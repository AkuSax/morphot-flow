"""Synthetic tests for source counts, the record-level CLI and the power helpers.

Tiny deterministic fixtures written to a temporary directory. No network, no real data.
"""
import contextlib
import gzip
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pyarrow as pa

from phase2.feasibility.recovery import checksum
from phase2.feasibility.recovery import record_check as rc
from phase2.feasibility.recovery.power import curve, self_match, table8_equal
from phase2.feasibility.recovery.source import read_transcripts

GENES = ["GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_E", "GENE_F"]
CONTROLS = ["NegControlProbe_X1", "UnassignedCodeword_0007"]
SAMPLE, OTHER = "SYNTH_SAMPLE_1", "SYNTH_SAMPLE_2"
CELL_PREFIX = "SYNTHCELL"


def make_source(n_cells=40, seed=3, tie=False):
    """Return transcript rows and expected per-definition counts [cells, genes]."""
    rng = np.random.default_rng(seed)
    rows, expect = [], {d: np.zeros((n_cells, len(GENES)), int) for d in ("D1", "D2", "D3")}
    centroids = []
    for c in range(n_cells):
        cx, cy = 20 * (c % 8) + 5, 20 * (c // 8) + 5
        centroids.append((cx, cy))
        cid = f"{SAMPLE}_{CELL_PREFIX}{c:04d}"
        for g, gene in enumerate(GENES):
            # Four transcript kinds: nucleus/good, nucleus/low-qv, cyto/good, cyto/low-qv.
            k = rng.integers(0, 4, size=4) + (np.arange(4) == 2)  # >=1 cytoplasmic good
            if tie and gene == "GENE_F":
                k = kinds_of_e[c]
            for kind, n in enumerate(k):
                nucleus, qv = kind < 2, (30.0 if kind % 2 == 0 else 10.0)
                for _ in range(int(n)):
                    rows.append((cid, int(nucleus), gene, cx + 0.25, cy + 0.25, qv))
                    if qv >= 20:
                        expect["D1"][c, g] += 1
                        if nucleus:
                            expect["D3"][c, g] += 1
                    if nucleus:
                        expect["D2"][c, g] += 1
            if tie and gene == "GENE_E":
                kinds_of_e[c] = k
        rows.append((cid, 1, CONTROLS[c % 2], cx + 0.25, cy + 0.25, 30.0))
    rows.append(("UNASSIGNED", 0, "GENE_A", 1.0, 1.0, 30.0))
    return rows, expect, np.array(centroids)


kinds_of_e = {}


def write_transcripts(path, rows):
    with gzip.open(path, "wt", encoding="utf-8", newline="") as f:
        f.write('"transcript_id","cell_id","overlaps_nucleus","feature_name","x_location",'
                '"y_location","z_location","qv","fov_name","nucleus_distance"\n')
        for t, (cid, nuc, gene, x, y, qv) in enumerate(rows):
            f.write(f'{t},"{cid}",{nuc},"{gene}",{x},{y},1.0,{qv},"A1",0.0\n')


def write_shard(path, groups, file_format=False, drop=None):
    """groups: list of (name, counts [n, G], coords [n, 2]). Pads each niche to 12 rows."""
    names, gexp, mask, coords, spot = [], [], [], [], []
    for name, counts, xy in groups:
        for a in range(0, len(counts), 10):
            part, pxy = counts[a:a + 10], xy[a:a + 10]
            pad = 12 - len(part)
            names.append(name)
            gexp.append(np.vstack([part, np.zeros((pad, part.shape[1]))]).astype(np.float32).tolist())
            mask.append([True] * len(part) + [False] * pad)
            coords.append(np.vstack([pxy, np.zeros((pad, 2))]).astype(np.int32).tolist())
            spot.append(part.sum(0).astype(np.float32).tolist())
    table = pa.table({
        "name": pa.array(names, pa.string()),
        "gexp": pa.array(gexp, pa.list_(pa.list_(pa.float32()))),
        "mask": pa.array(mask, pa.list_(pa.bool_())),
        "cell_coords": pa.array(coords, pa.list_(pa.list_(pa.int32()))),
        "spot_gexp": pa.array(spot, pa.list_(pa.float32())),
    })
    if drop:
        table = table.drop_columns([drop])
    opener = pa.ipc.new_file if file_format else pa.ipc.new_stream
    with pa.OSFile(str(path), "wb") as sink, opener(sink, table.schema) as writer:
        for batch in table.to_batches(max_chunksize=3):
            writer.write_batch(batch)


class Fixture(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self.tmp.name)
        self.rows, self.expect, self.cxy = make_source()
        self.transcripts = self.dir / "transcripts.csv.gz"
        write_transcripts(self.transcripts, self.rows)
        self.perm = np.random.default_rng(11).permutation(len(GENES))
        self.offset = np.array([1000, -300])

    def tearDown(self):
        self.tmp.cleanup()

    def shard(self, definition="D2", cells=slice(0, 30), name=SAMPLE, extra=True, **kw):
        counts = self.expect[definition][cells][:, self.perm]
        groups = [(name, counts, self.cxy[cells] + self.offset)]
        if extra:  # A second sample with different counts and far-away coordinates.
            other = self.expect["D1"][30:40][:, ::-1] + 7
            groups.append((OTHER, other, self.cxy[30:40] + 5000))
        path = self.dir / "shard.arrow"
        write_shard(path, groups, **kw)
        return path

    def run_cli(self, *args):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            rc.main([*map(str, args), "--out", str(self.dir / "out")])
        return out.getvalue()


class SourceTest(Fixture):
    def test_counts_per_definition(self):
        src = read_transcripts(self.transcripts, chunksize=50)
        self.assertEqual(src["features"], sorted(GENES))
        order = [int(c[-4:]) for c in src["cells"]]
        for d in ("D1", "D2", "D3"):
            np.testing.assert_array_equal(src["counts"][d], self.expect[d][order])
        np.testing.assert_allclose(src["centroid"], self.cxy[order] + 0.25)
        self.assertEqual(src["stats"]["unassigned_rows"], 1)
        self.assertEqual(src["stats"]["control_features"], 2)


class RecordCheckTest(Fixture):
    def test_verified_with_named_sample(self):
        shard = self.shard()
        printed = self.run_cli(shard, self.transcripts, SAMPLE, "D2")
        report = json.loads(printed)
        self.assertEqual(report["status"], "verified")
        expected = checksum([GENES[j] for j in self.perm])
        self.assertEqual(report["order_checksum"], expected)
        written = (self.dir / "out" / report["written"]).read_text(encoding="utf-8")
        full = json.loads(written)
        self.assertEqual(full["results"][0]["pairing"]["offset"], [1000, -300])
        self.assertEqual(full["results"][0]["release"]["integrity_pass"], 3)
        for text in (printed, written, report["written"]):
            self.assertNotIn(SAMPLE, text)
            self.assertNotIn(CELL_PREFIX, text)

    def test_auto_all_definitions_and_directory_input(self):
        shard = self.shard(definition="D3")
        report = json.loads(self.run_cli(shard, self.dir, "auto", "all"))
        self.assertEqual(report["best_definition"], "D3")
        self.assertEqual(report["status"], "verified")
        by_def = {r["definition"]: r for r in report["results"]}
        self.assertNotEqual(by_def["D1"]["status"], "verified")
        self.assertEqual(by_def["D1"]["paired"], 0)

    def test_file_format_and_write_order(self):
        shard = self.shard(file_format=True)
        self.run_cli(shard, self.transcripts, SAMPLE, "D2", "--write-order")
        order = next((self.dir / "out").glob("*_order.txt")).read_text(encoding="utf-8")
        self.assertEqual(order.split("\n"), [GENES[j] for j in self.perm])

    def test_absent_sample_is_unresolved(self):
        shard = self.shard()
        report = json.loads(self.run_cli(shard, self.transcripts, "NOT_THERE", "D2"))
        self.assertEqual(report["status"], "unresolved")
        full = json.loads((self.dir / "out" / report["written"]).read_text(encoding="utf-8"))
        self.assertEqual(full["status"], "unresolved")

    def test_tied_columns_stay_ambiguous(self):
        kinds_of_e.clear()
        self.rows, self.expect, self.cxy = make_source(tie=True)
        write_transcripts(self.transcripts, self.rows)
        report = json.loads(self.run_cli(self.shard(), self.transcripts, SAMPLE, "D2"))
        self.assertEqual(report["status"], "inferred")
        self.assertIsNone(report["order_checksum"])
        self.assertEqual(report["results"][0]["ambiguous_columns"], 2)

    def test_package_wrapper(self):
        from phase2.feasibility.recovery import run_record_check
        report = run_record_check(self.shard(), self.transcripts, SAMPLE, "D2", self.dir / "o")
        self.assertEqual(report["status"], "verified")
        json.dumps(report)

    def test_missing_column_rejected(self):
        shard = self.shard(drop="mask")
        with self.assertRaises(SystemExit), contextlib.redirect_stdout(io.StringIO()):
            self.run_cli(shard, self.transcripts, SAMPLE, "D2")


class PairingTest(unittest.TestCase):
    def test_strict_rejects_shared_signature(self):
        rel = np.array([[10, 10]])
        src = np.array([[10, 10], [40, 40]])
        sigs = ["s", "s"]
        r, s = rc.pair_records(rel, ["s"], src, sigs, 2, (0, 0), strict=True)
        self.assertEqual(len(r), 0)
        r, s = rc.pair_records(rel, ["s"], src, sigs, 2, (0, 0), strict=False)
        self.assertEqual((r.tolist(), s.tolist()), ([0], [0]))

    def test_two_candidates_in_box_unpaired(self):
        rel = np.array([[10, 10]])
        src = np.array([[10, 10], [11, 10]])
        r, _ = rc.pair_records(rel, ["s"], src, ["s", "s"], 2, (0, 0), strict=False)
        self.assertEqual(len(r), 0)

    def test_offset_estimate(self):
        rng = np.random.default_rng(0)
        src = rng.integers(0, 1000, size=(30, 2))
        rel = src + np.array([7, -4]) + rng.integers(-1, 2, size=(30, 2))
        sigs = [f"k{i}" for i in range(30)]
        offset, n, support = rc.estimate_offset(rel, sigs, src, sigs, 1)
        self.assertEqual(offset.tolist(), [7, -4])
        self.assertEqual((n, support), (30, 30))


class PowerHelpersTest(unittest.TestCase):
    def test_self_match_reports_zero_and_ties(self):
        m = np.array([[1, 1, 0, 2], [0, 0, 0, 3], [2, 2, 0, 1]])
        out = self_match(m, ["A", "B", "C", "D"], np.random.default_rng(0))
        self.assertEqual(out["zero_names"], ["C"])
        self.assertEqual(out["tied_nonzero_names"], ["A", "B"])
        self.assertEqual(out["matched"], 2)

    def test_curve_and_table8(self):
        m = np.arange(1, 61).reshape(30, 2)
        out = curve(m, ["A", "B"], 0)
        self.assertEqual(out["cells_for_all_columns_matched_all_reps"], 25)
        self.assertEqual(set(table8_equal(["A", "B"]).values()), {False})


if __name__ == "__main__":
    unittest.main()
