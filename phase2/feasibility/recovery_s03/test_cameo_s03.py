"""Synthetic tests for cameo_s03 (recovery-s03). No network, no real data."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
import pyarrow as pa

from phase2.feasibility.recovery import checksum
from phase2.feasibility.recovery_s03 import cameo_s03 as s03
from phase2.feasibility.recovery import record_check as rc
from phase2.feasibility.recovery.test_record_check import (GENES, OTHER, SAMPLE, make_source,
                                                           write_transcripts)


def write_nested_shard(path, groups, per_niche=10, pad_to=12):
    """Like test_record_check.write_shard, but spot_gexp is Array2D [1, G] as in CAMEO-Lung."""
    names, gexp, mask, coords, spot = [], [], [], [], []
    for name, counts, xy in groups:
        for a in range(0, len(counts), per_niche):
            part, pxy = counts[a:a + per_niche], xy[a:a + per_niche]
            pad = pad_to - len(part)
            names.append(name)
            gexp.append(np.vstack([part, np.zeros((pad, part.shape[1]))]).astype(np.float32).tolist())
            mask.append([True] * len(part) + [False] * pad)
            coords.append(np.vstack([pxy, np.zeros((pad, 2))]).astype(np.int32).tolist())
            spot.append([part.sum(0).astype(np.float32).tolist()])
    table = pa.table({
        "name": pa.array(names, pa.string()),
        "gexp": pa.array(gexp, pa.list_(pa.list_(pa.float32()))),
        "mask": pa.array(mask, pa.list_(pa.bool_())),
        "cell_coords": pa.array(coords, pa.list_(pa.list_(pa.int32()))),
        "spot_gexp": pa.array(spot, pa.list_(pa.list_(pa.float32()))),
    })
    with pa.OSFile(str(path), "wb") as sink, pa.ipc.new_stream(sink, table.schema) as writer:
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

    def tearDown(self):
        self.tmp.cleanup()

    def groups(self, definition, cells):
        counts = self.expect[definition][cells][:, self.perm]
        other = self.expect["D1"][30:40][:, ::-1] + 7
        return [(SAMPLE, counts, self.cxy[cells]), (OTHER, other, self.cxy[30:40] + 5000)]

    def true_order(self):
        return [sorted(GENES)[j] for j in self.perm]


class NestedReaderTest(Fixture):
    def test_s02_reader_rejects_real_layout_and_s03_accepts_it(self):
        path = self.dir / "nested.arrow"
        write_nested_shard(path, self.groups("D1", slice(0, 30)))
        with self.assertRaises(ValueError):
            rc.read_release(path)
        groups, width, names = s03.read_release(path)
        self.assertEqual(width, len(GENES))
        self.assertEqual(names, sorted([SAMPLE, OTHER]))
        self.assertEqual(groups[SAMPLE].integrity_pass, groups[SAMPLE].niches)

    def test_flat_layout_still_accepted(self):
        from phase2.feasibility.recovery.test_record_check import write_shard
        path = self.dir / "flat.arrow"
        write_shard(path, self.groups("D1", slice(0, 30)))
        groups, width, _ = s03.read_release(path)
        self.assertEqual(width, len(GENES))
        self.assertEqual(len(groups[SAMPLE].sigs), 30)

    def test_pools_one_sample_across_shards(self):
        a, b = self.dir / "a.arrow", self.dir / "b.arrow"
        write_nested_shard(a, self.groups("D1", slice(0, 15))[:1])
        write_nested_shard(b, self.groups("D1", slice(15, 30)))
        groups, _, _ = s03.read_release([a, b])
        self.assertEqual(len(groups[SAMPLE].sigs), 30)


class RunTest(Fixture):
    def test_verified_order_written_with_checksum_and_no_names(self):
        path = self.dir / "nested.arrow"
        write_nested_shard(path, self.groups("D1", slice(0, 30)))
        order_out = self.dir / "order.json"
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            s03.main([str(self.transcripts), str(path), "--out", str(self.dir / "out"),
                      "--order-out", str(order_out)])
        printed = out.getvalue()
        report = json.loads(printed)
        self.assertEqual(report["status"], "verified")
        self.assertEqual(report["best_definition"], "D1")
        self.assertEqual(report["order_checksum"], checksum(self.true_order()))
        payload = json.loads(order_out.read_text(encoding="utf-8"))
        self.assertEqual(payload["names"], self.true_order())
        self.assertEqual(payload["checksum_sha256"], checksum(self.true_order()))
        self.assertEqual(report["order_file_sha256"], rc.file_sha256(order_out))
        written = next((self.dir / "out").glob("*.json")).read_text(encoding="utf-8")
        for text in (printed, written):
            self.assertNotIn(SAMPLE, text)
            self.assertNotIn("SYNTHCELL", text)

    def test_wrong_definition_never_verified_and_no_order_file(self):
        path = self.dir / "nested.arrow"
        write_nested_shard(path, self.groups("D2", slice(0, 30)))
        order_out = self.dir / "order.json"
        report, _ = s03.run(self.transcripts, [path], "D1", self.dir / "out",
                            order_out=order_out)
        self.assertNotEqual(report["status"], "verified")
        self.assertFalse(order_out.exists())


class LabelVersionTest(unittest.TestCase):
    PANEL = ["AAA1", "ACTA2", "COL1A2", "FN1", "ITGB6", "LYZ", "MRC1", "PDGFRB", "ZZZ9"]

    def test_map_is_closed_permutation(self):
        self.assertEqual(len(s03.ORIGINAL_TO_CORRECTED), 35)
        self.assertEqual(set(s03.ORIGINAL_TO_CORRECTED), set(s03.ORIGINAL_TO_CORRECTED.values()))
        self.assertEqual(set(s03.ORIGINAL_TO_CORRECTED), set(rc.SWAPPED))

    def test_sorted_by_corrected_names(self):
        flags = s03.label_version(sorted(self.PANEL))
        self.assertTrue(flags["alphabetical_under_corrected_names"])

    def test_sorted_by_original_names(self):
        # Columns sorted by the pre-correction label; each holds the corrected gene.
        full = sorted(set(self.PANEL) | set(s03.ORIGINAL_TO_CORRECTED))
        order = [s03.ORIGINAL_TO_CORRECTED.get(g, g) for g in full]
        flags = s03.label_version(order)
        self.assertTrue(flags["alphabetical_under_original_names"])
        self.assertFalse(flags["alphabetical_under_corrected_names"])
        self.assertEqual(flags["positions_out_of_alphabetical_original"], 0)
        self.assertEqual(flags["columns_where_labels_differ"], 35)


if __name__ == "__main__":
    unittest.main()
