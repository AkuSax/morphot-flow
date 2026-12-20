"""Unit tests for the Swedish S-BSST1410 metadata-only adapter (test_sweden_adapter.py)."""
from __future__ import annotations

import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock
import zipfile

from phase2.production.adapters.b1_adapter import AdapterValidationError
from phase2.production.s05.sweden_adapter import (
    DEFAULT_CACHE_RELPATH,
    DEFAULT_METADATA_RELPATH,
    DEFAULT_SUMMARY_RELPATH,
    ROLE,
    SwedenCacheMissingError,
    SwedenManifestDigestError,
    SwedenOutcomeLockedError,
    SwedenVisiumAdapter,
)
from phase2.production.types import ROOT

N_SECTIONS = 25
N_BLOCKS = 16
N_DONORS = 8
SPOTS = 6


def _write_synthetic_tree(base: Path) -> dict[str, Path]:
    """Write a 25-section, 16-block, 8-donor synthetic cache with the real file layouts."""
    sids = [f"SYN{i:02d}-A1" for i in range(N_SECTIONS)]  # sorted order == ordinal order
    # Blocks 0..15, donor = block // 2 (donors 0-3 IPF, 4-7 control); sections 16..24 reuse blocks 0..8.
    block_of = [i if i < N_BLOCKS else i - N_BLOCKS for i in range(N_SECTIONS)]

    # Metadata TSV (same columns used by the real sweden.tsv, extra columns omitted).
    tsv = base / "sweden.tsv"
    lines = ["sample_name\tsample_id\tcondition\tsubject_alias\ttissue_alias"]
    for i, sid in enumerate(sids):
        b = block_of[i]
        donor = b // 2
        cond = "IPF" if donor < 4 else "control"
        lines.append(f"name{i}\t{sid}\t{cond}\tDON{donor}\tBLK{b:02d}")
    tsv.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Alignment ZIP: one oligo JSON per section, plus macOS junk entries that must be ignored.
    zpath = base / "hs_image_alignment_jsons.zip"
    with zipfile.ZipFile(zpath, "w") as z:
        z.writestr("image_alignment_jsons/", "")
        z.writestr("__MACOSX/image_alignment_jsons/._junk", b"x")
        for i, sid in enumerate(sids):
            in_tissue = 3 + (i % 3)
            oligo = [
                {"x": j, "y": j, "row": j, "col": 0, "dia": 90.0, "imageX": 1.0, "imageY": 1.0,
                 "tissue": j < in_tissue}
                for j in range(SPOTS)
            ]
            align = {"serialNumber": sid.rsplit("-", 1)[0], "area": "A1", "oligo": oligo,
                     "fiducial": [], "transform": [[1, 0, 0], [0, 1, 0]]}
            z.writestr(f"image_alignment_jsons/{sid}.json", json.dumps(align))

    # Summary: ordinal-keyed records that pass all checks.
    details = {}
    for i in range(N_SECTIONS):
        details[f"{i:02d}"] = {
            "gene": {"gene_pass": True, "features": 36601},
            "alignment": {"spots": SPOTS, "pass": True, "scale_fit": 1.0,
                          "scale_from_dia_rel_err": 0.0, "hires_scale_rel_err": 0.0},
            "jpeg_wh": [12000, 11600],
            "hires_wh": [2000, 1930],
        }
    summary = base / "summary.json"
    summary.write_text(json.dumps({"records": N_SECTIONS, "records_detail": details}), encoding="utf-8")
    return {"tsv": tsv, "zip": zpath, "summary": summary}


class TestSwedenVisiumAdapter(unittest.TestCase):
    def setUp(self) -> None:
        self._td = tempfile.TemporaryDirectory()
        self.base = Path(self._td.name)
        self.paths = _write_synthetic_tree(self.base)

    def tearDown(self) -> None:
        self._td.cleanup()

    def _adapter(self, **kwargs: object) -> SwedenVisiumAdapter:
        return SwedenVisiumAdapter(
            self.base,
            cache_zip=self.paths["zip"],
            summary_path=self.paths["summary"],
            metadata_tsv=self.paths["tsv"],
            **kwargs,
        )

    def test_counts_25_16_8(self) -> None:
        inv = self._adapter().inventory()
        self.assertEqual(inv["n_sections"], 25)
        self.assertEqual(inv["n_blocks"], 16)
        self.assertEqual(inv["n_donors"], 8)
        self.assertEqual(len(inv["sections"]), 25)
        self.assertEqual(inv["total_spots"], 25 * SPOTS)
        for sec in inv["sections"]:
            self.assertGreater(sec["in_tissue_spot_count"], 0)
            self.assertLessEqual(sec["in_tissue_spot_count"], sec["spot_count"])
            self.assertEqual(sec["role"], ROLE)
            self.assertIn("affine_scale_fit", sec["scale_factors"])

    def test_four_ipf_and_four_control_donors(self) -> None:
        inv = self._adapter().inventory()
        counts: dict[str, int] = {}
        for donor in inv["donors"]:
            self.assertEqual(donor["role"], "external_validation_only")
            counts[donor["condition"]] = counts.get(donor["condition"], 0) + 1
        self.assertEqual(counts, {"IPF": 4, "control": 4})

    def test_donor_groups_cover_all_sections(self) -> None:
        groups = self._adapter().donor_groups()
        self.assertEqual(len(groups), 8)
        keys = [k for ks in groups.values() for k in ks]
        self.assertEqual(len(keys), 25)
        self.assertEqual(len(set(keys)), 25)

    def test_outcome_lock(self) -> None:
        adapter = self._adapter()
        self.assertFalse(adapter.outcomes_loaded)
        self.assertFalse(adapter.inventory()["outcomes_loaded"])
        self.assertFalse(adapter.inventory()["counts_loaded"])
        for name in ("load_counts", "load_expression", "load_outcomes"):
            with self.subTest(method=name), self.assertRaises(SwedenOutcomeLockedError):
                getattr(adapter, name)("anything")

    def test_missing_cache_raises_without_download(self) -> None:
        self.paths["zip"].unlink()
        adapter = self._adapter()
        with mock.patch("urllib.request.urlopen", side_effect=AssertionError("network used")) as up:
            with self.assertRaises(SwedenCacheMissingError) as ctx:
                adapter.inventory()
        self.assertIn("never downloads", str(ctx.exception))
        up.assert_not_called()

    def test_tampered_manifest_digest_mismatch(self) -> None:
        pinned = self._adapter().inventory()["manifest_sha256"]
        data = json.loads(self.paths["summary"].read_text(encoding="utf-8"))
        data["records_detail"]["00"]["alignment"]["scale_fit"] = 1.001
        self.paths["summary"].write_text(json.dumps(data), encoding="utf-8")
        with self.assertRaises(SwedenManifestDigestError):
            self._adapter(expected_manifest_sha256=pinned).inventory()

    def test_pinned_digest_accepted_when_unchanged(self) -> None:
        pinned = self._adapter().inventory()["manifest_sha256"]
        inv = self._adapter(expected_manifest_sha256=pinned).inventory()
        self.assertEqual(inv["manifest_sha256"], pinned)

    def test_manifest_digest_excludes_sample_keys(self) -> None:
        inv = self._adapter().inventory()
        blob = json.dumps({k: v for k, v in inv.items() if k != "sections" and k != "donors"})
        self.assertNotIn("SYN00-A1", blob)

    def test_real_cache_counts_when_present(self) -> None:
        zip_path = ROOT / DEFAULT_CACHE_RELPATH
        meta_path = ROOT / DEFAULT_METADATA_RELPATH
        summary_path = ROOT / DEFAULT_SUMMARY_RELPATH
        if not (zip_path.is_file() and meta_path.is_file() and summary_path.is_file()):
            self.skipTest("real S-BSST1410 cache or metadata not present locally")
        inv = SwedenVisiumAdapter(ROOT).inventory()
        self.assertEqual((inv["n_sections"], inv["n_blocks"], inv["n_donors"]), (25, 16, 8))
        self.assertEqual(inv["condition_donor_counts"], {"IPF": 4, "control": 4})
        self.assertFalse(inv["outcomes_loaded"])


if __name__ == "__main__":
    unittest.main()
