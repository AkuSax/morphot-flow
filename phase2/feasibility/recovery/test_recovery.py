"""Synthetic tests for recovery utilities. Tiny deterministic fixtures, no network."""
import hashlib
import json
import unittest

import numpy as np

from phase2.feasibility.recovery import (checksum, compare_names, match_columns,
                                         row_signatures)

PANEL = ["GENE_A", "GENE_B", "GENE_C", "GENE_D"]


def counts(rows=6, cols=4, seed=0):
    """Distinct integer columns: column j is shifted so no two columns are equal."""
    rng = np.random.default_rng(seed)
    base = rng.integers(0, 5, size=(rows, cols))
    base[0] = np.arange(cols) + 1  # Guarantees column uniqueness.
    return base


class CompareNamesTest(unittest.TestCase):
    def test_identity_is_verified(self):
        out = compare_names(PANEL, list(PANEL))
        self.assertEqual(out["status"], "verified")
        self.assertEqual(out["order"], [0, 1, 2, 3])
        self.assertEqual(out["exact"]["count"], 4)
        self.assertEqual(out["normalized"]["count"], 0)
        json.dumps(out)

    def test_permutation_recovered(self):
        source = ["GENE_C", "GENE_A", "GENE_D", "GENE_B"]
        out = compare_names(PANEL, source)
        self.assertEqual(out["status"], "verified")
        self.assertEqual([source[j] for j in out["order"]], PANEL)

    def test_missing_and_extra(self):
        out = compare_names(PANEL, ["GENE_A", "GENE_B", "GENE_C", "NEG_CTRL_1"])
        self.assertEqual(out["status"], "unresolved")
        self.assertIsNone(out["order"])
        self.assertEqual(out["missing"]["names"], ["GENE_D"])
        self.assertEqual(out["extra"]["names"], ["NEG_CTRL_1"])

    def test_duplicate_source_names_are_ambiguous(self):
        out = compare_names(PANEL, ["GENE_A", "GENE_B", "GENE_C", "GENE_D", "GENE_D"])
        self.assertEqual(out["duplicates"]["source"], ["GENE_D"])
        self.assertEqual(out["ambiguous"]["items"][0]["candidates"], [3, 4])
        self.assertEqual(out["status"], "unresolved")

    def test_duplicate_release_names_are_ambiguous(self):
        out = compare_names(["GENE_A", "GENE_A"], ["GENE_A", "GENE_B"])
        self.assertEqual(out["duplicates"]["release"], ["GENE_A"])
        self.assertEqual(out["ambiguous"]["count"], 2)
        self.assertEqual(out["status"], "unresolved")

    def test_case_and_version_reported_separately(self):
        release = ["ENSG00000000001.5", "gene_b", "GENE_C"]
        source = ["ENSG00000000001", "GENE_B", "GENE_C"]
        out = compare_names(release, source)
        self.assertEqual(out["status"], "inferred")
        self.assertEqual(out["order"], [0, 1, 2])
        self.assertEqual(out["normalized"]["by_rule"],
                         {"ensembl_version": 1, "case_fold": 1})
        self.assertEqual(out["exact"]["count"], 1)

    def test_case_fold_collision_is_ambiguous(self):
        out = compare_names(["gene_a", "GENE_B"], ["GENE_A", "Gene_A", "GENE_B"])
        self.assertEqual(out["ambiguous"]["items"][0]["candidates"], [0, 1])
        self.assertEqual(out["status"], "unresolved")

    def test_exact_outranks_normalized(self):
        out = compare_names(["GENE_A", "gene_a"], ["GENE_A"])
        self.assertEqual(out["exact"]["pairs"], [[0, 0]])
        self.assertEqual(out["ambiguous"]["items"][0]["release_index"], 1)
        self.assertEqual(out["status"], "unresolved")

    def test_alias_requires_versioned_table(self):
        aliases = {"version": "synthetic-v1", "table": {"OLD_B": "GENE_B"}}
        out = compare_names(["GENE_A", "OLD_B"], ["GENE_A", "GENE_B"], aliases)
        self.assertEqual(out["status"], "inferred")
        self.assertEqual(out["normalized"]["by_rule"]["alias"], 1)
        self.assertEqual(out["normalized"]["alias_version"], "synthetic-v1")
        with self.assertRaises(ValueError):
            compare_names(["GENE_A"], ["GENE_A"], {"table": {"X": "Y"}})

    def test_invalid_identifiers_rejected(self):
        for bad in ([], ["GENE_A", ""], ["GENE_A "], ["GENE_A", 3], "GENE_A"):
            with self.assertRaises(ValueError):
                compare_names(bad, PANEL)
            with self.assertRaises(ValueError):
                compare_names(PANEL, bad)


class MatchColumnsTest(unittest.TestCase):
    def test_identity(self):
        x = counts()
        out = match_columns(x, x.copy())
        self.assertEqual(out["status"], "verified")
        self.assertEqual(out["order"], [0, 1, 2, 3])
        json.dumps(out)

    def test_permutation_recovery(self):
        x = counts(rows=8, cols=6, seed=1)
        perm = [4, 0, 5, 2, 1, 3]
        source = x[:, np.argsort(perm)]  # Source column perm[i] holds release column i.
        out = match_columns(x, source)
        self.assertEqual(out["status"], "verified")
        self.assertEqual(out["order"], perm)

    def test_float32_counts_accepted(self):
        x = counts()
        out = match_columns(x.astype(np.float32), x.astype(np.int32))
        self.assertEqual(out["status"], "verified")

    def test_missing_release_column(self):
        x = counts()
        source = x[:, :3]
        out = match_columns(x, source)
        self.assertEqual(out["status"], "unresolved")
        self.assertEqual(out["unmatched"]["release"], [3])
        self.assertIsNone(out["order"])
        self.assertEqual(out["partial"], [0, 1, 2, None])

    def test_extra_source_column(self):
        x = counts()
        source = np.column_stack([x, np.full(x.shape[0], 9)])
        strict = match_columns(x, source)
        self.assertEqual(strict["status"], "inferred")
        self.assertEqual(strict["unmatched"]["source"], [4])
        self.assertIsNone(strict["order"])
        loose = match_columns(x, source, allow_extra_source=True)
        self.assertEqual(loose["status"], "verified")
        self.assertEqual(loose["order"], [0, 1, 2, 3])

    def test_tied_columns_stay_ambiguous(self):
        x = counts()
        x[:, 1] = 0
        x[:, 2] = 0
        out = match_columns(x, x.copy())
        self.assertEqual(out["status"], "inferred")
        self.assertEqual(out["ambiguous"], [{"release": [1, 2], "source": [1, 2]}])
        self.assertEqual(out["partial"], [0, None, None, 3])
        self.assertEqual(out["zero_release_columns"], [1, 2])

    def test_too_few_rows_cannot_separate(self):
        x = np.array([[1, 1, 2, 2]])
        out = match_columns(x, x[:, ::-1].copy())
        self.assertEqual(out["status"], "inferred")
        self.assertIsNone(out["order"])
        self.assertEqual(len(out["ambiguous"]), 2)

    def test_near_equal_column_is_not_matched(self):
        x = counts()
        source = x.copy()
        source[2, 1] += 1  # One count off: no tolerance, no correlation.
        out = match_columns(x, source)
        self.assertEqual(out["unmatched"]["release"], [1])
        self.assertEqual(out["status"], "unresolved")

    def test_swapped_labels_recovered_by_content(self):
        # Labels in sorted order, but two columns hold each other's content.
        x = counts(rows=10, cols=5, seed=3)
        release = x[:, [0, 3, 2, 1, 4]]
        out = match_columns(release, x)
        self.assertEqual(out["order"], [0, 3, 2, 1, 4])
        names = ["G0", "G1", "G2", "G3", "G4"]
        self.assertEqual([names[j] for j in out["order"]], ["G0", "G3", "G2", "G1", "G4"])

    def test_invalid_inputs_rejected(self):
        x = counts()
        bad = [x.astype(float) + 0.5, np.where(x == 0, np.nan, x).astype(float),
               np.where(x == 0, np.inf, x).astype(float), -x - 1, x[0], x[:0],
               x.astype(bool), x.tolist()]
        for b in bad:
            with self.assertRaises(ValueError):
                match_columns(b, x)
        with self.assertRaises(ValueError):
            match_columns(x, x[:3])
        with self.assertRaises(ValueError):
            match_columns(x, x, allow_extra_source=1)


class ChecksumTest(unittest.TestCase):
    def test_known_digest_and_order_sensitivity(self):
        expected = hashlib.sha256(b"GENE_A\nGENE_B").hexdigest()
        self.assertEqual(checksum(["GENE_A", "GENE_B"]), expected)
        self.assertEqual(checksum(("GENE_A", "GENE_B")), expected)
        self.assertNotEqual(checksum(["GENE_B", "GENE_A"]), expected)

    def test_invalid_rejected(self):
        for bad in ([], [""], [" GENE_A"], [None], "GENE_A"):
            with self.assertRaises(ValueError):
                checksum(bad)


class RowSignatureTest(unittest.TestCase):
    def test_invariant_to_column_order(self):
        x = counts(seed=4)
        self.assertEqual(row_signatures(x), row_signatures(x[:, [3, 1, 0, 2]]))
        self.assertNotEqual(row_signatures(x)[0], row_signatures(x + 1)[0])

    def test_rejects_non_integer(self):
        with self.assertRaises(ValueError):
            row_signatures(np.array([[0.5, 1.0]]))


if __name__ == "__main__":
    unittest.main()
