"""Unit tests for bin/peka_fast.py. Run with: python -m unittest discover -s tests/python"""
import os
import random
import sys
import unittest
from itertools import product
from types import SimpleNamespace

try:
    import pandas as pd
except ImportError:
    pd = None

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import peka_fast  # noqa: E402


def reference_counts(seqs, k_length, window, repeats, kmer_list=False):
    """Same logic as pos_count_kmer in PEKA 1.0.0, for unmasked sequences."""
    shift = int((k_length + 1) / 2)
    zero_counts = {pos: 0 for pos in range(-window + shift, window + shift + 1)}
    counts = {"".join(kmer): zero_counts.copy() for kmer in product("ACGT", repeat=k_length)}
    for sequence in seqs:
        for i in range(k_length, len(sequence) - k_length + 1):
            kmer = sequence[i : i + k_length]
            pos = i - window - k_length + shift - 1
            if kmer in counts and pos in counts[kmer]:
                counts[kmer][pos] += 1
    return counts


class PosCountKmer(unittest.TestCase):
    def setUp(self):
        self.rng = random.Random(1)

    def sequences(self, number, length, alphabet="ACGT"):
        return ["".join(self.rng.choices(alphabet, k=length)) for _ in range(number)]

    def check(self, seqs, k_length, window):
        fast = peka_fast.make_pos_count_kmer(None)(seqs, k_length, window, "unmasked")
        expected = reference_counts(seqs, k_length, window, "unmasked")
        self.assertEqual(fast, expected)
        # PEKA relies on the order of k-mers and positions
        self.assertEqual(list(fast), list(expected))
        self.assertEqual(list(fast["A" * k_length]), list(expected["A" * k_length]))

    def test_same_counts(self):
        for k_length in (3, 4, 5):
            for window in (20, 150):
                with self.subTest(k_length=k_length, window=window):
                    self.check(self.sequences(200, 2 * (window + k_length) + 1), k_length, window)

    def test_unknown_bases_and_short_sequences(self):
        seqs = self.sequences(50, 51, "ACGTN") + self.sequences(20, 30) + self.sequences(5, 4) + ["", "N" * 51]
        self.check(seqs, 5, 20)

    def test_no_sequences(self):
        self.check([], 5, 20)

    def test_more_sequences_than_one_chunk(self):
        chunk, peka_fast.CHUNK = peka_fast.CHUNK, 7
        try:
            self.check(self.sequences(50, 51), 5, 20)
        finally:
            peka_fast.CHUNK = chunk

    def test_masked_runs_use_the_original(self):
        fast = peka_fast.make_pos_count_kmer(lambda *args: args)
        self.assertEqual(fast(["ACGT"], 5, 20, "masked"), (["ACGT"], 5, 20, "masked", False))


class Table:
    """Stands in for the BedTool returned by PEKA's intersect."""

    def __init__(self, rows):
        self.rows = rows

    def to_dataframe(self, names, dtype):
        return pd.DataFrame(self.rows, columns=names).astype(dtype)


@unittest.skipIf(pd is None, "needs pandas")
class IntersectMergeInfo(unittest.TestCase):
    def setUp(self):
        self.calls = 0
        self.sites = Table(
            [
                ("chr2", 9, 10, ".", 4, "-"),
                ("chr1", 4, 5, ".", 1, "+"),
                ("chr1", 4, 5, ".", 2, "+"),
                ("chr1", 4, 5, ".", 7, "-"),
            ]
        )
        self.regions = Table(
            [
                ("chr1", "x", "intron", 5, 5, ".", "+", ".", "gene a"),
                ("chr1", "x", "intron", 5, 5, ".", "-", ".", "gene b"),
                ("chr2", "x", "UTR3", 10, 10, ".", "-", ".", "gene c"),
            ]
        )
        self.merge = peka_fast.make_intersect_merge_info(
            SimpleNamespace(REGIONS_MAP={"intron": "intron.bed"}, intersect=self.intersect)
        )

    def intersect(self, interval_file, s_file):
        self.calls += 1
        return self.sites if interval_file == "intron.bed" else self.regions

    def test_scores_are_added_up_per_position_and_strand(self):
        table = self.merge("intron", "xl.bed")
        self.assertEqual(
            table[["chrom", "start", "end", "strand", "score", "feature", "attributes"]].values.tolist(),
            [
                ["chr1", 4, 5, "+", 3, "intron", "gene a"],
                ["chr1", 4, 5, "-", 7, "intron", "gene b"],
                ["chr2", 9, 10, "-", 4, "UTR3", "gene c"],
            ],
        )

    def test_second_call_reuses_an_unchanged_result(self):
        first = self.merge("intron", "xl.bed")
        expected = first.copy()
        first["score"] = 0
        first["quantile"] = 1
        second = self.merge("intron", "xl.bed")
        self.assertEqual(self.calls, 2)
        pd.testing.assert_frame_equal(second, expected)

    def test_no_overlap(self):
        self.regions = None
        self.assertIsNone(self.merge("intron", "xl.bed"))


if __name__ == "__main__":
    unittest.main()
