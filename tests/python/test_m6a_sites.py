"""Unit tests for bin/m6a_sites.py. Run with: python -m unittest discover -s tests/python"""
import gzip
import json
import os
import random
import sys
import tempfile
import unittest

import numpy as np
import pysam

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "bin"))
import m6a_sites as m6a  # noqa: E402

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        header, *body = [line.rstrip("\n").split("\t") for line in handle]
    return [dict(zip(header, line)) for line in body]


class InTempDir(unittest.TestCase):
    def setUp(self):
        self.start = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)

    def tearDown(self):
        os.chdir(self.start)
        self.tmp.cleanup()

    def write_fasta(self, contigs):
        with open("genome.fa", "w") as out:
            for name, seq in contigs.items():
                out.write(f">{name}\n{seq}\n")
        pysam.faidx("genome.fa")

    def run_command(self, *argv):
        args = m6a.parse_args([str(a) for a in argv])
        args.function(args)


class TestMotif(unittest.TestCase):
    def test_both_strands(self):
        forward = "TTTTGGACTTTTT"  # GGACT with its C at 7
        seq = np.frombuffer(b"N" * m6a.PAD + forward.encode() + b"N" * m6a.PAD, dtype=np.uint8)
        pos = np.arange(len(forward))
        plus = np.zeros(len(forward), dtype=bool)
        self.assertEqual(pos[m6a.is_drach_c(seq, pos, plus)].tolist(), [7])
        self.assertEqual(pos[m6a.is_drach_c(seq, pos, plus, 1)].tolist(), [6])
        self.assertEqual(m6a.kmers(seq, np.array([7]), np.array([False])), ["GGACT"])

        reverse = reverse_complement(forward)
        seq = np.frombuffer(b"N" * m6a.PAD + reverse.encode() + b"N" * m6a.PAD, dtype=np.uint8)
        c = len(forward) - 1 - 7
        self.assertEqual(pos[m6a.is_drach_c(seq, pos, ~plus)].tolist(), [c])
        self.assertEqual(pos[m6a.is_drach_c(seq, pos, ~plus, 1)].tolist(), [c + 1])
        self.assertEqual(m6a.kmers(seq, np.array([c]), np.array([True])), ["GGACT"])

    def test_motif_definition(self):
        for kmer, expected in {"GGACT": 1, "AAACA": 1, "TGACC": 1, "CGACT": 0, "GCACT": 0, "GGATT": 0, "GGACG": 0}.items():
            seq = np.frombuffer(b"N" * m6a.PAD + kmer.encode() + b"N" * m6a.PAD, dtype=np.uint8)
            self.assertEqual(int(m6a.is_drach_c(seq, np.array([3]), np.array([False]))[0]), expected, kmer)

    def test_contig_ends(self):
        seq = np.frombuffer(b"N" * m6a.PAD + b"ACT" + b"N" * m6a.PAD, dtype=np.uint8)
        self.assertFalse(m6a.is_drach_c(seq, np.array([0, 1, 2]), np.array([False, True, False]), 10).any())

    def test_background_of_c(self):
        # A motif C 10 nt upstream of the C at 13, and a C outside a motif 10 nt downstream
        seq = b"GGACT" + b"T" * 8 + b"C" + b"T" * 9 + b"C" + b"T" * 5
        padded = np.frombuffer(b"N" * m6a.PAD + seq + b"N" * m6a.PAD, dtype=np.uint8)
        result = m6a.background_share_of_c(padded, np.array([13]), np.array([False]), np.array([4]))
        self.assertEqual(result, (2.0, 4.0))


class TestCims(InTempDir):
    def setUp(self):
        super().setUp()
        # Plus strand: GGACT with its C at 50, and a C outside the motif at 60
        # Minus strand: AGTCC, i.e. GGACT read backwards, with the C opposite the G at 151
        seq = ["T"] * 300
        seq[47:52] = "GGACT"
        seq[60] = "C"
        seq[150:155] = "AGTCC"
        self.ref = "".join(seq)
        self.write_fasta({"chr1": self.ref, "empty": "ACGT" * 20})
        self.reads = []

    def add(self, start, cigar, changes=(), flag=0, low_quality=(), nm=None):
        """Read copied from the reference along the cigar, with {reference position: base} changes."""
        read = pysam.AlignedSegment()
        read.query_name = f"read{len(self.reads)}"
        seq, qual, position = "", [], start
        for op, length in cigar:
            for _ in range(length):
                if op in (1, 4):
                    seq += "G"
                    qual.append(30)
                elif op == 0:
                    seq += dict(changes).get(position, self.ref[position])
                    qual.append(5 if position in low_quality else 30)
                if op in (0, 2, 3):
                    position += 1
        read.query_sequence = seq
        read.flag, read.reference_id, read.reference_start, read.mapping_quality = flag, 0, start, 255
        read.cigartuples = cigar
        read.query_qualities = pysam.qualitystring_to_array("".join(chr(q + 33) for q in qual))
        read.set_tag("NM", len(dict(changes)) if nm is None else nm)
        self.reads.append(read)

    def call(self, *extra):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 300}, {"SN": "empty", "LN": 80}]}
        with pysam.AlignmentFile("reads.bam", "wb", header=header) as bam:
            for read in sorted(self.reads, key=lambda r: r.reference_start):
                bam.write(read)
        pysam.index("reads.bam")
        self.run_command("cims", "--id", "s", "--fasta", "genome.fa", "--bam", "reads.bam", *extra)
        with open("s.m6a_cims.json") as handle:
            summary = json.load(handle)
        return {(r["start"], r["strand"]): r for r in rows("s.m6a_cims.tsv.gz")}, summary

    def test_counts_and_coverage(self):
        for _ in range(3):
            self.add(45, [(0, 30)], {50: "T"})
        self.add(45, [(0, 30)])  # unchanged: coverage only
        self.add(45, [(0, 30)], {60: "T"})  # not a motif
        self.add(45, [(0, 30)], {50: "G"})  # another change: coverage only
        self.add(140, [(0, 30)], {151: "A"}, flag=16)
        self.add(140, [(0, 30)], {151: "A"}, flag=0)  # G-to-A on the plus strand is not an event
        table, summary = self.call()
        self.assertEqual(set(table), {("50", "+"), ("60", "+"), ("151", "-")})
        self.assertEqual([table["50", "+"][k] for k in ("ct_count", "coverage", "rate", "kmer", "drach")], ["3", "6", "0.5000", "GGACT", "1"])
        self.assertEqual([table["60", "+"][k] for k in ("ct_count", "coverage", "drach")], ["1", "6", "0"])
        self.assertEqual([table["151", "-"][k] for k in ("ct_count", "coverage", "kmer", "drach")], ["1", "1", "GGACT", "1"])
        self.assertEqual((summary["reads"], summary["ct_events"]), (8, 5))
        self.assertAlmostEqual(summary["ct_drach_share"], 0.8)

    def test_read_start_and_quality_filters(self):
        self.add(50, [(0, 30)], {50: "T"})  # first base of a plus read
        self.add(49, [(0, 30)], {50: "T"})  # second base
        self.add(122, [(0, 30)], {151: "A"}, flag=16)  # first base of a minus read
        self.add(45, [(0, 30)], {50: "T"}, low_quality=[50])
        self.add(48, [(0, 30)], {50: "T"})  # third base: counted
        table, summary = self.call()
        self.assertEqual(set(table), {("50", "+")})
        self.assertEqual((table["50", "+"]["ct_count"], table["50", "+"]["coverage"]), ("1", "1"))
        self.assertEqual(summary["ct_by_read_position"], {"0": 2, "1": 1, "2": 1})
        table, _ = self.call("--min-baseq", "0", "--min-read-pos", "0")
        self.assertEqual((table["50", "+"]["ct_count"], table["151", "-"]["ct_count"]), ("4", "1"))

    def test_gapped_reads(self):
        # Soft clip, insertion, deletion and intron before the motif
        self.add(20, [(4, 3), (0, 5), (1, 2), (0, 5), (2, 4), (0, 4), (3, 7), (0, 20)], {50: "T"}, nm=7)
        table, _ = self.call()
        self.assertEqual({k: (v["ct_count"], v["coverage"]) for k, v in table.items()}, {("50", "+"): ("1", "1")})

    def test_ignored_reads(self):
        for flag in (256, 2048, 512):
            self.add(45, [(0, 30)], {50: "T"}, flag=flag)
        table, summary = self.call()
        self.assertEqual((table, summary["reads"], summary["ct_drach_share"]), ({}, 0, 0))

    def test_threads_give_same_result(self):
        for _ in range(3):
            self.add(45, [(0, 30)], {50: "T"})
        one, _ = self.call("--threads", "1")
        two, _ = self.call("--threads", "2")
        self.assertEqual(one, two)

    def test_enrichment_without_dna_variants(self):
        # The motif C at 50 and the C at 60 are each other's background. The variant at 151 gets a C at 161
        self.ref = self.ref[:161] + "G" + self.ref[162:]
        self.write_fasta({"chr1": self.ref, "empty": "ACGT" * 20})
        self.add(45, [(0, 30)], {50: "T"})
        self.add(55, [(0, 30)], {60: "T"})
        _, expected = self.call()
        self.assertEqual((expected["ct_variant_positions"], expected["ct_variant_events"]), (0, 0))
        self.assertEqual((expected["ct_drach_share"], expected["ct_background_share"]), (0.5, 0.5))

        # A variant in the motif on the minus strand: all 20 reads have it
        for _ in range(20):
            self.add(140, [(0, 30)], {151: "A"}, flag=16)
        table, summary = self.call()
        self.assertEqual([table["151", "-"][k] for k in ("ct_count", "coverage", "rate", "drach")], ["20", "20", "1.0000", "1"])
        self.assertEqual((summary["ct_events"], summary["ct_positions"]), (22, 3))
        self.assertEqual((summary["ct_variant_events"], summary["ct_variant_positions"]), (20, 1))
        for key in ("ct_drach_share", "ct_background_share"):
            self.assertEqual(summary[key], expected[key], key)

        # The threshold is the one used for the sites
        _, summary = self.call("--max-ct-rate", "1")
        self.assertEqual(summary["ct_variant_events"], 0)
        self.assertAlmostEqual(summary["ct_drach_share"], 21 / 22)

    def test_only_dna_variants(self):
        for _ in range(10):
            self.add(45, [(0, 30)], {50: "T"})
        table, summary = self.call()
        self.assertEqual(set(table), {("50", "+")})
        self.assertEqual((summary["ct_events"], summary["ct_variant_events"]), (10, 10))
        self.assertEqual((summary["ct_drach_share"], summary["ct_background_share"]), (0, 0))


class TestOffset(InTempDir):
    def setUp(self):
        super().setUp()
        rng = random.Random(1)
        self.seq = "".join(rng.choice("ACGT") for _ in range(200000))
        self.write_fasta({"chr1": self.seq})
        self.rng = rng

    def write_crosslinks(self, path, distance=None, minus=False):
        """Random crosslinks, half of them `distance` nt upstream of a DRACH C if given."""
        seq = reverse_complement(self.seq) if minus else self.seq
        drach_c = [i for i in range(20, len(seq) - 20) if m6a_match(seq[i - 3 : i + 2])]
        with open(path, "w") as out:
            for _ in range(4000):
                position = self.rng.randrange(20, len(seq) - 20)
                if distance is not None and self.rng.random() < 0.5:
                    position = self.rng.choice(drach_c) - distance
                if minus:
                    position = len(seq) - 1 - position
                print("chr1", position, position + 1, ".", 2, "-" if minus else "+", sep="\t", file=out)

    def measure(self, *extra):
        self.run_command("offset", "--id", "s", "--fasta", "genome.fa", "--crosslinks", "xl.bed", "--min-events", 1000, *extra)
        with open("s.m6a_offset.json") as handle:
            return json.load(handle)

    def test_planted_offsets(self):
        for distance, minus in ((1, False), (1, True), (2, False), (-1, True)):
            self.write_crosslinks("xl.bed", distance, minus)
            result = self.measure()
            self.assertEqual((result["best"], result["status"]), (distance, "clear"), (distance, minus))

    def test_no_signal(self):
        self.write_crosslinks("xl.bed")
        self.assertEqual(self.measure()["status"], "unclear")

    def test_too_few(self):
        self.write_crosslinks("xl.bed", 1)
        self.assertEqual(self.measure("--min-events", 100000)["status"], "too_few")

    def test_no_crosslinks(self):
        open("xl.bed", "w").close()
        self.assertEqual(self.measure()["status"], "too_few")


def m6a_match(kmer):
    return len(kmer) == 5 and kmer[0] in "AGT" and kmer[1] in "AG" and kmer[2:4] == "AC" and kmer[4] in "ACT"


class TestResolve(unittest.TestCase):
    @staticmethod
    def sample(name, best, status):
        return dict(id=name, best=best, status=status)

    def test_borrow(self):
        measured = [self.sample("wt", 1, "clear"), self.sample("ko", 4, "unclear"), self.sample("small", 2, "too_few")]
        self.assertEqual(
            m6a.resolve_offsets(measured, "auto"), {"wt": (1, "measured"), "ko": (1, "borrowed"), "small": (1, "borrowed")}
        )

    def test_disagreement(self):
        measured = [self.sample("a", 1, "clear"), self.sample("b", 2, "clear"), self.sample("c", 4, "unclear")]
        self.assertEqual(m6a.resolve_offsets(measured, "auto"), {"a": (1, "measured"), "b": (2, "measured"), "c": (None, "none")})

    def test_fixed_and_off(self):
        measured = [self.sample("a", 1, "clear")]
        self.assertEqual(m6a.resolve_offsets(measured, "0"), {"a": (0, "fixed")})
        self.assertEqual(m6a.resolve_offsets(measured, "none"), {"a": (None, "off")})


class TestSites(InTempDir):
    def setUp(self):
        super().setUp()
        seq = ["T"] * 200
        seq[47:52] = "GGACT"
        seq[97:102] = "AAACA"
        seq[150:155] = "AGTCC"
        self.write_fasta({"chr1": "".join(seq)})
        with gzip.open("s.m6a_cims.tsv.gz", "wt") as out:
            print(*m6a.CIMS_COLUMNS, sep="\t", file=out)
            print("chr1", 50, 51, "+", 4, 10, 0.4, "GGACT", 1, sep="\t", file=out)
            print("chr1", 60, 61, "+", 9, 10, 0.9, "TTTCT", 0, sep="\t", file=out)
            print("chr1", 100, 101, "+", 5, 10, 0.5, "AAACA", 1, sep="\t", file=out)
        with open("xl.bed", "w") as out:
            for start, count, strand in ((49, 6, "+"), (99, 2, "+"), (120, 50, "+"), (152, 7, "-")):
                print("chr1", start, start + 1, ".", count, strand, sep="\t", file=out)

    def call(self, shift, *extra):
        with open("m6a_offsets.tsv", "w") as out:
            print("id\toffset\tsource", f"s\t{shift}\tmeasured", sep="\n", file=out)
        self.run_command(
            "sites", "--id", "s", "--fasta", "genome.fa", "--cims", "s.m6a_cims.tsv.gz",
            "--crosslinks", "xl.bed", "--offsets", "m6a_offsets.tsv", *extra,
        )
        return {(r["start"], r["strand"]): (r["source"], r["ct_count"], r["truncations"]) for r in rows("s.m6a_sites.tsv")}

    def test_combined_at_the_m6a(self):
        self.assertEqual(
            self.call(1), {("49", "+"): ("both", "4", "6"), ("99", "+"): ("cims", "5", "2"), ("152", "-"): ("cits", "0", "7")}
        )
        with open("s.m6a_sites.bed") as handle:
            self.assertEqual(handle.readline().split(), ["chr1", "49", "50", "GGACT", "10", "+"])

    def test_dna_variants(self):
        site = ("chr1", 100, "+")
        self.assertEqual(len(m6a.combine({site: (5, 10, "AAACA")}, {}, 3, 0.01, 0.5, 5)), 1)
        self.assertEqual(len(m6a.combine({site: (6, 10, "AAACA")}, {}, 3, 0.01, 0.5, 5)), 0)
        self.assertEqual(len(m6a.combine({site: (3, 3, "AAACA")}, {}, 3, 0.01, 0.5, 5)), 1)  # too few reads to tell
        # Truncations are not affected
        self.assertEqual(m6a.combine({site: (9, 10, "AAACA")}, {site: (5, "AAACA")}, 3, 0.01, 0.5, 5)[0][-1], "cits")

    def test_minimum_rate(self):
        site = ("chr1", 100, "+")
        self.assertEqual(len(m6a.combine({site: (3, 300, "AAACA")}, {}, 3, 0.01, 0.5, 5)), 1)  # exactly 1%
        self.assertEqual(len(m6a.combine({site: (3, 301, "AAACA")}, {}, 3, 0.01, 0.5, 5)), 0)
        self.assertEqual(len(m6a.combine({site: (3, 301, "AAACA")}, {}, 3, 0, 0.5, 5)), 1)
        # Truncations are not affected
        self.assertEqual(m6a.combine({site: (3, 301, "AAACA")}, {site: (5, "AAACA")}, 3, 0.01, 0.5, 5)[0][-1], "cits")
        # The sites at 50 and 100 have rates of 0.4 and 0.5
        self.assertEqual(self.call(1, "--min-ct-rate", "0.45")["49", "+"], ("cits", "4", "6"))

    def test_without_offset(self):
        self.assertEqual(set(self.call("NA")), {("49", "+"), ("99", "+")})
        self.assertEqual(rows("s.m6a_cits.tsv.gz"), [])


if __name__ == "__main__":
    unittest.main()
