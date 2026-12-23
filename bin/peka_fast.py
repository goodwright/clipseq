#!/usr/bin/env python3

"""Run PEKA with faster versions of its two slowest functions.

pos_count_kmer is called more than 100 times per region and loops over every position of every sequence in Python. The
version here uses numpy and returns the same counts.

intersect_merge_info adds up crosslink scores with sum(axis=0), which makes pandas call a Python function for every
crosslink position, and PEKA runs it twice on the same input. The version here uses pandas' own sum, and keeps the first
result for the second call.

Everything else is the PEKA installed in the container, and the arguments are the same.
"""

import importlib.util
import shutil
import sys
from itertools import product

import numpy as np

CHUNK = 100000  # sequences handled at once, to limit memory

BASE_CODES = np.full(256, 4, dtype=np.uint8)  # 4: not A, C, G or T
for _code, _base in enumerate(b"ACGT"):
    BASE_CODES[_base] = _code


def count_block(block, length, k_length, offset, positions, counts):
    """Add the k-mer counts of sequences of one length to counts (k-mer x position)."""
    codes = BASE_CODES[np.frombuffer("".join(block).encode("latin-1"), dtype=np.uint8)].reshape(-1, length).T
    n_kmers = counts.shape[0]
    for i in range(k_length, length - k_length + 1):
        column = positions.get(i + offset)
        if column is None:
            continue
        kmer = np.zeros(codes.shape[1], dtype=np.int64)
        valid = np.ones(codes.shape[1], dtype=bool)
        for base in codes[i : i + k_length]:
            kmer = kmer * 4 + base
            valid &= base < 4
        counts[:, column] += np.bincount(kmer[valid], minlength=n_kmers)


def make_pos_count_kmer(original):
    def pos_count_kmer(seqs, k_length, window, repeats, kmer_list=False):
        """Same counts as PEKA's pos_count_kmer. Repeat-masked runs use the original."""
        if kmer_list or repeats != "unmasked":
            return original(seqs, k_length, window, repeats, kmer_list)

        shift = int((k_length + 1) / 2)
        relative = list(range(-window + shift, window + shift + 1))
        positions = {pos: column for column, pos in enumerate(relative)}
        offset = shift - window - k_length - 1
        counts = np.zeros((4**k_length, len(relative)), dtype=np.int64)

        # Sequences at chromosome ends can be shorter
        by_length = {}
        for seq in seqs:
            by_length.setdefault(len(seq), []).append(seq)
        for length, group in by_length.items():
            if length < 2 * k_length:
                continue
            for start in range(0, len(group), CHUNK):
                count_block(group[start : start + CHUNK], length, k_length, offset, positions, counts)

        kmers = ("".join(kmer) for kmer in product("ACGT", repeat=k_length))
        return {kmer: dict(zip(relative, row)) for kmer, row in zip(kmers, counts.tolist())}

    return pos_count_kmer


def make_intersect_merge_info(peka):
    kept = {}

    def intersect_merge_info(region, s_file):
        """Same table as PEKA's intersect_merge_info."""
        key = (region, str(s_file))
        if key in kept:
            return kept.pop(key)

        interval_file = peka.REGIONS_MAP[region]
        sites = peka.intersect(interval_file, s_file)
        regions = peka.intersect(s_file, interval_file)
        if sites is None or regions is None:
            return None
        df_1 = sites.to_dataframe(
            names=["chrom", "start", "end", "name", "score", "strand"],
            dtype={"chrom": str, "start": int, "end": int, "name": str, "score": float, "strand": str},
        )
        df_1 = df_1.groupby(["chrom", "start", "end", "strand"], as_index=False)["score"].sum()
        df_1["name"] = "."
        columns = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attributes"]
        df_2 = regions.to_dataframe(names=columns, dtype={c: int if c in ("start", "end") else str for c in columns})
        df_2 = df_2.drop(columns=["source", "score", "frame", "start"])
        df_2 = df_2.rename(index=str, columns={"seqname": "chrom"})
        merged = df_1.merge(df_2, on=["chrom", "strand", "end"])
        kept[key] = merged.copy()  # PEKA adds columns to the table it gets
        return merged

    return intersect_merge_info


def load_peka():
    path = shutil.which("peka.py")
    if path is None:
        sys.exit("peka.py not found")
    spec = importlib.util.spec_from_file_location("peka", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["peka"] = module
    spec.loader.exec_module(module)
    return module


if __name__ == "__main__":
    peka = load_peka()
    peka.pos_count_kmer = make_pos_count_kmer(peka.pos_count_kmer)
    peka.intersect_merge_info = make_intersect_merge_info(peka)
    peka.main()
