#!/usr/bin/env python3
"""Call m6A sites from miCLIP reads.

The antibody crosslinks next to the m6A of a DRACH motif (D=[AGT], R=[AG], H=[ACT]).
Two signals are read at the C that follows the m6A:
  CIMS  C-to-T mutations in the reads
  CITS  reverse transcription stops, i.e. read starts. The distance from the crosslink
        position (read start - 1) to the C depends on the protocol, so it is measured

Subcommands
  cims      count C-to-T mutations and coverage per position
  offset    measure the distance from crosslinks to the C of DRACH motifs
  resolve   choose the distance used for each sample of a run
  sites     read truncations at that distance and combine them with the mutations
  qc        write the MultiQC table and plot

All positions are 0-based. Count tables give the C, the final site list gives the m6A.
"""
import argparse
import bisect
import collections
import gzip
import json
import multiprocessing
import statistics
import sys

import numpy as np
import pysam

BG_SHIFT = 10  # background: motif frequency this far either side of the signal
RATE_MIN_COVERAGE = 10  # reads needed before a high mutation rate is taken for a DNA variant
PAD = 32  # N bases added to each end of a contig, so that every lookup is in range

COMPLEMENT = np.full(256, ord("N"), dtype=np.uint8)
for _a, _b in zip(b"ACGT", b"TGCA"):
    COMPLEMENT[_a] = _b


# ---------------------------------------------------------------- sequence helpers


def load_contig(fasta, contig):
    """Upper-case contig sequence as an array, padded with N."""
    seq = np.frombuffer(fasta.fetch(contig).upper().encode(), dtype=np.uint8)
    pad = np.full(PAD, ord("N"), dtype=np.uint8)
    return np.concatenate([pad, seq, pad])


def bases_at(seq, pos, minus, shift):
    """Transcript-strand base `shift` nt downstream of each position."""
    index = np.clip(pos + np.where(minus, -shift, shift) + PAD, 0, len(seq) - 1)
    base = seq[index]
    return np.where(minus, COMPLEMENT[base], base)


def is_drach_c(seq, pos, minus, shift=0):
    """True where the base `shift` nt downstream is the C of a DRACH motif."""

    def one_of(offset, bases):
        return np.isin(bases_at(seq, pos, minus, shift + offset), np.frombuffer(bases, dtype=np.uint8))

    return (
        one_of(0, b"C") & one_of(-1, b"A") & one_of(-2, b"AG") & one_of(-3, b"AGT") & one_of(1, b"ACT")
    )


def kmers(seq, pos, minus):
    """Transcript-strand 5-mers with the position at index 3 (D R A [C] H)."""
    if not len(pos):
        return []
    columns = [bases_at(seq, pos, minus, offset) for offset in range(-3, 2)]
    return [row.tobytes().decode() for row in np.stack(columns, axis=1)]


def background_share(seq, pos, minus, count):
    """Summed count at DRACH motifs, averaged over the two background positions."""
    return sum(float(count[is_drach_c(seq, pos, minus, s)].sum()) for s in (-BG_SHIFT, BG_SHIFT)) / 2


def background_share_of_c(seq, pos, minus, count):
    """The same, as (count at DRACH motifs, count at any C). For signal that is always at a C."""
    on_c = sum(float(count[bases_at(seq, pos, minus, s) == ord("C")].sum()) for s in (-BG_SHIFT, BG_SHIFT)) / 2
    return background_share(seq, pos, minus, count), on_c


def open_fasta(path, fai):
    return pysam.FastaFile(path, filepath_index=fai) if fai else pysam.FastaFile(path)


def share(part, total):
    return part / total if total else 0.0


def is_variant(ct, coverage, max_ct_rate):
    """True for a likely DNA variant.

    A C that is a T in the cells' DNA is mutated in most reads, also without METTL3.
    """
    return coverage >= RATE_MIN_COVERAGE and ct / coverage > max_ct_rate


# ---------------------------------------------------------------- cims


def aligned_blocks(read):
    """(query start, reference start, length) of each aligned block."""
    qpos, rpos = 0, read.reference_start
    for op, length in read.cigartuples:
        if op in (0, 7, 8):
            yield qpos, rpos, length
            qpos += length
            rpos += length
        elif op in (1, 4):
            qpos += length
        elif op in (2, 3):
            rpos += length


def usable(read):
    return not (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail)


def cims_contig(job):
    """Count C-to-T mutations on one contig, then the coverage of the mutated positions."""
    bam_path, bai_path, fasta_path, fai_path, contig, min_read_pos, min_baseq, max_ct_rate = job
    with open_fasta(fasta_path, fai_path) as fasta:
        ref = fasta.fetch(contig).upper()
    bam = pysam.AlignmentFile(bam_path, index_filename=bai_path)
    counts = {False: collections.Counter(), True: collections.Counter()}
    read_pos_hist = collections.Counter()
    reads = reads_ct = 0

    for read in bam.fetch(contig):
        if not usable(read):
            continue
        reads += 1
        if read.has_tag("NM") and read.get_tag("NM") == 0:
            continue
        minus = read.is_reverse
        # The read sequence is given on the reference strand
        ref_base, read_base = ("G", "A") if minus else ("C", "T")
        seq, qual, qlen, found = read.query_sequence, read.query_qualities, read.query_length, False
        for qstart, rstart, length in aligned_blocks(read):
            block = seq[qstart : qstart + length]
            ref_block = ref[rstart : rstart + length]
            if block == ref_block:
                continue
            i = block.find(read_base)
            while i != -1:
                if ref_block[i : i + 1] == ref_base:
                    qpos = qstart + i
                    if qual is None or qual[qpos] >= min_baseq:
                        read_pos = qlen - 1 - qpos if minus else qpos
                        read_pos_hist[min(read_pos, 30)] += 1
                        if read_pos >= min_read_pos:
                            counts[minus][rstart + i] += 1
                            found = True
                i = block.find(read_base, i + 1)
        reads_ct += found

    # Coverage at the mutated positions, with the same filters
    sites = {minus: sorted(c) for minus, c in counts.items()}
    coverage = {False: collections.Counter(), True: collections.Counter()}
    if counts[False] or counts[True]:
        for read in bam.fetch(contig):
            if not usable(read):
                continue
            minus = read.is_reverse
            positions = sites[minus]
            i = bisect.bisect_left(positions, read.reference_start)
            if i == len(positions) or positions[i] >= read.reference_end:
                continue
            qual, qlen = None, read.query_length
            for qstart, rstart, length in aligned_blocks(read):
                i = bisect.bisect_left(positions, rstart, i)
                while i < len(positions) and positions[i] < rstart + length:
                    qpos = qstart + positions[i] - rstart
                    if (qlen - 1 - qpos if minus else qpos) >= min_read_pos:
                        if qual is None:
                            qual = read.query_qualities
                        if qual is None or qual[qpos] >= min_baseq:
                            coverage[minus][positions[i]] += 1
                    i += 1

    rows, drach_events, bg_events, bg_c_events = [], 0, 0.0, 0.0
    variant_positions = variant_events = 0
    if sites[False] or sites[True]:
        pos = np.array(sites[False] + sites[True], dtype=np.int64)
        minus = np.array([False] * len(sites[False]) + [True] * len(sites[True]))
        count = np.array([counts[m][p] for m in (False, True) for p in sites[m]])
        cover = [coverage[m][p] for m in (False, True) for p in sites[m]]
        with open_fasta(fasta_path, fai_path) as fasta:
            seq_array = load_contig(fasta, contig)
        drach = is_drach_c(seq_array, pos, minus)
        # One variant can hold most of the mutations of a shallow library, so the shares leave them out
        variant = np.array([is_variant(n, c, max_ct_rate) for n, c in zip(count.tolist(), cover)], dtype=bool)
        variant_positions, variant_events = int(variant.sum()), int(count[variant].sum())
        drach_events = int(count[drach & ~variant].sum())
        bg_events, bg_c_events = background_share_of_c(seq_array, pos[~variant], minus[~variant], count[~variant])
        strand = ["-" if m else "+" for m in minus]
        kmer = kmers(seq_array, pos, minus)
        rows = sorted(zip(pos.tolist(), strand, count.tolist(), cover, kmer, drach.astype(int).tolist()))
    return contig, rows, dict(
        reads=reads,
        reads_ct=reads_ct,
        drach=drach_events,
        background=bg_events,
        background_c=bg_c_events,
        variant_positions=variant_positions,
        variant_events=variant_events,
        read_pos=read_pos_hist,
    )


CIMS_COLUMNS = ["chrom", "start", "end", "strand", "ct_count", "coverage", "rate", "kmer", "drach"]


def cims(args):
    bam = pysam.AlignmentFile(args.bam, index_filename=args.bai)
    if bam.mapped == 0:
        contigs = []
    else:
        contigs = [s.contig for s in sorted(bam.get_index_statistics(), key=lambda s: -s.mapped) if s.mapped]
    order = {name: i for i, name in enumerate(bam.references)}
    bam.close()
    jobs = [
        (args.bam, args.bai, args.fasta, args.fai, c, args.min_read_pos, args.min_baseq, args.max_ct_rate)
        for c in contigs
    ]
    if args.threads > 1 and len(jobs) > 1:
        with multiprocessing.Pool(args.threads) as pool:
            results = pool.map(cims_contig, jobs, chunksize=1)
    else:
        results = [cims_contig(job) for job in jobs]
    results.sort(key=lambda r: order[r[0]])

    read_pos, total = collections.Counter(), collections.Counter()
    events = positions = 0
    with gzip.open(f"{args.id}.m6a_cims.tsv.gz", "wt") as out:
        print(*CIMS_COLUMNS, sep="\t", file=out)
        for contig, rows, stats in results:
            read_pos.update(stats.pop("read_pos"))
            total.update(stats)
            positions += len(rows)
            for start, strand, count, cover, kmer, drach in rows:
                events += count
                rate = f"{share(count, cover):.4f}"
                print(contig, start, start + 1, strand, count, cover, rate, kmer, drach, sep="\t", file=out)
    summary = dict(
        id=args.id,
        reads=total["reads"],
        reads_ct_share=share(total["reads_ct"], total["reads"]),
        ct_events=events,
        ct_positions=positions,
        # Likely DNA variants: in the table and the two counts above, but not in the two shares below
        ct_variant_positions=total["variant_positions"],
        ct_variant_events=total["variant_events"],
        ct_drach_share=share(total["drach"], events - total["variant_events"]),
        # Mutations are always at a C, so compare with how often a nearby C is in the motif
        ct_background_share=share(total["background"], total["background_c"]),
        ct_by_read_position={str(k): read_pos[k] for k in sorted(read_pos)},
    )
    write_json(f"{args.id}.m6a_cims.json", summary)


# ---------------------------------------------------------------- offset


def read_crosslinks(path):
    """BED6 of crosslink counts as {contig: (positions, is minus, counts)}."""
    raw = collections.defaultdict(lambda: ([], [], []))
    with open(path) as handle:
        for line in handle:
            contig, start, _, _, count, strand = line.split()
            pos, minus, counts = raw[contig]
            pos.append(int(start))
            minus.append(strand == "-")
            counts.append(float(count))
    return {c: (np.array(p, dtype=np.int64), np.array(m, dtype=bool), np.array(n)) for c, (p, m, n) in raw.items()}


def measure_offset(crosslinks, fasta, max_offset):
    """Motif and C frequency at each distance downstream of the crosslinks."""
    offsets = range(-max_offset, max_offset + 1)
    drach, on_c = dict.fromkeys(offsets, 0.0), dict.fromkeys(offsets, 0.0)
    background = events = 0.0
    for contig, (pos, minus, count) in crosslinks.items():
        seq = load_contig(fasta, contig)
        events += float(count.sum())
        background += background_share(seq, pos, minus, count)
        for k in offsets:
            on_c[k] += float(count[bases_at(seq, pos, minus, k) == ord("C")].sum())
            drach[k] += float(count[is_drach_c(seq, pos, minus, k)].sum())
    return dict(
        events=events,
        background_share=share(background, events),
        drach_share={k: share(drach[k], events) for k in offsets},
        # Share of the crosslinks on a C that are on a DRACH C. The plain motif share also
        # rises wherever C is common, which gives a false best distance in some samples
        score={k: share(drach[k], on_c[k]) for k in offsets},
    )


def judge_offset(profile, min_events, min_prominence, min_background_ratio):
    """Best distance, and whether it stands out enough to be used."""
    score = profile["score"]
    best = max(score, key=score.get)
    rest = statistics.median(v for k, v in score.items() if k != best)
    prominence = share(score[best], rest)
    ratio = share(profile["drach_share"][best], profile["background_share"])
    if profile["events"] < min_events:
        status = "too_few"
    elif prominence >= min_prominence and ratio >= min_background_ratio:
        status = "clear"
    else:
        status = "unclear"
    return dict(best=best, prominence=prominence, background_ratio=ratio, status=status)


def offset(args):
    with open_fasta(args.fasta, args.fai) as fasta:
        profile = measure_offset(read_crosslinks(args.crosslinks), fasta, args.max_offset)
    verdict = judge_offset(profile, args.min_events, args.min_prominence, args.min_background_ratio)
    write_json(f"{args.id}.m6a_offset.json", dict(id=args.id, **verdict, **profile))


# ---------------------------------------------------------------- resolve


def resolve_offsets(measured, mode):
    """{id: (offset or None, how it was chosen)} from the measured profiles.

    In auto mode a sample without a clear distance, such as a METTL3 knockout, takes the
    distance of the other samples in the run, if those all agree.
    """
    if mode == "none":
        return {m["id"]: (None, "off") for m in measured}
    if mode != "auto":
        return {m["id"]: (int(mode), "fixed") for m in measured}
    clear = {m["best"] for m in measured if m["status"] == "clear"}
    shared = clear.pop() if len(clear) == 1 else None
    chosen = {}
    for m in measured:
        if m["status"] == "clear":
            chosen[m["id"]] = (m["best"], "measured")
        elif shared is not None:
            chosen[m["id"]] = (shared, "borrowed")
        else:
            chosen[m["id"]] = (None, "none")
    return chosen


def resolve(args):
    measured = [read_json(path) for path in args.offsets]
    chosen = resolve_offsets(measured, args.mode)
    with open("m6a_offsets.tsv", "w") as out:
        print("id", "offset", "source", sep="\t", file=out)
        for name in sorted(chosen):
            value, source = chosen[name]
            print(name, "NA" if value is None else value, source, sep="\t", file=out)


def read_offsets(path):
    with open(path) as handle:
        next(handle)
        rows = [line.rstrip("\n").split("\t") for line in handle]
    return {name: (None if value == "NA" else int(value), source) for name, value, source in rows}


# ---------------------------------------------------------------- sites


def truncations_at_motifs(crosslinks, fasta, shift):
    """{(contig, position of the C, strand): (count, kmer)} and summary counts."""
    sites, events, drach_events, background = {}, 0.0, 0.0, 0.0
    for contig, (pos, minus, count) in crosslinks.items():
        seq = load_contig(fasta, contig)
        moved = pos + np.where(minus, -shift, shift)
        keep = is_drach_c(seq, moved, minus)
        events += float(count.sum())
        drach_events += float(count[keep].sum())
        background += background_share(seq, moved, minus, count)
        moved, minus, count = moved[keep], minus[keep], count[keep]
        for p, m, n, kmer in zip(moved.tolist(), minus.tolist(), count.tolist(), kmers(seq, moved, minus)):
            sites[(contig, p, "-" if m else "+")] = (int(n), kmer)
    return sites, dict(
        cits_events=int(events),
        cits_drach_share=share(drach_events, events),
        cits_background_share=share(background, events),
    )


def read_cims(path):
    """DRACH rows of a mutation table: {(contig, position of the C, strand): (count, coverage, kmer)}."""
    with gzip.open(path, "rt") as handle:
        next(handle)
        rows = (line.rstrip("\n").split("\t") for line in handle)
        return {(r[0], int(r[1]), r[3]): (int(r[4]), int(r[5]), r[7]) for r in rows if r[8] == "1"}


def combine(mutations, truncations, min_ct, min_ct_rate, max_ct_rate, min_truncations):
    """Sites called by either signal, with the evidence from both.

    At high coverage a few mutated reads are expected without m6A, so the mutation rate has a minimum too.
    """
    called = []
    for site in mutations.keys() | truncations.keys():
        ct, coverage, kmer = mutations.get(site, (0, 0, None))
        cits, kmer = truncations.get(site, (0, kmer))
        enough = ct >= min_ct and share(ct, coverage) >= min_ct_rate
        by_ct = enough and not is_variant(ct, coverage, max_ct_rate)
        by_cits = cits >= min_truncations
        if by_ct or by_cits:
            source = "both" if by_ct and by_cits else "cims" if by_ct else "cits"
            called.append((site, kmer, ct, coverage, cits, source))
    return called


SITE_COLUMNS = [
    "chrom", "start", "end", "strand", "kmer", "source", "ct_count", "ct_coverage", "ct_rate", "truncations"
]


def sites(args):
    shift, source = read_offsets(args.offsets).get(args.id, (None, "none"))
    mutations = read_cims(args.cims)
    truncations, stats = {}, dict(cits_events=0, cits_drach_share=None, cits_background_share=None)
    with open_fasta(args.fasta, args.fai) as fasta:
        order = {name: i for i, name in enumerate(fasta.references)}
        if shift is not None:
            truncations, stats = truncations_at_motifs(read_crosslinks(args.crosslinks), fasta, shift)

    def by_position(site):
        return order[site[0]], site[1], site[2]

    with gzip.open(f"{args.id}.m6a_cits.tsv.gz", "wt") as out:
        print("chrom", "start", "end", "strand", "truncations", "kmer", sep="\t", file=out)
        for site in sorted(truncations, key=by_position):
            contig, pos, strand = site
            print(contig, pos, pos + 1, strand, *truncations[site], sep="\t", file=out)

    called = combine(mutations, truncations, args.min_ct, args.min_ct_rate, args.max_ct_rate, args.min_truncations)
    called.sort(key=lambda row: by_position(row[0]))
    with open(f"{args.id}.m6a_sites.tsv", "w") as table, open(f"{args.id}.m6a_sites.bed", "w") as bed:
        print(*SITE_COLUMNS, sep="\t", file=table)
        for (contig, pos, strand), kmer, ct, coverage, cits, called_by in called:
            m6a = pos + 1 if strand == "-" else pos - 1  # the A before the C
            rate = f"{share(ct, coverage):.4f}" if coverage else "NA"
            print(contig, m6a, m6a + 1, strand, kmer, called_by, ct, coverage, rate, cits, sep="\t", file=table)
            print(contig, m6a, m6a + 1, kmer, ct + cits, strand, sep="\t", file=bed)

    called_by = collections.Counter(row[-1] for row in called)
    write_json(
        f"{args.id}.m6a_sites.json",
        dict(
            id=args.id, offset=shift, offset_source=source, **stats,
            cims_sites=called_by["cims"] + called_by["both"],
            cits_sites=called_by["cits"] + called_by["both"],
            both_sites=called_by["both"], total_sites=len(called),
        ),
    )


# ---------------------------------------------------------------- qc

QC_COLUMNS = {
    "ct_events": ("C>T mutations", "C-to-T mutations in the deduplicated reads"),
    "ct_drach_pct": ("C>T at motif %", "Share of the mutations that are in a DRACH motif, without likely DNA variants"),
    "ct_background_pct": ("C>T background %", "Share of the Cs 10 nt either side that are in the motif"),
    "ct_enrichment": ("C>T enrichment", "Motif share divided by background. Around 1 means no m6A signal"),
    "offset": ("Offset", "Distance from crosslinks to the C of the motif that was used"),
    "offset_source": ("Offset source", "measured, borrowed from the other samples, fixed, off, or none"),
    "best_offset": ("Best offset", "Distance with the strongest motif signal in this sample"),
    "prominence": ("Offset prominence", "Motif signal at the best distance relative to the other distances"),
    "cits_drach_pct": ("Truncations at motif %", "Truncations at the C of a DRACH motif, at the offset used"),
    "cits_background_pct": ("Truncation background %", "The same 10 nt either side"),
    "cims_sites": ("C>T sites", "DRACH sites called from mutations"),
    "cits_sites": ("Truncation sites", "DRACH sites called from truncations"),
    "both_sites": ("Both", "Sites called from both signals"),
    "total_sites": ("m6A sites", "All sites called"),
}


def qc(args):
    cims_by_id = {d["id"]: d for d in map(read_json, args.cims)}
    offset_by_id = {d["id"]: d for d in map(read_json, args.offsets)}
    sites_by_id = {d["id"]: d for d in map(read_json, args.sites)}

    def percent(value):
        return None if value is None else round(100 * value, 2)

    with open("m6a_summary_mqc.tsv", "w") as out:
        print("# id: 'm6a_summary'", file=out)
        print("# section_name: 'm6A sites'", file=out)
        print("# description: 'm6A signal at DRACH motifs, from C-to-T mutations and truncations.'", file=out)
        print("# plot_type: 'table'", file=out)
        print("# pconfig:", file=out)
        print("#    id: 'm6a_summary_table'", file=out)
        print("#    namespace: 'm6A'", file=out)
        print("# headers:", file=out)
        for i, (key, (title, description)) in enumerate(QC_COLUMNS.items()):
            print(f"#    {key}:", file=out)
            print(f"#        title: '{title}'", file=out)
            print(f"#        description: '{description}'", file=out)
            print(f"#        placement: {i + 1}", file=out)
            if key.endswith("_sites") or key == "ct_events":
                print("#        format: '{:,.0f}'", file=out)
        print("Sample", *QC_COLUMNS, sep="\t", file=out)
        for name in sorted(sites_by_id):
            c, o, s = cims_by_id.get(name, {}), offset_by_id.get(name, {}), sites_by_id[name]
            background = c.get("ct_background_share")
            enrichment = round(c["ct_drach_share"] / background, 2) if background else None
            row = dict(
                s,
                ct_events=c.get("ct_events"),
                ct_drach_pct=percent(c.get("ct_drach_share")),
                ct_background_pct=percent(c.get("ct_background_share")),
                ct_enrichment=enrichment,
                best_offset=o.get("best"),
                prominence=round(o["prominence"], 2) if o else None,
                cits_drach_pct=percent(s["cits_drach_share"]),
                cits_background_pct=percent(s["cits_background_share"]),
            )
            print(name, *("NA" if row[key] is None else row[key] for key in QC_COLUMNS), sep="\t", file=out)

    def by_distance(score):
        return {int(k): score[k] for k in sorted(score, key=int)}

    write_json(
        "m6a_offset_profile_mqc.json",
        dict(
            id="m6a_offset_profile",
            section_name="m6A truncation offset",
            description="Share of crosslinks on a C that are on the C of a DRACH motif, by distance downstream "
            "of the crosslink. A clear peak shows that reverse transcription stopped at the m6A.",
            plot_type="linegraph",
            pconfig=dict(
                id="m6a_offset_profile_plot",
                title="m6A: truncation offset",
                xlab="Distance from crosslink (nt)",
                ylab="DRACH share",
                ymin=0,
            ),
            data={name: by_distance(offset_by_id[name]["score"]) for name in sorted(offset_by_id)},
        ),
    )


# ---------------------------------------------------------------- command line


def write_json(path, data):
    with open(path, "w") as out:
        json.dump(data, out, indent=1)
        out.write("\n")


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description="Call m6A sites from miCLIP reads")
    sub = parser.add_subparsers(dest="command", required=True)

    def command(name, function, genome=True):
        p = sub.add_parser(name)
        p.set_defaults(function=function)
        if genome:
            p.add_argument("--id", required=True)
            p.add_argument("--fasta", required=True)
            p.add_argument("--fai")
        return p

    p = command("cims", cims)
    p.add_argument("--bam", required=True)
    p.add_argument("--bai")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--min-baseq", type=int, default=20)
    # The first two read bases are often non-templated
    p.add_argument("--min-read-pos", type=int, default=2)
    p.add_argument("--max-ct-rate", type=float, default=0.5)

    p = command("offset", offset)
    p.add_argument("--crosslinks", required=True)
    p.add_argument("--max-offset", type=int, default=6)
    p.add_argument("--min-events", type=float, default=100000)
    p.add_argument("--min-prominence", type=float, default=1.6)
    p.add_argument("--min-background-ratio", type=float, default=1.5)

    p = command("resolve", resolve, genome=False)
    p.add_argument("--mode", default="auto", help="auto, none or a whole number")
    p.add_argument("offsets", nargs="+")

    p = command("sites", sites)
    p.add_argument("--cims", required=True)
    p.add_argument("--crosslinks", required=True)
    p.add_argument("--offsets", required=True)
    p.add_argument("--min-ct", type=int, default=3)
    p.add_argument("--min-ct-rate", type=float, default=0.01)
    p.add_argument("--max-ct-rate", type=float, default=0.5)
    p.add_argument("--min-truncations", type=int, default=5)

    p = command("qc", qc, genome=False)
    p.add_argument("--cims", nargs="+", required=True)
    p.add_argument("--offsets", nargs="+", required=True)
    p.add_argument("--sites", nargs="+", required=True)
    return parser.parse_args(argv)


if __name__ == "__main__":
    arguments = parse_args()
    sys.exit(arguments.function(arguments))
