#!/usr/bin/env python3
"""Step 4: duplicate removal and depth for one aligned test BAM.

Reads are merged single-end reads covering whole molecules, so duplicates
are reads of the same library (read group) with the same chromosome, start,
end and strand (DeDup "merged" rule, but per library). Of each duplicate
group the read with the highest summed base quality is kept.

Output BAM: primary, mapped, deduplicated reads >= --min-len bp, sorted as
the input (coordinate). MAPQ is not filtered here (the MAPQ sweep happens at
calling). Stats TSV: per read group and total — input reads, mapped,
duplicates removed, kept — plus the depth of the kept reads on the autosomes
at MAPQ >= 0 and >= 25 (aligned M/=/X bases / autosomal length).

Usage: postprocess.py IN.bam OUT.bam STATS.tsv [--min-len 35]
"""
import argparse
from collections import defaultdict

import pysam

AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
ALIGNED_OPS = (0, 7, 8)  # M, =, X


def flush(group, out, counts):
    """group: reads sharing chrom and start. Keep the best per key."""
    best = {}
    for r in group:
        key = (r.get_tag("RG"), r.reference_end, r.is_reverse)
        q = sum(r.query_qualities) if r.query_qualities is not None else 0
        if key not in best or q > best[key][0]:
            best[key] = (q, r)
    for r in group:
        counts[r.get_tag("RG")]["dup"] += 1
    kept = sorted((r for _, r in best.values()), key=lambda r: r.reference_end)
    for r in kept:
        rg = r.get_tag("RG")
        counts[rg]["dup"] -= 1
        counts[rg]["kept"] += 1
        out.write(r)
        if r.reference_name in AUTOSOMES:
            b = sum(n for op, n in r.cigartuples if op in ALIGNED_OPS)
            counts[rg]["bases_mq0"] += b
            if r.mapping_quality >= 25:
                counts[rg]["bases_mq25"] += b


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("inbam")
    ap.add_argument("outbam")
    ap.add_argument("stats")
    ap.add_argument("--min-len", type=int, default=35)
    args = ap.parse_args()

    counts = defaultdict(lambda: defaultdict(int))
    with pysam.AlignmentFile(args.inbam) as inp, \
            pysam.AlignmentFile(args.outbam, "wb", template=inp) as out:
        auto_len = sum(inp.get_reference_length(c) for c in inp.references if c in AUTOSOMES)
        group, gkey = [], None
        for r in inp:
            if r.is_secondary or r.is_supplementary:
                continue
            rg = r.get_tag("RG")
            counts[rg]["input"] += 1
            if r.is_unmapped:
                continue
            counts[rg]["mapped"] += 1
            if r.query_length < args.min_len:
                counts[rg]["short"] += 1
                continue
            k = (r.reference_id, r.reference_start)
            if k != gkey:
                if group:
                    flush(group, out, counts)
                group, gkey = [], k
            group.append(r)
        if group:
            flush(group, out, counts)

    cols = ["input", "mapped", "short", "dup", "kept", "bases_mq0", "bases_mq25"]
    total = defaultdict(int)
    with open(args.stats, "w") as f:
        f.write("read_group\t" + "\t".join(cols) + "\tdup_rate\tdepth_mq0\tdepth_mq25\n")
        for rg in sorted(counts) + ["total"]:
            c = total if rg == "total" else counts[rg]
            if rg != "total":
                for k in cols:
                    total[k] += c[k]
            dup_rate = c["dup"] / (c["dup"] + c["kept"]) if c["dup"] + c["kept"] else 0
            f.write(f"{rg}\t" + "\t".join(str(c[k]) for k in cols)
                    + f"\t{dup_rate:.4f}\t{c['bases_mq0'] / auto_len:.4f}\t{c['bases_mq25'] / auto_len:.4f}\n")
    pysam.index(args.outbam)


if __name__ == "__main__":
    main()
