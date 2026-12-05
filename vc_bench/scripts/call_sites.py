#!/usr/bin/env python3
"""Step 5: pseudo-haploid calls at the truth SNV sites, aggregated to counts.

Runs `samtools mpileup -B -Q MINBQ -q 0 --output-MQ` on the truth sites of
one deduplicated BAM and, for every MAPQ threshold of the sweep and every
random draw, picks one read allele per site (random-haploid calling, as
pileupCaller --randomHaploid). Each read at a site gets one uniform random
key per draw; at each threshold the passing read with the smallest key is
drawn, so the draws are nested across thresholds (less noise between them).

Truth file (truth_callable.py snv.tsv.gz): chrom pos ref alt gt dp mut stratum.

Output TSV, one row per gt x mut x ctga x stratum x mapq x draw:
  n_sites   truth sites in the class
  covered   sites with >=1 passing read
  ref/alt/other   drawn allele = truth ref / truth alt / anything else
                  (at 0/0 sites alt is always 0, every non-ref is "other")
  other_ctga      "other" draws that are C->T or G->A vs the ref (damage-like)
  ref_reads/alt_reads/other_reads   all passing reads (allele counts)
ctga = yes if ref/alt is C/T or G/A (0/0: ref is C or G), the classes residual
deamination can create or mimic.
A per-threshold line with gt="ALL" gives the total passing reads over all
sites (for metrics vs fraction retained).

Usage: call_sites.py DEDUP.bam TRUTH_snv.tsv.gz OUT.tsv
         [--mapq 0,1,10,20,25,30] [--min-bq 30] [--draws 3] [--seed 1]
"""
import argparse
import gzip
import re
import subprocess
import sys
from collections import defaultdict

import numpy as np

SAMTOOLS = "samtools"  # from PATH (the vc-bench env)
CTGA = {("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")}
INDEL = re.compile(r"[+-](\d+)")


def parse_bases(s):
    """mpileup base string (no reference given) -> list of upper-case bases,
    '*' for deletions; one entry per read, aligned with quals/MAPQs."""
    out = []
    i, n = 0, len(s)
    while i < n:
        c = s[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            m = INDEL.match(s, i)
            i = m.end() + int(m.group(1))
            continue
        out.append(c.upper())
        i += 1
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("bam")
    ap.add_argument("truth")
    ap.add_argument("out")
    ap.add_argument("--mapq", default="0,1,10,20,25,30")
    ap.add_argument("--min-bq", type=int, default=30)
    ap.add_argument("--draws", type=int, default=3)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    thr = np.array([int(x) for x in args.mapq.split(",")])
    rng = np.random.default_rng(args.seed)

    # truth sites; class key per site
    sites = {}
    n_sites = defaultdict(int)
    pos_file = args.out + ".pos.tmp"
    with gzip.open(args.truth, "rt") as f, open(pos_file, "w") as pf:
        next(f)
        for line in f:
            chrom, pos, ref, alt, gt, _dp, mut, stratum = line.rstrip("\n").split("\t")
            if gt == "0/0":
                ctga = "yes" if ref in "CG" else "no"
            else:
                ctga = "yes" if (ref, alt) in CTGA else "no"
            key = (gt, mut, ctga, stratum)
            sites[(chrom, int(pos))] = (ref, alt, key)
            n_sites[key] += 1
            pf.write(f"{chrom}\t{pos}\n")

    # counts[key][t, d, field]
    F = ["covered", "ref", "alt", "other", "other_ctga", "ref_reads", "alt_reads", "other_reads"]
    counts = defaultdict(lambda: np.zeros((len(thr), args.draws, len(F)), dtype=np.int64))
    total_reads = np.zeros(len(thr), dtype=np.int64)
    dmg = {"C": "T", "G": "A"}

    cmd = [SAMTOOLS, "mpileup", "-B", "-Q", str(args.min_bq), "-q", "0", "--output-MQ",
           "-l", pos_file, args.bam]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
                         bufsize=1 << 20)
    for line in p.stdout:
        chrom, pos, _r, depth, bases, _q, mq = line.rstrip("\n").split("\t")
        if depth == "0":
            continue
        s = sites.get((chrom, int(pos)))
        if s is None:
            continue
        ref, alt, key = s
        b = parse_bases(bases)
        mqs = np.frombuffer(mq.encode(), dtype=np.uint8).astype(np.int16) - 33
        if len(b) != len(mqs):
            sys.exit(f"parse error at {chrom}:{pos}")
        keep = [i for i, x in enumerate(b) if x in "ACGT"]
        if not keep:
            continue
        b = [b[i] for i in keep]
        mqs = mqs[keep]
        cls = np.array([0 if x == ref else (1 if x == alt else 2) for x in b])
        is_dmg = np.array([x == dmg.get(ref) for x in b])
        passing = mqs[None, :] >= thr[:, None]          # (T, R)
        c = counts[key]
        npass = passing.sum(1)
        total_reads += npass
        for k in range(3):
            c[:, :, 5 + k] += (passing & (cls == k)).sum(1)[:, None]
        keys = rng.random((args.draws, len(b)))          # (D, R)
        for ti in range(len(thr)):
            if npass[ti] == 0:
                break  # thresholds ascend: none pass at higher ones either
            idx = np.flatnonzero(passing[ti])
            pick = idx[np.argmin(keys[:, idx], axis=1)]  # (D,)
            pc = cls[pick]
            c[ti, :, 0] += 1
            c[ti, :, 1] += pc == 0
            c[ti, :, 2] += pc == 1
            c[ti, :, 3] += pc == 2
            c[ti, :, 4] += (pc == 2) & is_dmg[pick]
    if p.wait() != 0:
        sys.exit(f"samtools mpileup failed ({p.returncode})")

    import os
    os.remove(pos_file)
    with open(args.out, "w") as f:
        f.write("gt\tmut\tctga\tstratum\tmapq\tdraw\tn_sites\t" + "\t".join(F) + "\n")
        for key in sorted(n_sites):
            c = counts.get(key)
            for ti, t in enumerate(thr):
                for d in range(args.draws):
                    vals = c[ti, d] if c is not None else np.zeros(len(F), dtype=np.int64)
                    f.write("\t".join(key) + f"\t{t}\t{d + 1}\t{n_sites[key]}\t"
                            + "\t".join(str(v) for v in vals) + "\n")
        for ti, t in enumerate(thr):
            f.write(f"ALL\t.\t.\t.\t{t}\t0\t{len(sites)}\t" + "\t".join(["0"] * 5)
                    + f"\t{total_reads[ti]}\t0\t0\n")


if __name__ == "__main__":
    main()
