#!/usr/bin/env python3
"""Build the map35_50 mask from a genmap mappability bedGraph.

genmap (`map -K 35 -E 1 --bedgraph`) reports, for every k-mer start, 1/N
where N is the number of occurrences of that k-mer in the genome (both
strands, up to E mismatches). A k-mer is unique when the value is 1.

A position is kept (Prüfer et al. 2014, "map35_50%") when at least 50% of
the K-mers overlapping it are unique. Writes a BED of kept positions.

Usage: map35_50.py MAPPABILITY.bedGraph CHROM.sizes [-k 35] [--min-frac 0.5] > map35_50.bed
"""
import argparse
import sys

import numpy as np


def emit(chrom, keep):
    """Print runs of True in `keep` as BED intervals."""
    if not keep.any():
        return
    d = np.diff(np.concatenate(([0], keep.view(np.int8), [0])))
    starts = np.flatnonzero(d == 1)
    ends = np.flatnonzero(d == -1)
    sys.stdout.write("".join(f"{chrom}\t{s}\t{e}\n" for s, e in zip(starts, ends)))


def finish(chrom, unique, k, min_frac):
    """unique[s] = 1 if the k-mer starting at s is unique."""
    n = len(unique)
    nk = n - k + 1  # valid k-mer starts
    if nk <= 0:
        return
    u = unique[:nk].astype(np.int64)
    c = np.concatenate(([0], np.cumsum(u)))
    pos = np.arange(n)
    lo = np.maximum(pos - k + 1, 0)       # first k-mer start covering pos
    hi = np.minimum(pos, nk - 1)          # last k-mer start covering pos
    n_unique = c[hi + 1] - c[lo]
    n_total = hi - lo + 1
    emit(chrom, n_unique >= min_frac * n_total)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("bedgraph")
    ap.add_argument("sizes")
    ap.add_argument("-k", type=int, default=35)
    ap.add_argument("--min-frac", type=float, default=0.5)
    args = ap.parse_args()

    sizes = dict(line.split()[:2] for line in open(args.sizes))
    chrom, unique = None, None
    with open(args.bedgraph) as f:
        for line in f:
            if line.startswith(("track", "#")):
                continue
            c, s, e, v = line.split()
            if c != chrom:
                if chrom is not None:
                    finish(chrom, unique, args.k, args.min_frac)
                chrom = c
                unique = np.zeros(int(sizes[c]), dtype=np.uint8)
                print(f"map35_50: {c}", file=sys.stderr)
            if float(v) == 1.0:
                unique[int(s):int(e)] = 1
    if chrom is not None:
        finish(chrom, unique, args.k, args.min_frac)


if __name__ == "__main__":
    main()
