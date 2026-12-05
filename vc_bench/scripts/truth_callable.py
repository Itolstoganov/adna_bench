#!/usr/bin/env python3
"""Build the truth callable set of one sample from Liang et al.'s all-sites VCFs.

Per autosome (in parallel) the VCF is streamed with `bcftools query`, limited
to the scored regions (autosomes minus cenSat and tandem repeats), and every
position present in the VCF is classified. Positions absent from the VCF (no
call, or heterozygotes removed by Liang's allele-balance filter) are never
used. Each site is tagged with its stratum: inside map35_50 ("map") or not
("nomap").

  0/0   hom-ref record (or variant record genotyped 0/0) with RGQ/GQ >= --min-gq
  0/1, 1/1   biallelic SNV, GQ >= --min-gq
  indel  biallelic insertion/deletion with GT 0/1 or 1/1, GQ >= --min-gq

The truth depth filter keeps sites with FORMAT/DP within the [--dp-low,
--dp-high] quantiles of the depth of all present sites in the main stratum
(catches copy-number gains relative to CHM13, and deletions).

Hom-ref sites are far too many to list, so all variants are kept but only a
seeded random fraction (--homref-frac) of hom-ref sites is written; the full
number of callable hom-ref positions is reported from depth histograms.

Outputs in OUTDIR:
  snv.tsv.gz      chrom pos ref alt gt dp mut stratum   (mut: ts/tv/. for 0/0)
  indel.tsv.gz    chrom pos ref alt gt dp stratum
  summary.tsv     site counts per class x mutation type x stratum, callable
                  hom-ref bp, depth thresholds, sampling fraction
  dp_hist.tsv     depth histograms (all present sites; callable hom-ref)

Usage: truth_callable.py VCF_DIR MASK_DIR OUTDIR [-j 22]
VCF_DIR holds output_se.chm13.chr{1..22}.vcf.gz (+ .tbi).
"""
import argparse
import gzip
import os
import subprocess
import sys
from multiprocessing import Pool

import numpy as np

BCFTOOLS = "bcftools"  # from PATH (the vc-bench env)
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
MAXDP = 1000  # depth histogram cap (truth depth is ~30-50x)


def read_bed(path, chrom):
    return [(int(s), int(e)) for c, s, e, *_ in
            (line.split() for line in open(path)) if c == chrom]


def interval_mask(intervals, length):
    m = np.zeros(length, dtype=bool)
    for s, e in intervals:
        m[s:e] = True
    return m


def process_chrom(args):
    chrom, vcf_dir, mask_dir, tmpdir, min_gq, homref_frac, seed = args
    sizes = dict(line.split()[:2] for line in open(os.path.join(mask_dir, "chrom.sizes")))
    inmap = interval_mask(read_bed(os.path.join(mask_dir, "map35_50.bed"), chrom), int(sizes[chrom]))
    rng = np.random.default_rng([seed, AUTOSOMES.index(chrom)])

    # Histograms index: [stratum 0=map 1=nomap][dp]
    hist_all = np.zeros((2, MAXDP + 1), dtype=np.int64)
    hist_homref = np.zeros((2, MAXDP + 1), dtype=np.int64)
    snv_path = os.path.join(tmpdir, f"{chrom}.snv.tsv")
    indel_path = os.path.join(tmpdir, f"{chrom}.indel.tsv")
    vcf = os.path.join(vcf_dir, f"output_se.chm13.{chrom}.vcf.gz")
    regions = os.path.join(tmpdir, f"{chrom}.regions.bed")
    with open(regions, "w") as f:
        for s, e in read_bed(os.path.join(mask_dir, "scored.bed"), chrom):
            f.write(f"{chrom}\t{s}\t{e}\n")
    cmd = [BCFTOOLS, "query", "-R", regions,
           "-f", "%POS\t%REF\t%ALT\t[%GT\t%DP\t%GQ\t%RGQ]\n", vcf]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    # Draw sampling decisions in blocks for speed.
    draws, di = rng.random(1 << 20), 0
    n_bad = 0
    with open(snv_path, "w") as snv, open(indel_path, "w") as indel:
        for line in proc.stdout:
            pos, ref, alt, gt, dp, gq, rgq = line.rstrip("\n").split("\t")
            if dp == ".":
                continue
            p = int(pos)
            st = 0 if inmap[p - 1] else 1
            d = min(int(dp), MAXDP)
            hist_all[st, d] += 1
            g = gt.replace("|", "/")
            if g == "0/0":
                q = rgq if alt == "." else gq
                if q == "." or int(q) < min_gq or len(ref) != 1:
                    continue
                hist_homref[st, d] += 1
                if di == len(draws):
                    draws, di = rng.random(1 << 20), 0
                if draws[di] < homref_frac:
                    snv.write(f"{chrom}\t{p}\t{ref}\t.\t0/0\t{d}\t.\t{'map' if st == 0 else 'nomap'}\n")
                di += 1
                continue
            if g not in ("0/1", "1/1") or "," in alt or alt in (".", "*"):
                continue
            if gq == "." or int(gq) < min_gq:
                continue
            stratum = "map" if st == 0 else "nomap"
            if len(ref) == 1 and len(alt) == 1:
                if ref not in "ACGT" or alt not in "ACGT":
                    n_bad += 1
                    continue
                mut = "ts" if (ref, alt) in TRANSITIONS else "tv"
                snv.write(f"{chrom}\t{p}\t{ref}\t{alt}\t{g}\t{d}\t{mut}\t{stratum}\n")
            else:
                indel.write(f"{chrom}\t{p}\t{ref}\t{alt}\t{g}\t{d}\t{stratum}\n")
    if proc.wait() != 0:
        raise RuntimeError(f"bcftools failed on {chrom}")
    os.remove(regions)
    print(f"[{chrom}] done", file=sys.stderr, flush=True)
    return chrom, hist_all, hist_homref, n_bad


def quantile_from_hist(hist, q):
    c = np.cumsum(hist)
    return int(np.searchsorted(c, q * c[-1]))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("vcf_dir")
    ap.add_argument("mask_dir")
    ap.add_argument("outdir")
    ap.add_argument("-j", type=int, default=22)
    ap.add_argument("--min-gq", type=int, default=30)
    ap.add_argument("--dp-low", type=float, default=0.025)
    ap.add_argument("--dp-high", type=float, default=0.975)
    ap.add_argument("--homref-frac", type=float, default=0.002)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--chroms", default=",".join(AUTOSOMES),
                    help="comma-separated subset, for testing")
    args = ap.parse_args()
    chroms = args.chroms.split(",")

    tmpdir = os.path.join(args.outdir, "tmp")
    os.makedirs(tmpdir, exist_ok=True)
    jobs = [(c, args.vcf_dir, args.mask_dir, tmpdir, args.min_gq, args.homref_frac, args.seed)
            for c in chroms]
    with Pool(args.j) as pool:
        results = pool.map(process_chrom, jobs, chunksize=1)

    hist_all = sum(r[1] for r in results)
    hist_homref = sum(r[2] for r in results)
    n_bad = sum(r[3] for r in results)
    lo = quantile_from_hist(hist_all[0], args.dp_low)
    hi = quantile_from_hist(hist_all[0], args.dp_high)
    print(f"truth DP filter: {lo} <= DP <= {hi} (main-stratum {args.dp_low}/{args.dp_high} quantiles)",
          file=sys.stderr)

    counts = {}
    with gzip.open(os.path.join(args.outdir, "snv.tsv.gz"), "wt") as out:
        out.write("chrom\tpos\tref\talt\tgt\tdp\tmut\tstratum\n")
        for c in chroms:
            for line in open(os.path.join(tmpdir, f"{c}.snv.tsv")):
                f = line.split("\t")
                if lo <= int(f[5]) <= hi:
                    out.write(line)
                    k = (f[4], f[6], f[7].rstrip())
                    counts[k] = counts.get(k, 0) + 1
    n_indel = {}
    with gzip.open(os.path.join(args.outdir, "indel.tsv.gz"), "wt") as out:
        out.write("chrom\tpos\tref\talt\tgt\tdp\tstratum\n")
        for c in chroms:
            for line in open(os.path.join(tmpdir, f"{c}.indel.tsv")):
                f = line.split("\t")
                if lo <= int(f[5]) <= hi:
                    out.write(line)
                    k = (f[4], f[6].rstrip())
                    n_indel[k] = n_indel.get(k, 0) + 1

    with open(os.path.join(args.outdir, "summary.tsv"), "w") as s:
        s.write("key\tvalue\n")
        s.write(f"dp_low\t{lo}\ndp_high\t{hi}\nmin_gq\t{args.min_gq}\n")
        s.write(f"homref_frac\t{args.homref_frac}\nseed\t{args.seed}\nnon_acgt_snv_skipped\t{n_bad}\n")
        for st, name in ((0, "map"), (1, "nomap")):
            s.write(f"present_sites_{name}\t{hist_all[st].sum()}\n")
            s.write(f"callable_homref_bp_{name}\t{hist_homref[st][lo:hi + 1].sum()}\n")
        for (gt, mut, st), n in sorted(counts.items()):
            s.write(f"snv_{gt}_{mut}_{st}\t{n}\n")
        for (gt, st), n in sorted(n_indel.items()):
            s.write(f"indel_{gt}_{st}\t{n}\n")
    with open(os.path.join(args.outdir, "dp_hist.tsv"), "w") as h:
        h.write("dp\tall_map\tall_nomap\thomref_map\thomref_nomap\n")
        for d in range(MAXDP + 1):
            h.write(f"{d}\t{hist_all[0, d]}\t{hist_all[1, d]}\t{hist_homref[0, d]}\t{hist_homref[1, d]}\n")
    for c in chroms:
        os.remove(os.path.join(tmpdir, f"{c}.snv.tsv"))
        os.remove(os.path.join(tmpdir, f"{c}.indel.tsv"))
    os.rmdir(tmpdir)


if __name__ == "__main__":
    main()
