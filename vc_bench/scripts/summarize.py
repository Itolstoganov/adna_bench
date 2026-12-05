#!/usr/bin/env python3
"""Step 6: metrics from the call_sites.py count tables.

Reads data/calls/<aligner>/<sample>/<cond>/<depth>.snv_counts.tsv and writes
one row per aligner x sample x cond x depth x stratum x mapq x class, with
draws pooled (sums over the 3 draws):

  n_ref, n_alt, n_other   drawn bases: ref, truth alt, neither (pooled)
  callable      covered / n_sites                          (all classes)
  ref_bias      ref / (ref + alt) - 0.5   reference bias   (0/1)
  fn_homalt     ref / (ref + alt)         FN at 1/1 sites  (1/1)
  fp_homref     other / covered           FP at 0/0 sites  (0/0)
  fp_homref_ctga  other_ctga / covered    (C->T/G->A only) (0/0)
  err_other     other / covered (neither truth allele)     (0/1, 1/1)
  reads_frac    passing reads at this MAPQ / at MAPQ 0     (whole BAM)

Classes: het, homalt, homref, each also split by ctga=yes/no (rows with
class het_ctga etc.). The 0.5x replicates are kept separate (depth column);
summing over them is left to the report.

Usage: summarize.py CALLS_DIR OUT.tsv [FILE...]
  FILEs (under CALLS_DIR) restrict the input; default: every table found.
"""
import argparse
import csv
import glob
import os
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("calls_dir")
    ap.add_argument("out")
    ap.add_argument("files", nargs="*")
    args = ap.parse_args()
    F = ["n_sites", "covered", "ref", "alt", "other", "other_ctga"]
    rows = []
    paths = args.files or glob.glob(os.path.join(args.calls_dir, "*/*/*/*.snv_counts.tsv"))
    for path in sorted(paths):
        rel = os.path.relpath(path, args.calls_dir).split(os.sep)
        aligner, sample, cond = rel[:3]
        depth = rel[3].replace(".snv_counts.tsv", "")
        agg = defaultdict(lambda: defaultdict(int))
        reads = {}
        with open(path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["gt"] == "ALL":
                    reads[int(r["mapq"])] = int(r["ref_reads"])
                    continue
                cls = {"0/0": "homref", "0/1": "het", "1/1": "homalt"}[r["gt"]]
                mq = int(r["mapq"])
                for c in (cls, f"{cls}_ctga" if r["ctga"] == "yes" else f"{cls}_nonctga"):
                    for st in (r["stratum"], "all"):
                        a = agg[(st, mq, c)]
                        for k in F:
                            a[k] += int(r[k])
        r0 = reads.get(0) or 1
        for (st, mq, c), a in sorted(agg.items()):
            cov = a["covered"] or 1
            ra = (a["ref"] + a["alt"]) or 1
            row = dict(aligner=aligner, sample=sample, cond=cond, depth=depth, stratum=st,
                       mapq=mq, cls=c, n_draws_sites=a["n_sites"], covered=a["covered"],
                       n_ref=a["ref"], n_alt=a["alt"], n_other=a["other"],
                       callable=a["covered"] / (a["n_sites"] or 1),
                       ref_bias="", fn_homalt="", fp_homref="", fp_homref_ctga="", err_other="",
                       reads_frac=reads.get(mq, 0) / r0)
            if c.startswith("het"):
                row["ref_bias"] = a["ref"] / ra - 0.5
                row["err_other"] = a["other"] / cov
            elif c.startswith("homalt"):
                row["fn_homalt"] = a["ref"] / ra
                row["err_other"] = a["other"] / cov
            else:
                row["fp_homref"] = a["other"] / cov
                row["fp_homref_ctga"] = a["other_ctga"] / cov
            rows.append(row)
    cols = list(rows[0])
    with open(args.out, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in
                              (r[c] for c in cols)) + "\n")


if __name__ == "__main__":
    main()
