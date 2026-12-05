#!/usr/bin/env python3
"""Residual-damage profile of an aDNA BAM: substitution rates by read position.

For every aligned base of a primary, mapped read (MAPQ >= --min-mapq), the
reference and read base are compared in the orientation of the original
molecule (reverse-strand reads are reverse-complemented), so position 0 is
the molecule's 5' end. Reported per position from the 5' end and from the
3' end:

  C>T   rate = C>T / reference C     (deamination; both ends in
                                       single-stranded libraries)
  G>A   rate = G>A / reference G     (3' end of double-stranded libraries)

each split by CpG context (reference C followed by G, or G preceded by C).
Methylated CpG cytosines deaminate to T rather than uracil, so UDG cannot
remove them: a CpG-only signal after UDG treatment is expected.

Usage: damage_profile.py BAM REF.fa [--positions 15] [--max-reads N]
Output: TSV on stdout with columns
  end  pos  context  C>T  C_total  C>T_rate  G>A  G_total  G>A_rate
"""
import argparse
import sys
from collections import defaultdict

import pysam

COMP = str.maketrans("ACGTN", "TGCAN")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("bam")
    ap.add_argument("ref")
    ap.add_argument("--positions", type=int, default=15)
    ap.add_argument("--min-mapq", type=int, default=25)
    ap.add_argument("--max-reads", type=int, default=0, help="0 = all")
    args = ap.parse_args()

    fasta = pysam.FastaFile(args.ref)
    npos = args.positions
    # counts[end][pos][context][(ref, read)] with end in {"5p", "3p"}
    counts = {e: [defaultdict(lambda: defaultdict(int)) for _ in range(npos)]
              for e in ("5p", "3p")}
    seqs = {}
    nreads = 0
    with pysam.AlignmentFile(args.bam) as bam:
        for r in bam:
            if r.is_unmapped or r.is_secondary or r.is_supplementary \
                    or r.mapping_quality < args.min_mapq:
                continue
            chrom = r.reference_name
            if chrom not in seqs:
                seqs = {chrom: fasta.fetch(chrom).upper()}
            ref = seqs[chrom]
            query = r.query_sequence.upper()
            qlen = r.query_length
            for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                # Context: base after a C and before a G on the molecule strand.
                if r.is_reverse:
                    rb = ref[rpos].translate(COMP)
                    qb = query[qpos].translate(COMP)
                    nxt = ref[rpos - 1].translate(COMP) if rpos > 0 else "N"
                    prv = ref[rpos + 1].translate(COMP) if rpos + 1 < len(ref) else "N"
                    p5 = qlen - 1 - qpos
                else:
                    rb, qb = ref[rpos], query[qpos]
                    nxt = ref[rpos + 1] if rpos + 1 < len(ref) else "N"
                    prv = ref[rpos - 1] if rpos > 0 else "N"
                    p5 = qpos
                if rb not in "CG":
                    continue
                cpg = (rb == "C" and nxt == "G") or (rb == "G" and prv == "C")
                ctx = "CpG" if cpg else "nonCpG"
                p3 = qlen - 1 - p5
                if p5 < npos:
                    counts["5p"][p5][ctx][(rb, qb)] += 1
                if p3 < npos:
                    counts["3p"][p3][ctx][(rb, qb)] += 1
            nreads += 1
            if args.max_reads and nreads >= args.max_reads:
                break

    print("end\tpos\tcontext\tC>T\tC_total\tC>T_rate\tG>A\tG_total\tG>A_rate")
    for end in ("5p", "3p"):
        for pos in range(npos):
            for ctx in ("all", "CpG", "nonCpG"):
                ctxs = ("CpG", "nonCpG") if ctx == "all" else (ctx,)
                c = defaultdict(int)
                for x in ctxs:
                    for k, v in counts[end][pos][x].items():
                        c[k] += v
                ct = c[("C", "T")]
                ctot = sum(v for (rb, _), v in c.items() if rb == "C")
                ga = c[("G", "A")]
                gtot = sum(v for (rb, _), v in c.items() if rb == "G")
                print(f"{end}\t{pos}\t{ctx}\t{ct}\t{ctot}\t{ct / ctot if ctot else 0:.4f}"
                      f"\t{ga}\t{gtot}\t{ga / gtot if gtot else 0:.4f}")
    print(f"# reads used: {nreads}", file=sys.stderr)


if __name__ == "__main__":
    main()
