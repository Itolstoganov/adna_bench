# Truth callable set per sample (scripts/truth_callable.py): autosomes outside
# cenSat/TRF, present in the VCF, truth DP within the quantiles, GQ/RGQ >=
# min_gq; 0/0, 0/1, 1/1 SNVs and 0/1, 1/1 indels; stratum map / nomap.


rule truth_callable:
    output:
        snv=f"{WORK}/truth/callable/{{sample}}/snv.tsv.gz",
        indel=f"{WORK}/truth/callable/{{sample}}/indel.tsv.gz",
        summary=f"{WORK}/truth/callable/{{sample}}/summary.tsv",
        hist=f"{WORK}/truth/callable/{{sample}}/dp_hist.tsv",
    input:
        vcf=lambda w: [truth_vcf(w.sample, c) for c in TRUTH_CHROMS],
        tbi=lambda w: [truth_vcf(w.sample, c) + ".tbi" for c in TRUTH_CHROMS],
        masks=[f"{MASKS}/chrom.sizes", f"{MASKS}/map35_50.bed", f"{MASKS}/scored.bed"],
    params:
        vcf_dir=lambda w: os.path.dirname(truth_vcf(w.sample, "chr1")),
        chroms=",".join(TRUTH_CHROMS),
        dp=TRUTH["dp_quantiles"],
    log: f"{WORK}/truth/callable_{{sample}}.log"
    threads: min(THREADS.get("truth", 22), len(TRUTH_CHROMS))
    resources: mem_mb=32000, runtime=240
    conda: VC_ENV
    shell:
        "python3 {SCRIPTS}/truth_callable.py {params.vcf_dir} {MASKS} "
        "$(dirname {output.snv}) -j {threads} --chroms {params.chroms} "
        "--min-gq {TRUTH[min_gq]} --dp-low {params.dp[0]} --dp-high {params.dp[1]} "
        "--homref-frac {TRUTH[homref_frac]} --seed {TRUTH[seed]} 2> {log}"
