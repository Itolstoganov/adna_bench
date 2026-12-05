# Random-haploid calls at the truth SNV sites (scripts/call_sites.py): one
# mpileup pass, MAPQ sweep, `draws` nested random draws; then metrics.

CALLS = f"{WORK}/calls/{{aligner}}/{{sample}}/{{cond}}/{{depth}}"

CALL_FILES = [f"{WORK}/calls/{a}/{s}/{c}/{d}.snv_counts.tsv"
              for a in ALIGNERS for s in SAMPLE_NAMES for c in CONDS for d in DEPTH_LABELS]


rule call_sites:
    output: f"{CALLS}.snv_counts.tsv"
    input:
        bam=f"{ALN}.dedup.bam",
        bai=f"{ALN}.dedup.bam.bai",
        truth=f"{WORK}/truth/callable/{{sample}}/snv.tsv.gz",
    params:
        mapq=lambda w: mapq_list(w.aligner),
    log: f"{CALLS}.snv_counts.tsv.log"
    resources: mem_mb=16000, runtime=120
    conda: VC_ENV
    shell:
        "python3 {SCRIPTS}/call_sites.py {input.bam} {input.truth} {output} "
        "--mapq {params.mapq} --min-bq {config[min_bq]} --draws {config[draws]} "
        "--seed {config[call_seed]} 2> {log}"


rule summarize:
    output: f"{WORK}/metrics_snv.tsv"
    input: CALL_FILES
    conda: VC_ENV
    shell: "python3 {SCRIPTS}/summarize.py {WORK}/calls {output} {input}"
