# Pool depth, residual damage, and the nested test read sets.

DEPTH_EST = config["depth_estimate"]
DAMAGE = config["damage"]


# A random sample of the whole pool (one LCG stream over the runs in order).
rule pool_sample:
    output:
        fq=temp(f"{DATA}/depth_est/{{sample}}.1pct.fq"),
        counts=f"{DATA}/depth_est/{{sample}}.pool_reads.tsv",
    input:
        lambda w: [pool_fastq(w.sample, run) for run in RUN_LIST[w.sample]],
    conda: VC_ENV
    shell:
        "bash {SCRIPTS}/pool_sample.sh {DEPTH_EST[fraction]} {DEPTH_EST[seed]} "
        "{output.fq} {output.counts} {input}"


rule pool_sample_map:
    output:
        bam=f"{DATA}/depth_est/{{sample}}.1pct.bam",
        bai=f"{DATA}/depth_est/{{sample}}.1pct.bam.bai",
        sai=temp(f"{DATA}/depth_est/{{sample}}.1pct.sai"),
    input:
        fq=f"{DATA}/depth_est/{{sample}}.1pct.fq",
        ref=REF,
        index=BWA_INDEX,
    params:
        args=ALIGNERS.get("bwaaln", {}).get("arguments", "-n 0.01 -o 2 -l 1024"),
    log: f"{DATA}/depth_est/{{sample}}.aln.log"
    threads: THREADS.get("align", 32)
    resources: mem_mb=16000, runtime=120
    conda: VC_ENV
    shell:
        """
        /usr/bin/time -v bwa aln -t {threads} {params.args} {input.ref} {input.fq} > {output.sai} 2> {log}
        bwa samse {input.ref} {output.sai} {input.fq} 2>> {log} | samtools sort -@ 8 -o {output.bam} -
        samtools index {output.bam}
        """


rule pool_depth:
    output: f"{DATA}/depth_est/{{sample}}.pool_depth.tsv"
    input:
        bam=f"{DATA}/depth_est/{{sample}}.1pct.bam",
        counts=f"{DATA}/depth_est/{{sample}}.pool_reads.tsv",
        fai=REF + ".fai",
    conda: VC_ENV
    shell:
        "bash {SCRIPTS}/pool_depth.sh {input.bam} {input.counts} {input.fai} "
        "{DEPTH_EST[min_mapq]} > {output}"


def _sample_of_run(run):
    return next(s for s in SAMPLE_NAMES if run in RUNS[s])


rule damage_profile:
    output: f"{DATA}/depth_est/damage_{{run}}.tsv"
    input:
        bam=lambda w: f"{DATA}/depth_est/{_sample_of_run(w.run)}.1pct.bam",
        ref=REF,
        fai=REF + ".fai",
    log: f"{DATA}/depth_est/damage_{{run}}.log"
    resources: mem_mb=8000
    conda: VC_ENV
    shell:
        """
        sub={output}.bam.tmp
        samtools view -b -q {DAMAGE[min_mapq]} -e 'qname=~"^{wildcards.run}\\\\."' -o $sub {input.bam}
        python3 {SCRIPTS}/damage_profile.py $sub {input.ref} --positions {DAMAGE[positions]} \
            > {output} 2> {log}
        rm $sub
        """


DRAW_SETS = " ".join(f"{label}:{d:g}:{r}" for label, d, r in DEPTH_SETS)


rule draw_test_reads:
    output:
        [test_reads("{sample}", c, d, "{run}") for c in CONDS for d in DEPTH_LABELS],
    input:
        fq=lambda w: pool_fastq(w.sample, w.run),
        depth=f"{DATA}/depth_est/{{sample}}.pool_depth.tsv",
    params:
        idx=lambda w: RUN_INDEX[(w.sample, w.run)],
        conds=" ".join(CONDS),
    log: f"{WORK}/test_reads/{{sample}}/{{run}}.log"
    threads: 4
    conda: VC_ENV
    shell:
        "bash {SCRIPTS}/draw_test_reads.sh {input.fq} {params.idx} {input.depth} "
        "{WORK}/test_reads/{wildcards.sample} {config[trim]} {config[min_len]} "
        "'{params.conds}' '{DRAW_SETS}' 2> {log}"
