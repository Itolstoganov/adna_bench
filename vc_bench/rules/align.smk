# Alignment per library (run) with its read group, then merge per test set,
# then dedup. Layout:
#   aln/<aligner>/<sample>/<cond>/<depth>/<run>.bam    per library (temp)
#   aln/<aligner>/<sample>/<cond>/<depth>/<run>.time   /usr/bin/time -v
#   aln/<aligner>/<sample>/<cond>/<depth>.bam          merged, sorted, indexed
#   aln/<aligner>/<sample>/<cond>/<depth>.dedup.bam    see postprocess
# Unmapped reads are kept in the merged BAM (mapping rates).

ALN = f"{WORK}/aln/{{aligner}}/{{sample}}/{{cond}}/{{depth}}"
ALIGN_THREADS = THREADS.get("align", 32)


def _ids(t):
    return "|".join(a for a in ALIGNERS if ALIGNERS[a]["type"] == t) or "^$"


rule align_bwaaln:
    wildcard_constraints:
        aligner=_ids("bwaaln"),
    output:
        bam=temp(f"{ALN}/{{run}}.bam"),
        sai=temp(f"{ALN}/{{run}}.sai"),
        time=f"{ALN}/{{run}}.time",
        samse_time=f"{ALN}/{{run}}.samse.time",
    input:
        fq=test_reads("{sample}", "{cond}", "{depth}", "{run}"),
        ref=REF,
        index=BWA_INDEX,
    params:
        args=lambda w: ALIGNERS[w.aligner]["arguments"],
    log: f"{ALN}/{{run}}.log"
    threads: ALIGN_THREADS
    resources: mem_mb=16000, runtime=600
    conda: VC_ENV
    shell:
        """
        /usr/bin/time -v -o {output.time} \
            bwa aln -t {threads} {params.args} {input.ref} {input.fq} > {output.sai} 2> {log}
        /usr/bin/time -v -o {output.samse_time} \
            bwa samse -r '@RG\\tID:{wildcards.run}\\tSM:{wildcards.sample}\\tLB:{wildcards.run}' \
            {input.ref} {output.sai} {input.fq} 2>> {log} \
            | samtools sort -@ 8 -m 2G -o {output.bam} -
        """


rule align_strobealign:
    wildcard_constraints:
        aligner=_ids("strobealign"),
    output:
        bam=temp(f"{ALN}/{{run}}.bam"),
        time=f"{ALN}/{{run}}.time",
    input:
        fq=test_reads("{sample}", "{cond}", "{depth}", "{run}"),
        binary=lambda w: strobealign_binary(ALIGNERS[w.aligner]),
        index=lambda w: strobealign_index(ALIGNERS[w.aligner]),
    params:
        args=lambda w: ALIGNERS[w.aligner]["arguments"],
        ref=lambda w: strobealign_index(ALIGNERS[w.aligner]).removesuffix(".sti"),
    log: f"{ALN}/{{run}}.log"
    threads: ALIGN_THREADS
    resources: mem_mb=32000, runtime=120
    conda: VC_ENV
    shell:
        """
        /usr/bin/time -v -o {output.time} \
            {input.binary} {params.args} --use-index -t {threads} \
            --rg-id {wildcards.run} --rg SM:{wildcards.sample} --rg LB:{wildcards.run} \
            {params.ref} {input.fq} 2> {log} \
            | samtools sort -@ 8 -m 2G -o {output.bam} -
        """


def _run_bams(w):
    base = f"{WORK}/aln/{w.aligner}/{w.sample}/{w.cond}/{w.depth}"
    return [f"{base}/{run}.bam" for run in RUN_LIST[w.sample]]


rule merge_bam:
    output:
        bam=f"{ALN}.bam",
        bai=f"{ALN}.bam.bai",
    input: _run_bams
    threads: 8
    resources: mem_mb=4000
    conda: VC_ENV
    shell:
        """
        samtools merge -f -@ {threads} -o {output.bam} {input}
        samtools index {output.bam}
        """


# Per-library dedup (start + end + strand; merged reads cover whole
# molecules), primary + mapped + >= dedup_min_len; depth stats.
rule postprocess:
    output:
        bam=f"{ALN}.dedup.bam",
        bai=f"{ALN}.dedup.bam.bai",
        stats=f"{ALN}.stats.tsv",
    input: f"{ALN}.bam"
    log: f"{ALN}.dedup.log"
    resources: mem_mb=4000, runtime=120
    conda: VC_ENV
    shell:
        "python3 {SCRIPTS}/postprocess.py {input} {output.bam} {output.stats} "
        "--min-len {config[dedup_min_len]} 2> {log}"
