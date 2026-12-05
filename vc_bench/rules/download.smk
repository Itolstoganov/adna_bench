# Downloads: reference, truth VCFs, ENA reads.

CHM13_MD5 = "42b830df45df08ab63068e9128156e56"   # same file as simx/genomes/CHM13.fa


rule download_chm13:
    output: REF
    shell:
        """
        curl -fL https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz \
            | zcat > {output}.tmp.fa
        echo "{CHM13_MD5}  {output}.tmp.fa" | md5sum -c
        mv {output}.tmp.fa {output}
        """


# All 22 autosomes of every sample, whatever truth.chroms selects: the
# archive is read once.
rule download_truth_vcfs:
    output:
        vcf=[truth_vcf(s, c) for s in SAMPLE_NAMES for c in AUTOSOMES],
        tbi=[truth_vcf(s, c) + ".tbi" for s in SAMPLE_NAMES for c in AUTOSOMES],
    params:
        dirs=" ".join(SAMPLES[s]["truth_vcf_dir"] for s in SAMPLE_NAMES),
        keep=int(bool(TRUTH.get("keep_archive", False))),
        record=TRUTH["zenodo_record"],
    log: f"{DATA}/truth/download.log"
    conda: VC_ENV
    shell:
        "bash {SCRIPTS}/fetch_truth.sh {DATA}/truth {params.record} {params.keep} {params.dirs} 2> {log}"


rule download_reads:
    output: pool_fastq("{sample}", "{run}")
    params:
        url=lambda w: "https://" + RUNS[w.sample][w.run]["url"].removeprefix("https://"),
        md5=lambda w: RUNS[w.sample][w.run]["md5"],
    resources:
        ena_downloads=1,
    log: f"{DATA}/reads/{{sample}}_{POOL_TAG}/{{run}}.download.log"
    conda: VC_ENV
    shell:
        "bash {SCRIPTS}/fetch_ena.sh {params.url} {params.md5} {output} "
        "{POOL[fraction]} {POOL[seed]} 2> {log}"
