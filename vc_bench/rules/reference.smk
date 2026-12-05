# Reference indexes and region masks (CHM13v2.0).

CENSAT_URL = "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_censat_v2.1.bed"
TRF_URL = "https://hgdownload.soe.ucsc.edu/hubs/GCA/009/914/755/GCA_009914755.4/bbi/GCA_009914755.4_T2T-CHM13v2.0.simpleRepeat.bb"


rule faidx:
    output: REF + ".fai"
    input: REF
    conda: VC_ENV
    shell: "samtools faidx {input}"


rule bwa_index:
    output: BWA_INDEX
    input: REF
    log: f"{DATA}/ref/bwa_index.log"
    resources: mem_mb=8000, runtime=240
    conda: VC_ENV
    shell: "/usr/bin/time -v bwa index {input} 2> {log}"


# Release build of strobealign at a pinned commit (simx builds debug).
rule compile_strobealign:
    output: "vc_bench/bin/strobealign/{commit}"
    log: "vc_bench/bin/strobealign/{commit}.build.log"
    threads: 8
    resources: mem_mb=8000
    shell:
        """
        tmp=$(mktemp -d vc_bench/bin/strobealign/build-{wildcards.commit}.XXXX)
        trap 'rm -rf "$tmp"' EXIT
        wget -q -O "$tmp/src.zip" https://github.com/ksahlin/strobealign/archive/{wildcards.commit}.zip
        unzip -q -d "$tmp" "$tmp/src.zip"
        (cd "$tmp"/strobealign-* && cargo build --release -j {threads}) > {log} 2>&1
        mv "$tmp"/strobealign-*/target/release/strobealign {output}
        {output} --version >> {log}
        """


# strobealign names an index built with custom parameters <ref>.sti, so each
# commit gets its own directory with a symlink to the reference.
rule strobealign_index:
    output:
        sti=f"{DATA}/ref/strobealign/{{commit}}/CHM13.fa.sti",
        header=f"{DATA}/ref/strobealign/{{commit}}/index_header.txt",
    input:
        binary="vc_bench/bin/strobealign/{commit}",
        ref=REF,
        fai=REF + ".fai",
    params:
        args=lambda w: _index_args[w.commit],
    log: f"{DATA}/ref/strobealign/{{commit}}/index.log"
    threads: THREADS.get("strobealign_index", 16)
    resources: mem_mb=24000, runtime=60
    conda: VC_ENV
    shell:
        """
        dir=$(dirname {output.sti})
        ln -sfn "$(readlink -f {input.ref})" "$dir/CHM13.fa"
        ln -sfn "$(readlink -f {input.fai})" "$dir/CHM13.fa.fai"
        /usr/bin/time -v {input.binary} --create-index {params.args} -t {threads} "$dir/CHM13.fa" 2> {log}
        python3 {SCRIPTS}/sti_header.py {output.sti} > {output.header}
        """


# --- masks ------------------------------------------------------------------
#   autosomes.bed       chr1-22
#   censat.bed          T2T cenSat v2.1, all non-"ct" entries merged (HOR
#                       arrays up to the centromere transitions, as Liang et al.)
#   simple_repeats.bed  UCSC simpleRepeat (TRF), GenBank accessions -> chr names
#   map35_50.bed        positions where >=50% of the overlapping 35-mers are
#                       unique with 1 mismatch (genmap -K 35 -E 1)
#   scored.bed          autosomes - censat - simple_repeats
#   scored_map35_50.bed / scored_not_map35_50.bed   main / secondary stratum

rule chrom_sizes:
    output:
        sizes=f"{MASKS}/chrom.sizes",
        autosomes=f"{MASKS}/autosomes.bed",
    input: REF + ".fai"
    shell:
        """
        cut -f1,2 {input} > {output.sizes}
        awk -v OFS='\\t' '$1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ {{print $1, 0, $2}}' {output.sizes} \
            | sort -k1,1 -k2,2n > {output.autosomes}
        """


rule censat_mask:
    output:
        raw=f"{MASKS}/chm13v2.0_censat_v2.1.bed",
        bed=f"{MASKS}/censat.bed",
    conda: VC_ENV
    shell:
        """
        curl -sSfL --retry 3 -o {output.raw} {CENSAT_URL}
        awk -v OFS='\\t' '$4 !~ /^ct/ {{print $1, $2, $3}}' {output.raw} \
            | sort -k1,1 -k2,2n | bedtools merge > {output.bed}
        """


rule simple_repeats_mask:
    output:
        raw=f"{MASKS}/chm13v2.0.simpleRepeat.bb",
        acc=f"{MASKS}/accession2chr.tsv",
        bed=f"{MASKS}/simple_repeats.bed",
    input: REF
    conda: VC_ENV
    shell:
        """
        curl -sSfL --retry 3 -o {output.raw} {TRF_URL}
        bigBedToBed {output.raw} {output.bed}.accession.tmp
        # FASTA headers look like ">chr1 CP068277.2 Homo sapiens ..."
        grep '^>' {input} | awk '{{sub(/^>/, ""); print $2 "\\t" $1}}' > {output.acc}
        awk -v OFS='\\t' 'NR == FNR {{chr[$1] = $2; next}}
            ($1 in chr) {{print chr[$1], $2, $3; next}}
            {{print "unknown contig " $1 > "/dev/stderr"; exit 1}}' \
            {output.acc} {output.bed}.accession.tmp \
            | sort -k1,1 -k2,2n | bedtools merge > {output.bed}
        rm {output.bed}.accession.tmp
        """


rule genmap_index:
    output: temp(directory(f"{MASKS}/genmap_index"))
    input: REF
    log: f"{MASKS}/genmap_index.log"
    resources: mem_mb=64000, runtime=240
    conda: VC_ENV
    shell:
        "rm -rf {output}; /usr/bin/time -v genmap index -F {input} -I {output} 2> {log}"


rule genmap_map:
    output: temp(f"{MASKS}/genmap_k35_e1.bedgraph")
    input: f"{MASKS}/genmap_index"
    log: f"{MASKS}/genmap_map.log"
    threads: THREADS.get("genmap", 32)
    resources: mem_mb=64000, runtime=240
    conda: VC_ENV
    shell:
        "/usr/bin/time -v genmap map -I {input} -O {MASKS}/genmap_k35_e1 -K 35 -E 1 "
        "-T {threads} --bedgraph 2> {log}"


rule map35_50:
    output: f"{MASKS}/map35_50.bed"
    input:
        bedgraph=f"{MASKS}/genmap_k35_e1.bedgraph",
        sizes=f"{MASKS}/chrom.sizes",
    resources: mem_mb=16000
    conda: VC_ENV
    shell: "python3 {SCRIPTS}/map35_50.py {input.bedgraph} {input.sizes} > {output}"


rule scored_regions:
    output:
        scored=f"{MASKS}/scored.bed",
        main=f"{MASKS}/scored_map35_50.bed",
        secondary=f"{MASKS}/scored_not_map35_50.bed",
        summary=f"{MASKS}/summary.txt",
    input:
        autosomes=f"{MASKS}/autosomes.bed",
        censat=f"{MASKS}/censat.bed",
        trf=f"{MASKS}/simple_repeats.bed",
        map=f"{MASKS}/map35_50.bed",
    conda: VC_ENV
    shell:
        """
        bedtools subtract -a {input.autosomes} -b {input.censat} \
            | bedtools subtract -a - -b {input.trf} > {output.scored}
        bedtools intersect -a {output.scored} -b {input.map} > {output.main}
        bedtools subtract -a {output.scored} -b {input.map} > {output.secondary}
        for f in autosomes censat simple_repeats map35_50 scored scored_map35_50 scored_not_map35_50; do
            printf '%-22s %8.1f Mb\\n' "$f" "$(awk '{{s += $3 - $2}} END {{print s / 1e6}}' {MASKS}/$f.bed)"
        done > {output.summary}
        """
