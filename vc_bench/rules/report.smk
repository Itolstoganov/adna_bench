# Plots and the runtime table (scripts/plot_results.py).

PLOT_DEPTH = config.get("plot_depth", DEPTH_LABELS[-1])
if PLOT_DEPTH not in DEPTH_LABELS:
    raise ValueError(f"plot_depth {PLOT_DEPTH} is not one of the depth sets {DEPTH_LABELS}")

PLOT_FILES = (
    expand(f"{RESULTS}/plots/{{p}}_{{st}}.png", p=["metrics_vs_mapq", "tradeoff"], st=["map", "nomap"])
    + [f"{RESULTS}/plots/mapq25_bars.png", f"{RESULTS}/plots/runtime.png",
       f"{RESULTS}/plots/runtime_{PLOT_DEPTH}.png"]
    + expand(f"{RESULTS}/plots/outcome_{{cls}}_{{cond}}.png", cls=["het", "homalt"], cond=CONDS)
    + expand(f"{RESULTS}/plots/slide_{{m}}.pdf", m=["covered", "ref_bias", "fn_homalt", "fp_homref"])
)


def _time_files():
    files = []
    for a, spec in ALIGNERS.items():
        exts = [".time", ".samse.time"] if spec["type"] == "bwaaln" else [".time"]
        for s in SAMPLE_NAMES:
            for c in CONDS:
                for d in DEPTH_LABELS:
                    for run in RUN_LIST[s]:
                        files += [f"{WORK}/aln/{a}/{s}/{c}/{d}/{run}{e}" for e in exts]
    return files


rule plots:
    output:
        PLOT_FILES,
        runtime=f"{RESULTS}/runtime.tsv",
    input:
        metrics=f"{WORK}/metrics_snv.tsv",
        times=_time_files(),
    params:
        aligners=" ".join(f"--aligner {a} '{spec['name']}' {spec['type']}" for a, spec in ALIGNERS.items()),
        samples=",".join(SAMPLE_NAMES),
        conds=",".join(CONDS),
    conda: VC_ENV
    shell:
        "python3 {SCRIPTS}/plot_results.py --metrics {input.metrics} --outdir {RESULTS} "
        "{params.aligners} --samples {params.samples} --conds {params.conds} "
        "--depth {PLOT_DEPTH} --threads {ALIGN_THREADS} --times {input.times}"
