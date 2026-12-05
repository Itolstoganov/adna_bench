import csv
import os

SCRIPTS = "vc_bench/scripts"
DATA = config["data_dir"]
WORK = config.get("work_dir", DATA)
RESULTS = config["results_dir"]
REF = f"{DATA}/ref/CHM13.fa"
MASKS = f"{DATA}/masks"
AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
BWA_INDEX = [REF + ext for ext in (".amb", ".ann", ".bwt", ".pac", ".sa")]
THREADS = config.get("threads", {})


def _conda_env(v):
    # a path to an env file (relative to the repo root) or an existing env's name
    return os.path.abspath(v) if v.endswith((".yml", ".yaml")) else v


VC_ENV = _conda_env(config.get("conda_env", "vc_bench/envs/vc-bench.yml"))

# --- samples and ENA runs ---------------------------------------------------
SAMPLES = config["samples"]
SAMPLE_NAMES = list(SAMPLES)
RUNS = {s: {} for s in SAMPLE_NAMES}
with open(config["runs_table"]) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["sample"] in RUNS:
            RUNS[r["sample"]][r["run"]] = r
for s in SAMPLE_NAMES:
    if not RUNS[s]:
        raise ValueError(f"no runs for sample {s} in {config['runs_table']}")
# Sorted like the shell glob the first round used: a run's 1-based position
# seeds its random streams when the test reads are drawn.
RUN_LIST = {s: sorted(RUNS[s]) for s in SAMPLE_NAMES}
RUN_INDEX = {(s, run): i + 1 for s in SAMPLE_NAMES for i, run in enumerate(RUN_LIST[s])}

POOL = config["pool"]
POOL_TAG = f"sub{POOL['fraction']}_seed{POOL['seed']}"


def pool_fastq(sample, run):
    return f"{DATA}/reads/{sample}_{POOL_TAG}/{run}.fastq.gz"


TRUTH = config["truth"]
TRUTH_CHROMS = TRUTH["chroms"]


def truth_vcf(sample, chrom):
    return f"{DATA}/truth/archaic_vcf/{SAMPLES[sample]['truth_vcf_dir']}/chm13/output_se.chm13.{chrom}.vcf.gz"


# --- test read sets ---------------------------------------------------------
# (label, target depth, random stream). Stream r is replicate r; the
# replicate-1 stream is shared by all depths, so the sets are nested.
DEPTH_SETS = []
for spec in config["depths"]:
    d, reps = float(spec["depth"]), int(spec.get("replicates", 1))
    for r in range(1, reps + 1):
        label = f"{d:g}x" + (f"_r{r}" if reps > 1 else "")
        DEPTH_SETS.append((label, d, r))
DEPTH_LABELS = [label for label, _d, _r in DEPTH_SETS]
if len(set(DEPTH_LABELS)) != len(DEPTH_LABELS):
    raise ValueError(f"duplicate depth labels: {DEPTH_LABELS}")
CONDS = config["conditions"]


def test_reads(sample, cond, depth, run):
    return f"{WORK}/test_reads/{sample}/{cond}/{depth}/{run}.fastq.gz"


# --- aligners ---------------------------------------------------------------
ALIGNERS = {a["id"]: a for a in config["aligners"]}
for a in ALIGNERS.values():
    if a["type"] not in ("bwaaln", "strobealign"):
        raise ValueError(f"aligner {a['id']}: unknown type {a['type']}")
# One index per strobealign commit: versions sharing a commit must share the
# index parameters.
_index_args = {}
for a in ALIGNERS.values():
    if a["type"] == "strobealign":
        prev = _index_args.setdefault(a["commit"], a["index_arguments"])
        if prev != a["index_arguments"]:
            raise ValueError(f"strobealign {a['commit']}: conflicting index_arguments")


def strobealign_binary(a):
    return f"vc_bench/bin/strobealign/{a['commit']}"


def strobealign_index(a):
    return f"{DATA}/ref/strobealign/{a['commit']}/CHM13.fa.sti"


def mapq_list(aligner):
    return ",".join(str(q) for q in config["mapq"] + ALIGNERS[aligner].get("extra_mapq", []))


wildcard_constraints:
    sample="|".join(SAMPLE_NAMES),
    cond="|".join(CONDS),
    depth=r"[0-9.]+x(_r[0-9]+)?",
    run=r"[A-Z]+[0-9]+",
    aligner="|".join(ALIGNERS),
    commit=r"[0-9a-f]{7,40}",
    chrom=r"chr[0-9XYM]+",
