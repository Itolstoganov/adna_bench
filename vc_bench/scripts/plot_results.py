#!/usr/bin/env python3
"""Step 7: plots for the vc_bench report.

Inputs: the metrics table (summarize.py) and the /usr/bin/time -v files of
the alignments (<aligner>/<sample>/<cond>/<depth>/<run>[.samse].time). Aligner
colors and markers come from shared/scripts/tool_style.py, as in simx and
meta_bench. DEPTH below is --depth (default 1x); "sets" are the depth labels
with the replicate suffix removed (0.5x_r1..r3 -> 0.5x, mean +- SD).

Outputs (OUTDIR/plots/):
  metrics_vs_mapq_<stratum>.png   4 SNV metrics vs MAPQ threshold, DEPTH
  tradeoff_<stratum>.png          reference bias / FN at 1/1 vs sites covered
                                  (one point per MAPQ threshold), DEPTH
  mapq25_bars.png                 metrics at MAPQ>=25, every set, both strata
  runtime.png/.pdf                alignment wall time and CPU time, every set
  runtime_<DEPTH>.png/.pdf        the same for DEPTH only (slides)
  slide_<metric>.pdf              one metric vs MAPQ (>=1), main stratum, DEPTH,
                                  samples side by side (for the slides)
  outcome_<het|homalt>_<cond>.png stacked bars of the drawn base at 0/1 or 1/1
                                  sites (simx mapping-accuracy style), DEPTH,
                                  main stratum, MAPQ 1-50, per sample
plus OUTDIR/runtime.tsv.

Usage: plot_results.py --metrics METRICS.tsv --outdir RESULTS
           --aligner ID NAME TYPE [--aligner ...] --samples S1,S2
           [--conds untrimmed,trimmed] [--depth 1x] [--threads 32]
           [--times FILE...]
"""
import argparse
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "shared", "scripts"))
import tool_style  # noqa: E402

# Set from the command line in main().
NAMES = {}       # aligner id -> display name, in plot order
STYLE = {}       # display name -> (color, marker)
SAMPLES = []
CONDS = []
DEPTH = "1x"
SETS = []        # depth sets, ascending
THREADS = 32
OUT = ""
RESULTS = ""
COND_LS = {"untrimmed": "-", "trimmed": "--"}
STRATUM_LABEL = {"map": "inside map35_50", "nomap": "outside map35_50"}
METRICS = [  # (cls, column, label, scale)
    ("het", "callable", "het sites covered (%)", 100),
    ("het", "ref_bias", "reference bias at 0/1 sites (pp)", 100),
    ("homalt", "fn_homalt", "FN at 1/1 sites (%)", 100),
    ("homref", "fp_homref", "FP at 0/0 sites (%)", 100),
]


def set_of(depth):
    return depth.str.replace(r"_r\d+$", "", regex=True)


def load(path):
    d = pd.read_csv(path, sep="\t")
    d = d[d.aligner.isin(NAMES) & d["sample"].isin(SAMPLES)].copy()
    d["set"] = set_of(d.depth)
    d["name"] = d.aligner.map(NAMES)
    return d


def metrics_vs_mapq(d, stratum):
    x = d[(d.stratum == stratum) & (d.depth == DEPTH)]
    fig, axes = plt.subplots(len(SAMPLES), len(METRICS), figsize=(16, 3.5 * len(SAMPLES)),
                             sharex=True, squeeze=False)
    for i, s in enumerate(SAMPLES):
        for j, (cls, col, lab, sc) in enumerate(METRICS):
            ax = axes[i, j]
            for (a, c), y in x[(x["sample"] == s) & (x.cls == cls)].groupby(["aligner", "cond"]):
                y = y.sort_values("mapq")
                color, marker = STYLE[NAMES[a]]
                ax.plot(y.mapq, y[col] * sc, ls=COND_LS[c], color=color, marker=marker,
                        ms=5, label=f"{NAMES[a]}, {c}")
            if col == "ref_bias":
                ax.axhline(0, color="grey", lw=0.6)
            ax.set_title(f"{s.capitalize()}: {lab}", fontsize=10)
            if i == len(SAMPLES) - 1:
                ax.set_xlabel("MAPQ threshold")
            ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f"SNV metrics vs MAPQ threshold, {DEPTH}, {STRATUM_LABEL[stratum]}")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"metrics_vs_mapq_{stratum}.png"), dpi=130)
    plt.close(fig)


def tradeoff(d, stratum):
    x = d[(d.stratum == stratum) & (d.depth == DEPTH)]
    panels = [("het", "ref_bias", "reference bias at 0/1 sites (pp)"), ("homalt", "fn_homalt", "FN at 1/1 sites (%)")]
    fig, axes = plt.subplots(len(SAMPLES), 2, figsize=(11, 4 * len(SAMPLES)), squeeze=False)
    for i, s in enumerate(SAMPLES):
        for j, (cls, col, lab) in enumerate(panels):
            ax = axes[i, j]
            for (a, c), y in x[(x["sample"] == s) & (x.cls == cls)].groupby(["aligner", "cond"]):
                y = y.sort_values("mapq")
                color, marker = STYLE[NAMES[a]]
                ax.plot(y.callable * 100, y[col] * 100, ls=COND_LS[c], color=color, marker=marker,
                        ms=5, label=f"{NAMES[a]}, {c}")
                for _, r in y.iterrows():
                    ax.annotate(str(r.mapq), (r.callable * 100, r[col] * 100), fontsize=6,
                                xytext=(3, 3), textcoords="offset points", color=color)
            ax.set_xlabel(f"{cls} sites covered (%)")
            ax.set_ylabel(lab)
            ax.set_title(s.capitalize(), fontsize=10)
            ax.grid(alpha=0.3)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f"Reference bias and FN vs sites covered; labels = MAPQ threshold; {DEPTH}, {STRATUM_LABEL[stratum]}")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"tradeoff_{stratum}.png"), dpi=130)
    plt.close(fig)


def mapq25_bars(d):
    x = d[d.mapq == 25]
    groups = [(st, s, c) for st in ["map", "nomap"] for s in SAMPLES for c in CONDS]
    fig, axes = plt.subplots(len(METRICS), len(SETS), figsize=(7.5 * len(SETS), 13), squeeze=False)
    w = 0.8 / len(NAMES)
    for k, setname in enumerate(SETS):
        nrep = x[x.set == setname].depth.nunique()
        for j, (cls, col, lab, sc) in enumerate(METRICS):
            ax = axes[j, k]
            for ai, a in enumerate(NAMES):
                means, sds = [], []
                for st, s, c in groups:
                    y = x[(x.stratum == st) & (x["sample"] == s) & (x.cond == c) & (x.cls == cls)
                          & (x.set == setname) & (x.aligner == a)][col] * sc
                    means.append(y.mean())
                    sds.append(y.std() if len(y) > 1 else 0)
                pos = [g + (ai - (len(NAMES) - 1) / 2) * w for g in range(len(groups))]
                ax.bar(pos, means, w, yerr=sds, color=STYLE[NAMES[a]][0], label=NAMES[a], capsize=2)
            ax.set_xticks(range(len(groups)))
            ax.set_xticklabels([f"{s[:3]} {c[:4]}\n{st}" for st, s, c in groups], fontsize=7)
            ax.set_title(f"{lab}, {setname}" + (f" (mean ± SD of {nrep} replicates)" if nrep > 1 else ""),
                         fontsize=9)
            ax.grid(axis="y", alpha=0.3)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle("SNV metrics at MAPQ >= 25 (map = inside map35_50, nomap = outside)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "mapq25_bars.png"), dpi=130)
    plt.close(fig)


# Outcome of the drawn base, bottom to top: (column, label, alpha, hatch).
# Fractions are of all draws x sites, so each bar sums to 100%.
OUTCOMES = {
    "het": [("n_alt", "alt", 1.0, None), ("n_ref", "ref", 0.6, ".."),
            ("n_other", "neither ref nor alt", 0.35, "///"), ("uncovered", "uncovered", None, None)],
    "homalt": [("n_alt", "correct (alt)", 1.0, None), ("wrong", "incorrect (ref or other)", 0.35, "///"),
               ("uncovered", "uncovered", None, None)],
}
UNCOVERED = "#e5e7eb"
OUTCOME_MAPQ = [1, 10, 20, 25, 30, 40, 50]  # 40, 50: strobealign only


def outcome_bars(d, cls, cond, stratum="map", depth=None):
    """simx-style stacked bars: one bar per aligner, MAPQ thresholds grouped by sample."""
    depth = depth or DEPTH
    x = d[(d.stratum == stratum) & (d.depth == depth) & (d.cls == cls) & (d.cond == cond)].copy()
    if x.empty or "n_alt" not in x:
        return
    x["uncovered"] = x.n_draws_sites - x.covered
    x["wrong"] = x.n_ref + x.n_other
    aligners = [a for a in NAMES if a in set(x.aligner)]
    bw = 0.8 / len(aligners)
    centers, labels, spans, pos = [], [], [], 0.0
    for s in SAMPLES:
        first = pos
        for mq in OUTCOME_MAPQ:
            centers.append(pos)
            labels.append((s, mq))
            pos += 1
        spans.append((s, first, pos - 1))
        pos += 0.6
    fig, ax = plt.subplots(figsize=(12, 4.8))
    for i, a in enumerate(aligners):
        color = STYLE[NAMES[a]][0]
        rows = x[x.aligner == a].set_index(["sample", "mapq"])
        xs, parts = [], {col: [] for col, *_ in OUTCOMES[cls]}
        for c, key in zip(centers, labels):
            if key not in rows.index:
                continue
            r = rows.loc[key]
            xs.append(c - 0.4 + bw * (i + 0.5))
            for col in parts:
                parts[col].append(100 * r[col] / r.n_draws_sites)
        bottom = [0.0] * len(xs)
        for col, _lab, alpha, hatch in OUTCOMES[cls]:
            kw = dict(color=UNCOVERED) if col == "uncovered" else dict(color=color, alpha=alpha, hatch=hatch)
            ax.bar(xs, parts[col], bw * 0.9, bottom=bottom, edgecolor="white", linewidth=0.5, **kw)
            bottom = [b + v for b, v in zip(bottom, parts[col])]
        if cls == "het":  # no reference bias: alt = ref = half of the ref+alt draws
            for bx, al, rf in zip(xs, parts["n_alt"], parts["n_ref"]):
                ax.hlines((al + rf) / 2, bx - bw * 0.45, bx + bw * 0.45, color="red", lw=1.5, zorder=3)
        first = OUTCOMES[cls][0][0]
        cov = [100 - u for u in parts["uncovered"]]
        for bx, v, cv in zip(xs, parts[first], cov):
            ax.text(bx, 101, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5)
            ax.text(bx, 108, f"{cv:.1f}", ha="center", va="bottom", fontsize=7.5, color="#6b7280")
    ax.set_xticks(centers)
    ax.set_xticklabels([f"MQ{mq}" for _s, mq in labels], fontsize=9)
    ax.set_xlim(centers[0] - 0.5, centers[-1] + 0.5)
    for (_s, _f, last), (_n, nf, _l) in zip(spans, spans[1:]):
        ax.axvline((last + nf) / 2, color="#9ca3af", linewidth=0.8)
    for s, f, l in spans:
        ax.text((f + l) / 2, -0.1, s.capitalize(), transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=11, fontweight="bold")
    ax.set_ylim(0, 116)
    ax.set_yticks(range(0, 101, 20))
    ax.set_ylabel(f"{'0/1' if cls == 'het' else '1/1'} sites (%)")
    ax.spines[["top", "right"]].set_visible(False)
    tool_leg = fig.legend([Patch(facecolor=STYLE[NAMES[a]][0]) for a in aligners],
                          [NAMES[a] for a in aligners], title="Aligner", loc="center left",
                          bbox_to_anchor=(1.0, 0.5), frameon=False)
    fig.add_artist(tool_leg)
    handles = [Patch(facecolor=UNCOVERED) if col == "uncovered" else
               Patch(facecolor="#6b7280", alpha=alpha, hatch=hatch, edgecolor="white")
               for col, _l, alpha, hatch in OUTCOMES[cls]]
    names = [lab for _c, lab, *_ in OUTCOMES[cls]]
    if cls == "het":
        handles.append(Line2D([], [], color="red", lw=1.5))
        names.append("alt = ref (no bias)")
    fig.legend(handles, names, title="Drawn base",
               loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=len(handles), frameon=False)
    fig.suptitle(f"{'0/1' if cls == 'het' else '1/1'} sites, {cond}, {depth}, {STRATUM_LABEL[stratum]}")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"outcome_{cls}_{cond}.png"), dpi=150, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, f"outcome_{cls}_{cond}.pdf"), bbox_inches="tight")
    plt.close(fig)


SLIDE_METRICS = [  # (file, cls, column, y label, scale, reference line)
    ("covered", "het", "callable", "0/1 sites covered (%)", 100, None),
    ("ref_bias", "het", "ref_bias", "#ref / (#ref + #alt) at 0/1 sites", 1, 0.5),
    ("fn_homalt", "homalt", "fn_homalt", "FNR at 1/1 sites (%)", 100, None),
    ("fp_homref", "homref", "fp_homref", "FPR at 0/0 sites (%)", 100, None),
]


def slide_metric(d, name, cls, col, lab, sc, ref, stratum="map", depth=None):
    depth = depth or DEPTH
    x = d[(d.stratum == stratum) & (d.depth == depth) & (d.cls == cls) & (d.mapq >= 1)]
    fig, axes = plt.subplots(1, len(SAMPLES), figsize=(5.5 * len(SAMPLES), 4.2), squeeze=False)
    axes = axes[0]
    for ax, s in zip(axes, SAMPLES):
        for (a, c), y in x[x["sample"] == s].groupby(["aligner", "cond"]):
            y = y.sort_values("mapq")
            color, marker = STYLE[NAMES[a]]
            v = y[col] + (0.5 if col == "ref_bias" else 0)  # slides: plain #ref/(#ref+#alt)
            ax.plot(y.mapq, v * sc, ls=COND_LS[c], color=color, marker=marker, ms=6, lw=1.8,
                    label=f"{NAMES[a]}, {c}")
        if ref is not None:
            ax.axhline(ref, color="red", lw=1, ls=":")
        ax.set_title(s.capitalize(), fontsize=13)
        ax.set_xlabel("MAPQ threshold", fontsize=12)
        ax.set_xticks(sorted(x.mapq.unique()))
        ax.grid(alpha=0.3)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel(lab, fontsize=12)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=4, frameon=False, fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"slide_{name}.pdf"), bbox_inches="tight")
    plt.close(fig)


def parse_time(path):
    wall = cpu = rss = 0.0
    for line in open(path):
        line = line.strip()
        if line.startswith("Elapsed"):
            t = [float(v) for v in line.split()[-1].split(":")]
            wall = t[0] * 3600 + t[1] * 60 + t[2] if len(t) == 3 else t[0] * 60 + t[1]
        elif line.startswith(("User time", "System time")):
            cpu += float(line.split()[-1])
        elif line.startswith("Maximum resident"):
            rss = float(line.split()[-1]) / 1048576
    return wall, cpu, rss


def runtime(times):
    rows = []
    for path in times:
        a, s, c, dep = path.split(os.sep)[-5:-1]
        wall, cpu, rss = parse_time(path)
        rows.append(dict(aligner=a, sample=s, cond=c, depth=dep, wall=wall, cpu=cpu, rss=rss))
    t = pd.DataFrame(rows).groupby(["aligner", "sample", "cond", "depth"]).agg(
        wall_min=("wall", lambda v: v.sum() / 60), cpu_h=("cpu", lambda v: v.sum() / 3600),
        max_rss_gb=("rss", "max")).reset_index()
    t.round(3).to_csv(os.path.join(RESULTS, "runtime.tsv"), sep="\t", index=False)
    t["set"] = set_of(t.depth)
    g = t.groupby(["aligner", "sample", "cond", "set"])[["wall_min", "cpu_h"]].mean().reset_index()
    runtime_bars(g, SETS, "runtime",
                 f"Alignment cost, summed over libraries ({THREADS} threads; replicates averaged)")
    runtime_bars(g, [DEPTH], f"runtime_{DEPTH}", f"Mapping time, {DEPTH} ({THREADS} threads)")


def runtime_bars(g, sets, name, title):
    groups = [(s, c, st) for s in SAMPLES for c in CONDS for st in sets]
    one = len(sets) == 1
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2) if one else (14, 4.5))
    w = 0.8 / len(NAMES)
    for ax, col, lab in zip(axes, ["wall_min", "cpu_h"], ["wall time (min)", "CPU time (h)"]):
        for ai, a in enumerate(NAMES):
            vals = [g[(g.aligner == a) & (g["sample"] == s) & (g.cond == c) & (g.set == st)][col].mean()
                    for s, c, st in groups]
            xs = [i + (ai - (len(NAMES) - 1) / 2) * w for i in range(len(groups))]
            ax.bar(xs, vals, w, color=STYLE[NAMES[a]][0], label=NAMES[a])
            if one:
                for x, v in zip(xs, vals):
                    ax.text(x, v * 1.08, f"{v:.1f}" if v < 10 else f"{v:.0f}", ha="center",
                            va="bottom", fontsize=9)
        ax.set_yscale("log")
        ax.set_xticks(range(len(groups)))
        if one:
            ax.set_xticklabels([f"{s.capitalize()}\n{c}" for s, c, _st in groups], fontsize=10)
            ax.set_ylim(top=ax.get_ylim()[1] * 2)
            ax.spines[["top", "right"]].set_visible(False)
        else:
            ax.set_xticklabels([f"{s[:3]} {c[:4]}\n{st}" for s, c, st in groups], fontsize=7)
        ax.set_ylabel(lab)
        ax.grid(axis="y", alpha=0.3)
    axes[0].legend(fontsize=9 if one else 8, frameon=False)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=130)
    fig.savefig(os.path.join(OUT, f"{name}.pdf"))
    plt.close(fig)


def depth_key(label):
    return float(label.rstrip("x").split("x_r")[0])


def main():
    global NAMES, STYLE, SAMPLES, CONDS, DEPTH, SETS, THREADS, OUT, RESULTS
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--aligner", nargs=3, action="append", required=True, metavar=("ID", "NAME", "TYPE"))
    ap.add_argument("--samples", required=True)
    ap.add_argument("--conds", default="untrimmed,trimmed")
    ap.add_argument("--depth", default="1x")
    ap.add_argument("--threads", type=int, default=32)
    ap.add_argument("--times", nargs="*", default=[])
    args = ap.parse_args()

    NAMES = {i: (tool_style.display(n) if t != "strobealign" else n) for i, n, t in args.aligner}
    STYLE = tool_style.styles(list(NAMES.values()),
                              strobealign=[NAMES[i] for i, _n, t in args.aligner if t == "strobealign"])
    SAMPLES = args.samples.split(",")
    CONDS = args.conds.split(",")
    DEPTH = args.depth
    THREADS = args.threads
    RESULTS = args.outdir
    OUT = os.path.join(RESULTS, "plots")
    os.makedirs(OUT, exist_ok=True)

    d = load(args.metrics)
    SETS = sorted(d.set.unique(), key=depth_key)
    for st in ["map", "nomap"]:
        metrics_vs_mapq(d, st)
        tradeoff(d, st)
    mapq25_bars(d)
    for cls in OUTCOMES:
        for cond in CONDS:
            outcome_bars(d, cls, cond)
    for m in SLIDE_METRICS:
        slide_metric(d, *m)
    runtime(args.times)


if __name__ == "__main__":
    main()
