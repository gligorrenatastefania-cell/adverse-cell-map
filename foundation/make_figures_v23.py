"""The two README figures, rebuilt from the v2.3 results.

The old pair came from the v2 benchmark and showed p-values; these show the
grouped-bootstrap intervals, which are what the project now reports. Positive
and negative get one hue each with a neutral zero line — a polarity scale, not
a categorical one — and every bar carries its own value, so the figure reads
without the colour.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results")
POSITIVE, NEGATIVE = "#257de0", "#ec4647"
INK, INK2, GRID, NEUTRAL = "#191919", "#666666", "#dcdcdc", "#9c9c9c"
LABEL = {"cardiac": "heart", "renal": "kidney", "hepatic": "liver",
         "respiratory": "lung", "gastro": "gut", "neuro": "nervous system",
         "skin": "skin", "ocular": "eye", "muscular": "muscle",
         "haematologic": "blood", "endocrine": "endocrine"}

plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID, "text.color": INK,
                     "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "figure.facecolor": "white",
                     "axes.facecolor": "white"})


def per_organ(path):
    stats = json.load(open(os.path.join(OUT, "statistics_v22.json")))
    items = sorted(((o, v["case_fraction"]) for o, v in stats["per_organ"].items()),
                   key=lambda kv: kv[1]["rho"])
    names = [LABEL.get(o, o) for o, _ in items]
    rho = [v["rho"] for _, v in items]
    low = [v["rho"] - v["ci_low"] for _, v in items]
    high = [v["ci_high"] - v["rho"] for _, v in items]
    crosses = [v["ci_low"] <= 0 <= v["ci_high"] for _, v in items]

    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    y = range(len(items))
    colours = [NEUTRAL if c else (POSITIVE if r > 0 else NEGATIVE)
               for r, c in zip(rho, crosses)]
    ax.barh(list(y), rho, color=colours, height=0.6)
    ax.errorbar(rho, list(y), xerr=[low, high], fmt="none",
                ecolor=INK2, elinewidth=1, capsize=2.5)
    for i, (r, c) in enumerate(zip(rho, crosses)):
        offset = 0.012 if r >= 0 else -0.012
        ax.text(max(r, 0) + abs(offset) + high[i] if r >= 0
                else min(r, 0) - abs(offset) - low[i], i,
                f"{r:+.3f}" + ("" if not c else "  n.s."),
                va="center", ha="left" if r >= 0 else "right",
                fontsize=8, color=INK2)
    ax.axvline(0, color=NEUTRAL, linewidth=1)
    ax.set_yticks(list(y))
    ax.set_yticklabels(names)
    ax.set_xlabel("Spearman ρ between target expression and the reported "
                  "case fraction")
    ax.set_title("Twelve years of FAERS, grouped bootstrap over 416 target sets",
                 fontsize=9.5, color=INK, loc="left")
    ax.set_xlim(-0.30, 0.47)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    print("wrote", path)


def top1(path):
    d = json.load(open(os.path.join(OUT, "old_vs_new.json")))
    bars = [("random guess", d["top1"]["new"]["random"], NEUTRAL),
            ("this model (v2, mentions)", d["top1"]["old"]["model"], NEUTRAL),
            ("this model (v2.3, cases)", d["top1"]["new"]["model"], POSITIVE),
            (f"always '{d['top1']['new']['commonest_organ_name']}'",
             d["top1"]["new"]["commonest_organ"], NEGATIVE)]
    fig, ax = plt.subplots(figsize=(6.2, 2.4))
    names = [b[0] for b in bars]
    ax.barh(names, [b[1] for b in bars], color=[b[2] for b in bars], height=0.6)
    for i, b in enumerate(bars):
        ax.text(b[1] + 0.006, i, f"{b[1]:.1%}", va="center", fontsize=8,
                color=INK2)
    ax.invert_yaxis()
    ax.set_xlim(0, 0.42)
    ax.set_xlabel("share of drugs whose top-scoring organ is the most reported one")
    ax.set_title("The baseline still wins: naming one organ beats the model",
                 fontsize=9.5, color=INK, loc="left")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    print("wrote", path)


if __name__ == "__main__":
    per_organ(os.path.join(OUT, "per_organ_correlation.png"))
    top1(os.path.join(OUT, "top1_accuracy.png"))
