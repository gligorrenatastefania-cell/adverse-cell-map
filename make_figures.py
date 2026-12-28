"""Step 6: the two figures used in the README."""
import json, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
bench = json.load(open(os.path.join(OUT, "benchmark.json")))

POSITIVE, NEGATIVE = "#257de0", "#ec4647"      # polarity: two hues, neutral midpoint
INK, INK2, GRID = "#191919", "#666666", "#dcdcdc"
NEUTRAL = "#9c9c9c"

LABEL = {"cardiac": "heart", "renal": "kidney", "hepatic": "liver",
         "respiratory": "lung", "gastro": "gut", "neuro": "nervous system",
         "skin": "skin", "ocular": "eye", "muscular": "muscle",
         "haematologic": "blood", "endocrine": "endocrine"}

plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "figure.facecolor": "white", "axes.facecolor": "white"})

# ---- figure 1: per-organ correlation, signed ----
items = sorted(bench["per_organ"].items(), key=lambda kv: kv[1]["rho"])
names = [LABEL.get(k, k) for k, _ in items]
rhos = [v["rho"] for _, v in items]
ps = [v["p"] for _, v in items]

fig, ax = plt.subplots(figsize=(5.6, 3.4), dpi=200)
ypos = list(range(len(names)))
bars = ax.barh(ypos, rhos, height=0.62,
               color=[POSITIVE if r > 0 else NEGATIVE for r in rhos])
ax.set_yticks(ypos)
ax.set_yticklabels(names)
for b in bars:                                  # rounded data-end, 2px look
    b.set_linewidth(0)
ax.axvline(0, color=INK2, linewidth=0.8)
ax.set_xlabel("Spearman ρ between target-expression score and reported events")
ax.set_xlim(-0.23, 0.26)
ax.grid(axis="x", color=GRID, linewidth=0.6)
ax.set_axisbelow(True)
for spine in ("top", "right", "left"):
    ax.spines[spine].set_visible(False)
for y, r, p in zip(ypos, rhos, ps):
    mark = " *" if p < 0.05 else ""
    ax.text(r + (0.008 if r > 0 else -0.008), y, f"{r:+.3f}{mark}",
            va="center", ha="left" if r > 0 else "right", color=INK2, fontsize=8)
ax.set_title("Target expression predicts adverse events only where the effect is local\n"
             f"{bench['n_drugs']} approved drugs · * p < 0.05", loc="left",
             fontsize=9.5, color=INK, pad=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "per_organ_correlation.png"), bbox_inches="tight")

# ---- figure 2: top-1 accuracy against the baselines ----
t = bench["top1"]
labels = ["target-expression\nscore", "random organ",
          f"always answer\n'{t['commonest_organ_name']}'"]
vals = [t["model"], t["random"], t["commonest_organ"]]
colors = [POSITIVE, NEUTRAL, NEGATIVE]

fig, ax = plt.subplots(figsize=(4.4, 3.0), dpi=200)
bars = ax.bar(labels, vals, width=0.56, color=colors)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.012, f"{v:.1%}",
            ha="center", color=INK, fontsize=9)
ax.set_ylim(0, 0.52)
ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_yticklabels([f"{v:.0%}" for v in (0, 0.1, 0.2, 0.3, 0.4, 0.5)])
ax.set_ylabel("top organ called correctly")
ax.grid(axis="y", color=GRID, linewidth=0.6)
ax.set_axisbelow(True)
for spine in ("top", "right", "left"):
    ax.spines[spine].set_visible(False)
ax.set_title("The trivial baseline wins", loc="left", fontsize=9.5, color=INK, pad=10)
fig.tight_layout()
fig.savefig(os.path.join(OUT, "top1_accuracy.png"), bbox_inches="tight")
print("figures written to", OUT)
