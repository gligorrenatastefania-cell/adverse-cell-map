"""One figure for Phase 3: what each feature block buys, against the baseline.

Grouped cross-validation, random forest, AUPRC with a grouped-bootstrap
interval. The baseline is drawn as a line, because a model below it has learned
nothing, and every bar carries its own number so the figure reads without the
colour.
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                   # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BLUE, RED, INK, INK2, GRID, NEUTRAL = ("#257de0", "#ec4647", "#191919",
                                       "#666666", "#dcdcdc", "#9c9c9c")
ORDER = [("chemistry::random_forest", "chemistry"),
         ("cellular::random_forest", "cells only"),
         ("chemistry_molecular::random_forest", "chemistry + pharmacology"),
         ("integrated::random_forest", "+ cells"),
         ("integrated_faers::random_forest", "+ FAERS reports")]

plt.rcParams.update({"font.size": 9, "axes.edgecolor": GRID, "text.color": INK,
                     "axes.labelcolor": INK2, "xtick.color": INK2,
                     "ytick.color": INK2, "figure.facecolor": "white",
                     "axes.facecolor": "white"})


def main(results, path):
    d = json.load(open(results))
    base = d["models"]["majority_class"]["auprc"]
    names, values, los, his, colours = [], [], [], [], []
    for key, label in ORDER:
        m = d["models"][key]
        names.append(label)
        values.append(m["auprc"])
        los.append(m["auprc"] - m["auprc_ci"]["ci_low"])
        his.append(m["auprc_ci"]["ci_high"] - m["auprc"])
        colours.append(NEUTRAL if key.startswith("integrated_faers") else BLUE)

    fig, ax = plt.subplots(figsize=(6.4, 3.1))
    y = list(range(len(names)))
    ax.barh(y, values, color=colours, height=0.58)
    ax.errorbar(values, y, xerr=[los, his], fmt="none", ecolor=INK2,
                elinewidth=1, capsize=2.5)
    for i, v in enumerate(values):
        ax.text(v + his[i] + 0.012, i, f"{v:.3f}", va="center", fontsize=8,
                color=INK2)
    ax.axvline(base, color=RED, linewidth=1.2, linestyle="--")
    ax.text(base - 0.008, len(names) - 0.3, f"baseline {base:.3f}", ha="right",
            va="center", fontsize=8, color=RED)
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlim(0.5, 1.0)
    ax.set_xlabel("AUPRC, grouped 5-fold cross-validation (random forest)")
    ax.set_title("Adding the cell layer changes nothing the interval can see",
                 fontsize=9.5, color=INK, loc="left")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    print("wrote", path)


if __name__ == "__main__":
    main(os.path.join(ROOT, "results", "dili", "results_label.json"),
         os.path.join(ROOT, "results", "dili", "feature_blocks.png"))
