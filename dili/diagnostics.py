"""Phase 3, post-hoc diagnostics — added AFTER the pre-specified results were
seen, and labelled exploratory for that reason (DECISIONS.md, 2026-12-30).

Two questions the main run raised and cannot answer by itself:

1. The cellular block alone scores well above the baseline. Is that biology, or
   is it "this drug has known targets at all"? A drug with no targets has every
   cellular column missing, so the missing-indicator alone could carry it.
2. How much does the molecular block carry on its own?
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from evaluate import grouped_bootstrap, load, metrics, out_of_fold  # noqa: E402
from models import columns_for                                      # noqa: E402

SETS = {
    "molecular_only": lambda h: columns_for(("mol",), h),
    "n_targets_only": lambda h: [c for c in h if c.startswith("mol_n_targets")],
    "has_targets_only": lambda h: ["mol_n_targets_total"],
    "cellular_without_missingness": None,     # handled below
}


def main(dataset, out_dir, label_column="label"):
    _, header, rows = load(dataset, label_column)
    y = np.array([int(r[label_column]) for r in rows])
    groups = [r["group"] for r in rows]
    out = {"note": "post-hoc, exploratory; not part of the fixed protocol"}

    for name, chooser in SETS.items():
        if chooser is None:
            continue
        columns = chooser(header)
        for algo in ("logistic", "random_forest"):
            pred = out_of_fold(rows, columns, groups, y, algo)
            out[f"{name}::{algo}"] = {"n_features": len(columns),
                                      **metrics(y, pred),
                                      **grouped_bootstrap(y, pred, groups)}
            e = out[f"{name}::{algo}"]
            print(f"  {name:28s} {algo:14s} {len(columns):>5} features  "
                  f"AUPRC {e['auprc']:.3f} "
                  f"[{e['auprc_ci']['ci_low']:.3f},{e['auprc_ci']['ci_high']:.3f}]")

    # the cellular block restricted to drugs that HAVE targets, so that
    # "has any target at all" cannot be doing the work
    cell_columns = columns_for(("cell",), header)
    with_targets = [i for i, r in enumerate(rows)
                    if float(r["mol_n_targets_total"] or 0) > 0]
    sub = [rows[i] for i in with_targets]
    ys, gs = y[with_targets], [groups[i] for i in with_targets]
    print(f"\n  restricted to the {len(sub):,} drugs that have at least one "
          f"target ({int(ys.sum()):,} positive):")
    for blocks, name in ((("cell",), "cellular"), (("chem", "mol"), "chemistry_molecular"),
                         (("chem", "mol", "cell"), "integrated")):
        for algo in ("random_forest",):
            pred = out_of_fold(sub, columns_for(blocks, header), gs, ys, algo)
            key = f"targets_only_subset::{name}::{algo}"
            out[key] = {"n_drugs": len(sub), **metrics(ys, pred),
                        **grouped_bootstrap(ys, pred, gs)}
            e = out[key]
            print(f"    {name:22s} AUPRC {e['auprc']:.3f} "
                  f"[{e['auprc_ci']['ci_low']:.3f},{e['auprc_ci']['ci_high']:.3f}]"
                  f"  AUROC {e['auroc']:.3f}")
    # and the paired difference on that subset
    a = out_of_fold(sub, columns_for(("chem", "mol", "cell"), header), gs, ys,
                    "random_forest")
    b = out_of_fold(sub, columns_for(("chem", "mol"), header), gs, ys,
                    "random_forest")
    d = grouped_bootstrap(ys, a, gs, other=b)["difference"]
    out["targets_only_subset::cellular_contribution"] = d
    print(f"    cellular contribution on this subset: {d['point']:+.4f} "
          f"[{d['ci_low']:+.4f},{d['ci_high']:+.4f}] p {d['p']:.4f}")

    json.dump(out, open(os.path.join(out_dir, "diagnostics.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    main(os.path.join(ROOT, "results", "dili", "dataset.csv"),
         os.path.join(ROOT, "results", "dili"),
         sys.argv[1] if len(sys.argv) > 1 else "label")
