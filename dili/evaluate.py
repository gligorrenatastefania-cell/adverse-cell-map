"""Phase 3, stage C: grouped cross-validation, ablation, calibration, bootstrap.

Nothing here touches the held-out part of `dataset.csv`. Every number comes
from out-of-fold predictions inside the development part, with folds and
bootstrap resamples both grouped by the same groups (shared scaffold or shared
target set), because drugs in one group are not independent observations.

Primary metric AUPRC, as the protocol fixes; AUROC and the Brier score beside
it; and two baselines a model must beat to mean anything — the majority class
and a single descriptor.
"""
import collections
import csv
import json
import os
import random
import sys

import numpy as np
from sklearn.metrics import (average_precision_score, brier_score_loss,
                             roc_auc_score)
from sklearn.model_selection import GroupKFold

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from models import ALGORITHMS, MODELS, SEED, columns_for  # noqa: E402

N_BOOT = int(os.environ.get("N_BOOT", "2000"))
FOLDS = 5


def load(path, label_column="label"):
    rows = list(csv.DictReader(open(path)))
    header = list(rows[0].keys())
    keep = [r for r in rows
            if r["split"] == "development" and r[label_column] not in ("", None)]
    return rows, header, keep


def matrix(rows, columns):
    out = np.empty((len(rows), len(columns)), dtype=float)
    for i, r in enumerate(rows):
        for j, c in enumerate(columns):
            v = r[c]
            out[i, j] = float(v) if v not in ("", None) else np.nan
    return out


def out_of_fold(rows, columns, groups, y, algorithm_name):
    from models import algorithm
    X = matrix(rows, columns)
    pred = np.full(len(rows), np.nan)
    splitter = GroupKFold(n_splits=FOLDS)
    for train, test in splitter.split(X, y, groups):
        model = algorithm(algorithm_name)
        model.fit(X[train], y[train])
        pred[test] = model.predict_proba(X[test])[:, 1]
    return pred


def metrics(y, pred):
    return {"auprc": float(average_precision_score(y, pred)),
            "auroc": float(roc_auc_score(y, pred)),
            "brier": float(brier_score_loss(y, pred)),
            "prevalence": float(np.mean(y))}


def grouped_bootstrap(y, pred, groups, n=N_BOOT, seed=SEED, other=None):
    """Resamples groups, not drugs. Returns intervals, and the paired
    difference against `other` when given."""
    rng = random.Random(seed)
    by_group = collections.defaultdict(list)
    for i, g in enumerate(groups):
        by_group[g].append(i)
    keys = list(by_group)
    draws = {"auprc_ci": [], "auroc_ci": [], "difference": []}
    for _ in range(n):
        picked = [by_group[rng.choice(keys)] for _ in keys]
        idx = [i for chunk in picked for i in chunk]
        ys, ps = y[idx], pred[idx]
        if len(set(ys.tolist())) < 2:
            continue
        draws["auprc_ci"].append(average_precision_score(ys, ps))
        draws["auroc_ci"].append(roc_auc_score(ys, ps))
        if other is not None:
            draws["difference"].append(
                average_precision_score(ys, ps)
                - average_precision_score(ys, other[idx]))
    out = {}
    for key, values in draws.items():
        if not values:
            continue
        values.sort()
        lo = values[int(0.025 * len(values))]
        hi = values[int(0.975 * len(values)) - 1]
        out[key] = {"ci_low": float(lo), "ci_high": float(hi)}
        if key == "difference":
            point = float(np.mean(values))
            side = sum(1 for d in values if (d <= 0 if point > 0 else d >= 0))
            out[key]["point"] = point
            out[key]["p"] = max(1.0 / len(values), 2 * side / len(values))
    return out


def calibration_curve(y, pred, bins=5):
    order = np.argsort(pred)
    chunks = np.array_split(order, bins)
    return [{"mean_predicted": float(np.mean(pred[c])),
             "observed": float(np.mean(y[c])), "n": int(len(c))}
            for c in chunks if len(c)]


def main(dataset, out_dir, label_column="label"):
    os.makedirs(out_dir, exist_ok=True)
    _, header, rows = load(dataset, label_column)
    y = np.array([int(r[label_column]) for r in rows])
    groups = [r["group"] for r in rows]
    print(f"{len(rows):,} development drugs with a {label_column}: "
          f"{int(y.sum()):,} positive, {int((1 - y).sum()):,} negative, "
          f"{len(set(groups)):,} groups")

    results = {"n_drugs": len(rows), "n_positive": int(y.sum()),
               "n_groups": len(set(groups)), "folds": FOLDS,
               "n_bootstrap": N_BOOT, "label": label_column, "models": {}}

    # baselines first, so every model is read against them
    weight = [c for c in header if c.endswith("mol_weight")]
    baselines = {"majority_class": np.full(len(rows), float(y.mean()))}
    if weight:
        baselines["molecular_weight_only"] = out_of_fold(
            rows, weight, groups, y, "logistic")
    for name, pred in baselines.items():
        results["models"][name] = {"algorithm": "baseline",
                                   **metrics(y, pred),
                                   **grouped_bootstrap(y, pred, groups)}
        print(f"  baseline {name:24s} AUPRC {results['models'][name]['auprc']:.3f}")

    reference = {}
    for model_name, blocks in MODELS.items():
        columns = columns_for(blocks, header)
        for algo in ALGORITHMS:
            key = f"{model_name}::{algo}"
            pred = out_of_fold(rows, columns, groups, y, algo)
            entry = {"algorithm": algo, "blocks": list(blocks),
                     "n_features": len(columns), **metrics(y, pred),
                     **grouped_bootstrap(y, pred, groups),
                     "calibration": calibration_curve(y, pred)}
            results["models"][key] = entry
            reference[key] = pred
            ci = entry.get("auprc_ci", {})
            print(f"  {model_name:20s} {algo:18s} "
                  f"AUPRC {entry['auprc']:.3f} "
                  f"[{ci.get('ci_low', float('nan')):.3f},"
                  f"{ci.get('ci_high', float('nan')):.3f}]  "
                  f"AUROC {entry['auroc']:.3f}  Brier {entry['brier']:.3f}")

    # the headline question, paired per drug: does the cellular layer add
    # anything to chemistry plus pharmacology?
    results["cellular_contribution"] = {}
    for algo in ALGORITHMS:
        a = reference[f"integrated::{algo}"]
        b = reference[f"chemistry_molecular::{algo}"]
        results["cellular_contribution"][algo] = grouped_bootstrap(
            y, a, groups, other=b)["difference"]
        d = results["cellular_contribution"][algo]
        print(f"  integrated - chemistry_molecular ({algo}): "
              f"{d['point']:+.3f} [{d['ci_low']:+.3f},{d['ci_high']:+.3f}] "
              f"p {d['p']:.4f}")

    # ablation: each block removed from the integrated model in turn
    results["ablation"] = {}
    for algo in ALGORITHMS:
        full = MODELS["integrated"]
        for drop in full:
            blocks = tuple(b for b in full if b != drop)
            pred = out_of_fold(rows, columns_for(blocks, header), groups, y, algo)
            results["ablation"][f"without_{drop}::{algo}"] = {
                **metrics(y, pred),
                **grouped_bootstrap(y, reference[f"integrated::{algo}"], groups,
                                    other=pred)}
    json.dump(results, open(os.path.join(out_dir, f"results_{label_column}.json"),
                            "w"), indent=1)
    print(f"\nwritten to {out_dir}/results_{label_column}.json")
    return results


if __name__ == "__main__":
    label = sys.argv[1] if len(sys.argv) > 1 else "label"
    main(os.path.join(ROOT, "results", "dili", "dataset.csv"),
         os.path.join(ROOT, "results", "dili"), label)
