"""Step 7: three further explanations for the weak result. All three fail."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import chembl, stats
from advcell.organs import ORGAN_TERMS, ORGAN_TISSUES

CACHE = os.environ.get("ADVCELL_CACHE", "data")
EXPR, LA = os.path.join(CACHE, "expression"), os.path.join(CACHE, "labels")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
bench = json.load(open(os.path.join(OUT, "benchmark.json")))
rows = bench["rows"]
drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
out = {}

# ---------------------------------------------------------------- test 3
print("TEST 3 - is the target reliably seen in the atlas?")
print("If the weak result came from targets the atlas barely detects, keeping only")
print("the well-detected ones should sharpen it.\n")


def best_detection(gene):
    d = json.load(open(os.path.join(EXPR, gene + ".json")))
    best = 0.0
    for _tissue, cell_types in d.items():
        for ct, v in cell_types.items():
            if ct in ("CL:0000000", "tissue_stats") or "pc" not in v:
                continue
            if v.get("n", 0) >= 100:
                best = max(best, v["pc"])
    return best


for r in rows:
    genes = {t["gene"] for t in drugs[r["chembl_id"]]["targets"]}
    r["max_pc"] = max((best_detection(g) for g in genes), default=0.0)

t3 = {}
for label, keep in (("all", lambda r: True),
                    ("well detected", lambda r: r["max_pc"] > 0.25)):
    sub = [r for r in rows if keep(r)]
    acc, n = stats.top1_accuracy(sub)
    t3[label] = {"top1": acc, "n": n}
    print(f"  {label:14s} top1={acc:.3f}  n={n}")
out["detection"] = t3

# ---------------------------------------------------------------- test 4
print("\nTEST 4 - grade against the official label instead of the reports")
print("The label is the regulator's attribution, so it should be free of the")
print("disease confounding that spoils spontaneous reports.\n")


def auc(pos, neg):
    if not pos or not neg:
        return None
    merged = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg])
    ranks, i = {}, 0
    while i < len(merged):
        j = i
        while j + 1 < len(merged) and merged[j + 1][0] == merged[i][0]:
            j += 1
        for k in range(i, j + 1):
            ranks[k] = (i + j) / 2 + 1
        i = j + 1
    rsum = sum(ranks[k] for k, (_v, lab) in enumerate(merged) if lab == 1)
    return (rsum - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


text = {}
for r in rows:
    p = os.path.join(LA, r["chembl_id"] + ".json")
    if os.path.exists(p):
        t = json.load(open(p))["text"].upper()
        if len(t) > 200:
            text[r["chembl_id"]] = t
print(f"  drugs with usable label text: {len(text)}")
t4 = {}
print(f"\n  {'organ':14s} {'AUC':>6s} {'labelled':>9s} {'not':>5s}")
for organ in ORGAN_TISSUES:
    pos, neg = [], []
    for r in rows:
        t, s = text.get(r["chembl_id"]), r["score"][organ]
        if t is None or s is None:
            continue
        (pos if any(k in t for k in ORGAN_TERMS[organ]) else neg).append(s)
    a = auc(pos, neg)
    t4[organ] = {"auc": a, "n_labelled": len(pos), "n_not": len(neg)}
    if a is not None and min(len(pos), len(neg)) >= 20:
        print(f"  {organ:14s} {a:6.3f} {len(pos):9d} {len(neg):5d}")
out["label_truth"] = t4

# ---------------------------------------------------------------- test 5
print("\nTEST 5 - does the drug even reach the organ?")
print("Expression says nothing about distribution. For the nervous system the")
print("question is testable: keep only drugs whose chemistry suggests they cross")
print("into the brain.\n")
props = chembl.molecule_properties(CACHE)


def cns_score(p):
    """A crude 0-4 count of the usual brain-penetration rules of thumb."""
    try:
        mw = float(p.get("full_mwt") or p.get("mw_freebase"))
        logp, psa, hbd = float(p["alogp"]), float(p["psa"]), float(p["hbd"])
    except (TypeError, ValueError, KeyError):
        return None
    return sum((mw <= 360, 1 <= logp <= 4, psa <= 90, hbd <= 1))


for r in rows:
    r["cns"] = cns_score(props.get(r["chembl_id"], {}))
have = [r for r in rows if r["cns"] is not None and r["score"]["neuro"] is not None]
t5 = {}
for label, keep in (("all", lambda r: True),
                    ("brain-penetrant (>=3 of 4)", lambda r: r["cns"] >= 3),
                    ("not penetrant (<=1 of 4)", lambda r: r["cns"] <= 1)):
    sub = [r for r in have if keep(r)]
    if len(sub) < 30:
        continue
    rho = stats.spearman([r["score"]["neuro"] for r in sub],
                         [r["frac"]["neuro"] for r in sub])
    acc, n_acc = stats.top1_accuracy(sub)
    rnd, _ = stats.random_baseline(sub)
    t5[label] = {"rho_neuro": rho, "n": len(sub),
                 "p": stats.spearman_p(rho, len(sub)),
                 "top1": acc, "random_top1": rnd, "n_top1": n_acc}
    print(f"  {label:28s} n={len(sub):4d}  rho(nervous system)={rho:+.3f}"
          f"  top1={acc:.3f} (random {rnd:.3f})")
out["distribution"] = t5

json.dump(out, open(os.path.join(OUT, "further_tests.json"), "w"), indent=1)
print(f"\nwritten to {os.path.join(OUT, 'further_tests.json')}")

# ---------------------------------------------------------------- test 6
print("\nTEST 6 - are the drugs independent observations?")
print("Most of these drugs have one mapped target and many share it, so the")
print("correlations above count the same biology more than once. Collapse every")
print("drug with the same target set into one point and measure again.\n")

by_target = {}
for r in rows:
    genes = tuple(sorted({t["gene"] for t in drugs[r["chembl_id"]]["targets"]}))
    by_target.setdefault(genes, []).append(r)
print(f"  {len(rows)} drugs collapse to {len(by_target)} distinct target sets")
t6 = {}
print(f"\n  {'organ':14s} {'rho (drugs)':>12s} {'rho (targets)':>14s} {'n':>5s}")
for organ in ORGAN_TISSUES:
    sub = [r for r in rows if r["score"][organ] is not None]
    if len(sub) < 30:
        continue
    rho_drug = stats.spearman([r["score"][organ] for r in sub],
                              [r["frac"][organ] for r in sub])
    xs, ys = [], []
    for _genes, group in by_target.items():
        g = [r for r in group if r["score"][organ] is not None]
        if not g:
            continue
        xs.append(g[0]["score"][organ])                       # identical within a set
        ys.append(sum(r["frac"][organ] for r in g) / len(g))
    rho_tgt = stats.spearman(xs, ys) if len(xs) >= 30 else None
    t6[organ] = {"rho_per_drug": rho_drug, "rho_per_target": rho_tgt, "n_targets": len(xs)}
    if rho_tgt is not None:
        print(f"  {organ:14s} {rho_drug:12.3f} {rho_tgt:14.3f} {len(xs):5d}")
out["independence"] = t6

json.dump(out, open(os.path.join(OUT, "further_tests.json"), "w"), indent=1)
print(f"\nwritten again to {os.path.join(OUT, 'further_tests.json')}")
