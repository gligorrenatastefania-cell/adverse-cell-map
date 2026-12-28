"""Step 5: the two explanations for the weak result, each tested and each rejected."""
import collections, json, os, statistics, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import chembl, score, stats
from advcell.organs import ORGAN_TERMS, ORGAN_TISSUES

CACHE = os.environ.get("ADVCELL_CACHE", "data")
EXPR = os.path.join(CACHE, "expression")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")

# ATC level 1 -> the organ systems that class of drug is PRESCRIBED for
ATC_FOR_ORGAN = {"C": {"cardiac"}, "N": {"neuro"}, "R": {"respiratory"},
                 "A": {"gastro", "endocrine"}, "D": {"skin"}, "S": {"ocular"},
                 "B": {"haematologic"}, "M": {"muscular"}, "H": {"endocrine"},
                 "G": {"renal"}}
T2O = {t: o for o, ts in ORGAN_TISSUES.items() for t in ts}

bench = json.load(open(os.path.join(OUT, "benchmark.json")))
rows = bench["rows"]
atc = chembl.atc_classes(CACHE)
for r in rows:
    r["atc1"] = sorted({c[0] for c in atc.get(r["chembl_id"], []) if c})

print("TEST 1 - indication confounding")
print("Drop, per organ, the drugs prescribed for that organ system. If reports")
print("followed the disease rather than the drug, the correlation should improve.\n")
print(f"{'organ':14s} {'all drugs':>10s} {'not prescribed for it':>22s}")
test1 = {}
for organ in ORGAN_TISSUES:
    sub = [r for r in rows if r["score"][organ] is not None]
    clean = [r for r in sub if r["atc1"]
             and not any(organ in ATC_FOR_ORGAN.get(c, set()) for c in r["atc1"])]
    if len(clean) < 30:
        continue
    a = stats.spearman([r["score"][organ] for r in sub], [r["frac"][organ] for r in sub])
    c = stats.spearman([r["score"][organ] for r in clean], [r["frac"][organ] for r in clean])
    test1[organ] = {"all": a, "not_indicated": c, "n_all": len(sub), "n_clean": len(clean)}
    print(f"{organ:14s} {a:10.3f} {c:22.3f}")

print("\nTEST 2 - atlas coverage bias")
print("An organ with many cell types in the atlas wins a max-over-cell-types score")
print("by chance alone. Score organs by a cell-weighted mean instead, then rank")
print("the organs within each gene.\n")


def gene_organ_rank(ensg):
    d = json.load(open(os.path.join(EXPR, ensg + ".json")))
    num, den = collections.defaultdict(float), collections.defaultdict(float)
    for tissue, cell_types in d.items():
        organ = T2O.get(tissue)
        if not organ:
            continue
        for ct, v in cell_types.items():
            if ct in ("CL:0000000", "tissue_stats") or "pc" not in v:
                continue
            if v.get("n", 0) < score.MIN_CELLS:
                continue
            num[organ] += v["me"] * v["pc"] * v["n"]
            den[organ] += v["n"]
    vals = {o: num[o] / den[o] for o in den if den[o] > 0}
    order = sorted(vals, key=lambda o: vals[o])
    return {o: (i + 1) / len(order) for i, o in enumerate(order)}


drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
profiles = {}
alt = []
for r in rows:
    genes = {t["gene"] for t in drugs[r["chembl_id"]]["targets"]}
    ps = []
    for g in genes:
        if g not in profiles:
            profiles[g] = gene_organ_rank(g)
        if profiles[g]:
            ps.append(profiles[g])
    if not ps:
        continue
    sc = {o: statistics.mean([p[o] for p in ps if o in p])
          for o in ORGAN_TISSUES if any(o in p for p in ps)}
    alt.append({"score": {o: sc.get(o) for o in ORGAN_TISSUES}, "frac": r["frac"]})

alt_top1, _ = stats.top1_accuracy(alt)
print(f"top-1 with the original score : {bench['top1']['model']:.3f}")
print(f"top-1 with the organ-rank score: {alt_top1:.3f}")
print(f"random                         : {bench['top1']['random']:.3f}")

json.dump({"indication": test1,
           "coverage": {"original_top1": bench["top1"]["model"],
                        "organ_rank_top1": alt_top1,
                        "random_top1": bench["top1"]["random"]}},
          open(os.path.join(OUT, "confounding_tests.json"), "w"), indent=1)
print(f"\nwritten to {os.path.join(OUT, 'confounding_tests.json')}")
