"""Step 4: the benchmark. Writes results/benchmark.json and prints the tables."""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import faers, score, stats
from advcell.organs import ORGAN_TISSUES

CACHE = os.environ.get("ADVCELL_CACHE", "data")
EXPR = os.path.join(CACHE, "expression")
FA = os.path.join(CACHE, "faers")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
os.makedirs(OUT, exist_ok=True)

drugs = json.load(open(os.path.join(CACHE, "drug_table.json")))
rows = []
for cid, v in drugs.items():
    p = os.path.join(FA, v["name"].lower().replace("/", "_") + ".json")
    if not os.path.exists(p):
        continue
    counts = json.load(open(p))
    frac, total = score.organ_report_fractions(counts)
    if frac is None:
        continue
    rows.append({"drug": v["name"], "chembl_id": cid, "n_event_mentions": total,
                 "n_targets": len({t["gene"] for t in v["targets"]}),
                 "score": score.organ_scores([t["gene"] for t in v["targets"]], EXPR),
                 "frac": frac})

model, n = stats.top1_accuracy(rows)
rnd, _ = stats.random_baseline(rows)
triv, _, guess = stats.commonest_organ_baseline(rows)

print(f"drugs graded: {len(rows)}\n")
print("Does the top-scoring organ match the most-reported one?")
print(f"  target-expression score       {model:.3f}")
print(f"  random organ                  {rnd:.3f}")
print(f"  always answer '{guess}'{' ' * max(1, 16 - len(guess))}{triv:.3f}")

per_organ = {}
print(f"\n{'organ':14s} {'rho':>7s} {'p':>10s} {'p adj':>10s} {'n':>5s}")
for organ in ORGAN_TISSUES:
    sub = [r for r in rows if r["score"][organ] is not None]
    if len(sub) < 30:
        continue
    rho = stats.spearman([r["score"][organ] for r in sub],
                         [r["frac"][organ] for r in sub])
    p = stats.spearman_p(rho, len(sub))
    # eleven organs are tested at once, so the p value is corrected for that
    p_adj = min(1.0, p * len(ORGAN_TISSUES))
    per_organ[organ] = {"rho": rho, "p": p, "p_bonferroni": p_adj, "n": len(sub)}
    print(f"{organ:14s} {rho:7.3f} {p:10.2g} {p_adj:10.2g} {len(sub):5d}")

json.dump({"n_drugs": len(rows),
           "top1": {"model": model, "random": rnd,
                    "commonest_organ": triv, "commonest_organ_name": guess},
           "per_organ": per_organ, "rows": rows},
          open(os.path.join(OUT, "benchmark.json"), "w"), indent=1)
print(f"\nwritten to {os.path.join(OUT, 'benchmark.json')}")
