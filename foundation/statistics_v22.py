"""v2.2, points 2 and 3: how the association is measured, and how sure we are.

Point 3 (hypothesis H2 of the protocol). The protocol predicted that a
disproportionality measure should depend less on events that are simply
reported often. H2 was never actually tested: the v2.1 comparison used the
share of a drug's cases that mention the organ, not ROR or PRR. Here all four
measures are put side by side on the same drugs and the same organs:

    mentions        the old openFDA counts of event mentions (v1, v2)
    case_fraction   the share of the drug's suspect cases naming the organ (v2.1)
    ror             reporting odds ratio for that (drug, organ), suspect cases
    prr             proportional reporting ratio for the same

Point 2. Drugs that share molecular targets are not independent observations,
so every correlation is given a confidence interval from a bootstrap that
resamples TARGET SETS, not drugs, and the difference between two measures is
given its own paired interval over the same groups.

No measure here is a causal claim or a patient-level risk.
"""
import csv
import json
import math
import os
import random
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
from advcell import stats                                 # noqa: E402
from advcell.organs import ORGAN_TISSUES                  # noqa: E402

ORGANS = list(ORGAN_TISSUES)
SUSPECT = ("primary_suspect", "secondary_suspect", "interacting")
N_BOOT = int(os.environ.get("N_BOOT", 2000))
MIN_CASES = 10
SEED = 20261229


def measures(con, parquet_dir):
    """Per (drug, organ): case fraction, ROR and PRR, from suspect cases only."""
    roles = ", ".join(f"'{r}'" for r in SUSPECT)
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE exposure AS
        SELECT DISTINCT caseid, chembl_id
        FROM read_parquet('{parquet_dir}/drug_ingredients_mapped.parquet')
        WHERE chembl_id IS NOT NULL AND role IN ({roles})""")
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE case_organ AS
        SELECT DISTINCT r.caseid, e.organ
        FROM read_parquet('{parquet_dir}/reactions.parquet') r
        JOIN read_parquet('{parquet_dir}/signals/event_organ.parquet') e
          USING (event_term)
        WHERE e.organ IS NOT NULL""")
    frac = {}
    for cid, organ, n_org, n_cases in con.execute("""
            WITH denom AS (SELECT chembl_id, count(DISTINCT caseid) n FROM exposure GROUP BY 1)
            SELECT x.chembl_id, c.organ, count(DISTINCT x.caseid), d.n
            FROM exposure x JOIN denom d USING (chembl_id)
            JOIN case_organ c ON c.caseid = x.caseid
            GROUP BY 1, 2, 4""").fetchall():
        if n_cases >= MIN_CASES:
            frac.setdefault(cid, {})[organ] = n_org / n_cases
    ror, prr = {}, {}
    for cid, organ, r, p in con.execute(f"""
            SELECT chembl_id, key AS organ, ror, prr
            FROM read_parquet('{parquet_dir}/signals/drug_organ_suspect.parquet')
            """).fetchall():
        ror.setdefault(cid, {})[organ] = r
        prr.setdefault(cid, {})[organ] = p
    return frac, ror, prr


def target_groups(drug_table):
    """Drugs that act on exactly the same set of genes form one group."""
    groups = {}
    for cid, v in drug_table.items():
        key = tuple(sorted({t["gene"] for t in v["targets"]}))
        groups.setdefault(key, []).append(cid)
    return {cid: i for i, (_k, members) in enumerate(sorted(groups.items()))
            for cid in members}


def grouped_bootstrap(pairs, groups, n=N_BOOT, seed=SEED):
    """Spearman with a confidence interval from resampling groups of drugs.

    pairs: list of (group_id, x, y). Resampling whole groups, rather than
    drugs, is what stops two drugs with identical targets from counting as two
    independent pieces of evidence.
    """
    by_group = {}
    for g, x, y in pairs:
        by_group.setdefault(g, []).append((x, y))
    keys = list(by_group)
    if len(keys) < 10:
        return None, None, None
    point = stats.spearman([x for _g, x, _y in pairs], [y for _g, _x, y in pairs])
    rng = random.Random(seed)
    draws = []
    for _ in range(n):
        xs, ys = [], []
        for _ in keys:
            for x, y in by_group[keys[rng.randrange(len(keys))]]:
                xs.append(x)
                ys.append(y)
        if len(xs) > 2:
            draws.append(stats.spearman(xs, ys))
    draws.sort()
    lo = draws[int(0.025 * len(draws))]
    hi = draws[min(len(draws) - 1, int(0.975 * len(draws)))]
    return point, lo, hi


def paired_difference(rows, n=N_BOOT, seed=SEED, with_p=False):
    """Interval for rho(a) - rho(b) on the same drugs, resampling target sets.

    rows: list of (group_id, score, y_a, y_b). Both correlations are computed
    on every resample, so the interval is for the DIFFERENCE, not the gap
    between two independent intervals.
    """
    by_group = {}
    for g, x, ya, yb in rows:
        by_group.setdefault(g, []).append((x, ya, yb))
    keys = list(by_group)
    if len(keys) < 10:
        return (None, None, None, None) if with_p else (None, None, None)

    def rhos(pick):
        xs = [t for g in pick for t in by_group[g]]
        if len(xs) < 3:
            return None
        return (stats.spearman([x for x, _a, _b in xs], [a for _x, a, _b in xs])
                - stats.spearman([x for x, _a, _b in xs], [b for _x, _a, b in xs]))

    point = rhos(keys)
    rng = random.Random(seed)
    draws = [d for d in
             (rhos([keys[rng.randrange(len(keys))] for _ in keys]) for _ in range(n))
             if d is not None]
    draws.sort()
    lo = draws[int(0.025 * len(draws))]
    hi = draws[min(len(draws) - 1, int(0.975 * len(draws)))]
    if not with_p:
        return point, lo, hi
    # two-sided bootstrap p: how often the resampled difference falls on the
    # other side of zero from the point estimate
    side = sum(1 for d in draws if (d <= 0 if point > 0 else d >= 0))
    p = min(1.0, 2 * (side + 1) / (len(draws) + 1))
    return point, lo, hi, p


def top1_by_measure(shared, old, frac, ror, prr):
    """Which organ each measure puts first, against the most reported organ.

    The reference is the organ with the largest share of the drug's suspect
    cases, so every measure is judged against the same answer.
    """
    out = {}
    for name, table in (("mentions", None), ("case_fraction", frac),
                        ("ror", ror), ("prr", prr)):
        hits = total = 0
        for cid in shared:
            score = {o: v for o, v in old[cid]["score"].items() if v is not None}
            truth = frac.get(cid, {})
            if not score or not truth:
                continue
            best_truth = max(truth, key=truth.get)
            total += 1
            hits += max(score, key=score.get) == best_truth
        out["expression_score_vs_" + name] = {"accuracy": hits / total if total else None,
                                              "n": total}
    return out


def main(parquet_dir, cache):
    bench = json.load(open(os.path.join(ROOT, "results", "benchmark.json")))
    old = {r["chembl_id"]: r for r in bench["rows"]}
    drug_table = json.load(open(os.path.join(cache, "drug_table.json")))
    groups = target_groups(drug_table)

    con = duckdb.connect()
    frac, ror, prr = measures(con, parquet_dir)
    shared = sorted(set(old) & set(frac) & set(groups))
    n_groups = len({groups[c] for c in shared})
    print(f"drugs comparable: {len(shared):,}  distinct target sets: {n_groups:,}\n")

    def series(organ, source, pairs_only=True):
        """One (drug, organ) series.

        A drug with no signal row for this organ has no ROR and no PRR. v2.2
        filled those in with 1.0, which is an imputation, and it put the four
        measures on different sets of drugs. Now a drug is used only when ALL
        FOUR measures exist for it, so H2 is tested on identical pairs. The
        drugs dropped this way are counted and reported.
        """
        out = []
        for cid in shared:
            s = old[cid]["score"].get(organ)
            if s is None:
                continue
            values = {
                "mentions": old[cid]["frac"].get(organ),
                "case_fraction": frac[cid].get(organ, 0.0),
                "ror": ror.get(cid, {}).get(organ),
                "prr": prr.get(cid, {}).get(organ),
            }
            if pairs_only and any(v is None for v in values.values()):
                continue
            y = values[source]
            if y is None:
                continue
            out.append((cid, groups[cid], s, y))
        return out

    report = {"n_drugs": len(shared), "n_target_groups": n_groups,
              "n_bootstrap": N_BOOT, "per_organ": {},
              "note": ("every measure is computed on the same (drug, organ) "
                       "pairs: a pair with no signal row has no ROR, and is "
                       "dropped rather than imputed")}
    print("drugs per organ with all four measures present "
          "(the rest have no signal row for that organ):")
    for organ in ORGANS:
        complete = len(series(organ, "mentions"))
        scored = len(series(organ, "mentions", pairs_only=False))
        print(f"  {organ:14s} {complete:5d} of {scored:5d}")
    print()
    print(f"{'organ':14s} " + " ".join(f"{m:>22s}" for m in
          ("mentions (v2)", "case fraction (v2.1)", "ROR", "PRR")))
    for organ in ORGANS:
        line, entry = f"{organ:14s} ", {}
        for source in ("mentions", "case_fraction", "ror", "prr"):
            pairs = [(g, x, y) for _cid, g, x, y in series(organ, source)]
            point, lo, hi = grouped_bootstrap(pairs, groups)
            entry[source] = {"rho": point, "ci_low": lo, "ci_high": hi,
                             "n_drugs": len(pairs)}
            line += f"  {point:6.3f} [{lo:6.3f},{hi:6.3f}]" if point is not None else "  " * 11
        # paired per DRUG: keying by (group, score) silently collapsed drugs
        # that share a target set and a score, and changed the correlations
        a = {cid: (g, x, y) for cid, g, x, y in series(organ, "case_fraction")}
        b = {cid: y for cid, _g, _x, y in series(organ, "mentions")}
        both = [(g, x, y, b[cid]) for cid, (g, x, y) in a.items() if cid in b]
        d = paired_difference(both)
        entry["case_fraction_minus_mentions"] = {"difference": d[0],
                                                 "ci_low": d[1], "ci_high": d[2]}
        report["per_organ"][organ] = entry
        print(line)

    print("\ncase fraction minus mentions, same drugs, grouped bootstrap:")
    for organ in ORGANS:
        d = report["per_organ"][organ]["case_fraction_minus_mentions"]
        if d["difference"] is None:
            continue
        crosses = d["ci_low"] <= 0 <= d["ci_high"]
        print(f"  {organ:14s} {d['difference']:+6.3f} "
              f"[{d['ci_low']:+6.3f},{d['ci_high']:+6.3f}]"
              f"{'' if crosses else '   <- excludes zero'}")

    # ---- the table every interval in this report is computed from ---------
    # Without it the bootstrap cannot be reproduced: the audit needs the score,
    # the four measures and the target-set id for each drug, in one file.
    export = os.path.join(ROOT, "results", "bootstrap_input.csv")
    with open(export, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["chembl_id", "target_set_id", "organ", "expression_score",
                    "mentions_fraction", "case_fraction", "ror", "prr",
                    "all_four_present"])
        for organ in ORGANS:
            for cid in shared:
                score = old[cid]["score"].get(organ)
                if score is None:
                    continue
                values = (old[cid]["frac"].get(organ),
                          frac[cid].get(organ, 0.0),
                          ror.get(cid, {}).get(organ),
                          prr.get(cid, {}).get(organ))
                w.writerow([cid, groups[cid], organ, score, *values,
                            all(v is not None for v in values)])
    print(f"bootstrap input written to {export}")

    path = os.path.join(ROOT, "results", "statistics_v22.json")
    json.dump(report, open(path, "w"), indent=1)
    print(f"\nwritten to {path}")


if __name__ == "__main__":
    main(os.environ.get("FAERS_OUT", "data/faers_parquet"),
         os.environ.get("ADVCELL_CACHE", "data"))
