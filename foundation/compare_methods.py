"""Phase 1, step 12: the old methodology against the new one, on the same drugs.

Old (v1/v2): openFDA aggregate counts of the 200 most reported terms per drug,
every role mixed together, one reported event counted as one "report", and the
organ share computed over those mention counts.

New (v2.1): the FDA's own quarterly files, one row per case after dropping
withdrawn cases and superseded versions, only cases where the drug was a
SUSPECT, the organ share computed over DISTINCT CASES, and every term that is
not an organ effect kept out instead of being silently counted as a miss.

Both are screening associations. Neither is evidence of causation, and neither
estimates a risk for any individual patient.
"""
import json
import os
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
from advcell import stats                                # noqa: E402
from advcell.organs import ORGAN_TISSUES                 # noqa: E402

SHARED_ORGANS = list(ORGAN_TISSUES)          # the 11 the expression atlas scores
SUSPECT = ("primary_suspect", "secondary_suspect", "interacting")


def new_fractions(con, parquet_dir, min_cases=10):
    """Per drug: the share of its suspect cases that report each organ."""
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE mapped AS
        SELECT * FROM read_parquet('{parquet_dir}/drug_ingredients_mapped.parquet')""")
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE reactions AS
        SELECT * FROM read_parquet('{parquet_dir}/reactions.parquet')""")
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE event_organ AS
        SELECT * FROM read_parquet('{parquet_dir}/signals/event_organ.parquet')""")
    roles = ", ".join(f"'{r}'" for r in SUSPECT)
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE exposure AS
        SELECT DISTINCT caseid, chembl_id FROM mapped
        WHERE chembl_id IS NOT NULL AND role IN ({roles})""")
    rows = con.execute("""
        WITH case_organ AS (
            SELECT DISTINCT r.caseid, e.organ
            FROM reactions r JOIN event_organ e USING (event_term)
            WHERE e.organ IS NOT NULL),
        denom AS (SELECT chembl_id, count(DISTINCT caseid) AS n_cases
                  FROM exposure GROUP BY 1)
        SELECT x.chembl_id, d.n_cases, c.organ, count(DISTINCT x.caseid) AS n_organ
        FROM exposure x
        JOIN denom d USING (chembl_id)
        JOIN case_organ c ON c.caseid = x.caseid
        GROUP BY 1, 2, 3""").fetchall()
    out = {}
    for chembl_id, n_cases, organ, n_organ in rows:
        if n_cases < min_cases:
            continue
        e = out.setdefault(chembl_id, {"n_cases": n_cases,
                                       "frac": {o: 0.0 for o in SHARED_ORGANS}})
        if organ in e["frac"]:
            e["frac"][organ] = n_organ / n_cases
    return out


def main(parquet_dir):
    old = json.load(open(os.path.join(ROOT, "results", "benchmark.json")))
    old_rows = {r["chembl_id"]: r for r in old["rows"]}
    con = duckdb.connect()
    new = new_fractions(con, parquet_dir)

    shared = sorted(set(old_rows) & set(new))
    print(f"drugs graded by the old methodology : {len(old_rows):,}")
    print(f"drugs with >= 10 suspect cases (new): {len(new):,}")
    print(f"drugs in both, so comparable        : {len(shared):,}\n")

    rows_new = [{"chembl_id": c, "drug": old_rows[c]["drug"],
                 "score": old_rows[c]["score"],
                 "frac": new[c]["frac"], "n_cases": new[c]["n_cases"]}
                for c in shared]
    rows_old = [{"chembl_id": c, "drug": old_rows[c]["drug"],
                 "score": old_rows[c]["score"],
                 "frac": old_rows[c]["frac"]} for c in shared]

    report = {"n_shared_drugs": len(shared), "per_organ": {}, "top1": {}}
    for label, rows in (("old", rows_old), ("new", rows_new)):
        model, _ = stats.top1_accuracy(rows)
        rnd, _ = stats.random_baseline(rows)
        triv, _, guess = stats.commonest_organ_baseline(rows)
        report["top1"][label] = {"model": model, "random": rnd,
                                 "commonest_organ": triv, "commonest_organ_name": guess}
        print(f"{label}: top-1 {model:.3f}, random {rnd:.3f}, "
              f"always '{guess}' {triv:.3f}")

    print(f"\n{'organ':14s} {'rho old':>9s} {'rho new':>9s} {'p adj new':>11s} {'n':>6s}")
    for organ in SHARED_ORGANS:
        sub = [i for i, r in enumerate(rows_new) if r["score"][organ] is not None]
        if len(sub) < 30:
            report["per_organ"][organ] = {"note": "fewer than 30 drugs with a score"}
            print(f"{organ:14s} {'-':>9s} {'-':>9s} {'-':>11s} {len(sub):6d}")
            continue
        s = [rows_new[i]["score"][organ] for i in sub]
        rho_old = stats.spearman(s, [rows_old[i]["frac"][organ] for i in sub])
        rho_new = stats.spearman(s, [rows_new[i]["frac"][organ] for i in sub])
        p_new = stats.spearman_p(rho_new, len(sub))
        p_adj = min(1.0, p_new * len(SHARED_ORGANS))
        report["per_organ"][organ] = {"rho_old": rho_old, "rho_new": rho_new,
                                      "p_new": p_new, "p_bonferroni_new": p_adj,
                                      "n": len(sub)}
        print(f"{organ:14s} {rho_old:9.3f} {rho_new:9.3f} {p_adj:11.2g} {len(sub):6d}")

    path = os.path.join(ROOT, "results", "old_vs_new.json")
    json.dump(report, open(path, "w"), indent=1)
    print(f"\nwritten to {path}")


if __name__ == "__main__":
    main(os.environ.get("FAERS_OUT", "data/faers_parquet"))
