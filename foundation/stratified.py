"""v2.2, point 4: does the indication, the role or the patient change the answer?

A reported event can be the disease the drug was given for rather than an
effect of the drug. FAERS carries the reported indication, the role each drug
played, the patient's age and sex, and the date, and none of those were used in
v2.1. Here each is varied in turn, and the correlation between the biological
score and the reported organ share is recomputed, with a confidence interval
from resampling target sets.

The indication stratum is the important one: a case is dropped when the drug's
own reported indication names the SAME organ system as the event, because there
the report cannot tell a treated disease from a caused one.
"""
import csv
import json
import os
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
sys.path.insert(0, HERE)
from advcell.organs import ORGAN_TISSUES                  # noqa: E402
from statistics_v22 import (grouped_bootstrap, paired_difference,  # noqa: E402
                            target_groups, MIN_CASES, N_BOOT)

ORGANS = list(ORGAN_TISSUES)
SUSPECT = ("primary_suspect", "secondary_suspect", "interacting")


def _tables(con, parquet_dir):
    for name in ("cases", "reactions", "indications", "drug_ingredients_mapped"):
        con.execute(f"""CREATE OR REPLACE TEMP TABLE {name} AS
                        SELECT * FROM read_parquet('{parquet_dir}/{name}.parquet')""")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE event_organ AS
                    SELECT * FROM read_parquet('{parquet_dir}/signals/event_organ.parquet')""")
    con.execute("""CREATE OR REPLACE TEMP TABLE case_organ AS
                   SELECT DISTINCT r.caseid, e.organ
                   FROM reactions r JOIN event_organ e USING (event_term)
                   WHERE e.organ IS NOT NULL""")
    # the indication, mapped through the same event-to-organ classifier
    con.execute("""CREATE OR REPLACE TEMP TABLE indication_organ AS
                   SELECT DISTINCT i.caseid, i.drug_seq, e.organ
                   FROM indications i JOIN event_organ e
                     ON upper(trim(i.indication)) = e.event_term
                   WHERE e.organ IS NOT NULL""")


def fractions(con, where_exposure="", drop_matching_indication=False,
              case_filter="", roles=SUSPECT):
    """Share of a drug's cases, under one stratum, that report each organ."""
    roles = ", ".join(f"'{r}'" for r in roles)
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE exposure AS
        SELECT DISTINCT d.caseid, d.chembl_id, d.drug_seq
        FROM drug_ingredients_mapped d JOIN cases c USING (caseid)
        WHERE d.chembl_id IS NOT NULL
          AND d.role IN ({roles}) {where_exposure} {case_filter}""")
    join = """
        JOIN case_organ o ON o.caseid = x.caseid"""
    if drop_matching_indication:
        join += """
        LEFT JOIN indication_organ io
          ON io.caseid = x.caseid AND io.drug_seq = x.drug_seq AND io.organ = o.organ
        """
    cond = "WHERE io.organ IS NULL" if drop_matching_indication else ""
    rows = con.execute(f"""
        WITH denom AS (SELECT chembl_id, count(DISTINCT caseid) n
                       FROM exposure GROUP BY 1)
        SELECT x.chembl_id, o.organ, count(DISTINCT x.caseid), d.n
        FROM exposure x {join}
        JOIN denom d ON d.chembl_id = x.chembl_id
        {cond}
        GROUP BY 1, 2, 4""").fetchall()
    out = {}
    for cid, organ, n_org, n_cases in rows:
        if n_cases >= MIN_CASES:
            out.setdefault(cid, {"n": n_cases, "frac": {}})["frac"][organ] = n_org / n_cases
    return out


def main(parquet_dir, cache):
    bench = json.load(open(os.path.join(ROOT, "results", "benchmark.json")))
    old = {r["chembl_id"]: r for r in bench["rows"]}
    groups = target_groups(json.load(open(os.path.join(cache, "drug_table.json"))))
    con = duckdb.connect()
    _tables(con, parquet_dir)

    strata = {
        "all suspect roles": dict(),
        "primary suspect only": dict(where_exposure="AND d.role = 'primary_suspect'"),
        "concomitant only": dict(),      # roles replaced in main()
        "indication organ dropped": dict(drop_matching_indication=True),
        "age under 65": dict(case_filter="""AND TRY_CAST(c.age AS DOUBLE) IS NOT NULL
             AND c.age_cod = 'YR' AND TRY_CAST(c.age AS DOUBLE) < 65"""),
        "age 65 and over": dict(case_filter="""AND c.age_cod = 'YR'
             AND TRY_CAST(c.age AS DOUBLE) >= 65"""),
        "female": dict(case_filter="AND c.sex = 'F'"),
        "male": dict(case_filter="AND c.sex = 'M'"),
        "filed in 2025": dict(case_filter="AND c.fda_dt LIKE '2025%'"),
        "filed in 2026": dict(case_filter="AND c.fda_dt LIKE '2026%'"),
    }

    report, exported = {}, {}
    for label, kwargs in strata.items():
        # concomitant has no suspect restriction: it replaces it
        if label == "concomitant only":
            frac = fractions(con, roles=("concomitant",))
        else:
            frac = fractions(con, **kwargs)
        shared = [c for c in old if c in frac and c in groups]
        entry = {"n_drugs": len(shared), "per_organ": {}}
        for organ in ORGANS:
            pairs = [(groups[c], old[c]["score"][organ], frac[c]["frac"].get(organ, 0.0))
                     for c in shared if old[c]["score"].get(organ) is not None]
            point, lo, hi = grouped_bootstrap(pairs, groups, n=N_BOOT)
            entry["per_organ"][organ] = {"rho": point, "ci_low": lo, "ci_high": hi,
                                         "n": len(pairs)}
        report[label] = entry
        exported[label] = frac
        print(f"{label} ({len(shared)} drugs)")
        for organ in ("hepatic", "haematologic", "skin", "gastro", "ocular",
                      "respiratory", "cardiac"):
            e = entry["per_organ"][organ]
            if e["rho"] is None:
                continue
            flag = "" if e["ci_low"] <= 0 <= e["ci_high"] else "  *"
            print(f"   {organ:14s} {e['rho']:+6.3f} "
                  f"[{e['ci_low']:+6.3f},{e['ci_high']:+6.3f}]{flag}")
        print()

    # ---- the role comparison, paired per drug and corrected for 11 organs --
    # v2.2 compared two independent intervals, which is not a test of their
    # difference. These are paired on the same drugs and the same target sets,
    # and the two-sided bootstrap p value is corrected by Holm across organs.
    pairs = {}
    frac_primary = fractions(con, where_exposure="AND d.role = 'primary_suspect'")
    frac_conc = fractions(con, roles=("concomitant",))
    rows_out = []
    for organ in ORGANS:
        both = []
        for cid in old:
            if cid not in groups or cid not in frac_primary or cid not in frac_conc:
                continue
            s_ = old[cid]["score"].get(organ)
            if s_ is None:
                continue
            both.append((groups[cid], s_,
                         frac_primary[cid]["frac"].get(organ, 0.0),
                         frac_conc[cid]["frac"].get(organ, 0.0)))
        point, lo, hi, p = paired_difference(both, n=N_BOOT, with_p=True)
        pairs[organ] = {"difference_primary_minus_concomitant": point,
                        "ci_low": lo, "ci_high": hi, "p_bootstrap": p,
                        "n_drugs": len(both)}
        rows_out.append((organ, point, lo, hi, p))

    # Holm-Bonferroni over the organs tested at once
    ordered = sorted((r for r in rows_out if r[4] is not None), key=lambda r: r[4])
    m = len(ordered)
    running = 0.0
    for i, (organ, _pt, _lo, _hi, p) in enumerate(ordered):
        adjusted = min(1.0, max(running, p * (m - i)))
        running = adjusted
        pairs[organ]["p_holm"] = adjusted
    report["primary_suspect_minus_concomitant"] = pairs

    print("primary suspect minus concomitant, paired per drug, "
          "Holm-corrected over 11 organs:")
    print(f"  {'organ':14s} {'difference':>11s} {'95% interval':>22s} "
          f"{'p':>9s} {'p Holm':>9s}")
    for organ in ORGANS:
        e = pairs[organ]
        if e["difference_primary_minus_concomitant"] is None:
            continue
        print(f"  {organ:14s} {e['difference_primary_minus_concomitant']:+11.3f} "
              f"[{e['ci_low']:+8.3f},{e['ci_high']:+8.3f}] "
              f"{e['p_bootstrap']:>9.4f} {e.get('p_holm', float('nan')):>9.4f}")

    export = os.path.join(ROOT, "results", "stratified_input.csv")
    with open(export, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["chembl_id", "target_set_id", "stratum", "organ",
                    "expression_score", "case_fraction", "cases_in_stratum"])
        for label, frac in exported.items():
            for cid, entry in frac.items():
                if cid not in groups or cid not in old:
                    continue
                for organ in ORGANS:
                    score = old[cid]["score"].get(organ)
                    if score is None:
                        continue
                    w.writerow([cid, groups[cid], label, organ, score,
                                entry["frac"].get(organ, 0.0), entry["n"]])
    print(f"stratified input written to {export}")

    path = os.path.join(ROOT, "results", "stratified.json")
    json.dump(report, open(path, "w"), indent=1)
    print(f"\nwritten to {path}  (* = interval excludes zero)")


if __name__ == "__main__":
    main(os.environ.get("FAERS_OUT", "data/faers_parquet"),
         os.environ.get("ADVCELL_CACHE", "data"))
