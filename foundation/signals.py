"""Phase 1, step 4: case-level counts and disproportionality per drug.

Everything here counts CASES, each exactly once, after deduplication. This is the
unit FAERS is built on and the unit the disproportionality measures assume. It is
not what version 1 of this project used, and the comparison between the two is in
`compare_with_v1.py`.

Two tables come out:

* `drug_event_signals` — one row per (drug, event term)
* `drug_organ_signals` — one row per (drug, organ system)

Both carry the full 2x2 table, so anyone can recompute the measures or apply a
different screening rule. Both are computed separately for the drug as a
SUSPECT and as a CONCOMITANT medication, because the difference between those
two is the whole point of using report-level data.
"""
import os
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "src"))
sys.path.insert(0, HERE)
from advcell.pharmacovigilance import is_signal, ror_prr  # noqa: E402
from build_quarter import configure                    # noqa: E402
from event_mapping import classify, event_nature       # noqa: E402

SUSPECT_ROLES = ("primary_suspect", "secondary_suspect", "interacting")
MIN_CASES = 3          # the usual floor for a screening signal


def load(con, parquet_dir):
    for name in ("cases", "reactions", "drug_ingredients_mapped"):
        con.execute(f"""CREATE OR REPLACE TEMP TABLE {name} AS
                        SELECT * FROM read_parquet('{parquet_dir}/{name}.parquet')""")
    con.execute("""CREATE OR REPLACE TEMP TABLE event_organ
                   (event_term VARCHAR, organ VARCHAR, bucket VARCHAR,
                    kind VARCHAR, nature VARCHAR)""")
    terms = con.execute("SELECT DISTINCT event_term FROM reactions").fetchall()
    rows = []
    for (t,) in terms:
        organs, kind = classify(t)
        nature = event_nature(t)
        # the primary analysis uses a term that names exactly one system AND is
        # an adverse reaction: a gastroscopy names the gut, a normal liver test
        # names the liver, and neither is an effect of a drug
        organ = (organs[0] if kind == "organ" and len(organs) == 1
                 and nature == "adverse_event" else None)
        rows.append((t, organ, "|".join(organs), kind, nature))
    con.executemany("INSERT INTO event_organ VALUES (?, ?, ?, ?, ?)", rows)
    return len(terms)


def _exposure(con, roles, name):
    """One row per (case, drug) where the drug held one of these roles."""
    role_list = ", ".join(f"'{r}'" for r in roles)
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE {name} AS
        SELECT DISTINCT caseid, chembl_id
        FROM drug_ingredients_mapped
        WHERE chembl_id IS NOT NULL AND role IN ({role_list})
    """)


def _signals(con, exposure, target, key_sql, out_table):
    """Build the 2x2 table for every drug against every event (or organ)."""
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE {out_table}_counts AS
        WITH total AS (SELECT count(*) AS n FROM cases),
             drug_n AS (SELECT chembl_id, count(DISTINCT caseid) AS n_drug
                        FROM {exposure} GROUP BY 1),
             event_n AS (SELECT {key_sql} AS key, count(DISTINCT caseid) AS n_event
                         FROM {target} GROUP BY 1),
             pair AS (SELECT e.chembl_id, t.key, count(DISTINCT e.caseid) AS n_both
                      FROM {exposure} e
                      JOIN (SELECT caseid, {key_sql} AS key FROM {target}) t
                        USING (caseid)
                      GROUP BY 1, 2)
        SELECT p.chembl_id, p.key, p.n_both, d.n_drug, v.n_event, (SELECT n FROM total) AS n_total
        FROM pair p JOIN drug_n d USING (chembl_id) JOIN event_n v ON v.key = p.key
    """)
    rows = con.execute(f"SELECT * FROM {out_table}_counts WHERE n_both >= {MIN_CASES}").fetchall()
    out = []
    for chembl_id, key, a, n_drug, n_event, n_total in rows:
        b = n_drug - a
        c = n_event - a
        d = n_total - n_drug - c
        m = ror_prr(a, b, c, d)
        # EVALUATED is not the same as POSITIVE: every pair with enough cases
        # gets a ROR, but only some meet the screening rule (>= 3 cases and a
        # lower limit above 1). Both counts are reported, and the flag travels
        # with the row so no reader can mistake one for the other.
        out.append((chembl_id, key, a, b, c, d,
                    m.ror, m.ror_low, m.ror_high, m.prr, m.prr_low, m.prr_high,
                    is_signal(m)))
    con.execute(f"""CREATE OR REPLACE TEMP TABLE {out_table}
                    (chembl_id VARCHAR, key VARCHAR, a BIGINT, b BIGINT, c BIGINT, d BIGINT,
                     ror DOUBLE, ror_low DOUBLE, ror_high DOUBLE,
                     prr DOUBLE, prr_low DOUBLE, prr_high DOUBLE,
                     is_screening_signal BOOLEAN)""")
    con.executemany(f"INSERT INTO {out_table} VALUES ({', '.join('?' * 13)})", out)
    return len(out), sum(1 for r in out if r[-1])


def build(parquet_dir, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    con = configure(duckdb.connect(), out_dir)
    stats = {"distinct_event_terms": load(con, parquet_dir)}
    stats["event_terms_mapped"] = con.execute(
        "SELECT count(*) FROM event_organ WHERE organ IS NOT NULL").fetchone()[0]
    for nature in ("adverse_event", "procedure", "normal_finding",
                   "investigation", "not_an_event"):
        stats[f"event_mentions_{nature}"] = con.execute(f"""
            SELECT count(*) FROM reactions r JOIN event_organ e USING (event_term)
            WHERE e.nature = '{nature}'""").fetchone()[0]
    for kind in ("organ", "non_organ", "ambiguous", "unmapped"):
        stats[f"event_mentions_{kind}"] = con.execute(f"""
            SELECT count(*) FROM reactions r JOIN event_organ e USING (event_term)
            WHERE e.kind = '{kind}'""").fetchone()[0]
    stats["event_mentions_total"] = con.execute(
        "SELECT count(*) FROM reactions").fetchone()[0]

    con.execute("""CREATE OR REPLACE TEMP TABLE case_organs AS
                   SELECT DISTINCT r.caseid, e.organ
                   FROM reactions r JOIN event_organ e USING (event_term)
                   WHERE e.organ IS NOT NULL""")

    _exposure(con, SUSPECT_ROLES, "exposure_suspect")
    _exposure(con, ("concomitant",), "exposure_concomitant")
    stats["cases_with_a_suspect_drug"] = con.execute(
        "SELECT count(DISTINCT caseid) FROM exposure_suspect").fetchone()[0]
    stats["drugs_as_suspect"] = con.execute(
        "SELECT count(DISTINCT chembl_id) FROM exposure_suspect").fetchone()[0]

    for label, exposure, target, key in (
            ("drug_event_suspect", "exposure_suspect", "reactions", "event_term"),
            ("drug_organ_suspect", "exposure_suspect", "case_organs", "organ"),
            ("drug_organ_concomitant", "exposure_concomitant", "case_organs", "organ")):
        evaluated, positive = _signals(con, exposure, target, key, label)
        stats[f"{label}_pairs_evaluated"] = evaluated
        stats[f"{label}_pairs_screening_positive"] = positive

    for name in ("drug_event_suspect", "drug_organ_suspect", "drug_organ_concomitant",
                 "event_organ"):
        con.execute(f"COPY {name} TO '{os.path.join(out_dir, name + '.parquet')}' (FORMAT parquet)")
    return stats, con


if __name__ == "__main__":
    pq = os.environ.get("FAERS_OUT", "data/faers_parquet")
    out = os.environ.get("SIGNALS_OUT", os.path.join(pq, "signals"))
    stats, con = build(pq, out)
    width = max(len(k) for k in stats)
    for k, v in stats.items():
        print(f"{k:<{width}}  {v:>12,}")
    print("\nstrongest organ-level signals, drug as suspect "
          "(a screening signal, not a causal claim):")
    rows = con.execute("""
        SELECT chembl_id, key, a, ror, ror_low, ror_high FROM drug_organ_suspect
        WHERE a >= 50 ORDER BY ror_low DESC LIMIT 12""").fetchall()
    for cid, organ, a, ror, lo, hi in rows:
        print(f"  {cid:<16} {organ:<14} cases={a:>6,}  ROR={ror:6.2f}  95% CI {lo:5.2f}-{hi:6.2f}")
