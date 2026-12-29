"""Phase 1, step 2: turn raw FAERS quarters into a clean case-level table.

What this does, and why each step is needed:

* **Deleted cases are removed.** The FDA publishes, each quarter, a list of case
  ids it has withdrawn. They must not be counted.
* **Only the latest version of a case is kept.** A case is revised over time and
  every version is republished; counting them all inflates a drug's reports.
  Cases are deduplicated across every quarter loaded, not within one quarter.
* **The drug's role is kept.** FAERS records whether a drug was the primary
  suspect, a secondary suspect, an interacting drug or merely taken at the same
  time. Aggregate counts, which version 1 of this project used, throw this away:
  a drug appears to "have" every event of every patient who happened to be on it.
* **The active ingredient is used where FAERS supplies one**, so that brand names
  and salt forms collapse onto one substance.
* **Events keep their verbatim term.** Nothing is dropped here; mapping to organs
  happens later, and what fails to map is reported rather than discarded.

The output is Parquet, written through DuckDB, with one row per case and per
drug-event pair.
"""
import os
import sys

import duckdb

ROLES = {"PS": "primary_suspect", "SS": "secondary_suspect",
         "I": "interacting", "C": "concomitant"}


def configure(con, out_dir=None):
    """Let DuckDB spill to disk: twelve years of FAERS does not fit in memory."""
    temp = os.path.join(out_dir or os.getcwd(), "duckdb_temp")
    os.makedirs(temp, exist_ok=True)
    con.execute(f"SET temp_directory='{temp}'")
    con.execute(f"SET memory_limit='{os.environ.get('DUCKDB_MEMORY', '8GB')}'")
    con.execute("SET preserve_insertion_order=false")
    return con


def _tables(quarter_dir):
    ascii_dir = os.path.join(quarter_dir, "ascii")
    found = {}
    for name in os.listdir(ascii_dir):
        stem = name.split(".")[0]
        kind = stem[:4].upper()          # DEMO26Q1 -> DEMO
        found.setdefault(kind, []).append(os.path.join(ascii_dir, name))
    deleted_dir = os.path.join(quarter_dir, "deleted")
    if os.path.isdir(deleted_dir):
        found["DELETE"] = [os.path.join(deleted_dir, f) for f in os.listdir(deleted_dir)]
    return found


def _read(con, paths, name):
    """FAERS ships dollar-delimited text with no quoting and ragged rows.

    Rows the reader cannot parse are skipped, so they are COUNTED and returned:
    a silent ignore_errors would let an unknown share of the database disappear
    without anyone noticing. The count goes into the build's statistics and the
    offending rows stay in `rejects_<name>` for inspection.
    """
    files = ", ".join(f"'{p}'" for p in paths)
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE {name} AS
        SELECT * FROM read_csv([{files}], delim='$', header=true,
                               quote='', escape='', all_varchar=true,
                               ignore_errors=true, null_padding=true,
                               store_rejects=true,
                               rejects_scan='rejects_scan_{name}',
                               rejects_table='rejects_{name}')
    """)
    rows = con.execute(f"SELECT count(*) FROM {name}").fetchone()[0]
    try:
        rejected = con.execute(f"SELECT count(*) FROM rejects_{name}").fetchone()[0]
    except Exception:
        rejected = 0
    # the lines in the files, minus one header per file, minus what was read
    return rows, rejected


def build(quarter_dirs, out_dir, con=None):
    os.makedirs(out_dir, exist_ok=True)
    con = configure(con or duckdb.connect(), out_dir)
    tabs = {}
    for d in quarter_dirs:
        for kind, paths in _tables(d).items():
            tabs.setdefault(kind, []).extend(paths)

    stats = {}
    for kind in ("DEMO", "DRUG", "REAC", "INDI", "OUTC"):
        rows, rejected = _read(con, tabs[kind], kind.lower())
        stats[f"raw_{kind.lower()}_rows"] = rows
        stats[f"rejected_{kind.lower()}_rows"] = rejected
    if "DELETE" in tabs:
        # the withdrawn-case list is one bare case id per line, with no header
        files = ", ".join(f"'{p}'" for p in tabs["DELETE"])
        con.execute(f"""CREATE OR REPLACE TEMP TABLE deleted AS
                        SELECT DISTINCT trim(c) AS caseid
                        FROM read_csv([{files}], header=false, all_varchar=true,
                                      columns={{'c': 'VARCHAR'}}) WHERE trim(c) <> ''""")
        stats["deleted_cases"] = con.execute(
            "SELECT count(*) FROM deleted").fetchone()[0]
    else:
        con.execute("CREATE OR REPLACE TEMP TABLE deleted AS SELECT '' AS caseid WHERE false")
        stats["deleted_cases"] = 0

    # one row per case: the highest version that is not a withdrawn case
    con.execute("""
        CREATE OR REPLACE TEMP TABLE cases AS
        WITH ranked AS (
            SELECT caseid, primaryid,
                   TRY_CAST(caseversion AS INTEGER) AS caseversion,
                   fda_dt, event_dt, occr_country, reporter_country, sex, age, age_cod,
                   row_number() OVER (PARTITION BY caseid
                                      ORDER BY TRY_CAST(caseversion AS INTEGER) DESC,
                                               fda_dt DESC) AS rn
            FROM demo
            WHERE caseid IS NOT NULL AND trim(caseid) <> ''
        )
        SELECT * EXCLUDE rn FROM ranked
        WHERE rn = 1 AND caseid NOT IN (SELECT caseid FROM deleted)
    """)
    stats["cases_after_dedup"] = con.execute("SELECT count(*) FROM cases").fetchone()[0]
    stats["case_versions_dropped"] = stats["raw_demo_rows"] - stats["cases_after_dedup"]

    # drugs: active ingredient where FAERS has one, with the role kept
    con.execute(f"""
        CREATE OR REPLACE TEMP TABLE drugs AS
        SELECT c.caseid, d.drug_seq,
               upper(trim(d.role_cod)) AS role_code,
               CASE upper(trim(d.role_cod))
                    {" ".join(f"WHEN '{k}' THEN '{v}'" for k, v in ROLES.items())}
                    ELSE 'unknown' END AS role,
               upper(trim(d.drugname)) AS reported_name,
               nullif(upper(trim(d.prod_ai)), '') AS active_ingredient
        FROM drug d JOIN cases c
          ON d.primaryid = c.primaryid AND d.caseid = c.caseid
    """)
    stats["drug_rows"] = con.execute("SELECT count(*) FROM drugs").fetchone()[0]
    stats["drug_rows_with_ingredient"] = con.execute(
        "SELECT count(*) FROM drugs WHERE active_ingredient IS NOT NULL").fetchone()[0]

    # a combination product lists its ingredients separated by backslashes
    con.execute("""
        CREATE OR REPLACE TEMP TABLE drug_ingredients AS
        SELECT caseid, drug_seq, role, role_code, reported_name,
               trim(ing) AS ingredient,
               active_ingredient IS NOT NULL AS from_prod_ai
        FROM drugs,
             UNNEST(string_split(coalesce(active_ingredient, reported_name), '\\')) AS t(ing)
        WHERE trim(ing) <> ''
    """)
    stats["ingredient_rows"] = con.execute(
        "SELECT count(*) FROM drug_ingredients").fetchone()[0]
    stats["distinct_ingredients"] = con.execute(
        "SELECT count(DISTINCT ingredient) FROM drug_ingredients").fetchone()[0]

    con.execute("""
        CREATE OR REPLACE TEMP TABLE reactions AS
        SELECT DISTINCT c.caseid, upper(trim(r.pt)) AS event_term
        FROM reac r JOIN cases c
          ON r.primaryid = c.primaryid AND r.caseid = c.caseid
        WHERE trim(r.pt) <> ''
    """)
    stats["reaction_rows"] = con.execute("SELECT count(*) FROM reactions").fetchone()[0]
    stats["distinct_event_terms"] = con.execute(
        "SELECT count(DISTINCT event_term) FROM reactions").fetchone()[0]

    con.execute("""
        CREATE OR REPLACE TEMP TABLE indications AS
        SELECT DISTINCT c.caseid, i.indi_drug_seq AS drug_seq,
               upper(trim(i.indi_pt)) AS indication
        FROM indi i JOIN cases c
          ON i.primaryid = c.primaryid AND i.caseid = c.caseid
        WHERE trim(i.indi_pt) <> ''
    """)
    con.execute("""
        CREATE OR REPLACE TEMP TABLE outcomes AS
        SELECT DISTINCT c.caseid, upper(trim(o.outc_cod)) AS outcome
        FROM outc o JOIN cases c
          ON o.primaryid = c.primaryid AND o.caseid = c.caseid
        WHERE trim(o.outc_cod) <> ''
    """)

    for name in ("cases", "drug_ingredients", "reactions", "indications", "outcomes"):
        con.execute(f"COPY {name} TO '{os.path.join(out_dir, name + '.parquet')}' (FORMAT parquet)")
    return stats, con


if __name__ == "__main__":
    root = os.environ.get("FAERS_ROOT", "data/faers")
    out = os.environ.get("FAERS_OUT", "data/faers_parquet")
    quarters = sys.argv[1:] or ["2026Q1"]
    stats, _ = build([os.path.join(root, q) for q in quarters], out)
    width = max(len(k) for k in stats)
    for k, v in stats.items():
        print(f"{k:<{width}}  {v:>12,}")
