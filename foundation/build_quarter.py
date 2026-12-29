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


# What each table must yield, and the column names FAERS has used for it over
# the years. The schema moved: before 2014Q3 the sex column was `gndr_cod`, and
# some quarters repeat a column name inside one file, which no reader accepts.
CANONICAL = {
    "demo": {"primaryid": ["primaryid"], "caseid": ["caseid"],
             "caseversion": ["caseversion"], "fda_dt": ["fda_dt"],
             "event_dt": ["event_dt"], "occr_country": ["occr_country"],
             "reporter_country": ["reporter_country"],
             "sex": ["sex", "gndr_cod"], "age": ["age"], "age_cod": ["age_cod"]},
    "drug": {"primaryid": ["primaryid"], "caseid": ["caseid"],
             "drug_seq": ["drug_seq"], "role_cod": ["role_cod"],
             "drugname": ["drugname"], "prod_ai": ["prod_ai"]},
    "reac": {"primaryid": ["primaryid"], "caseid": ["caseid"], "pt": ["pt"]},
    "indi": {"primaryid": ["primaryid"], "caseid": ["caseid"],
             "indi_drug_seq": ["indi_drug_seq"], "indi_pt": ["indi_pt"]},
    "outc": {"primaryid": ["primaryid"], "caseid": ["caseid"],
             "outc_cod": ["outc_cod"]},
}


def _header(path):
    """The file's own column names, with repeats made unique.

    Some quarters list the same column twice (2014Q1 DEMO has occp_cod twice).
    Reading with an explicit column list is the only way through, so the header
    is read here rather than by the CSV reader.
    """
    with open(path, encoding="latin-1") as f:
        raw = f.readline().rstrip("\r\n").split("$")
    seen, out = {}, []
    for col in raw:
        col = col.strip().lower() or "unnamed"
        seen[col] = seen.get(col, 0) + 1
        out.append(col if seen[col] == 1 else f"{col}__{seen[col]}")
    return out


def _read(con, paths, name, raw_dir=None):
    """Read one table across every quarter into one canonical shape.

    Each file is converted to Parquet first and the table is then a VIEW over
    those files. Holding twelve years of FAERS in DuckDB temp tables exhausts
    the machine's memory; reading from Parquet streams instead.

    Rows the reader cannot parse are counted and returned: a silent
    ignore_errors would let an unknown share of the database disappear. A
    column a given year does not have becomes NULL rather than an error.
    """
    wanted = CANONICAL[name]
    rejected = 0
    raw_dir = raw_dir or os.path.join(os.getcwd(), "raw")
    here = os.path.join(raw_dir, name)
    os.makedirs(here, exist_ok=True)
    missing = {}
    for path in sorted(paths):
        header = _header(path)
        cols = ", ".join(f"'{c}': 'VARCHAR'" for c in header)
        select = []
        for canon, aliases in wanted.items():
            found = next((a for a in aliases if a in header), None)
            if found is None:
                missing.setdefault(canon, []).append(os.path.basename(path))
                select.append(f"NULL::VARCHAR AS {canon}")
            else:
                select.append(f'"{found}" AS {canon}')
        tag = os.path.splitext(os.path.basename(path))[0].lower()
        out = os.path.join(here, f"{tag}.parquet")
        table = f"rejects_{name}_{abs(hash(path)) % 10 ** 8}"
        if not os.path.exists(out):
            con.execute(f"""
                COPY (SELECT {", ".join(select)}
                      FROM read_csv('{path}', delim='$', header=true, quote='',
                                    escape='', columns={{{cols}}},
                                    ignore_errors=true, null_padding=true,
                                    store_rejects=true,
                                    rejects_scan='scan_{table}',
                                    rejects_table='{table}'))
                TO '{out}' (FORMAT parquet)""")
            try:
                rejected += con.execute(
                    f"SELECT count(*) FROM {table}").fetchone()[0]
            except Exception:
                pass
    con.execute(f"""CREATE OR REPLACE VIEW {name} AS
                    SELECT * FROM read_parquet('{here}/*.parquet')""")
    rows = con.execute(f"SELECT count(*) FROM {name}").fetchone()[0]
    for canon, files in missing.items():
        print(f"  note: {name}.{canon} absent from {len(files)} file(s), "
              f"e.g. {files[0]}")
    return rows, rejected


def _materialise(con, name, sql, out_dir):
    """Write a derived table to Parquet and expose it as a view over that file.

    Keeping these as DuckDB temp tables worked for three quarters and was
    killed by the kernel at forty-nine: they live in memory. Writing each step
    to Parquet keeps the whole build within a few gigabytes.
    """
    path = os.path.join(out_dir, name + ".parquet")
    con.execute(f"COPY ({sql}) TO '{path}' (FORMAT parquet)")
    con.execute(f"""CREATE OR REPLACE VIEW {name} AS
                    SELECT * FROM read_parquet('{path}')""")
    return path


def build(quarter_dirs, out_dir, con=None):
    os.makedirs(out_dir, exist_ok=True)
    con = configure(con or duckdb.connect(), out_dir)
    tabs = {}
    for d in quarter_dirs:
        for kind, paths in _tables(d).items():
            tabs.setdefault(kind, []).extend(paths)

    stats = {}
    for kind in ("DEMO", "DRUG", "REAC", "INDI", "OUTC"):
        rows, rejected = _read(con, tabs[kind], kind.lower(),
                               os.path.join(out_dir, "raw"))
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
    _materialise(con, "cases", """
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
    """, out_dir)
    stats["cases_after_dedup"] = con.execute("SELECT count(*) FROM cases").fetchone()[0]
    stats["case_versions_dropped"] = stats["raw_demo_rows"] - stats["cases_after_dedup"]

    # drugs: active ingredient where FAERS has one, with the role kept
    _materialise(con, "drugs", f"""
        SELECT c.caseid, d.drug_seq,
               upper(trim(d.role_cod)) AS role_code,
               CASE upper(trim(d.role_cod))
                    {" ".join(f"WHEN '{k}' THEN '{v}'" for k, v in ROLES.items())}
                    ELSE 'unknown' END AS role,
               upper(trim(d.drugname)) AS reported_name,
               nullif(upper(trim(d.prod_ai)), '') AS active_ingredient
        FROM drug d JOIN cases c
          ON d.primaryid = c.primaryid AND d.caseid = c.caseid
    """, out_dir)
    stats["drug_rows"] = con.execute("SELECT count(*) FROM drugs").fetchone()[0]
    stats["drug_rows_with_ingredient"] = con.execute(
        "SELECT count(*) FROM drugs WHERE active_ingredient IS NOT NULL").fetchone()[0]

    # a combination product lists its ingredients separated by backslashes
    _materialise(con, "drug_ingredients", """
        SELECT caseid, drug_seq, role, role_code, reported_name,
               trim(ing) AS ingredient,
               active_ingredient IS NOT NULL AS from_prod_ai
        FROM drugs,
             UNNEST(string_split(coalesce(active_ingredient, reported_name), '\\')) AS t(ing)
        WHERE trim(ing) <> ''
    """, out_dir)
    stats["ingredient_rows"] = con.execute(
        "SELECT count(*) FROM drug_ingredients").fetchone()[0]
    stats["distinct_ingredients"] = con.execute(
        "SELECT count(DISTINCT ingredient) FROM drug_ingredients").fetchone()[0]

    _materialise(con, "reactions", """
        SELECT DISTINCT c.caseid, upper(trim(r.pt)) AS event_term
        FROM reac r JOIN cases c
          ON r.primaryid = c.primaryid AND r.caseid = c.caseid
        WHERE trim(r.pt) <> ''
    """, out_dir)
    stats["reaction_rows"] = con.execute("SELECT count(*) FROM reactions").fetchone()[0]
    stats["distinct_event_terms"] = con.execute(
        "SELECT count(DISTINCT event_term) FROM reactions").fetchone()[0]

    _materialise(con, "indications", """
        SELECT DISTINCT c.caseid, i.indi_drug_seq AS drug_seq,
               upper(trim(i.indi_pt)) AS indication
        FROM indi i JOIN cases c
          ON i.primaryid = c.primaryid AND i.caseid = c.caseid
        WHERE trim(i.indi_pt) <> ''
    """, out_dir)
    _materialise(con, "outcomes", """
        SELECT DISTINCT c.caseid, upper(trim(o.outc_cod)) AS outcome
        FROM outc o JOIN cases c
          ON o.primaryid = c.primaryid AND o.caseid = c.caseid
        WHERE trim(o.outc_cod) <> ''
    """, out_dir)

    return stats, con


if __name__ == "__main__":
    root = os.environ.get("FAERS_ROOT", "data/faers")
    out = os.environ.get("FAERS_OUT", "data/faers_parquet")
    # with no arguments, every quarter present under FAERS_ROOT
    quarters = sys.argv[1:] or sorted(
        d for d in os.listdir(root)
        if os.path.isdir(os.path.join(root, d, "ascii")))
    print(f"building {len(quarters)} quarters: {quarters[0]} to {quarters[-1]}")
    stats, _ = build([os.path.join(root, q) for q in quarters], out)
    width = max(len(k) for k in stats)
    for k, v in stats.items():
        print(f"{k:<{width}}  {v:>12,}")
