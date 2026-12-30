"""Phase 2: the biological matrix, one row per (drug, organ, action class).

What this is for: to let the independent contribution of cellular information
to adverse-effect prediction be TESTED. It is not a model and nothing here is
trained. The matrix is built so that a later ablation can remove one source at
a time and see what it was worth.

Three rules it obeys, all set before it was written:

1. **Provenance.** Every column's source and version is in `atlas/FEATURES.md`
   and `atlas/SOURCES.json`; a feature with no pinned source is not built.
2. **Agonist, antagonist and inhibitor are kept apart.** A drug that activates
   a receptor in the liver and one that blocks it are not the same evidence, so
   the features are computed per action class and never pooled.
3. **Missing is not zero.** Every numeric column has an `*_observed` companion.
   A gene absent from a source is missing; a gene measured at zero is zero.
"""
import csv
import json
import os
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
import gene_features                                       # noqa: E402
from organ_tissues import ORGANS                           # noqa: E402

# ChEMBL and Open Targets use the same vocabulary of action types
ACTION_CLASS = {
    "AGONIST": "agonist", "PARTIAL AGONIST": "agonist",
    "POSITIVE ALLOSTERIC MODULATOR": "agonist", "ACTIVATOR": "agonist",
    "OPENER": "agonist", "STABILISER": "agonist",
    "ANTAGONIST": "antagonist", "BLOCKER": "antagonist",
    "NEGATIVE ALLOSTERIC MODULATOR": "antagonist", "INVERSE AGONIST": "antagonist",
    "INHIBITOR": "inhibitor",
}
NUMERIC = ["hpa_tissue_ntpm_max", "hpa_tissue_share", "hpa_cell_ncpm_max",
           "cxg_percentile", "string_partners", "string_partners_in_organ",
           "reactome_pathways"]


def action_class(action):
    return ACTION_CLASS.get((action or "").upper(), "other")


def gene_table(con, raw, cache):
    """Build (gene, organ) features from every source, then join them."""
    stats = {}
    stats["hpa_tissue_rows"] = gene_features.hpa_tissue(con, raw)
    stats["hpa_cell_rows"], stats["hpa_cell_types_unmapped"] = \
        gene_features.hpa_single_cell(con, raw)
    stats["string_genes"] = gene_features.string_partners(con, raw)

    # uniprot -> symbol, from the mapping v2 already used for its targets
    uni = {}
    path = os.path.join(cache, "uniprot_symbol.json")
    if os.path.exists(path):
        uni = json.load(open(path))
    else:
        # HPA carries the same mapping, which keeps this reproducible offline
        for u, sym in con.execute("""SELECT "Uniprot", "Gene" FROM hpa_main_raw
                                     WHERE "Uniprot" IS NOT NULL""").fetchall() \
                if con.execute("SELECT count(*) FROM duckdb_tables() "
                               "WHERE table_name = 'hpa_main_raw'").fetchone()[0] else []:
            uni[u] = sym
    stats["reactome_genes"] = gene_features.reactome(con, raw, uni) if uni else 0

    # the v2 expression layer, per (gene, organ): its percentile score
    cxg = os.path.join(cache, "organ_gene_percentile.json")
    con.execute("""CREATE OR REPLACE TEMP TABLE cxg (gene VARCHAR, organ VARCHAR,
                                                     cxg_percentile DOUBLE)""")
    if os.path.exists(cxg):
        rows = [(g, o, v) for g, per in json.load(open(cxg)).items()
                for o, v in per.items() if v is not None]
        con.executemany("INSERT INTO cxg VALUES (?, ?, ?)", rows)
        stats["cxg_rows"] = len(rows)
    else:
        stats["cxg_rows"] = 0

    con.execute("""CREATE OR REPLACE TEMP TABLE gene_organ AS
        WITH universe AS (
            SELECT gene, organ FROM hpa_tissue_features
            UNION SELECT gene, organ FROM hpa_cell_features
            UNION SELECT gene, organ FROM cxg)
        SELECT u.gene, u.organ,
               t.hpa_tissue_ntpm_max, t.hpa_tissue_share,
               c.hpa_cell_ncpm_max, x.cxg_percentile,
               s.string_partners, o.string_partners_in_organ,
               r.reactome_pathways
        FROM universe u
        LEFT JOIN hpa_tissue_features t USING (gene, organ)
        LEFT JOIN hpa_cell_features c USING (gene, organ)
        LEFT JOIN cxg x USING (gene, organ)
        LEFT JOIN (SELECT DISTINCT gene, symbol FROM hpa_raw) names USING (gene)
        LEFT JOIN string_degree s ON s.symbol = names.symbol
        LEFT JOIN string_in_organ o ON o.symbol = names.symbol AND o.organ = u.organ
        LEFT JOIN reactome_features r ON r.symbol = names.symbol""")
    stats["gene_organ_rows"] = con.execute(
        "SELECT count(*) FROM gene_organ").fetchone()[0]
    return stats


def drug_table(con, drugs):
    """One row per (drug, organ, action class), aggregated over its targets."""
    rows = [(cid, t["gene"], action_class(t.get("action")))
            for cid, v in drugs.items() for t in v["targets"]]
    con.execute("""CREATE OR REPLACE TEMP TABLE drug_target
                   (chembl_id VARCHAR, gene VARCHAR, action_class VARCHAR)""")
    con.executemany("INSERT INTO drug_target VALUES (?, ?, ?)", rows)
    aggregates = ", ".join(
        f"max(g.{c}) AS {c}_max, avg(g.{c}) AS {c}_mean, "
        f"count(g.{c}) > 0 AS {c}_observed" for c in NUMERIC)
    con.execute(f"""CREATE OR REPLACE TEMP TABLE drug_organ_features AS
        SELECT d.chembl_id, g.organ, d.action_class,
               count(DISTINCT d.gene) AS n_targets,
               {aggregates}
        FROM drug_target d JOIN gene_organ g USING (gene)
        GROUP BY 1, 2, 3""")
    return con.execute("SELECT count(*) FROM drug_organ_features").fetchone()[0]


def main(raw, cache, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    con = duckdb.connect()
    con.execute(f"SET temp_directory='{os.path.join(out_dir, 'duckdb_temp')}'")
    con.execute(f"SET memory_limit='{os.environ.get('DUCKDB_MEMORY', '6GB')}'")
    drugs = json.load(open(os.path.join(cache, "drug_table.json")))

    stats = gene_table(con, raw, cache)
    stats["drug_organ_rows"] = drug_table(con, drugs)
    for name in ("gene_organ", "drug_organ_features"):
        con.execute(f"""COPY {name} TO '{os.path.join(out_dir, name + '.parquet')}'
                        (FORMAT parquet)""")

    # how much of each feature is actually observed, which an ablation needs
    coverage = {}
    for c in NUMERIC:
        present, total = con.execute(
            f"SELECT count({c}), count(*) FROM gene_organ").fetchone()
        zeros = con.execute(
            f"SELECT count(*) FROM gene_organ WHERE {c} = 0").fetchone()[0]
        coverage[c] = {"observed": present, "of": total,
                       "observed_share": present / total if total else None,
                       "observed_and_zero": zeros}
    stats["coverage"] = coverage
    json.dump(stats, open(os.path.join(out_dir, "atlas_stats.json"), "w"), indent=1)

    print(f"{'feature':28s} {'observed':>12s} {'share':>8s} {'zeros':>10s}")
    for c, v in coverage.items():
        print(f"{c:28s} {v['observed']:>12,} {v['observed_share']:>7.1%} "
              f"{v['observed_and_zero']:>10,}")
    print(f"\n(gene, organ) rows: {stats['gene_organ_rows']:,}")
    print(f"(drug, organ, action class) rows: {stats['drug_organ_rows']:,}")
    return stats, con


if __name__ == "__main__":
    main(os.environ.get("ATLAS_RAW", "data/atlas_raw"),
         os.environ.get("ADVCELL_CACHE", "data"),
         os.environ.get("ATLAS_OUT", "data/atlas"))
