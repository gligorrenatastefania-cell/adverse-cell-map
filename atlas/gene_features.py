"""Phase 2: gene-level features per organ, with provenance and missingness.

One row per (gene, organ). Every numeric column has a companion `*_observed`
column: a gene absent from a source is NOT a zero. A gene measured in a tissue
and found at zero is a zero, and the two must never be confused — that was one
of the conditions for this phase.

Sources, all pinned in atlas/SOURCES.json:

| column | source |
|---|---|
| `hpa_tissue_ntpm_max` | HPA consensus tissue RNA (nTPM) |
| `hpa_tissue_share` | the organ's share of the gene's total nTPM over all tissues |
| `hpa_cell_ncpm_max` | HPA single cell type RNA (nCPM) |
| `cxg_percentile` | CELLxGENE expression percentile, as computed by v2 |
| `string_partners` | STRING partners at confidence >= 700 (organ-independent) |
| `string_partners_in_organ` | those partners with nTPM >= 1 in the organ |
| `reactome_pathways` | Reactome pathways containing the gene (organ-independent) |
"""
import gzip
import json
import os
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
from organ_tissues import (CELLXGENE_TISSUES, HPA_CELL_TYPES,  # noqa: E402
                           HPA_TISSUES, ORGANS)

STRING_CONFIDENCE = 700          # STRING's own "high confidence" cut-off
EXPRESSED_NTPM = 1.0             # the conventional floor for "expressed"


def _unzip(path, member):
    import zipfile
    out = os.path.join(os.path.dirname(path), member)
    if not os.path.exists(out):
        with zipfile.ZipFile(path) as z:
            z.extract(member, os.path.dirname(path))
    return out


def hpa_tissue(con, raw):
    """nTPM per (gene, organ): the highest of the organ's tissues, and its share."""
    tsv = _unzip(os.path.join(raw, "rna_tissue_consensus.tsv.zip"),
                 "rna_tissue_consensus.tsv")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE hpa_raw AS
        SELECT "Gene" AS gene, "Gene name" AS symbol, "Tissue" AS tissue,
               TRY_CAST("nTPM" AS DOUBLE) AS ntpm
        FROM read_csv('{tsv}', delim='\t', header=true, all_varchar=true)""")
    rows = [(organ, t) for organ, ts in HPA_TISSUES.items() for t in ts]
    con.execute("CREATE OR REPLACE TEMP TABLE organ_tissue (organ VARCHAR, tissue VARCHAR)")
    con.executemany("INSERT INTO organ_tissue VALUES (?, ?)", rows)
    con.execute("""CREATE OR REPLACE TEMP TABLE hpa_tissue_features AS
        WITH total AS (SELECT gene, sum(ntpm) AS all_ntpm FROM hpa_raw GROUP BY 1)
        SELECT h.gene, o.organ,
               max(h.ntpm) AS hpa_tissue_ntpm_max,
               CASE WHEN t.all_ntpm > 0 THEN max(h.ntpm) / t.all_ntpm END AS hpa_tissue_share
        FROM hpa_raw h JOIN organ_tissue o USING (tissue) JOIN total t USING (gene)
        GROUP BY h.gene, o.organ, t.all_ntpm""")
    return con.execute("SELECT count(*) FROM hpa_tissue_features").fetchone()[0]


def hpa_single_cell(con, raw):
    """nCPM per (gene, organ) over the organ's named cell types."""
    tsv = _unzip(os.path.join(raw, "rna_single_cell_type.tsv.zip"),
                 "rna_single_cell_type.tsv")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE hpa_cell_raw AS
        SELECT "Gene" AS gene, lower("Cell type") AS cell_type,
               TRY_CAST("nCPM" AS DOUBLE) AS ncpm
        FROM read_csv('{tsv}', delim='\t', header=true, all_varchar=true)""")
    rows = [(organ, c) for organ, cs in HPA_CELL_TYPES.items() for c in cs]
    con.execute("CREATE OR REPLACE TEMP TABLE organ_cell (organ VARCHAR, cell_type VARCHAR)")
    con.executemany("INSERT INTO organ_cell VALUES (?, ?)", rows)
    con.execute("""CREATE OR REPLACE TEMP TABLE hpa_cell_features AS
        SELECT c.gene, o.organ, max(c.ncpm) AS hpa_cell_ncpm_max
        FROM hpa_cell_raw c JOIN organ_cell o USING (cell_type)
        GROUP BY 1, 2""")
    unmatched = con.execute("""SELECT count(DISTINCT cell_type) FROM hpa_cell_raw
        WHERE cell_type NOT IN (SELECT cell_type FROM organ_cell)""").fetchone()[0]
    return (con.execute("SELECT count(*) FROM hpa_cell_features").fetchone()[0],
            unmatched)


def string_partners(con, raw):
    """High-confidence partners per gene, and how many are expressed per organ."""
    links = os.path.join(raw, "9606.protein.links.v12.0.txt.gz")
    info = os.path.join(raw, "9606.protein.info.v12.0.txt.gz")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE string_name AS
        SELECT split_part("#string_protein_id", '.', 2) AS ensp,
               preferred_name AS symbol
        FROM read_csv('{info}', delim='\t', header=true, all_varchar=true)""")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE string_link AS
        SELECT split_part(protein1, '.', 2) AS p1, split_part(protein2, '.', 2) AS p2
        FROM read_csv('{links}', delim=' ', header=true,
                      columns={{'protein1':'VARCHAR','protein2':'VARCHAR',
                                'combined_score':'INTEGER'}})
        WHERE combined_score >= {STRING_CONFIDENCE}""")
    con.execute("""CREATE OR REPLACE TEMP TABLE string_pair AS
        SELECT a.symbol AS symbol, b.symbol AS partner
        FROM string_link l
        JOIN string_name a ON a.ensp = l.p1
        JOIN string_name b ON b.ensp = l.p2""")
    con.execute("""CREATE OR REPLACE TEMP TABLE string_degree AS
        SELECT symbol, count(DISTINCT partner) AS string_partners
        FROM string_pair GROUP BY 1""")
    # partners expressed in the organ: the interaction that could actually happen
    con.execute(f"""CREATE OR REPLACE TEMP TABLE string_in_organ AS
        WITH expressed AS (
            SELECT h.symbol, o.organ
            FROM hpa_raw h JOIN organ_tissue o USING (tissue)
            GROUP BY 1, 2 HAVING max(h.ntpm) >= {EXPRESSED_NTPM})
        SELECT p.symbol, e.organ, count(DISTINCT p.partner) AS string_partners_in_organ
        FROM string_pair p JOIN expressed e ON e.symbol = p.partner
        GROUP BY 1, 2""")
    return con.execute("SELECT count(*) FROM string_degree").fetchone()[0]


def reactome(con, raw, uniprot_to_symbol):
    """Pathway count per gene, human entries only."""
    path = os.path.join(raw, "UniProt2Reactome_All_Levels.txt")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE reactome_raw AS
        SELECT col0 AS uniprot, col1 AS pathway, col5 AS species
        FROM read_csv('{path}', delim='\t', header=false, all_varchar=true,
                      columns={{'col0':'VARCHAR','col1':'VARCHAR','col2':'VARCHAR',
                                'col3':'VARCHAR','col4':'VARCHAR','col5':'VARCHAR'}})
        WHERE col5 = 'Homo sapiens'""")
    con.execute("CREATE OR REPLACE TEMP TABLE uniprot_symbol (uniprot VARCHAR, symbol VARCHAR)")
    con.executemany("INSERT INTO uniprot_symbol VALUES (?, ?)",
                    list(uniprot_to_symbol.items()))
    con.execute("""CREATE OR REPLACE TEMP TABLE reactome_features AS
        SELECT u.symbol, count(DISTINCT r.pathway) AS reactome_pathways
        FROM reactome_raw r JOIN uniprot_symbol u USING (uniprot)
        GROUP BY 1""")
    return con.execute("SELECT count(*) FROM reactome_features").fetchone()[0]
