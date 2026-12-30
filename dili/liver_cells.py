"""Phase 3, step A4: features for the five liver cell types.

The liver is not one compartment. A drug whose target sits in hepatocytes and
one whose target sits in Kupffer cells injure the liver by different routes,
and Phase 2's organ-level columns cannot tell them apart. This builds one set
of features per cell type:

    hepatocyte, Kupffer cell, hepatic stellate cell, cholangiocyte,
    liver sinusoidal endothelial cell

from TWO independent sources, kept in separate columns:

* **CELLxGENE** (UBERON:0002107, liver) — mean expression and the fraction of
  cells of that type that express the gene, plus where the cell type ranks
  among the liver's cell types for that gene. The fraction matters: a high mean
  in 2 % of cells is not the same evidence as a moderate mean in 80 %.
* **HPA single-cell** — nCPM for the same five types, as a second opinion from
  a different atlas and a different normalisation.

Missing stays missing. A gene absent from the CELLxGENE cache has no
`cxg_*` value; it does not get a zero.
"""
import csv
import json
import os
import sys

LIVER = "UBERON:0002107"
CELLS = {
    "hepatocyte": {"cl": "CL:0000182", "hpa": "hepatocytes"},
    "kupffer": {"cl": "CL:0000091", "hpa": "kupffer cells"},
    "stellate": {"cl": "CL:0000632", "hpa": "hepatic stellate cells"},
    "cholangiocyte": {"cl": "CL:1000488", "hpa": "cholangiocytes"},
    "sinusoidal_endothelial": {"cl": "CL:1000398",
                               "hpa": "vascular endothelial cells"},
}
# every cell type a gene is measured in, used for the within-liver rank
MEASURES = ("cxg_mean", "cxg_fraction", "cxg_rank", "hpa_ncpm")


def cellxgene(cache_dir):
    """{gene symbol via ensembl: {cell: {...}}} from the per-gene cache."""
    import glob
    out = {}
    for path in glob.glob(os.path.join(cache_dir, "expression", "*.json")):
        gene = os.path.basename(path)[:-len(".json")]
        if "." in gene:                      # versioned duplicate of the same id
            continue
        try:
            data = json.load(open(path))
        except json.JSONDecodeError:
            continue
        liver = data.get(LIVER) or {}
        if not liver:
            continue
        # rank each cell type by mean expression, within the liver only
        ordered = sorted(liver.items(), key=lambda kv: kv[1].get("me") or 0.0)
        rank = {cl: (i + 1) / len(ordered) for i, (cl, _) in enumerate(ordered)}
        row = {}
        for name, spec in CELLS.items():
            entry = liver.get(spec["cl"])
            if entry is None:
                continue
            row[name] = {"cxg_mean": entry.get("me"),
                         "cxg_fraction": entry.get("pc"),
                         "cxg_rank": rank.get(spec["cl"]),
                         "cxg_cells": entry.get("n")}
        if row:
            out[gene] = row
    return out


def hpa_single_cell(raw):
    """{gene symbol: {cell: nCPM}} for the five liver types."""
    want = {spec["hpa"]: name for name, spec in CELLS.items()}
    out = {}
    with open(os.path.join(raw, "rna_single_cell_type.tsv")) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            name = want.get((row["Cell type"] or "").strip().lower())
            if name is None:
                continue
            symbol = (row["Gene name"] or "").strip().upper()
            if not symbol:
                continue
            value = float(row["nCPM"]) if row["nCPM"] else None
            out.setdefault(symbol, {})[name] = value
    return out


def main(raw, cache_dir, out_path):
    sys.path.insert(0, os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
    from advcell.identifiers import symbol_to_ensembl
    ensembl_of = symbol_to_ensembl(cache_dir)      # symbol -> ENSG, from the atlas
    cxg = cellxgene(cache_dir)
    hpa = hpa_single_cell(raw)
    print(f"CELLxGENE: {len(cxg):,} genes with liver cell types")
    print(f"HPA single cell: {len(hpa):,} genes over the five types")

    symbol_of = {ensg: symbol for symbol, ensg in ensembl_of.items()}
    genes = set(hpa) | {symbol_of[g] for g in cxg if g in symbol_of}
    header = ["gene"] + [f"{cell}_{m}" for cell in CELLS for m in MEASURES] \
        + [f"{cell}_{m}_observed" for cell in CELLS for m in MEASURES]
    rows = 0
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for gene in sorted(genes):
            c = cxg.get(ensembl_of.get(gene, gene), {})
            h = hpa.get(gene, {})
            if not c and not h:
                continue
            values, observed = [], []
            for cell in CELLS:
                entry = c.get(cell, {})
                for m in MEASURES:
                    v = h.get(cell) if m == "hpa_ncpm" else entry.get(m)
                    values.append(v)
                    observed.append(v is not None)
            w.writerow([gene] + values + observed)
            rows += 1
    print(f"{rows:,} genes written to {out_path}")
    return rows


if __name__ == "__main__":
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    main(os.environ.get("ATLAS_RAW", "data/atlas_raw"),
         os.environ.get("ADVCELL_CACHE", "data"),
         os.path.join(root, "results", "atlas", "liver_cell_features.csv"))
