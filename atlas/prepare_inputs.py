"""Phase 2: the two inputs the matrix needs that no source ships ready-made.

1. `uniprot_symbol.json` — UniProt accession to gene symbol, taken from the
   Human Protein Atlas's own table rather than a separate mapping service, so
   the whole atlas rests on sources that are pinned in SOURCES.json.
2. `organ_gene_percentile.json` — the CELLxGENE expression percentile per
   (gene, organ) that v2 computed on the fly, now materialised per gene and
   extended to the twelfth organ class, `vascular`, which v2 reported without
   a score.

A gene with no detected expression in an organ gets `null`, never 0.
"""
import json
import os
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src"))
from advcell.score import cell_type_percentiles              # noqa: E402
from organ_tissues import CELLXGENE_TISSUES                  # noqa: E402


def uniprot_symbol(raw, cache):
    """UniProt -> gene symbol, from the HPA main table."""
    path = os.path.join(raw, "proteinatlas.tsv.zip")
    with zipfile.ZipFile(path) as z:
        name = z.namelist()[0]
        with z.open(name) as f:
            header = f.readline().decode("utf-8").rstrip("\n").split("\t")
            i_sym = header.index("Gene")
            i_uni = [i for i, h in enumerate(header) if h.strip('"') == "Uniprot"][0]
            out = {}
            for line in f:
                cols = line.decode("utf-8", "replace").rstrip("\n").split("\t")
                if len(cols) <= max(i_sym, i_uni):
                    continue
                for acc in cols[i_uni].strip('"').split(", "):
                    acc = acc.strip()
                    if acc:
                        out.setdefault(acc, cols[i_sym].strip('"'))
    json.dump(out, open(os.path.join(cache, "uniprot_symbol.json"), "w"))
    return len(out)


def organ_percentiles(cache, expression_dir=None):
    """Per (gene, organ): the highest cell-type percentile in that organ."""
    expression_dir = expression_dir or os.path.join(cache, "expression")
    out = {}
    genes = [f[:-5] for f in sorted(os.listdir(expression_dir))
             if f.startswith("ENSG") and f.endswith(".json")]
    for gene in genes:
        profile = cell_type_percentiles(gene, expression_dir)
        per_organ = {}
        for organ, tissues in CELLXGENE_TISSUES.items():
            values = [v for (tissue, _cell), v in profile.items() if tissue in tissues]
            # no detected expression is "we saw nothing here", not a zero
            per_organ[organ] = max(values) if values else None
        out[gene] = per_organ
    json.dump(out, open(os.path.join(cache, "organ_gene_percentile.json"), "w"))
    scored = {organ: sum(1 for g in out if out[g][organ] is not None)
              for organ in CELLXGENE_TISSUES}
    return len(out), scored


if __name__ == "__main__":
    raw = os.environ.get("ATLAS_RAW", "data/atlas_raw")
    cache = os.environ.get("ADVCELL_CACHE", "data")
    n = uniprot_symbol(raw, cache)
    print(f"uniprot -> symbol: {n:,} accessions")
    genes, scored = organ_percentiles(cache)
    print(f"expression percentiles for {genes:,} genes")
    for organ, k in sorted(scored.items(), key=lambda kv: -kv[1]):
        print(f"  {organ:14s} {k:>6,} genes scored")
