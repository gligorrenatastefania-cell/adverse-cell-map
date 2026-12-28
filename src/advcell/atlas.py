"""Fetch per-cell-type expression for a set of Ensembl genes from CZ CELLxGENE."""
import json, urllib.request, os, time

API = "https://api.cellxgene.cziscience.com/wmg/v2/query"
CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cache")
os.makedirs(CACHE, exist_ok=True)


def fetch_gene(ensg):
    """Return {tissue_id: {cell_type_id: {me, n, pc, tpc}}} for one gene."""
    path = os.path.join(CACHE, ensg + ".json")
    if os.path.exists(path):
        return json.load(open(path))
    body = json.dumps({
        "filter": {"gene_ontology_term_ids": [ensg],
                   "organism_ontology_term_id": "NCBITaxon:9606"},
        "is_rollup": True}).encode()
    req = urllib.request.Request(API, data=body,
                                headers={"Content-Type": "application/json"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                d = json.load(r)
            break
        except Exception:
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))
    summ = d.get("expression_summary", {}).get(ensg, {})
    slim = {t: {ct: v["aggregated"] for ct, v in cts.items()} for t, cts in summ.items()}
    labels = d.get("term_id_labels", {}).get("cell_types", {})
    json.dump(slim, open(path, "w"))
    lp = os.path.join(CACHE, "_cell_type_labels.json")
    known = json.load(open(lp)) if os.path.exists(lp) else {}
    for tissue, items in labels.items():
        for it in items:
            if isinstance(it, dict) and "cell_type_ontology_term_id" in it:
                known[it["cell_type_ontology_term_id"]] = it.get("name") or it.get("cell_type")
    json.dump(known, open(lp, "w"))
    return slim
