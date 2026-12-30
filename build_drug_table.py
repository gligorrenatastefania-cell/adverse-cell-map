"""Step 1: approved drugs -> target genes with the direction of the effect."""
import collections, json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "src"))
from advcell import chembl, identifiers

CACHE = os.environ.get("ADVCELL_CACHE", "data")
os.makedirs(CACHE, exist_ok=True)

mech = chembl.mechanisms(CACHE)
names = chembl.drug_names(CACHE)
t2u = identifiers.target_to_uniprot(CACHE)
approved = [m for m in mech
            if (m.get("max_phase") or 0) >= 4
            and m.get("target_chembl_id")
            and m["action_type"] in chembl.SIGN]
wanted = {u for m in approved for u in t2u.get(m["target_chembl_id"], [])}
u2e = identifiers.uniprot_to_ensembl(CACHE, wanted)
in_atlas = identifiers.atlas_gene_ids(CACHE)

drugs = collections.defaultdict(lambda: {"name": None, "targets": []})
for m in approved:
    cid = m.get("parent_molecule_chembl_id") or m["molecule_chembl_id"]
    genes = {u2e[u] for u in t2u.get(m["target_chembl_id"], []) if u in u2e}
    genes = [g for g in genes if g in in_atlas]
    if not genes:
        continue
    d = drugs[cid]
    d["name"] = d["name"] or chembl.preferred_name(names.get(cid))
    for g in genes:
        d["targets"].append({"gene": g, "action": m["action_type"],
                             "sign": chembl.SIGN[m["action_type"]]})

drugs = {k: v for k, v in drugs.items() if v["name"]}
json.dump(drugs, open(os.path.join(CACHE, "drug_table.json"), "w"), indent=1)
genes = sorted({t["gene"] for v in drugs.values() for t in v["targets"]})
json.dump(genes, open(os.path.join(CACHE, "target_gene_list.json"), "w"))
print(f"{len(drugs)} approved drugs with a mapped target, {len(genes)} target genes")
