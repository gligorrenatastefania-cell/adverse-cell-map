"""v2.2, point 6: build the ChEMBL caches the normalisation needs.

v2.1 consumed three cache files — chembl_synonyms.json, chembl_parents.json and
drug_names.json — that were produced by hand in a terminal and never committed
as a script. Nobody else could rebuild them, which made the drug standardisation
irreproducible. This is that script.

    chembl_synonyms.json  {chembl_id: [every name ChEMBL lists for it]}
    chembl_parents.json   {chembl_id: parent chembl_id}   (salt -> acid, etc.)
    drug_names.json       {chembl_id: ChEMBL's own preferred name}

Only molecules with a known ChEMBL id are fetched, in pages of 1,000; the public
API answers in about 25 s per page, so one run takes a while and is cached.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "src"))
from advcell.chembl import _paginate                      # noqa: E402

FIELDS = ("molecule_chembl_id,pref_name,molecule_synonyms,molecule_hierarchy,"
          "max_phase,molecule_type")


def build(cache_dir, max_phase=4):
    """Fetch every molecule at this development phase and write the caches.

    max_phase 4 is "approved". Lowering it widens the project to investigational
    drugs and makes the files much bigger.
    """
    os.makedirs(cache_dir, exist_ok=True)
    raw_path = os.path.join(cache_dir, f"chembl_molecules_phase{max_phase}.json")
    if os.path.exists(raw_path):
        molecules = json.load(open(raw_path))
    else:
        molecules = _paginate("molecule", max_phase=max_phase, only=FIELDS)
        json.dump(molecules, open(raw_path, "w"))

    synonyms, parents, names = {}, {}, {}
    for m in molecules:
        cid = m.get("molecule_chembl_id")
        if not cid:
            continue
        pref = m.get("pref_name")
        all_names = [pref] if pref else []
        for syn in (m.get("molecule_synonyms") or []):
            if syn.get("molecule_synonym"):
                all_names.append(syn["molecule_synonym"])
        if all_names:
            synonyms[cid] = sorted({n.strip() for n in all_names if n and n.strip()})
        if pref:
            # the shape the rest of the project reads: {"name": ..., "type": ...}
            names[cid] = {"name": pref, "type": m.get("molecule_type")}
        hierarchy = m.get("molecule_hierarchy") or {}
        parent = hierarchy.get("parent_chembl_id")
        if parent and parent != cid:
            parents[cid] = parent

    out = {"chembl_synonyms.json": synonyms,
           "chembl_parents.json": parents,
           "drug_names.json": names}
    for name, payload in out.items():
        json.dump(payload, open(os.path.join(cache_dir, name), "w"))
    return {"molecules": len(molecules), "with_synonyms": len(synonyms),
            "with_a_parent": len(parents), "with_a_preferred_name": len(names),
            "distinct_names": sum(len(v) for v in synonyms.values())}


if __name__ == "__main__":
    stats = build(os.environ.get("ADVCELL_CACHE", "data"))
    for k, v in stats.items():
        print(f"{k:<24} {v:>9,}")
