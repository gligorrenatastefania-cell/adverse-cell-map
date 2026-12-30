"""Approved drugs, their targets and the direction of the effect, from ChEMBL."""
import json, os, time, urllib.parse, urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data"
SIGN = {"AGONIST": 1, "PARTIAL AGONIST": 1, "POSITIVE ALLOSTERIC MODULATOR": 1,
        "ANTAGONIST": -1, "INHIBITOR": -1, "BLOCKER": -1,
        "NEGATIVE ALLOSTERIC MODULATOR": -1}


def _get(path, **params):
    url = f"{BASE}/{path}.json?" + urllib.parse.urlencode(params)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return json.load(r)
        except Exception:
            if attempt == 3:
                raise
            time.sleep(5 * (attempt + 1))        # the public API is slow, ~25 s/call


def _paginate(path, **params):
    offset, out = 0, []
    while True:
        d = _get(path, limit=1000, offset=offset, **params)
        key = next(k for k in d if k != "page_meta")
        out.extend(d[key])
        offset += 1000
        if offset >= d["page_meta"]["total_count"]:
            return out


def mechanisms(cache_dir):
    """All drug-target mechanism records (7.5k), cached on disk."""
    p = os.path.join(cache_dir, "all_mechanisms.json")
    if not os.path.exists(p):
        json.dump(_paginate("mechanism"), open(p, "w"))
    return json.load(open(p))


def preferred_name(entry):
    """The preferred name from either cache shape.

    The cache has been written two ways: {id: {"name": ..., "type": ...}} by
    this module and {id: name} by foundation/fetch_chembl.py. Both are read
    here so that whichever script filled the cache, the other still works.
    """
    if entry is None:
        return None
    return entry.get("name") if isinstance(entry, dict) else entry


def drug_names(cache_dir):
    p = os.path.join(cache_dir, "drug_names.json")
    if not os.path.exists(p):
        mols = _paginate("molecule", max_phase=4,
                         only="molecule_chembl_id,pref_name,molecule_type")
        json.dump({m["molecule_chembl_id"]: {"name": m.get("pref_name"),
                                             "type": m.get("molecule_type")}
                   for m in mols}, open(p, "w"))
    return json.load(open(p))


def atc_classes(cache_dir):
    """ATC code per drug: what the drug is used FOR, needed for the confounding test."""
    p = os.path.join(cache_dir, "drug_atc.json")
    if not os.path.exists(p):
        mols = _paginate("molecule", max_phase=4,
                         only="molecule_chembl_id,atc_classifications")
        json.dump({m["molecule_chembl_id"]: m.get("atc_classifications") or []
                   for m in mols}, open(p, "w"))
    return json.load(open(p))


def molecule_properties(cache_dir):
    """Physicochemical properties per drug, for the distribution test."""
    p = os.path.join(cache_dir, "drug_props.json")
    if not os.path.exists(p):
        mols = _paginate("molecule", max_phase=4,
                         only="molecule_chembl_id,molecule_properties")
        json.dump({m["molecule_chembl_id"]: m.get("molecule_properties") or {}
                   for m in mols}, open(p, "w"))
    return json.load(open(p))
