"""Phase 3, step A1: molecular structures from ChEMBL.

PubChem's REST endpoint has answered 503 on every attempt since Phase 2, so
ChEMBL is the structure source. Asked in batches of 50 through the `__in`
filter: one request per batch takes about a minute whatever its size, so
fetching one molecule at a time would have taken nine hours.

Cached in `structures.json`; nothing is refetched.
"""
import json
import os
import sys
import time
import urllib.error
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
FIELDS = "molecule_chembl_id,molecule_structures,molecule_properties"
CHUNK = 10   # 20 or more makes the ChEMBL gateway time out


def _get(url, attempts=4):
    for i in range(attempts):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return json.load(r)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as e:
            if i == attempts - 1:
                raise
            print(f"    retry {i + 1}: {e}")
            time.sleep(20 * (i + 1))


def fetch(ids, cache_path):
    cache = {}
    if os.path.exists(cache_path):
        cache = json.load(open(cache_path))
    todo = [i for i in ids if i not in cache]
    print(f"{len(ids):,} requested, {len(ids) - len(todo):,} cached, "
          f"{len(todo):,} to fetch in {len(todo) // CHUNK + 1} batches")
    for start in range(0, len(todo), CHUNK):
        batch = todo[start:start + CHUNK]
        url = (f"{BASE}?molecule_chembl_id__in={','.join(batch)}"
               f"&limit={CHUNK}&only={FIELDS}")
        data = _get(url)
        for m in data.get("molecules", []):
            structures = m.get("molecule_structures") or {}
            cache[m["molecule_chembl_id"]] = {
                "smiles": structures.get("canonical_smiles"),
                "inchi_key": structures.get("standard_inchi_key"),
                "properties": m.get("molecule_properties") or {},
            }
        for cid in batch:                      # a molecule ChEMBL does not know
            cache.setdefault(cid, {"smiles": None, "inchi_key": None,
                                   "properties": {}})
        json.dump(cache, open(cache_path, "w"))
        got = sum(1 for cid in batch if cache[cid]["smiles"])
        print(f"  {start + len(batch):>5,}/{len(todo):,}  {got}/{len(batch)} "
              f"with a structure")
    return cache


if __name__ == "__main__":
    cache_dir = os.environ.get("ADVCELL_CACHE", "data")
    import csv
    path = sys.argv[1] if len(sys.argv) > 1 else \
        os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     "results", "atlas", "hepatic_pilot.csv")
    ids = [r["chembl_id"] for r in csv.DictReader(open(path))]
    cache = fetch(ids, os.path.join(cache_dir, "structures.json"))
    have = sum(1 for cid in ids if cache[cid]["smiles"])
    print(f"\n{have:,} of {len(ids):,} drugs have a canonical SMILES "
          f"({have / len(ids):.1%})")
