"""Phase 3, step A3: why 366 of the pilot drugs have no biological target.

A drug with no human protein target can have no cellular features at all, so
these drugs would quietly weaken any comparison between a chemical and a
cellular model. They are examined here rather than dropped, because *why* a
target is missing decides what the missing value means:

* a target in another organism (an antibacterial, an antifungal, an antiviral)
  has no human cellular route — a biological fact, not a gap in the data;
* no mechanism record at all is a gap in the annotation;
* a mechanism with no protein target (a diagnostic agent, an osmotic laxative,
  a chelator) is a drug that does not act through a protein.

Writes `results/dili/untargeted_drugs.csv` and a summary JSON.
"""
import collections
import csv
import json
import os
import time
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def target_organism(target_id, cache, attempts=4):
    """ChEMBL target organism, cached. The endpoint answers 504 often enough
    that a single failed call would otherwise be cached as 'organism unknown'
    and quietly become a wrong reason in the table, so failures are retried and
    never cached."""
    if target_id in cache:
        return cache[target_id]
    for i in range(attempts):
        try:
            with urllib.request.urlopen(
                    f"https://www.ebi.ac.uk/chembl/api/data/target/{target_id}"
                    ".json", timeout=300) as r:
                d = json.load(r)
            cache[target_id] = {"organism": d.get("organism"),
                                "type": d.get("target_type"),
                                "name": d.get("pref_name")}
            return cache[target_id]
        except Exception as e:                   # 504 is routine here
            if i == attempts - 1:
                print(f"    {target_id}: gave up after {attempts} tries ({e})")
                return {"organism": None, "type": None, "name": None,
                        "unresolved": True}
            time.sleep(15 * (i + 1))


def main(cache_dir, pilot, out_dir, resolve_targets=True):
    os.makedirs(out_dir, exist_ok=True)
    drugs = json.load(open(os.path.join(cache_dir, "drug_table.json")))
    mech = json.load(open(os.path.join(cache_dir, "all_mechanisms.json")))
    by_id = collections.defaultdict(list)
    for m in mech:
        by_id[m.get("molecule_chembl_id")].append(m)

    organism_cache_path = os.path.join(cache_dir, "target_organisms.json")
    organisms = json.load(open(organism_cache_path)) \
        if os.path.exists(organism_cache_path) else {}

    rows = list(csv.DictReader(open(pilot)))
    out, reasons = [], collections.Counter()
    for r in rows:
        cid = r["chembl_id"]
        if cid in drugs and drugs[cid]["targets"]:
            continue
        recs = by_id.get(cid, [])
        targets = [rec.get("target_chembl_id") for rec in recs
                   if rec.get("target_chembl_id")]
        if not recs:
            reason, detail = "no mechanism record in ChEMBL", ""
        elif not targets:
            reason = "a mechanism with no protein target"
            detail = "; ".join(sorted({rec.get("mechanism_of_action") or ""
                                       for rec in recs}))
        else:
            info = (target_organism(targets[0], organisms) if resolve_targets
                    else {"organism": None, "name": None, "type": None})
            organism = info.get("organism")
            if organism and organism != "Homo sapiens":
                reason = "the target is not human"
            elif info.get("type") in ("PROTEIN FAMILY", "PROTEIN COMPLEX",
                                      "PROTEIN-PROTEIN INTERACTION"):
                reason = "the target is a family, not one gene"
            elif info.get("unresolved"):
                reason = "the target could not be checked (ChEMBL unavailable)"
            else:
                reason = "the target did not map to a gene"
            detail = f"{targets[0]} {info.get('name') or ''} " \
                     f"({organism or 'organism unknown'})".strip()
        reasons[reason] += 1
        out.append({"chembl_id": cid, "compound": r["compound"],
                    "dilirank_concern": r["label_dilirank_concern"],
                    "reason": reason, "detail": detail,
                    "mechanism_records": len(recs)})

    json.dump(organisms, open(organism_cache_path, "w"))
    path = os.path.join(out_dir, "untargeted_drugs.csv")
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
        w.writeheader()
        w.writerows(out)

    concerns = collections.Counter(r["dilirank_concern"] for r in out)
    stats = {"pilot_drugs": len(rows), "without_a_target": len(out),
             "reasons": dict(reasons), "dilirank_concern": dict(concerns),
             "note": ("a drug with no human protein target has no cellular "
                      "features; these are reported apart and never counted as "
                      "a cellular model's failure")}
    json.dump(stats, open(os.path.join(out_dir, "untargeted_drugs.json"), "w"),
              indent=1)
    print(f"{len(out):,} of {len(rows):,} pilot drugs have no biological target")
    for reason, n in reasons.most_common():
        print(f"  {n:>5,}  {reason}")
    print("\nDILIrank label of those drugs:")
    for k, n in concerns.most_common():
        print(f"  {k:10s} {n:>5,}")
    return stats


if __name__ == "__main__":
    main(os.environ.get("ADVCELL_CACHE", "data"),
         os.path.join(ROOT, "results", "atlas", "hepatic_pilot.csv"),
         os.path.join(ROOT, "results", "dili"))
