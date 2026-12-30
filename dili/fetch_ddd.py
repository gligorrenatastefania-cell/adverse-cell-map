"""Daily dose, from the WHO Collaborating Centre's ATC/DDD index.

Dose is the strongest known chemical risk factor for liver injury and this
project had no source for it. FDA label text gives it unreliably — a regex over
`dosage_and_administration` found a plausible phrase for only 30 % of a sample,
and several of those were per-administration or titration-step doses, not daily
ones. The WHO's **defined daily dose** is a single curated number per ATC code:
"the assumed average maintenance dose per day for a drug used for its main
indication in adults". It is a statistical unit for drug-utilisation studies,
NOT a recommended dose, and must never be presented as one.

One request per 4th-level ATC group returns every child code with its DDD, unit
and route, which is 401 requests instead of 988.
"""
import csv
import json
import os
import re
import time
import urllib.request

INDEX = "https://atcddd.fhi.no/atc_ddd_index/?code={}&showdescription=no"
ROW = re.compile(r"^([A-Z]\d\d[A-Z]{2}\d\d)$")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _cells(html):
    start = html.find("ATC code")
    if start < 0:
        return []
    body = re.sub(r"<[^>]+>", "|", html[start:]).replace("&nbsp;", " ")
    return [c.strip() for c in re.sub(r"\|+", "|", body).split("|")]


def parse(html):
    """{atc code: {ddd, unit, route}} — the first route listed, usually oral."""
    cells = _cells(html)
    out, i = {}, 0
    while i < len(cells):
        if ROW.match(cells[i]):
            code, name = cells[i], cells[i + 1] if i + 1 < len(cells) else ""
            j, entry = i + 2, None
            while j + 2 < len(cells) and not ROW.match(cells[j]):
                value, unit, route = cells[j], cells[j + 1], cells[j + 2]
                try:
                    value = float(value.replace(",", "."))
                except ValueError:
                    j += 1
                    continue
                if unit in ("g", "mg", "mcg", "U", "TU", "MU", "mmol", "ml"):
                    entry = {"ddd": value, "unit": unit, "route": route,
                             "name": name}
                    break
                j += 1
            if entry:
                out[code] = entry
            i += 1
        else:
            i += 1
    return out


def to_mg(entry):
    """A daily dose in milligrams, where the unit is a mass. None otherwise:
    units of activity (U, MU) are not masses and are not converted."""
    factor = {"g": 1000.0, "mg": 1.0, "mcg": 0.001}.get(entry["unit"])
    return entry["ddd"] * factor if factor else None


def fetch(groups, cache_path, pause=1.0):
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}
    todo = [g for g in groups if g not in cache.get("_groups_done", [])]
    done = set(cache.get("_groups_done", []))
    for n, group in enumerate(todo, 1):
        try:
            with urllib.request.urlopen(INDEX.format(group), timeout=120) as r:
                html = r.read().decode("latin-1")
            cache.update(parse(html))
            done.add(group)
        except Exception as e:
            print(f"  {group}: {e}")
        if n % 50 == 0 or n == len(todo):
            cache["_groups_done"] = sorted(done)
            json.dump(cache, open(cache_path, "w"))
            print(f"  {n}/{len(todo)} groups, {len(cache) - 1:,} codes with a DDD")
        time.sleep(pause)
    cache["_groups_done"] = sorted(done)
    json.dump(cache, open(cache_path, "w"))
    return cache


def main(cache_dir, dataset):
    atc = json.load(open(os.path.join(cache_dir, "drug_atc.json")))
    rows = [r for r in csv.DictReader(open(dataset)) if r["label"] not in ("", None)]
    codes = {c for r in rows for c in (atc.get(r["chembl_id"]) or [])}
    groups = sorted({c[:5] for c in codes})
    print(f"{len(rows):,} labelled drugs, {len(codes):,} ATC codes, "
          f"{len(groups):,} groups to fetch")
    ddd = fetch(groups, os.path.join(cache_dir, "who_ddd.json"))

    have, mass = 0, 0
    for r in rows:
        entries = [ddd[c] for c in (atc.get(r["chembl_id"]) or []) if c in ddd]
        if entries:
            have += 1
            if any(to_mg(e) for e in entries):
                mass += 1
    print(f"\n{have:,} of {len(rows):,} labelled drugs have a defined daily dose "
          f"({have / len(rows):.1%}); {mass:,} of those in milligrams "
          f"({mass / len(rows):.1%})")
    return {"labelled_drugs": len(rows), "with_a_ddd": have, "in_mass_units": mass}


if __name__ == "__main__":
    stats = main(os.environ.get("ADVCELL_CACHE", "data"),
                 os.path.join(ROOT, "results", "dili", "dataset.csv"))
    out = os.path.join(ROOT, "results", "dili", "ddd_coverage.json")
    json.dump(stats, open(out, "w"), indent=1)
    print("written to", out)
