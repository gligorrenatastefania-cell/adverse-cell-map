"""Reported adverse events per drug, from openFDA (FAERS)."""
import json, os, urllib.error, urllib.parse, urllib.request

# openFDA allows 1000 requests a day without a key: everything is cached.
URL = "https://api.fda.gov/drug/event.json"


def reaction_counts(drug_name, cache_dir):
    """{preferred term: number of reports} for one drug, or {} if none."""
    key = drug_name.lower().replace("/", "_")
    p = os.path.join(cache_dir, key + ".json")
    if os.path.exists(p):
        return json.load(open(p))
    q = urllib.parse.urlencode({
        "search": f'patient.drug.openfda.generic_name:"{drug_name.lower()}"',
        "count": "patient.reaction.reactionmeddrapt.exact", "limit": 200})
    try:
        with urllib.request.urlopen(f"{URL}?{q}", timeout=60) as r:
            d = json.load(r)
        res = {x["term"]: x["count"] for x in d.get("results", [])}
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise
        res = {}                                  # no reports for this drug
    json.dump(res, open(p, "w"))
    return res
