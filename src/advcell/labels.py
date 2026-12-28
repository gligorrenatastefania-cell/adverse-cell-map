"""Official label text per drug, from openFDA.

A label is the regulator's attribution: what the drug is held to cause, rather
than what a patient happened to report while taking it. It is the natural second
ground truth to grade against.
"""
import json, os, urllib.error, urllib.parse, urllib.request

URL = "https://api.fda.gov/drug/label.json"
SECTIONS = ("adverse_reactions", "warnings_and_cautions")


def label_text(drug_name, chembl_id, cache_dir):
    p = os.path.join(cache_dir, chembl_id + ".json")
    if os.path.exists(p):
        return json.load(open(p))["text"]
    q = urllib.parse.urlencode({
        "search": f'openfda.generic_name:"{drug_name.lower()}"', "limit": 1})
    try:
        with urllib.request.urlopen(f"{URL}?{q}", timeout=60) as r:
            res = json.load(r).get("results", [{}])[0]
        text = " ".join(" ".join(res.get(s) or []) for s in SECTIONS)[:200000]
    except urllib.error.HTTPError as e:
        if e.code != 404:
            raise
        text = ""
    json.dump({"text": text}, open(p, "w"))
    return text
