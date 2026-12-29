"""v2.2, point 5: audit the drug standardisation instead of trusting 93.7 %.

93.7 % is COVERAGE — the share of drug mentions that got a ChEMBL id. It says
nothing about whether those ids are right. This script does three things:

1. draws a stratified sample for manual checking (most-reported exact matches,
   rarely reported ones, every salt-stripped match, most-reported unmatched
   substances) and writes it with ChEMBL's own preferred name beside the
   reported string, so a wrong id is visible on sight;
2. flags matches automatically where the reported string and the preferred name
   share no word, which is where a wrong id would hide;
3. counts what the new refusal rule changed: a name two molecules claim is now
   refused rather than handed to a third molecule after its salt word is
   stripped.
"""
import csv
import json
import os
import random
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from normalise_drugs import (build_lookup, load_preferred_names,  # noqa: E402
                             match, normalise)

SEED = 20261229
PER_STRATUM = 60


def _words(s):
    return {w for w in normalise(s).split() if len(w) > 3}


def main(parquet_dir, cache):
    synonyms = json.load(open(os.path.join(cache, "chembl_synonyms.json")))
    names = load_preferred_names(os.path.join(cache, "drug_names.json"))
    parents = json.load(open(os.path.join(cache, "chembl_parents.json")))
    lookup, ambiguous = build_lookup(synonyms, parents, names)

    con = duckdb.connect()
    rows = con.execute(f"""
        SELECT ingredient, count(*) AS mentions
        FROM read_parquet('{parquet_dir}/drug_ingredients.parquet')
        GROUP BY 1 ORDER BY mentions DESC""").fetchall()

    graded = []
    for ingredient, mentions in rows:
        chembl_id, how = match(ingredient, lookup, ambiguous)
        preferred = names.get(chembl_id or "", "")
        shares_a_word = bool(_words(ingredient) & _words(preferred)) if preferred else None
        graded.append({"ingredient": ingredient, "mentions": mentions,
                       "chembl_id": chembl_id or "", "match_type": how,
                       "chembl_preferred_name": preferred,
                       "shares_a_word_with_the_preferred_name": shares_a_word})

    counts = {}
    for g in graded:
        counts[g["match_type"]] = counts.get(g["match_type"], 0) + 1
    mention_counts = {}
    for g in graded:
        mention_counts[g["match_type"]] = mention_counts.get(g["match_type"], 0) + g["mentions"]
    total_mentions = sum(mention_counts.values())
    print(f"{'match type':<16} {'substances':>11} {'mentions':>12} {'share':>8}")
    for how, n in sorted(counts.items(), key=lambda kv: -mention_counts[kv[0]]):
        print(f"{how:<16} {n:>11,} {mention_counts[how]:>12,} "
              f"{mention_counts[how] / total_mentions:>7.1%}")

    suspicious = [g for g in graded
                  if g["chembl_id"] and g["shares_a_word_with_the_preferred_name"] is False]
    print(f"\nmatched substances sharing no word with ChEMBL's preferred name: "
          f"{len(suspicious):,} "
          f"({sum(g['mentions'] for g in suspicious):,} mentions)")
    for g in sorted(suspicious, key=lambda g: -g["mentions"])[:15]:
        print(f"  {g['mentions']:>8,}  {g['ingredient'][:38]:38s} -> "
              f"{g['chembl_preferred_name'][:28]} ({g['match_type']})")

    rng = random.Random(SEED)
    matched = [g for g in graded if g["match_type"] == "exact"]
    strata = {
        "exact, most reported": matched[:PER_STRATUM],
        "exact, randomly drawn": rng.sample(matched, min(PER_STRATUM, len(matched))),
        "salt stripped": [g for g in graded if g["match_type"] == "salt_stripped"][:PER_STRATUM],
        "refused as ambiguous": [g for g in graded if g["match_type"] == "ambiguous"][:PER_STRATUM],
        "unmatched, most reported": [g for g in graded
                                     if g["match_type"] == "unmatched"][:PER_STRATUM],
    }
    path = os.path.join(ROOT, "results", "drug_mapping_audit.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["stratum", "ingredient", "mentions", "chembl_id",
                    "chembl_preferred_name", "match_type",
                    "shares_a_word", "verdict_for_a_pharmacist"])
        for stratum, sample in strata.items():
            for g in sample:
                w.writerow([stratum, g["ingredient"], g["mentions"], g["chembl_id"],
                            g["chembl_preferred_name"], g["match_type"],
                            g["shares_a_word_with_the_preferred_name"], ""])
    print(f"\nstratified sample for manual checking written to {path}")

    json.dump({"by_match_type": counts, "mentions_by_match_type": mention_counts,
               "matched_sharing_no_word": len(suspicious),
               "ambiguous_names_in_chembl": len(ambiguous)},
              open(os.path.join(ROOT, "results", "drug_mapping_audit.json"), "w"),
              indent=1)


if __name__ == "__main__":
    main(os.environ.get("FAERS_OUT", "data/faers_parquet"),
         os.environ.get("ADVCELL_CACHE", "data"))
