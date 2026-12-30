"""Phase 2: the hepatic slice and the table the DILIrank pilot will use.

Built first, as asked, because the liver is the one organ with an independent
reference: the FDA's DILIrank, made from drug labels rather than from reports.

What this script does and does NOT do. It assembles features and labels, counts
them, and writes the table. **It trains nothing**, and it does not read the
outcomes of the held-out part: the split is assigned here so that the pilot
cannot be tuned against its own test set later, and only the group counts are
printed.

Three kinds of column, never mixed:

* `feature_*`  — biology: expression, interactions, pathways, per action class;
* `faers_*`    — what reports say, which is evidence of a different kind and is
                 an INPUT to be ablated, never a label;
* `label_*`    — DILIrank and the Open Targets warnings.
"""
import collections
import csv
import json
import os
import random
import sys

import duckdb

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "foundation"))
sys.path.insert(0, os.path.join(ROOT, "src"))
import dilirank                                            # noqa: E402
from normalise_drugs import (build_lookup, load_preferred_names,  # noqa: E402
                            match)
from organ_tissues import OT_TOXICITY_CLASS                # noqa: E402

ORGAN = "hepatic"
HOLDOUT_SHARE = 0.25
SEED = 20261230
NUMERIC = ["hpa_tissue_ntpm_max", "hpa_tissue_share", "hpa_cell_ncpm_max",
           "cxg_percentile", "string_partners", "string_partners_in_organ",
           "reactome_pathways"]
ACTION_CLASSES = ["agonist", "antagonist", "inhibitor", "other"]


def chembl_lookup(cache):
    synonyms = json.load(open(os.path.join(cache, "chembl_synonyms.json")))
    parents = json.load(open(os.path.join(cache, "chembl_parents.json")))
    names = load_preferred_names(os.path.join(cache, "drug_names.json"))
    return build_lookup(synonyms, parents, names)


def main(raw, cache, atlas_out, faers_out, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    con = duckdb.connect()
    lookup, ambiguous = chembl_lookup(cache)

    rows = dilirank.read(os.path.join(raw, "dilirank.xlsx"))
    matched, unmatched = {}, []
    for r in rows:
        cid, how = match(r["compound"], lookup, ambiguous)
        if cid:
            # a drug can appear twice (salt and base); the stronger concern wins
            order = {"most": 3, "less": 2, "ambiguous": 1, "none": 0}
            keep = matched.get(cid)
            if keep is None or order[r["concern"]] > order[keep["concern"]]:
                matched[cid] = r
        else:
            unmatched.append((r["compound"], how))
    print(f"DILIrank: {len(rows):,} drugs, {len(matched):,} matched to ChEMBL, "
          f"{len(unmatched):,} not matched")

    # features: the hepatic rows of the matrix, one column per action class
    con.execute(f"""CREATE OR REPLACE TEMP TABLE feat AS
        SELECT * FROM read_parquet('{atlas_out}/drug_organ_features.parquet')
        WHERE organ = '{ORGAN}'""")
    feat = collections.defaultdict(dict)
    cols = [d[0] for d in con.execute("DESCRIBE SELECT * FROM feat").fetchall()]
    for row in con.execute("SELECT * FROM feat").fetchall():
        rec = dict(zip(cols, row))
        feat[rec["chembl_id"]][rec["action_class"]] = rec

    # Open Targets warnings for this organ, an independent label source
    warn = set()
    for chembl_ids, toxicity in con.execute(f"""
            SELECT chemblIds, toxicityClass
            FROM read_parquet('{raw}/ot/drug_warning.parquet')""").fetchall():
        if OT_TOXICITY_CLASS.get((toxicity or "").lower()) != ORGAN:
            continue
        for cid in (chembl_ids or []):
            warn.add(cid)

    # what FAERS says, kept as an input of its own kind
    faers = {}
    signals = os.path.join(faers_out, "signals", "drug_organ_suspect.parquet")
    if os.path.exists(signals):
        for cid, ror, low, positive, a in con.execute(f"""
                SELECT chembl_id, ror, ror_low, is_screening_signal, a
                FROM read_parquet('{signals}') WHERE key = '{ORGAN}'""").fetchall():
            faers[cid] = {"ror": ror, "ror_low": low, "cases": a,
                          "screening_positive": positive}

    # the held-out split: by target set, so a drug cannot be predicted from a
    # sibling that shares its targets. Assigned now, never read back here.
    drugs = json.load(open(os.path.join(cache, "drug_table.json")))
    groups = {}
    for cid, v in drugs.items():
        groups[cid] = tuple(sorted({t["gene"] for t in v["targets"]}))
    # a drug whose targets we do not know gets a group of its own: defaulting
    # them all to one group would quietly keep every such drug on one side of
    # the split
    for cid in matched:
        groups.setdefault(cid, (f"no_targets:{cid}",))
    rng = random.Random(SEED)
    distinct = sorted({g for cid, g in groups.items() if cid in matched})
    rng.shuffle(distinct)
    held = set(distinct[:int(round(HOLDOUT_SHARE * len(distinct)))])

    path = os.path.join(out_dir, "hepatic_pilot.csv")
    header = (["chembl_id", "compound", "split", "target_set_size",
               "n_targets_total"]
              + [f"feature_{c}_{a}" for a in ACTION_CLASSES for c in NUMERIC]
              + [f"feature_{c}_{a}_observed" for a in ACTION_CLASSES for c in NUMERIC]
              + ["faers_ror", "faers_ror_low", "faers_cases",
                 "faers_screening_positive", "faers_observed",
                 "label_dilirank_concern", "label_dilirank_severity",
                 "label_ot_hepatotoxicity_warning"])
    written = 0
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for cid, r in sorted(matched.items()):
            per_action = feat.get(cid, {})
            if not per_action and cid not in faers:
                continue            # nothing known about this drug at all
            values, observed = [], []
            for action in ACTION_CLASSES:
                rec = per_action.get(action)
                for c in NUMERIC:
                    values.append(rec.get(f"{c}_max") if rec else None)
                    observed.append(bool(rec and rec.get(f"{c}_observed")))
            fa = faers.get(cid)
            w.writerow([cid, r["compound"],
                        "held_out" if groups[cid] in held else "development",
                        len(groups.get(cid, ())),
                        sum(rec.get("n_targets", 0) for rec in per_action.values())]
                       + values + observed
                       + [fa["ror"] if fa else None,
                          fa["ror_low"] if fa else None,
                          fa["cases"] if fa else None,
                          fa["screening_positive"] if fa else None,
                          fa is not None,
                          r["concern"], r["severity_class"],
                          cid in warn])
            written += 1

    concerns = collections.Counter(r["concern"] for cid, r in matched.items())
    stats = {"dilirank_rows": len(rows), "matched_to_chembl": len(matched),
             "rows_written": written, "concern_counts": dict(concerns),
             "with_open_targets_warning": sum(1 for cid in matched if cid in warn),
             "with_a_faers_hepatic_signal": sum(1 for cid in matched if cid in faers),
             "held_out_target_sets": len(held),
             "note": ("ambiguous DILIrank drugs are NOT negatives; the held-out "
                      "split is assigned by target set and its outcomes were "
                      "not read")}
    json.dump(stats, open(os.path.join(out_dir, "hepatic_pilot_stats.json"), "w"),
              indent=1)

    print(f"\nrows written: {written:,} -> {path}")
    for concern, n in concerns.most_common():
        print(f"  {concern:10s} {n:>5,}")
    print(f"\nwith an Open Targets hepatotoxicity warning: "
          f"{stats['with_open_targets_warning']:,}")
    print(f"with a FAERS hepatic signal row: {stats['with_a_faers_hepatic_signal']:,}")
    print(f"held-out target sets: {len(held):,} of {len(distinct):,}")
    return stats


if __name__ == "__main__":
    main(os.environ.get("ATLAS_RAW", "data/atlas_raw"),
         os.environ.get("ADVCELL_CACHE", "data"),
         os.environ.get("ATLAS_OUT", "data/atlas"),
         os.environ.get("FAERS_OUT", "data/faers_parquet"),
         os.path.join(ROOT, "results", "atlas"))
