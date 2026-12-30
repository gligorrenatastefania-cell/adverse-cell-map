"""Phase 3: assemble the modelling table, with the feature blocks kept apart.

Four blocks, exactly as the protocol fixes them:

* `chem_`  — RDKit descriptors and the Morgan fingerprint.
* `mol_`   — pharmacology with no expression in it at all: how many targets, of
             which action classes, their STRING degree and Reactome pathway
             counts. This is the block the cellular layer has to beat.
* `cell_`  — expression: the five liver cell types (two sources each) and the
             organ-level columns from Phase 2.
* `faers_` — this project's own hepatic disproportionality, evaluated apart.

Groups for every split and every bootstrap: two drugs share a group if they
share a generic Bemis-Murcko scaffold **or** a target set, taken as connected
components.
"""
import collections
import csv
import json
import os

import duckdb

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CELLS = ["hepatocyte", "kupffer", "stellate", "cholangiocyte",
         "sinusoidal_endothelial"]
CELL_MEASURES = ["cxg_mean", "cxg_fraction", "cxg_rank", "hpa_ncpm"]
ACTIONS = ["agonist", "antagonist", "inhibitor", "other"]
ORGAN_FEATURES = ["hpa_tissue_ntpm_max", "hpa_tissue_share",
                  "hpa_cell_ncpm_max", "cxg_percentile"]
MOLECULAR_FEATURES = ["string_partners", "string_partners_in_organ",
                      "reactome_pathways"]
LABELS = {"most": 1, "less": 1, "none": 0}          # primary, protocol §Labels
STRICT = {"most": 1, "none": 0}                     # sensitivity analysis


def _float(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def groups(pilot_rows, chemistry, drugs):
    """Connected components over 'shares a generic scaffold or a target set'."""
    parent = {r["chembl_id"]: r["chembl_id"] for r in pilot_rows}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb

    by_scaffold, by_targets = collections.defaultdict(list), \
        collections.defaultdict(list)
    for r in pilot_rows:
        cid = r["chembl_id"]
        chem = chemistry.get(cid)
        if chem and chem["scaffold_generic"] not in ("", "ACYCLIC"):
            by_scaffold[chem["scaffold_generic"]].append(cid)
        targets = tuple(sorted({t["gene"] for t in
                                drugs.get(cid, {}).get("targets", [])}))
        if targets:
            by_targets[targets].append(cid)
    for members in list(by_scaffold.values()) + list(by_targets.values()):
        for other in members[1:]:
            union(members[0], other)
    return {cid: find(cid) for cid in parent}


def build(cache_dir, atlas_out, out_path):
    pilot = list(csv.DictReader(
        open(os.path.join(ROOT, "results", "atlas", "hepatic_pilot.csv"))))
    chemistry = {r["chembl_id"]: r for r in csv.DictReader(
        open(os.path.join(ROOT, "results", "dili", "chemistry.csv")))}
    cells = {r["gene"]: r for r in csv.DictReader(
        open(os.path.join(ROOT, "results", "atlas", "liver_cell_features.csv")))}
    drugs = json.load(open(os.path.join(cache_dir, "drug_table.json")))

    con = duckdb.connect()
    hepatic = collections.defaultdict(dict)
    cols = None
    for row in con.execute(f"""
            SELECT * FROM read_parquet('{atlas_out}/drug_organ_features.parquet')
            WHERE organ = 'hepatic'""").fetchall():
        if cols is None:
            cols = [d[0] for d in con.execute(
                f"DESCRIBE SELECT * FROM read_parquet"
                f"('{atlas_out}/drug_organ_features.parquet')").fetchall()]
        rec = dict(zip(cols, row))
        hepatic[rec["chembl_id"]][rec["action_class"]] = rec

    component_of = groups(pilot, chemistry, drugs)
    # The protocol's own contingency: if one connected component holds more
    # than 15 % of the drugs, report it and fall back to the generic scaffold.
    # It does - chaining through shared target sets merges 46 % of the drugs
    # into one component - so the fallback is what the models use, and the
    # component is kept in a column of its own so the choice stays visible.
    sizes = collections.Counter(component_of[r["chembl_id"]] for r in pilot
                                if r["chembl_id"] in chemistry)
    n_chem = sum(1 for r in pilot if r["chembl_id"] in chemistry)
    biggest = max(sizes.values()) / n_chem
    fallback = biggest > 0.15
    print(f"largest connected component: {max(sizes.values()):,} drugs "
          f"({biggest:.1%}) -> "
          f"{'falling back to the generic scaffold' if fallback else 'components kept'}")
    group_of = {r["chembl_id"]: (chemistry[r["chembl_id"]]["scaffold_generic"]
                                 if fallback else component_of[r["chembl_id"]])
                for r in pilot if r["chembl_id"] in chemistry}
    fp_bits = sorted(int(k[3:]) for k in (chemistry[next(iter(chemistry))].keys()
                                          if chemistry else []) if k.startswith("fp_"))
    desc_names = [k for k in (chemistry[next(iter(chemistry))].keys()
                              if chemistry else []) if k.startswith("desc_")]

    header = (["chembl_id", "compound", "split", "group", "component", "label",
               "label_strict", "dilirank_concern", "label_ot_warning"]
              + [f"chem_{n[5:]}" for n in desc_names]
              + [f"chem_fp_{b}" for b in fp_bits]
              + [f"mol_n_targets_{a}" for a in ACTIONS]
              + ["mol_n_targets_total"]
              + [f"mol_{f}_{a}" for a in ACTIONS for f in MOLECULAR_FEATURES]
              + [f"cell_{c}_{m}_{a}" for a in ACTIONS for c in CELLS
                 for m in CELL_MEASURES]
              + [f"cell_organ_{f}_{a}" for a in ACTIONS for f in ORGAN_FEATURES]
              + ["faers_ror", "faers_ror_low", "faers_cases",
                 "faers_screening_positive"])

    written = 0
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in pilot:
            cid = r["chembl_id"]
            chem = chemistry.get(cid)
            if chem is None:
                continue                       # no structure: no chemistry block
            concern = r["label_dilirank_concern"]
            per_action = hepatic.get(cid, {})
            targets = {a: [t["gene"] for t in drugs.get(cid, {}).get("targets", [])
                           if _action(t) == a] for a in ACTIONS}

            cell_values = []
            for a in ACTIONS:
                genes = [cells[g] for g in targets[a] if g in cells]
                for c in CELLS:
                    for m in CELL_MEASURES:
                        vals = [_float(g[f"{c}_{m}"]) for g in genes
                                if g[f"{c}_{m}_observed"] == "True"]
                        vals = [v for v in vals if v is not None]
                        cell_values.append(max(vals) if vals else None)
            organ_values = []
            for a in ACTIONS:
                rec = per_action.get(a)
                for fname in ORGAN_FEATURES:
                    organ_values.append(rec.get(f"{fname}_max") if rec and
                                        rec.get(f"{fname}_observed") else None)
            mol_values = []
            for a in ACTIONS:
                rec = per_action.get(a)
                for fname in MOLECULAR_FEATURES:
                    mol_values.append(rec.get(f"{fname}_max") if rec and
                                      rec.get(f"{fname}_observed") else None)

            w.writerow([cid, r["compound"], r["split"], group_of[cid],
                        component_of[cid],
                        LABELS.get(concern), STRICT.get(concern), concern,
                        r["label_ot_hepatotoxicity_warning"]]
                       + [_float(chem[n]) for n in desc_names]
                       + [int(chem[f"fp_{b}"]) for b in fp_bits]
                       + [len(targets[a]) for a in ACTIONS]
                       + [sum(len(targets[a]) for a in ACTIONS)]
                       + mol_values + cell_values + organ_values
                       + [_float(r["faers_ror"]), _float(r["faers_ror_low"]),
                          _float(r["faers_cases"]),
                          1 if r["faers_screening_positive"] == "True" else
                          (0 if r["faers_screening_positive"] == "False" else None)])
            written += 1
    final = collections.Counter(group_of[r["chembl_id"]] for r in pilot
                                if r["chembl_id"] in chemistry)
    print(f"{written:,} drugs written to {out_path}")
    print(f"{len(final):,} groups; largest holds {max(final.values()):,} drugs "
          f"({max(final.values()) / written:.1%})")
    return {"rows": written, "groups": len(final),
            "largest_group": max(final.values()),
            "largest_group_share": max(final.values()) / written,
            "grouping": "generic scaffold (protocol fallback)" if fallback
                        else "connected components of scaffold or target set",
            "largest_component": max(sizes.values()),
            "largest_component_share": biggest}


def _action(target):
    from build_atlas import action_class            # the Phase 2 mapping, reused
    return action_class(target.get("action"))


if __name__ == "__main__":
    import sys
    sys.path.insert(0, os.path.join(ROOT, "atlas"))
    out = os.path.join(ROOT, "results", "dili")
    os.makedirs(out, exist_ok=True)
    stats = build(os.environ.get("ADVCELL_CACHE", "data"),
                  os.environ.get("ATLAS_OUT", "data/atlas"),
                  os.path.join(out, "dataset.csv"))
    json.dump(stats, open(os.path.join(out, "dataset_stats.json"), "w"), indent=1)
