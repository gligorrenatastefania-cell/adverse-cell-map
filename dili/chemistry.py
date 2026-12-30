"""Phase 3, step A2: molecular descriptors and fingerprints with RDKit.

Three blocks, kept apart so the ablation can switch them on and off:

* `desc_*`  — 20 interpretable descriptors (size, lipophilicity, polarity,
  rings, charge). Lipophilicity and dose are the two best known chemical risk
  factors for liver injury; dose is not in any public source we have, and its
  absence is a stated limitation, not an imputed column.
* `fp_*`    — a 1024-bit Morgan fingerprint, radius 2. Structure as such.
* `scaffold` — the Bemis-Murcko scaffold, used to group chemically related
  drugs so that no split puts two members of a family on both sides.

A molecule RDKit cannot parse is dropped and counted, never silently skipped.
"""
import csv
import json
import os
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
N_BITS = 1024
RADIUS = 2

DESCRIPTORS = {
    "mol_weight": Descriptors.MolWt,
    "logp": Crippen.MolLogP,
    "tpsa": rdMolDescriptors.CalcTPSA,
    "hbd": rdMolDescriptors.CalcNumHBD,
    "hba": rdMolDescriptors.CalcNumHBA,
    "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds,
    "rings": rdMolDescriptors.CalcNumRings,
    "aromatic_rings": rdMolDescriptors.CalcNumAromaticRings,
    "heteroatoms": rdMolDescriptors.CalcNumHeteroatoms,
    "heavy_atoms": lambda m: m.GetNumHeavyAtoms(),
    "fraction_csp3": rdMolDescriptors.CalcFractionCSP3,
    "formal_charge": Chem.GetFormalCharge,
    "stereocentres": lambda m: len(Chem.FindMolChiralCenters(
        m, includeUnassigned=True, useLegacyImplementation=False)),
    "molar_refractivity": Crippen.MolMR,
    "bridgehead_atoms": rdMolDescriptors.CalcNumBridgeheadAtoms,
    "spiro_atoms": rdMolDescriptors.CalcNumSpiroAtoms,
    "amide_bonds": rdMolDescriptors.CalcNumAmideBonds,
    "heavy_atom_mol_weight": Descriptors.HeavyAtomMolWt,
    "valence_electrons": Descriptors.NumValenceElectrons,
    "qed": None,          # filled from ChEMBL's own property block when present
}


def featurise(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    row = {}
    for name, fn in DESCRIPTORS.items():
        if fn is None:
            continue
        try:
            row[f"desc_{name}"] = float(fn(mol))
        except Exception:
            row[f"desc_{name}"] = None
    fp = AllChem.GetMorganFingerprintAsBitVect(mol, RADIUS, nBits=N_BITS)
    for i, bit in enumerate(fp):
        row[f"fp_{i}"] = int(bit)
    try:
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:
        scaffold = ""
    row["scaffold"] = scaffold or "ACYCLIC"
    # the generic scaffold ignores atom identity, so related rings group together
    try:
        generic = Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(
            MurckoScaffold.GetScaffoldForMol(mol)))
    except Exception:
        generic = ""
    row["scaffold_generic"] = generic or "ACYCLIC"
    return row


def main(cache_dir, pilot, out_path):
    structures = json.load(open(os.path.join(cache_dir, "structures.json")))
    pilot_rows = list(csv.DictReader(open(pilot)))
    written, no_smiles, unparsable = 0, [], []
    header = None
    with open(out_path, "w", newline="") as f:
        w = None
        for r in pilot_rows:
            cid = r["chembl_id"]
            smiles = (structures.get(cid) or {}).get("smiles")
            if not smiles:
                no_smiles.append(cid)
                continue
            row = featurise(smiles)
            if row is None:
                unparsable.append(cid)
                continue
            row = {"chembl_id": cid, "smiles": smiles, **row}
            qed = (structures[cid].get("properties") or {}).get("qed_weighted")
            row["desc_qed"] = float(qed) if qed not in (None, "") else None
            if w is None:
                header = list(row.keys())
                w = csv.DictWriter(f, fieldnames=header)
                w.writeheader()
            w.writerow(row)
            written += 1
    print(f"{written:,} drugs featurised -> {out_path}")
    print(f"{len(no_smiles):,} without a SMILES in ChEMBL, "
          f"{len(unparsable):,} RDKit could not parse")
    if unparsable:
        print("  unparsable:", ", ".join(unparsable[:10]))
    return {"featurised": written, "no_smiles": len(no_smiles),
            "unparsable": len(unparsable), "bits": N_BITS, "radius": RADIUS,
            "descriptors": sum(1 for v in DESCRIPTORS.values() if v) + 1}


if __name__ == "__main__":
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    out = os.path.join(root, "results", "dili")
    os.makedirs(out, exist_ok=True)
    stats = main(os.environ.get("ADVCELL_CACHE", "data"),
                 os.path.join(root, "results", "atlas", "hepatic_pilot.csv"),
                 os.path.join(out, "chemistry.csv"))
    json.dump(stats, open(os.path.join(out, "chemistry_stats.json"), "w"), indent=1)
