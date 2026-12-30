"""Phase 2: the pinned source registry.

Every source used by the biological atlas is named here with its version, the
exact URL it came from and the SHA-256 of the file that was downloaded. A
feature whose source is not in this registry does not go into the matrix.

Open Targets and the Human Protein Atlas both publish dated releases and change
their contents between them; Reactome and STRING publish a "current" file whose
content moves, so for those the hash and the date of retrieval ARE the version.
"""
import hashlib
import json
import os
import time
import urllib.request

OT_RELEASE = "26.12"
STRING_VERSION = "v12.0"

SOURCES = {
    "hpa_tissue": {
        "description": "Human Protein Atlas, consensus RNA expression per tissue (nTPM)",
        "url": "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip",
        "file": "rna_tissue_consensus.tsv.zip",
        "version": "HPA release as published on the download page",
    },
    "hpa_single_cell": {
        "description": "Human Protein Atlas, RNA expression per single cell type (nCPM)",
        "url": "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip",
        "file": "rna_single_cell_type.tsv.zip",
        "version": "HPA release as published on the download page",
    },
    "hpa_main": {
        "description": "Human Protein Atlas, one row per gene: specificity, protein class, evidence",
        "url": "https://www.proteinatlas.org/download/proteinatlas.tsv.zip",
        "file": "proteinatlas.tsv.zip",
        "version": "HPA release as published on the download page",
    },
    "ot_target_safety": {
        "description": "Open Targets, curated target safety liabilities, with the organ affected",
        "url": f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{OT_RELEASE}/output/target_safety_event/00000000.parquet",
        "file": "ot/target_safety_event.parquet",
        "version": f"Open Targets Platform {OT_RELEASE}",
    },
    "ot_drug_warning": {
        "description": "Open Targets, black-box warnings and withdrawals by toxicity class",
        "url": f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{OT_RELEASE}/output/drug_warning/00000000.parquet",
        "file": "ot/drug_warning.parquet",
        "version": f"Open Targets Platform {OT_RELEASE}",
    },
    "ot_mechanism": {
        "description": "Open Targets, drug mechanism of action with the action type",
        "url": f"https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/{OT_RELEASE}/output/drug_mechanism_of_action/00000000.parquet",
        "file": "ot/drug_mechanism_of_action.parquet",
        "version": f"Open Targets Platform {OT_RELEASE}",
    },
    "reactome": {
        "description": "Reactome, UniProt to pathway at all levels",
        "url": "https://reactome.org/download/current/UniProt2Reactome_All_Levels.txt",
        "file": "UniProt2Reactome_All_Levels.txt",
        "version": "Reactome current release at the date of retrieval",
    },
    "string": {
        "description": "STRING, human protein-protein links with confidence scores",
        "url": f"https://stringdb-downloads.org/download/protein.links.{STRING_VERSION}/9606.protein.links.{STRING_VERSION}.txt.gz",
        "file": f"9606.protein.links.{STRING_VERSION}.txt.gz",
        "version": f"STRING {STRING_VERSION}",
    },
    "string_info": {
        "description": "STRING, protein id to gene symbol",
        "url": f"https://stringdb-downloads.org/download/protein.info.{STRING_VERSION}/9606.protein.info.{STRING_VERSION}.txt.gz",
        "file": f"9606.protein.info.{STRING_VERSION}.txt.gz",
        "version": f"STRING {STRING_VERSION}",
    },
    "dilirank": {
        "description": "FDA DILIrank, drug-induced liver injury concern classes",
        "url": "https://www.fda.gov/media/113052/download?attachment",
        "file": "dilirank.xlsx",
        "version": "DILIrank as published by the FDA LTKB (version 2 sheet)",
    },
}


def _sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                return h.hexdigest()
            h.update(b)


def fetch(name, root, force=False):
    """Download one source if it is not already there, and record what it was."""
    spec = SOURCES[name]
    path = os.path.join(root, spec["file"])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    if force or not os.path.exists(path):
        req = urllib.request.Request(spec["url"],
                                     headers={"User-Agent": "adverse-cell-map"})
        with urllib.request.urlopen(req, timeout=900) as r, open(path, "wb") as out:
            while True:
                b = r.read(1 << 20)
                if not b:
                    break
                out.write(b)
    return path


def manifest(root, names=None):
    """Hash whatever has been downloaded and write atlas/SOURCES.json."""
    out = {}
    for name in (names or SOURCES):
        path = os.path.join(root, SOURCES[name]["file"])
        if not os.path.exists(path):
            continue
        out[name] = dict(SOURCES[name])
        out[name]["bytes"] = os.path.getsize(path)
        out[name]["sha256"] = _sha256(path)
        out[name]["retrieved_utc"] = time.strftime(
            "%Y-%m-%dT%H:%M:%SZ", time.gmtime(os.path.getmtime(path)))
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "SOURCES.json"), "w"),
              indent=1, sort_keys=True)
    return out


if __name__ == "__main__":
    root = os.environ.get("ATLAS_RAW", "data/atlas_raw")
    for name in SOURCES:
        print(f"fetching {name} ...", flush=True)
        fetch(name, root)
    got = manifest(root)
    print(f"\n{len(got)} sources recorded")
    for name, spec in sorted(got.items()):
        print(f"  {name:20s} {spec['bytes']:>12,} bytes  {spec['sha256'][:16]}...")
