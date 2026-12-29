"""Phase 1, step 1: fetch one FAERS quarterly ASCII release from the FDA.

These are the FDA's own files, not the openFDA copy. They carry what openFDA's
aggregate counts cannot: the case id, the case version, the role each drug played
in the report, the active ingredient, the reported indication, and the list of
cases the FDA has since deleted.
"""
import hashlib
import io
import json
import os
import sys
import time
import urllib.request
import zipfile

URL = "https://fis.fda.gov/content/Exports/faers_ascii_{quarter}.zip"
KEEP = (".txt",)


def _record(root, entry):
    """Append one source to the manifest, so a result can be traced to a file."""
    path = os.path.join(root, "SOURCES.json")
    manifest = json.load(open(path)) if os.path.exists(path) else {}
    manifest[entry["quarter"]] = entry
    json.dump(manifest, open(path, "w"), indent=1, sort_keys=True)


def fetch(quarter, root):
    """Download and unpack one quarter, e.g. "2026Q1". Returns its directory.

    The archive's SHA-256, its size and the date it was fetched go into
    SOURCES.json next to the data: the FDA reissues quarters, so the file name
    alone does not identify what was processed.
    """
    out = os.path.join(root, quarter)
    if os.path.isdir(out) and any(
            f.endswith(".txt") for d in ("ascii", "deleted")
            for f in os.listdir(os.path.join(out, d))
            if os.path.isdir(os.path.join(out, d))):
        return out
    os.makedirs(out, exist_ok=True)
    url = URL.format(quarter=quarter)
    req = urllib.request.Request(url, headers={"User-Agent": "adverse-cell-map"})
    with urllib.request.urlopen(req, timeout=900) as r:
        blob = r.read()
    _record(root, {"quarter": quarter, "url": url, "bytes": len(blob),
                   "sha256": hashlib.sha256(blob).hexdigest(),
                   "fetched_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    with zipfile.ZipFile(io.BytesIO(blob)) as z:
        for name in z.namelist():
            if not name.lower().endswith(KEEP):
                continue                      # the PDFs are documentation, not data
            flat = os.path.basename(name)
            if not flat:
                continue
            folder = "deleted" if flat.upper().startswith("DELETE") else "ascii"
            os.makedirs(os.path.join(out, folder), exist_ok=True)
            with z.open(name) as src, open(os.path.join(out, folder, flat), "wb") as dst:
                dst.write(src.read())
    return out


if __name__ == "__main__":
    root = os.environ.get("FAERS_ROOT", "data/faers")
    for quarter in sys.argv[1:] or ["2026Q1"]:
        d = fetch(quarter, root)
        files = sorted(os.listdir(os.path.join(d, "ascii")))
        print(f"{quarter}: {len(files)} tables in {d}")
