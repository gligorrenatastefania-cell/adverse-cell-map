"""Phase 1, step 1: fetch one FAERS quarterly ASCII release from the FDA.

These are the FDA's own files, not the openFDA copy. They carry what openFDA's
aggregate counts cannot: the case id, the case version, the role each drug played
in the report, the active ingredient, the reported indication, and the list of
cases the FDA has since deleted.
"""
import io
import os
import sys
import urllib.request
import zipfile

URL = "https://fis.fda.gov/content/Exports/faers_ascii_{quarter}.zip"
KEEP = (".txt",)


def fetch(quarter, root):
    """Download and unpack one quarter, e.g. "2026Q1". Returns its directory."""
    out = os.path.join(root, quarter)
    if os.path.isdir(out) and any(f.endswith(".txt") for f in os.listdir(out)):
        return out
    os.makedirs(out, exist_ok=True)
    url = URL.format(quarter=quarter)
    req = urllib.request.Request(url, headers={"User-Agent": "adverse-cell-map"})
    with urllib.request.urlopen(req, timeout=900) as r:
        blob = r.read()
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
