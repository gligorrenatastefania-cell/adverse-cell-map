"""Phase 2: the FDA's DILIrank, read from the published spreadsheet.

DILIrank is the independent reference for the liver pilot: it is built from
drug labels by FDA reviewers, not from reports, so it does not share FAERS's
biases. Four classes, and the fourth is the one that must not be misused:

    vMost-DILI-concern / vLess-DILI-concern / vNo-DILI-concern  -> usable
    Ambiguous-DILI-concern                                      -> NOT a negative

The ambiguous class is drugs whose causality could not be determined. Treating
them as negatives would train a model to call unknown cases safe, so they are
carried through with their own label and excluded from any positive/negative
split.
"""
import os
import re
import xml.etree.ElementTree as ET
import zipfile

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
CONCERN = {
    "vmost-dili-concern": "most",
    "vless-dili-concern": "less",
    "vno-dili-concern": "none",
    "ambiguous-dili-concern": "ambiguous",
}


def _cells(sheet_xml, shared):
    """Rows as {column letter: value}, so sparse cells cannot shift a column."""
    root = ET.fromstring(sheet_xml)
    for row in root.iter(NS + "row"):
        out = {}
        for c in row.iter(NS + "c"):
            ref = c.get("r") or ""
            col = re.match(r"[A-Z]+", ref)
            v = c.find(NS + "v")
            if v is None or col is None:
                continue
            text = shared[int(v.text)] if c.get("t") == "s" else v.text
            out[col.group(0)] = (text or "").strip()
        if out:
            yield out


def read(path, sheet="version 2"):
    """Returns [{compound, severity_class, label_section, concern}], one per drug."""
    z = zipfile.ZipFile(path)
    shared = []
    if "xl/sharedStrings.xml" in z.namelist():
        # one entry per <si>, joining its <t> parts: a rich-text string holds
        # several <t> elements, and counting those shifts every index after it
        for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(NS + "si"):
            shared.append("".join(t.text or "" for t in si.iter(NS + "t")))
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    names = [s.get("name") for s in wb.iter(NS + "sheet")]
    index = names.index(sheet) + 1
    rows = list(_cells(z.read(f"xl/worksheets/sheet{index}.xml"), shared))
    # the sheet starts with a stray cell above the header in the published file
    head_i = next(i for i, r in enumerate(rows)
                  if any(v.lower() == "compoundname" for v in r.values()))
    header = {v.lower(): k for k, v in rows[head_i].items()}
    col = {name: header.get(name) for name in
           ("compoundname", "severityclass", "labelsection", "comment")}
    concern_col = next((k for v, k in header.items() if "dili-concern" in v), None)
    out = []
    for row in rows[head_i + 1:]:
        compound = row.get(col["compoundname"] or "", "")
        if not compound:
            continue
        raw = (row.get(concern_col or "", "") or "").lower()
        out.append({
            "compound": compound.upper(),
            "severity_class": row.get(col["severityclass"] or "", ""),
            "label_section": row.get(col["labelsection"] or "", ""),
            "concern": CONCERN.get(raw, raw or "unknown"),
            "revision": (row.get(col["comment"] or "", "") or "").lower(),
        })
    return out


if __name__ == "__main__":
    import collections
    path = os.path.join(os.environ.get("ATLAS_RAW", "data/atlas_raw"), "dilirank.xlsx")
    rows = read(path)
    print(f"{len(rows):,} drugs in DILIrank")
    for concern, n in collections.Counter(r["concern"] for r in rows).most_common():
        print(f"  {concern:12s} {n:>6,}")
