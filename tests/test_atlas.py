"""Regression tests for Phase 2 and for the v2.3 corrections.

Each test here stands for a fault that was actually made and found, or for a
rule that must not be allowed to drift: missing is not zero, ambiguous is not
negative, and an action class is never pooled with another.
"""
import os
import sys
import zipfile

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "atlas"))
sys.path.insert(0, os.path.join(ROOT, "foundation"))

import build_atlas                                          # noqa: E402
import dilirank                                             # noqa: E402
import organ_tissues                                        # noqa: E402
from event_mapping import event_nature, is_adverse_organ_event, classify  # noqa: E402


def _xlsx(path, rows):
    """A minimal workbook, with one rich-text shared string on purpose."""
    strings = []
    index = {}
    for row in rows:
        for v in row:
            if v not in index:
                index[v] = len(strings)
                strings.append(v)
    si = []
    for i, s in enumerate(strings):
        if i == 0:
            # rich text: two <t> elements inside one <si>. Counting <t> instead
            # of <si> shifted every later index and gave the wrong columns.
            si.append(f"<si><r><t>{s[:1]}</t></r><r><t>{s[1:]}</t></r></si>")
        else:
            si.append(f"<si><t>{s}</t></si>")
    sheet = []
    for r, row in enumerate(rows, start=1):
        cells = "".join(
            f'<c r="{chr(65 + c)}{r}" t="s"><v>{index[v]}</v></c>'
            for c, v in enumerate(row))
        sheet.append(f'<row r="{r}">{cells}</row>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/sharedStrings.xml",
                   '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/'
                   '2006/main">' + "".join(si) + "</sst>")
        z.writestr("xl/workbook.xml",
                   '<workbook xmlns="http://schemas.openxmlformats.org/'
                   'spreadsheetml/2006/main"><sheets>'
                   '<sheet name="version 2" sheetId="1"/>'
                   '<sheet name="version 1" sheetId="2"/></sheets></workbook>')
        z.writestr("xl/worksheets/sheet1.xml",
                   '<worksheet xmlns="http://schemas.openxmlformats.org/'
                   'spreadsheetml/2006/main"><sheetData>'
                   + "".join(sheet) + "</sheetData></worksheet>")


@pytest.fixture
def book(tmp_path):
    path = tmp_path / "dilirank.xlsx"
    _xlsx(path, [
        ["Drug Induced Liver Injury Rank (DILIrank) Dataset Ver 2.0 | FDA"],
        ["LTKBID", "CompoundName", "SeverityClass", "LabelSection",
         "vDILI-Concern", "Comment"],
        ["LT1", "Abacavir sulfate", "8", "Warnings", "vMost-DILI-concern", "Unchanged"],
        ["LT2", "Abaloparatide", "0", "No match", "vNo-DILI-concern", "New"],
        ["LT3", "Amineptine", "3", "Box", "Ambiguous-DILI-concern", "New"],
    ])
    return str(path)


def test_rich_text_shared_string_does_not_shift_the_columns(book):
    """The first bug: the header read 'Zolpidem tartrate' where the concern
    column should be, because a rich-text string counted as two entries."""
    rows = dilirank.read(book)
    assert [r["compound"] for r in rows] == ["ABACAVIR SULFATE", "ABALOPARATIDE",
                                             "AMINEPTINE"]
    assert rows[0]["severity_class"] == "8"


def test_the_title_row_above_the_header_is_skipped(book):
    assert len(dilirank.read(book)) == 3


def test_the_concern_column_is_read_not_the_comment_column(book):
    """Reading 'Comment' instead gave unchanged/new/revised as the label."""
    assert [r["concern"] for r in dilirank.read(book)] == ["most", "none",
                                                           "ambiguous"]
    assert dilirank.read(book)[1]["revision"] == "new"


def test_ambiguous_drugs_are_their_own_class_never_a_negative(book):
    """Her rule: the 354 undetermined-causality drugs are not negatives."""
    concerns = {r["compound"]: r["concern"] for r in dilirank.read(book)}
    assert concerns["AMINEPTINE"] == "ambiguous"
    assert concerns["AMINEPTINE"] != "none"


# --- v2.3: the nature of an event, separate from the organ it names ---------

@pytest.mark.parametrize("term,nature", [
    ("HEPATIC FAILURE", "adverse_event"),
    ("LIVER TRANSPLANT", "procedure"),
    ("LIVER FUNCTION TEST NORMAL", "normal_finding"),
    ("LIVER FUNCTION TEST", "investigation"),
    ("LIVER FUNCTION TEST ABNORMAL", "adverse_event"),
    ("BLOOD PRESSURE MEASUREMENT", "investigation"),
])
def test_event_nature(term, nature):
    assert event_nature(term) == nature


def test_a_procedure_on_an_organ_is_not_an_adverse_event_of_that_organ():
    """Point 4 of her audit: a liver transplant names the liver but is not a
    reaction of the liver."""
    assert classify("LIVER TRANSPLANT")[0] == ("hepatic",)
    assert not is_adverse_organ_event("LIVER TRANSPLANT")
    assert is_adverse_organ_event("HEPATIC FAILURE")


def test_a_normal_laboratory_result_is_not_an_adverse_event():
    assert not is_adverse_organ_event("LIVER FUNCTION TEST NORMAL")


# --- the matrix's own rules ------------------------------------------------

def test_action_classes_are_not_pooled():
    assert build_atlas.ACTION_CLASS["AGONIST"] == "agonist"
    assert build_atlas.ACTION_CLASS["ANTAGONIST"] == "antagonist"
    assert build_atlas.ACTION_CLASS["INHIBITOR"] == "inhibitor"
    assert build_atlas.ACTION_CLASS["BLOCKER"] == "antagonist"
    assert build_atlas.ACTION_CLASS["PARTIAL AGONIST"] == "agonist"
    # an unknown type is kept as `other`, not silently dropped
    assert build_atlas.ACTION_CLASS.get("VACCINE ANTIGEN", "other") == "other"


def test_a_measured_zero_and_a_missing_value_are_told_apart():
    """The rule that matters most in this matrix: a gene measured at zero nTPM
    in the liver is evidence of absence; a gene with no HPA row is not. Both
    would come out as 0.0 without the `_observed` flag."""
    import duckdb
    con = duckdb.connect()
    cols = ", ".join(f"{c} DOUBLE" for c in build_atlas.NUMERIC)
    con.execute(f"CREATE TABLE gene_organ (gene VARCHAR, organ VARCHAR, {cols})")
    con.execute("INSERT INTO gene_organ VALUES ('ZERO', 'hepatic', 0, 0, 0, 0, 0, 0, 0)")
    con.execute("INSERT INTO gene_organ VALUES ('NONE', 'hepatic', "
                "NULL, NULL, NULL, NULL, NULL, NULL, NULL)")
    drugs = {"CHEMBL_A": {"targets": [{"gene": "ZERO", "action": "INHIBITOR"}]},
             "CHEMBL_B": {"targets": [{"gene": "NONE", "action": "INHIBITOR"}]}}
    assert build_atlas.drug_table(con, drugs) == 2
    got = dict(con.execute(
        "SELECT chembl_id, hpa_tissue_ntpm_max_observed FROM drug_organ_features"
    ).fetchall())
    assert got["CHEMBL_A"] is True       # measured, and the measurement is zero
    assert got["CHEMBL_B"] is False      # no measurement at all
    value = con.execute("SELECT hpa_tissue_ntpm_max_max FROM drug_organ_features "
                        "WHERE chembl_id = 'CHEMBL_A'").fetchone()[0]
    assert value == 0.0
    assert len(build_atlas.NUMERIC) == 7


def test_the_vascular_organ_has_tissues_in_every_source():
    """v2 reported a vascular class with no score at all."""
    assert organ_tissues.HPA_TISSUES.get("vascular")
    assert organ_tissues.CELLXGENE_TISSUES.get("vascular")


def test_each_tissue_belongs_to_exactly_one_organ():
    seen = {}
    for organ, tissues in organ_tissues.HPA_TISSUES.items():
        for t in tissues:
            assert t not in seen, f"{t} is in both {seen.get(t)} and {organ}"
            seen[t] = organ


def test_an_open_targets_toxicity_class_without_an_organ_maps_to_none():
    """Ototoxicity has no organ class in this project; guessing one would
    invent a label."""
    assert organ_tissues.OT_TOXICITY_CLASS["hepatotoxicity"] == "hepatic"
    assert organ_tissues.OT_TOXICITY_CLASS["ototoxicity"] is None
