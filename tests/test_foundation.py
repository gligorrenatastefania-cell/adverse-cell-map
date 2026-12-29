"""Tests for the Phase 1 data foundation, one per processing stage.

The fixtures are a hand-written miniature of the FDA's own file layout, with
cases whose right answer is known by construction: a case filed twice, a
withdrawn case, a combination product, a drug in each of the four roles. They
are test fixtures, never evidence about biology.

Run: python3 -m pytest tests/test_foundation.py -q
"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "foundation"))
sys.path.insert(0, os.path.join(ROOT, "src"))

import build_quarter                                     # noqa: E402
import normalise_drugs                                   # noqa: E402
from event_mapping import classify, organ_of, organs_of  # noqa: E402
from advcell.pharmacovigilance import ror_prr, is_signal  # noqa: E402

DEMO_COLS = ("primaryid$caseid$caseversion$i_f_code$event_dt$mfr_dt$init_fda_dt$fda_dt$"
             "rept_cod$auth_num$mfr_num$mfr_sndr$lit_ref$age$age_cod$age_grp$sex$e_sub$"
             "wt$wt_cod$rept_dt$to_mfr$occp_cod$reporter_country$occr_country")
DRUG_COLS = ("primaryid$caseid$drug_seq$role_cod$drugname$prod_ai$val_vbm$route$dose_vbm$"
             "cum_dose_chr$cum_dose_unit$dechal$rechal$lot_num$exp_dt$nda_num$dose_amt$"
             "dose_unit$dose_form$dose_freq")


def _demo(primaryid, caseid, version, fda_dt, country="US"):
    row = [""] * 25
    row[0], row[1], row[2], row[7], row[23], row[24] = (
        primaryid, caseid, version, fda_dt, country, country)
    return "$".join(row)


def _drug(primaryid, caseid, seq, role, name, prod_ai=""):
    row = [""] * 20
    row[0], row[1], row[2], row[3], row[4], row[5] = (
        primaryid, caseid, seq, role, name, prod_ai)
    return "$".join(row)


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """One synthetic quarter, built through the real pipeline."""
    q = tmp_path_factory.mktemp("quarter")
    (q / "ascii").mkdir()
    (q / "deleted").mkdir()
    a = q / "ascii"

    (a / "DEMO99Q1.txt").write_text("\n".join([
        DEMO_COLS,
        _demo("1001", "100", "1", "20250101"),   # superseded by version 2
        _demo("1002", "100", "2", "20250401"),   # the version that must survive
        _demo("1003", "101", "1", "20250101"),
        _demo("1004", "102", "1", "20250101"),   # withdrawn, must disappear
    ]) + "\n")
    (a / "DRUG99Q1.txt").write_text("\n".join([
        DRUG_COLS,
        _drug("1002", "100", "1", "PS", "TRIPLEX", "ASPIRIN\\CAFFEINE"),
        _drug("1002", "100", "2", "C", "VITAMIN C"),
        _drug("1001", "100", "1", "PS", "OLD NAME ONLY IN VERSION 1"),
        _drug("1003", "101", "1", "SS", "METOPROLOL TARTRATE", "METOPROLOL TARTRATE"),
        _drug("1003", "101", "2", "I", "SOMETHING INTERACTING"),
        _drug("1004", "102", "1", "PS", "DRUG OF A WITHDRAWN CASE"),
    ]) + "\n")
    (a / "REAC99Q1.txt").write_text("\n".join([
        "primaryid$caseid$pt$drug_rec_act",
        "1002$100$NAUSEA$",
        "1002$100$NAUSEA$",            # the same term twice on one case
        "1002$100$OFF LABEL USE$",
        "1003$101$HEPATIC FAILURE$",
        "1004$102$RASH$",
    ]) + "\n")
    (a / "INDI99Q1.txt").write_text(
        "primaryid$caseid$indi_drug_seq$indi_pt\n1002$100$1$HEADACHE\n")
    (a / "OUTC99Q1.txt").write_text("primaryid$caseid$outc_cod\n1002$100$HO\n")
    (q / "deleted" / "DELETE99Q1.txt").write_text("102\n")

    out = tmp_path_factory.mktemp("parquet")
    stats, con = build_quarter.build([str(q)], str(out))
    return stats, con


# ---- stage 1: reading the files the FDA publishes -------------------------

def test_every_published_table_is_read(built):
    stats, _ = built
    assert stats["raw_demo_rows"] == 4
    assert stats["raw_drug_rows"] == 6
    assert stats["raw_reac_rows"] == 5


# ---- stage 2: duplicates and successive versions of a case ----------------

def test_only_the_latest_version_of_a_case_survives(built):
    stats, con = built
    assert stats["cases_after_dedup"] == 2          # cases 100 and 101
    assert stats["case_versions_dropped"] == 2      # version 1 of 100, and 102
    kept = con.execute(
        "SELECT caseversion FROM cases WHERE caseid = '100'").fetchone()[0]
    assert kept == 2


def test_a_withdrawn_case_is_removed_with_everything_on_it(built):
    stats, con = built
    assert stats["deleted_cases"] == 1
    assert con.execute("SELECT count(*) FROM cases WHERE caseid = '102'").fetchone()[0] == 0
    assert con.execute(
        "SELECT count(*) FROM drug_ingredients WHERE caseid = '102'").fetchone()[0] == 0
    assert con.execute(
        "SELECT count(*) FROM reactions WHERE caseid = '102'").fetchone()[0] == 0


def test_drugs_of_a_superseded_version_do_not_leak_in(built):
    """Case 100 is on file twice; only the drugs of version 2 may be counted."""
    _, con = built
    names = [r[0] for r in con.execute(
        "SELECT DISTINCT reported_name FROM drug_ingredients WHERE caseid = '100'").fetchall()]
    assert "OLD NAME ONLY IN VERSION 1" not in names


def test_the_same_term_reported_twice_on_one_case_counts_once(built):
    _, con = built
    n = con.execute("""SELECT count(*) FROM reactions
                       WHERE caseid = '100' AND event_term = 'NAUSEA'""").fetchone()[0]
    assert n == 1


# ---- stage 3: the role of a drug in a report ------------------------------

def test_each_role_code_keeps_its_own_meaning(built):
    _, con = built
    roles = dict(con.execute("""SELECT reported_name, role FROM drug_ingredients
                                WHERE caseid IN ('100', '101')
                                GROUP BY 1, 2""").fetchall())
    assert roles["TRIPLEX"] == "primary_suspect"
    assert roles["VITAMIN C"] == "concomitant"
    assert roles["METOPROLOL TARTRATE"] == "secondary_suspect"
    assert roles["SOMETHING INTERACTING"] == "interacting"


# ---- stage 4: ingredients -------------------------------------------------

def test_a_combination_product_becomes_one_row_per_ingredient(built):
    _, con = built
    ing = sorted(r[0] for r in con.execute(
        "SELECT ingredient FROM drug_ingredients WHERE reported_name = 'TRIPLEX'").fetchall())
    assert ing == ["ASPIRIN", "CAFFEINE"]


def test_a_drug_without_an_active_ingredient_falls_back_to_the_reported_name(built):
    _, con = built
    row = con.execute("""SELECT ingredient, from_prod_ai FROM drug_ingredients
                         WHERE reported_name = 'VITAMIN C'""").fetchone()
    assert row == ("VITAMIN C", False)


# ---- stage 5: standardising names against ChEMBL --------------------------

SYNONYMS = {
    "CHEMBL25": ["ASPIRIN", "ACETYLSALICYLIC ACID"],
    "CHEMBL113": ["CAFFEINE"],
    "CHEMBL13": ["METOPROLOL"],
    "CHEMBL1200984": ["METOPROLOL TARTRATE"],
    "CHEMBL6": ["AMBIGUOUS NAME"],
    "CHEMBL7": ["AMBIGUOUS NAME"],
}
PARENTS = {"CHEMBL1200984": "CHEMBL13"}
NAMES = {"CHEMBL13": "METOPROLOL", "CHEMBL25": "ASPIRIN"}


def test_a_salt_is_collapsed_onto_the_parent_molecule():
    lookup, _ambiguous = normalise_drugs.build_lookup(SYNONYMS, PARENTS, NAMES)
    assert normalise_drugs.match("METOPROLOL TARTRATE", lookup)[0] == "CHEMBL13"
    assert normalise_drugs.match("METOPROLOL", lookup)[0] == "CHEMBL13"


def test_a_name_two_molecules_claim_is_left_unmatched_rather_than_guessed():
    lookup, _ambiguous = normalise_drugs.build_lookup(SYNONYMS, PARENTS, NAMES)
    chembl_id, how = normalise_drugs.match("AMBIGUOUS NAME", lookup)
    assert chembl_id is None and how == "unmatched"


def test_an_unknown_substance_is_kept_and_marked_not_dropped():
    lookup, _ambiguous = normalise_drugs.build_lookup(SYNONYMS, PARENTS, NAMES)
    chembl_id, how = normalise_drugs.match("SOMETHING NOT IN CHEMBL", lookup)
    assert chembl_id is None and how == "unmatched"


def test_mapping_the_table_keeps_every_row_including_the_unmatched(built):
    """Standardising names must never silently drop a drug we could not match."""
    _, con = built
    before = con.execute("SELECT count(*) FROM drug_ingredients").fetchone()[0]
    stats = normalise_drugs.map_table(con, SYNONYMS, PARENTS, NAMES)
    after = con.execute("SELECT count(*) FROM drug_ingredients_mapped").fetchone()[0]
    assert after == before
    assert stats["rows_matched"] < after      # VITAMIN C is not in this ChEMBL stub
    assert con.execute("""SELECT count(*) FROM drug_ingredients_mapped
                          WHERE chembl_id IS NULL""").fetchone()[0] > 0


def test_a_salt_in_the_data_is_mapped_to_the_parent_in_the_table(built):
    _, con = built
    normalise_drugs.map_table(con, SYNONYMS, PARENTS, NAMES)
    row = con.execute("""SELECT chembl_id FROM drug_ingredients_mapped
                         WHERE ingredient = 'METOPROLOL TARTRATE'""").fetchone()
    assert row[0] == "CHEMBL13"


# ---- stage 6: the disproportionality statistics ---------------------------

def test_ror_and_prr_against_a_table_computed_by_hand():
    d = ror_prr(20, 80, 100, 9800)
    assert round(d.ror, 2) == 24.50          # (20/80) / (100/9800)
    assert round(d.ror_low, 2) == 14.45
    assert round(d.ror_high, 2) == 41.55
    assert round(d.prr, 2) == 19.80          # (20/100) / (100/9900)
    assert d.prr_low < d.prr < d.prr_high


def test_no_association_gives_one_and_an_interval_that_spans_one():
    d = ror_prr(10, 90, 100, 900)
    assert round(d.ror, 2) == 1.00
    assert d.ror_low < 1 < d.ror_high


def test_the_interval_widens_when_the_counts_are_small():
    wide = ror_prr(3, 10, 100, 10000)
    narrow = ror_prr(300, 1000, 10000, 1000000)
    assert (wide.ror_high / wide.ror_low) > (narrow.ror_high / narrow.ror_low)


def test_a_signal_needs_both_three_cases_and_a_lower_limit_above_one():
    assert not is_signal(ror_prr(2, 5, 100, 10000))      # only two cases
    assert not is_signal(ror_prr(10, 90, 100, 900))      # interval spans one
    assert is_signal(ror_prr(20, 80, 100, 9800))


# ---- stage 7: mapping an event to an organ --------------------------------

def test_an_organ_term_maps_to_exactly_that_organ():
    assert classify("HEPATIC FAILURE") == (("hepatic",), "organ")
    assert classify("ACUTE KIDNEY INJURY") == (("renal",), "organ")


def test_a_term_naming_two_systems_is_counted_in_neither():
    # an explicit rule now reads CARDIAC ASTHMA as the old wording for heart
    # failure, so the generic case is tested with a term no rule covers
    assert organ_of("CARDIAC ASTHMA") == "cardiac"
    assert organ_of("HEPATORENAL SYNDROME") is None


def test_a_medication_error_is_not_an_organ_effect():
    assert classify("OFF LABEL USE")[1] == "non_organ"
    assert classify("INJECTION SITE PAIN") == (("product_or_use_issue",), "non_organ")
    assert organ_of("INJECTION SITE PAIN") is None


def test_an_unknown_term_stays_unmapped_and_never_becomes_an_organ():
    organs, kind = classify("ZZZ NOT A REAL TERM")
    assert (organs, kind) == ((), "unmapped")
    assert organ_of("ZZZ NOT A REAL TERM") is None


# ---- v2.2 regression tests: one per fault the audit found -----------------

@pytest.mark.parametrize("term,expected", [
    ("PULMONARY OEDEMA", "respiratory"),      # had been "general symptom"
    ("EYE PAIN", "ocular"),                   # had been "general symptom"
    ("EYE SWELLING", "ocular"),               # had been "general symptom"
    ("RENAL PAIN", "renal"),                 # had been "general symptom"
    ("BONE MARROW FAILURE", "haematologic"),  # had been "musculoskeletal"
    ("DYSKINESIA", "neuro"),                  # had matched SKIN inside the word
    ("TARDIVE DYSKINESIA", "neuro"),
    ("ADRENAL INSUFFICIENCY", "endocrine"),   # had matched RENAL inside ADRENAL
    ("ADRENAL DISORDER", "endocrine"),
    ("AUTOIMMUNE HEPATITIS", "hepatic"),      # had been "immune"
])
def test_the_audited_terms_reach_the_right_organ(term, expected):
    assert organ_of(term) == expected


def test_a_keyword_never_matches_inside_a_word():
    """SKIN must not match DYSKINESIA, RENAL must not match ADRENAL."""
    assert "skin" not in organs_of("DYSKINESIA")
    assert "renal" not in organs_of("ADRENAL INSUFFICIENCY")


def test_anatomy_beats_a_generic_symptom_but_not_a_medication_error():
    assert classify("PULMONARY OEDEMA")[1] == "organ"
    assert classify("INJECTION SITE PAIN")[1] == "non_organ"
    assert classify("PRODUCT DOSE OMISSION ISSUE")[1] == "non_organ"


def test_a_term_naming_two_systems_is_kept_but_left_out_of_the_primary_analysis():
    organs, kind = classify("HEPATORENAL SYNDROME")
    assert kind == "organ" and set(organs) == {"hepatic", "renal"}
    assert organs_of("HEPATORENAL SYNDROME") == organs   # available for sensitivity
    assert organ_of("HEPATORENAL SYNDROME") is None      # not counted in either


def test_a_pharmacist_s_decision_outranks_the_keywords(tmp_path, monkeypatch):
    import event_mapping
    path = tmp_path / "review.csv"
    path.write_text("event_term,organs,kind,reviewer,date,note\n"
                    "NAUSEA,neuro,organ,RG,2026-12-29,test override\n")
    monkeypatch.setattr(event_mapping, "MEDICAL_REVIEW",
                        event_mapping._load_medical_review(str(path)))
    try:
        assert event_mapping.organ_of("NAUSEA") == "neuro"
        assert event_mapping.provenance("NAUSEA") == "medical_review"
    finally:
        monkeypatch.undo()
        event_mapping.MEDICAL_REVIEW = event_mapping._load_medical_review()
    assert event_mapping.organ_of("NAUSEA") == "gastro"


def test_an_ambiguous_name_is_not_handed_to_a_third_molecule_by_stripping_a_salt():
    syn = {"CHEMBL_A": ["ZOLTAX"], "CHEMBL_B": ["ZOLTAX"],
           "CHEMBL_C": ["ZOLTAX SODIUM"]}
    lookup, ambiguous = normalise_drugs.build_lookup(syn)
    assert normalise_drugs.match("ZOLTAX", lookup, ambiguous) == (None, "ambiguous")
    assert normalise_drugs.match("ZOLTAX SODIUM", lookup, ambiguous)[0] == "CHEMBL_C"


def test_unparsable_rows_are_counted_and_not_silently_dropped(built):
    stats, _ = built
    assert "rejected_demo_rows" in stats
    assert stats["rejected_demo_rows"] == 0        # the fixture is well formed


def test_the_paired_difference_is_paired_by_drug_not_by_score():
    """Two drugs sharing a target set and a score are two observations.

    Keying the pairing on (target set, score) collapsed 917 drugs to 393 and
    changed hepatic from -0.008 to -0.108.
    """
    import statistics_v22 as S
    rows = [(i // 3, 0.5, 0.5, 0.5) for i in range(60)]
    point, lo, hi = S.paired_difference(rows, n=50)
    assert point == 0 and lo <= 0 <= hi


def test_the_faers_fetch_no_longer_orders_drugs_by_their_number_of_targets():
    src = open(os.path.join(ROOT, "fetch_faers.py")).read()
    assert 'key=lambda kv: kv[1]["name"]' in src
    assert "else 900" not in src
