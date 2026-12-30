"""Regression tests for Phase 3 — the DILI pilot.

They guard the things that would quietly invalidate the answer to the question
the phase asks: a label that should not exist, a feature block that leaks into
another, a fold that puts one chemical family on both sides, and a bootstrap
that resamples drugs instead of groups.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "dili"))

import chemistry                                               # noqa: E402
import dataset                                                 # noqa: E402
from evaluate import grouped_bootstrap, out_of_fold            # noqa: E402
from models import MODELS, columns_for                         # noqa: E402


# --- labels ----------------------------------------------------------------

def test_an_ambiguous_dilirank_drug_gets_no_binary_label():
    """Her rule, and the one mistake this pilot cannot make: undetermined
    causality must never be read as 'safe'."""
    assert dataset.LABELS.get("ambiguous") is None
    assert dataset.STRICT.get("ambiguous") is None


def test_the_primary_and_strict_labels_differ_only_in_how_less_is_read():
    assert dataset.LABELS == {"most": 1, "less": 1, "none": 0}
    assert dataset.STRICT == {"most": 1, "none": 0}
    assert "less" not in dataset.STRICT        # excluded, not called negative


# --- feature blocks --------------------------------------------------------

def test_the_blocks_do_not_leak_into_each_other():
    header = ["chembl_id", "chem_logp", "chem_fp_7", "mol_n_targets_total",
              "cell_hepatocyte_cxg_mean_inhibitor", "faers_ror", "label"]
    assert columns_for(("chem",), header) == ["chem_logp", "chem_fp_7"]
    assert columns_for(("cell",), header) == \
        ["cell_hepatocyte_cxg_mean_inhibitor"]
    assert columns_for(("mol",), header) == ["mol_n_targets_total"]
    # the identifier and the label are in no block
    for blocks in MODELS.values():
        assert "chembl_id" not in columns_for(blocks, header)
        assert "label" not in columns_for(blocks, header)


def test_the_cellular_model_never_sees_faers():
    header = ["chem_logp", "cell_x", "faers_ror"]
    assert "faers_ror" not in columns_for(MODELS["integrated"], header)
    assert "faers_ror" in columns_for(MODELS["integrated_faers"], header)


# --- chemistry -------------------------------------------------------------

def test_featurise_returns_descriptors_a_fingerprint_and_a_scaffold():
    row = chemistry.featurise("CC(=O)Nc1ccc(O)cc1")              # paracetamol
    assert row["desc_mol_weight"] == pytest.approx(151.16, abs=0.1)
    assert sum(1 for k in row if k.startswith("fp_")) == chemistry.N_BITS
    assert row["scaffold"] == "c1ccccc1"


def test_an_unparsable_smiles_returns_nothing_rather_than_a_row_of_zeros():
    assert chemistry.featurise("not a molecule") is None


# --- splitting and resampling ---------------------------------------------

def test_two_drugs_sharing_a_generic_scaffold_land_in_one_group():
    pilot = [{"chembl_id": "A"}, {"chembl_id": "B"}, {"chembl_id": "C"}]
    chem = {"A": {"scaffold_generic": "C1CCCCC1"},
            "B": {"scaffold_generic": "C1CCCCC1"},
            "C": {"scaffold_generic": "C1CCCCCC1"}}
    g = dataset.groups(pilot, chem, {})
    assert g["A"] == g["B"] != g["C"]


def test_two_drugs_sharing_a_target_set_land_in_one_group():
    pilot = [{"chembl_id": "A"}, {"chembl_id": "B"}]
    drugs = {"A": {"targets": [{"gene": "CYP3A4"}]},
             "B": {"targets": [{"gene": "CYP3A4"}]}}
    g = dataset.groups(pilot, {}, drugs)
    assert g["A"] == g["B"]


def test_a_group_is_never_split_across_a_fold():
    """A chemical family on both sides of a fold is leakage, and it is the
    single easiest way to report a performance that is not real."""
    rows = [{"x": str(i % 3)} for i in range(60)]
    groups = [f"g{i % 10}" for i in range(60)]
    y = np.array([i % 2 for i in range(60)])
    from sklearn.model_selection import GroupKFold
    seen = {}
    for fold, (_, test) in enumerate(GroupKFold(n_splits=5).split(
            np.zeros((60, 1)), y, groups)):
        for i in test:
            seen.setdefault(groups[i], fold)
            assert seen[groups[i]] == fold


def test_the_bootstrap_resamples_groups_not_drugs():
    """With every drug in one single group, resampling groups can only ever
    draw that one group, so the interval has zero width. Resampling drugs
    would give a non-degenerate interval - which is the bug this guards."""
    y = np.array([0, 1] * 20)
    pred = np.array([0.2, 0.8] * 20)
    groups = ["only"] * 40
    out = grouped_bootstrap(y, pred, groups, n=50)
    assert out["auprc_ci"]["ci_low"] == out["auprc_ci"]["ci_high"]


def test_a_paired_difference_against_an_identical_model_is_zero():
    y = np.array([0, 1] * 20)
    pred = np.array([0.3, 0.7] * 20)
    groups = [f"g{i}" for i in range(40)]
    d = grouped_bootstrap(y, pred, groups, n=100, other=pred)["difference"]
    assert d["point"] == pytest.approx(0.0, abs=1e-9)


def test_out_of_fold_predicts_every_drug_exactly_once():
    rows = [{"f": str(i), "label": str(i % 2)} for i in range(40)]
    y = np.array([i % 2 for i in range(40)])
    groups = [f"g{i % 8}" for i in range(40)]
    pred = out_of_fold(rows, ["f"], groups, y, "logistic")
    assert not np.isnan(pred).any()
