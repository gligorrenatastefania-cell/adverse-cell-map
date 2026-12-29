import json, os, sys, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
from advcell import score, stats
from advcell.organs import ORGAN_TERMS, ORGAN_TISSUES


def test_every_event_term_belongs_to_one_organ():
    """The organ classes must not share event terms, or a report would be
    counted twice and two organs would rise together for no reason."""
    seen = {}
    for organ, kws in ORGAN_TERMS.items():
        for k in kws:
            assert k not in seen, f"{k} used by {organ} and {seen.get(k)}"
            seen[k] = organ


def test_every_organ_has_tissues_and_terms():
    assert set(ORGAN_TERMS) == set(ORGAN_TISSUES)
    for organ in ORGAN_TISSUES:
        assert ORGAN_TISSUES[organ] and ORGAN_TERMS[organ]


def test_spearman_known_values():
    assert abs(stats.spearman([1, 2, 3, 4], [1, 2, 3, 4]) - 1.0) < 1e-9
    assert abs(stats.spearman([1, 2, 3, 4], [4, 3, 2, 1]) + 1.0) < 1e-9
    assert abs(stats.spearman([1, 1, 1, 1], [1, 2, 3, 4])) < 1e-9   # no variance


def test_spearman_handles_ties():
    assert abs(stats.spearman([1, 1, 2, 2], [1, 1, 2, 2]) - 1.0) < 1e-9


def test_top1_and_baselines_on_a_tiny_set():
    rows = [
        {"score": {"a": 0.9, "b": 0.1}, "frac": {"a": 0.5, "b": 0.0}},   # hit
        {"score": {"a": 0.9, "b": 0.1}, "frac": {"a": 0.0, "b": 0.5}},   # miss
        {"score": {"a": 0.9, "b": 0.1}, "frac": {"a": 0.0, "b": 0.0}},   # no events
    ]
    acc, n = stats.top1_accuracy(rows)
    assert n == 2 and abs(acc - 0.5) < 1e-9
    triv, n2, guess = stats.commonest_organ_baseline(rows)
    assert n2 == 2 and guess in ("a", "b") and abs(triv - 0.5) < 1e-9


def test_a_gene_with_no_expression_anywhere_scores_nothing():
    """Ties used to be ranked by file order, so an undetected gene could be handed
    the top rank in whichever organ happened to come last."""
    gene = {"UBERON:0000948": {"CL:1": {"me": 0.0, "pc": 0.0, "n": 500},
                               "CL:2": {"me": 0.0, "pc": 0.0, "n": 500}},
            "UBERON:0002113": {"CL:3": {"me": 0.0, "pc": 0.0, "n": 500},
                               "CL:4": {"me": 0.0, "pc": 0.0, "n": 500}}}
    with tempfile.TemporaryDirectory() as d:
        json.dump(gene, open(os.path.join(d, "G.json"), "w"))
        sc = score.organ_scores(["G"], d)
    assert all(v is None for v in sc.values())


def test_equal_expression_gets_equal_rank_whatever_the_file_order():
    a = {"UBERON:0000948": {"CL:1": {"me": 1.0, "pc": 0.5, "n": 500}},
         "UBERON:0002113": {"CL:2": {"me": 1.0, "pc": 0.5, "n": 500}}}
    b = {"UBERON:0002113": {"CL:2": {"me": 1.0, "pc": 0.5, "n": 500}},
         "UBERON:0000948": {"CL:1": {"me": 1.0, "pc": 0.5, "n": 500}}}
    scores = []
    for gene in (a, b):
        with tempfile.TemporaryDirectory() as d:
            json.dump(gene, open(os.path.join(d, "G.json"), "w"))
            scores.append(score.organ_scores(["G"], d))
    assert scores[0]["cardiac"] == scores[0]["renal"]
    assert scores[0] == scores[1]


def test_an_event_naming_two_systems_is_counted_in_neither():
    assert score.classify_term("CARDIAC ASTHMA") is None
    assert score.classify_term("TACHYCARDIA") == "cardiac"
    assert score.classify_term("SOMETHING UNRELATED") is None


def test_drug_with_too_few_reports_is_not_graded():
    frac, total = score.organ_report_fractions({"NAUSEA": 10})
    assert frac is None and total == 10


def test_report_fractions_sum_to_the_matched_share():
    counts = {"NAUSEA": 100, "RASH": 100, "SOMETHING UNMAPPED": 100}
    frac, total = score.organ_report_fractions(counts)
    assert total == 300
    assert abs(frac["gastro"] - 1 / 3) < 1e-9
    assert abs(frac["skin"] - 1 / 3) < 1e-9
    assert abs(sum(frac.values()) - 2 / 3) < 1e-9


def test_percentiles_ignore_rollups_and_thin_cell_types():
    gene = {"UBERON:0000948": {
        "CL:0000000": {"me": 99.0, "pc": 1.0, "n": 10000},   # ontology root
        "tissue_stats": {"me": 99.0, "n": 10000},            # tissue total, no pc
        "CL:0000001": {"me": 5.0, "pc": 0.9, "n": 10},       # too few cells
        "CL:0000002": {"me": 1.0, "pc": 0.5, "n": 500},
        "CL:0000003": {"me": 2.0, "pc": 0.5, "n": 500}}}
    with tempfile.TemporaryDirectory() as d:
        json.dump(gene, open(os.path.join(d, "ENSG0.json"), "w"))
        p = score.cell_type_percentiles("ENSG0", d)
    assert set(k[1] for k in p) == {"CL:0000002", "CL:0000003"}
    assert p[("UBERON:0000948", "CL:0000003")] > p[("UBERON:0000948", "CL:0000002")]


def test_organ_scores_average_over_targets_not_sum():
    """Two targets in the same place must not score higher than one."""
    gene = {"UBERON:0000948": {"CL:0000002": {"me": 1.0, "pc": 0.5, "n": 500},
                               "CL:0000003": {"me": 2.0, "pc": 0.5, "n": 500}},
            "UBERON:0002113": {"CL:0000004": {"me": 0.1, "pc": 0.1, "n": 500}}}
    with tempfile.TemporaryDirectory() as d:
        for g in ("ENSG0", "ENSG1"):
            json.dump(gene, open(os.path.join(d, g + ".json"), "w"))
        one = score.organ_scores(["ENSG0"], d)
        two = score.organ_scores(["ENSG0", "ENSG1"], d)
    assert abs(one["cardiac"] - two["cardiac"]) < 1e-9
