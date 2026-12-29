"""Turn target expression into a per-organ score for a drug."""
import json, os, statistics

from .organs import ORGAN_TERMS, ORGAN_TISSUES

MIN_CELLS = 100            # a cell type below this is too thin to trust
MIN_MENTIONS = 200         # a drug below this has too little reported to grade


def cell_type_percentiles(ensg, cache_dir):
    """Percentile rank of expression over every (tissue, cell type) pair, one gene.

    Expression is mean expression times the fraction of cells expressing it, so a
    gene seen weakly in a few cells does not outrank one seen in most of them.

    Two rules keep the ranking honest, and both matter:

    * **Equal values get equal ranks.** Ranking by position instead would hand the
      last of a run of identical values the top rank, which is decided by the order
      the atlas happens to return tissues in, not by biology.
    * **Cell types where the gene is not detected at all are left out**, rather than
      ranked at the bottom. "Not seen" is not a measurement of "low", and a gene
      absent everywhere should produce no score at all instead of a tidy 0.5.
    """
    d = json.load(open(os.path.join(cache_dir, ensg + ".json")))
    vals = []
    for tissue, cell_types in d.items():
        for ct, v in cell_types.items():
            # CL:0000000 is the ontology root and tissue_stats is a tissue total:
            # neither is a cell type, and both would otherwise win every ranking.
            if ct in ("CL:0000000", "tissue_stats") or "pc" not in v:
                continue
            if v.get("n", 0) < MIN_CELLS:
                continue
            value = v["me"] * v["pc"]
            if value <= 0:
                continue
            vals.append(((tissue, ct), value))
    if not vals:
        return {}
    vals.sort(key=lambda x: x[1])
    n = len(vals)
    out, i = {}, 0
    while i < n:                                   # a run of equal values shares a rank
        j = i
        while j + 1 < n and vals[j + 1][1] == vals[i][1]:
            j += 1
        rank = ((i + 1) + (j + 1)) / 2 / n
        for k in range(i, j + 1):
            out[vals[k][0]] = rank
        i = j + 1
    return out


def organ_scores(target_genes, cache_dir):
    """Per organ: how high this drug's targets rank among that organ's cell types.

    The organ takes its most affected cell type (max), and the drug's targets are
    then averaged, so a drug is not rewarded merely for having many targets. An
    organ where none of the targets is detected scores None, not zero: the claim
    is "no evidence here", which is not the same as "evidence of nothing".
    """
    profiles = [cell_type_percentiles(g, cache_dir) for g in sorted(set(target_genes))]
    out = {}
    for organ, tissues in ORGAN_TISSUES.items():
        per_target = []
        for p in profiles:
            vs = [v for (t, _ct), v in p.items() if t in tissues]
            if vs:
                per_target.append(max(vs))
        out[organ] = statistics.mean(per_target) if per_target else None
    return out


def classify_term(term):
    """Which organ an adverse-event term belongs to, or None.

    A term that matches more than one organ class (CARDIAC ASTHMA matches both
    the heart and the lung) is deliberately dropped rather than counted twice:
    it would otherwise make two organs rise together for one report.
    """
    hits = [organ for organ, kws in ORGAN_TERMS.items() if any(k in term for k in kws)]
    return hits[0] if len(hits) == 1 else None


def organ_report_fractions(counts):
    """Share of a drug's reported events that fall in each organ class.

    `counts` maps an event term to the number of FAERS reports mentioning it, so
    the total counts MENTIONS, not reports: one report listing nausea, dizziness
    and headache is counted three times. The fractions are therefore shares of
    reported events, not incidence, and FAERS does not establish that any drug
    caused any event. Only the top 200 terms per drug are retrieved, so the tail
    is missing as well.
    """
    total = sum(counts.values())
    if total < MIN_MENTIONS:
        return None, total
    out = {organ: 0.0 for organ in ORGAN_TERMS}
    for term, c in counts.items():
        organ = classify_term(term)
        if organ is not None:
            out[organ] += c / total
    return out, total
