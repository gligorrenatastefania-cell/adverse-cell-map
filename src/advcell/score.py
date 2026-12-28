"""Turn target expression into a per-organ score for a drug."""
import collections, json, math, os, statistics

from .organs import ORGAN_TERMS, ORGAN_TISSUES

MIN_CELLS = 100            # a cell type below this is too thin to trust
MIN_REPORTS = 200          # a drug below this has too few reports to grade


def cell_type_percentiles(ensg, cache_dir):
    """Percentile rank of expression over every (tissue, cell type) pair, one gene.

    Expression is mean expression times the fraction of cells expressing it, so a
    gene seen weakly in a few cells does not outrank one seen in most of them.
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
            vals.append(((tissue, ct), v["me"] * v["pc"]))
    vals.sort(key=lambda x: x[1])
    n = len(vals) or 1
    return {k: (i + 1) / n for i, (k, _) in enumerate(vals)}


def organ_scores(target_genes, cache_dir):
    """Per organ: how high this drug's targets rank among that organ's cell types.

    The organ takes its most affected cell type (max), and the drug's targets are
    then averaged, so a drug is not rewarded merely for having many targets.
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


def organ_report_fractions(counts):
    """Share of a drug's reports that fall in each organ class."""
    total = sum(counts.values())
    if total < MIN_REPORTS:
        return None, total
    out = {}
    for organ, keywords in ORGAN_TERMS.items():
        out[organ] = sum(c for term, c in counts.items()
                         if any(k in term for k in keywords)) / total
    return out, total
