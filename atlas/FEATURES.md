# Phase 2 — the biological matrix: every column, and where it comes from

One row per **(drug, organ, action class)** in
`results/atlas/drug_organ_features.parquet`, built from `(gene, organ)` rows in
`gene_organ.parquet`. Sources and their SHA-256 are pinned in
`atlas/SOURCES.json`; nothing enters the matrix from a source that is not
there.

## The three rules this matrix obeys

1. **Agonist, antagonist and inhibitor are never pooled.** Every feature is
   computed separately per action class, because a drug that activates a
   receptor in the liver and one that blocks it are not the same evidence.
   ChEMBL's and Open Targets' action types map as: agonist ← AGONIST, PARTIAL
   AGONIST, POSITIVE ALLOSTERIC MODULATOR, ACTIVATOR, OPENER, STABILISER;
   antagonist ← ANTAGONIST, BLOCKER, NEGATIVE ALLOSTERIC MODULATOR, INVERSE
   AGONIST; inhibitor ← INHIBITOR; other ← everything else (binding agent,
   modulator, vaccine antigen, ...), kept rather than discarded.
2. **Missing is not zero.** Every numeric column has an `*_observed`
   companion. A gene absent from a source is missing; a gene measured in a
   tissue and found at zero is a zero. The coverage table below says how often
   each is the case.
3. **Provenance travels with the feature.** Each column names one source, and
   no column mixes two.

## Gene-level features, per (gene, organ)

| column | source | what it is |
|---|---|---|
| `hpa_tissue_ntpm_max` | HPA consensus tissue RNA | the highest nTPM among the organ's tissues |
| `hpa_tissue_share` | HPA consensus tissue RNA | that value divided by the gene's total nTPM over all 50 tissues — tissue specificity, not level |
| `hpa_cell_ncpm_max` | HPA single-cell RNA | the highest nCPM among the organ's named cell types |
| `cxg_percentile` | CELLxGENE (v2's own layer) | where the gene ranks among that organ's cell types, 0 to 1 |
| `string_partners` | STRING v12.0, score ≥ 700 | high-confidence interaction partners; organ-independent |
| `string_partners_in_organ` | STRING + HPA | those partners that are themselves expressed (nTPM ≥ 1) in the organ, i.e. interactions that could happen there |
| `reactome_pathways` | Reactome, human entries | pathways the gene belongs to; organ-independent |

Each is aggregated over the drug's targets in that action class as both `_max`
and `_mean`, plus `n_targets`.

## Coverage, as built (241,945 gene-organ rows)

| feature | observed | share | observed and zero |
|---|---|---|---|
| `hpa_tissue_ntpm_max` | 241,944 | 100.0 % | 32,709 |
| `hpa_tissue_share` | 237,516 | 98.2 % | 28,281 |
| `hpa_cell_ncpm_max` | 201,038 | 83.1 % | 39,219 |
| `cxg_percentile` | 11,160 | 4.6 % | 0 |
| `string_partners` | 190,584 | 78.8 % | 0 |
| `string_partners_in_organ` | 182,701 | 75.5 % | 0 |
| `reactome_pathways` | 136,284 | 56.3 % | 0 |

`cxg_percentile` is the narrow layer by design: the CELLxGENE cache covers the
~1,000 genes that are drug targets in this project, while HPA covers ~20,000
genes. For the drugs the project actually scores, its coverage is 835 of the
1,217 hepatic-pilot drugs. **This asymmetry is the reason the ablation has to be
run per feature and not per drug**: a model given all sources would otherwise
look better simply where CELLxGENE happens to be present.

The zeros matter: 32,709 gene-organ pairs are measured at zero nTPM. Those are
evidence of absence in that tissue; the 4,429 pairs with no HPA value at all
are not.

## Organ classes

Twelve, including **`vascular`**, which v2 reported without a score and which
now has expression for 728 genes. Each source's tissue and cell-type names are
mapped in `atlas/organ_tissues.py`, one organ per tissue — the pancreas sits in
`endocrine`, and that choice is written down rather than implied.

## Labels, kept apart from features

| column | source | note |
|---|---|---|
| `label_dilirank_concern` | FDA DILIrank v2 | most / less / none / **ambiguous** |
| `label_dilirank_severity` | FDA DILIrank v2 | the severity class, 0 to 8 |
| `label_ot_hepatotoxicity_warning` | Open Targets `drug_warning` | a black-box warning or withdrawal for hepatotoxicity |
| `faers_*` | this project's Phase 1 | what reports say: an input of a different kind, to be ablated, never a label |

The 354 **ambiguous** DILIrank drugs are drugs whose causality could not be
determined. They are carried with their own label and are not negatives.
