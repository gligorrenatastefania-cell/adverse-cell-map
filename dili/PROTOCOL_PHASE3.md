# Phase 3 — DILI Prediction Pilot: protocol, fixed before any model was run

Written 30 December 2026, **before the first model was fitted**, and committed
before any result existed. Everything below was decided without having seen a
single performance number. Any change made after a result is seen will be
recorded in `DECISIONS.md` with its date and the work relabelled exploratory.

## The scientific question

**Does cellular information add predictive power independent of the drug's
chemistry and pharmacology?**

Not "can we predict DILI" — that is answered in the literature. The question is
whether the cell-type layer earns its place next to structure and target
pharmacology. A negative answer is a publishable answer and will be reported as
plainly as a positive one.

## Labels

From FDA DILIrank version 2, by way of `results/atlas/hepatic_pilot.csv`.

* **Primary binary label**: positive = `vMost-DILI-concern` ∪
  `vLess-DILI-concern`; negative = `vNo-DILI-concern`.
* **`Ambiguous-DILI-concern` drugs are excluded from the primary
  classification.** Their causality could not be determined; calling them
  negative would teach a model that the unknown is safe.
* **Secondary, stricter label** (sensitivity analysis, pre-specified here):
  positive = most concern only, negative = no concern, `less` excluded.
* Open Targets hepatotoxicity warnings are an **independent second label
  source**, used only to check agreement, never for training.

## Feature blocks

| block | contents | source |
|---|---|---|
| **chemistry** | 20 RDKit descriptors + 1024-bit Morgan fingerprint (radius 2) | ChEMBL structures |
| **molecular** | target count, action classes, STRING partners, Reactome pathways — pharmacology without any cell type | ChEMBL, STRING v12.0, Reactome |
| **cellular** | per-cell-type expression of the drug's targets in hepatocytes, Kupffer cells, hepatic stellate cells, cholangiocytes and liver sinusoidal endothelial cells | CELLxGENE + HPA single-cell, two independent columns each |
| **faers** | the drug's hepatic disproportionality from Phase 1 | this project's own FAERS build |

The five models to compare, as asked:

1. chemistry only
2. chemistry + molecular
3. cellular only
4. integrated (chemistry + molecular + cellular)
5. integrated + FAERS — **evaluated separately**, because FAERS is a record of
   reported outcomes, not a property of the molecule, and a model using it
   answers a different question.

## Splitting

**Grouped, by chemistry and by pharmacology at once.** Two drugs are in the
same group if they share a Bemis-Murcko generic scaffold *or* a target set.
Groups are connected components of that relation, so a chemical family cannot
be split across the two sides of an evaluation, and neither can a target
family.

* **Held-out test set: 25 % of groups, assigned already** (seed 20261230,
  `results/atlas/hepatic_pilot.csv`, column `split`). **It is not opened in
  Phase 3.** Every number reported in this phase comes from grouped
  cross-validation inside the development part.
* **Cross-validation**: 5-fold `GroupKFold` over the development groups.
* If one connected component swallows more than 15 % of the drugs, the
  component structure is reported and the analysis falls back to grouping by
  generic scaffold alone, stated as such.

## Algorithms

Logistic regression (L2, standardised inputs), random forest, and gradient
boosting, in that order. Nothing more complex unless these justify it; "justify"
means a cross-validated AUPRC interval that excludes the simpler model's point
estimate. Hyperparameters are fixed in `dili/models.py` and not tuned against
the test set.

## Metrics, pre-specified

* **Primary**: AUPRC (the classes are unbalanced), with a 95 % interval from a
  **bootstrap grouped by the same groups**, so drugs sharing a scaffold or a
  target set are resampled together.
* AUROC, as the figure the literature reports.
* **Calibration**: Brier score and a calibration curve. A model whose
  probabilities are not calibrated is not usable for a decision, whatever its
  AUROC.
* **Ablation**: each block removed from the integrated model in turn, and each
  block alone. The headline comparison is *integrated minus (chemistry +
  molecular)*, paired per fold and per drug.
* The **majority-class baseline** and a **molecular-weight-only** model are
  reported next to every result, because a model that cannot beat one
  descriptor has not learned chemistry.

## Comparison with existing tools

ProTox (II/3.0) and the other published hepatotoxicity predictors will be
compared **after** the internal results, and the comparison will state the
training-data overlap: ProTox's hepatotoxicity model is trained partly on data
derived from the same FDA labels DILIrank comes from, so an apparent agreement
is not independent validation. Any overlap that cannot be quantified will be
reported as unquantified rather than assumed small.

## What would count as a negative result

* The integrated model's AUPRC interval overlaps the chemistry+molecular
  model's point estimate → **cellular information adds nothing measurable at
  this sample size**, and that is the finding.
* The cellular model alone performs at the baseline → the cell-type layer
  carries no signal on its own.
* Either outcome is reported in the headline of the report, not in a footnote.

## Standing limits

No daily dose (the strongest known chemical risk factor for DILI) is available
in any public source in this project — stated, not imputed. 366 pilot drugs
have no human protein target and therefore no cellular features; they are
analysed apart (`results/dili/untargeted_drugs.csv`) and never counted as a
cellular model's failure. A FAERS association is not causation and not an
individual patient's risk. This is research software, not a diagnostic.
