# Phase 3 — DILI Prediction Pilot: results

30 December 2026. The protocol in `dili/PROTOCOL_PHASE3.md` was written and
committed (`8fe919a`) **before the first model was fitted**; nothing in it was
changed afterwards. The held-out quarter of the drugs was **not opened**: every
number below comes from grouped cross-validation inside the development part.

---

## The answer to the question that was asked

> **Does cellular information add predictive power independent of the drug's
> chemistry and pharmacology?**

**On these data, no.** Adding the whole cellular block to a model that already
has chemistry and target pharmacology moves the primary metric by an amount the
interval cannot distinguish from zero:

| algorithm | integrated − (chemistry + pharmacology), AUPRC | 95 % interval | p |
|---|---|---|---|
| logistic regression | +0.0002 | [−0.014, +0.013] | 0.94 |
| random forest | +0.0008 | [−0.008, +0.009] | 0.84 |
| gradient boosting | +0.0069 | [−0.007, +0.022] | 0.34 |

The ablation says the same thing from the other side: removing the cellular
block from the integrated model costs nothing (random forest −0.0008,
p = 0.84), while removing chemistry costs the most (−0.027, p = 0.050).

This is the result, and it is a negative one. It is not a failure of the
pipeline: the same table shows the models working.

## What the models do

582 development drugs (377 positive, 205 negative, prevalence 0.648), 318
groups, 5-fold grouped cross-validation, random forest; AUPRC with a
grouped-bootstrap interval.

| model | AUPRC | 95 % interval | AUROC | Brier |
|---|---|---|---|---|
| majority class (baseline) | 0.648 | [0.593, 0.700] | 0.500 | 0.228 |
| molecular weight alone | 0.597 | [0.514, 0.716] | 0.464 | 0.250 |
| chemistry | 0.780 | [0.720, 0.839] | 0.693 | 0.206 |
| cells only | 0.792 | [0.738, 0.856] | 0.715 | 0.204 |
| chemistry + pharmacology | 0.833 | [0.775, 0.886] | 0.746 | 0.194 |
| **integrated (+ cells)** | **0.834** | [0.774, 0.888] | 0.752 | 0.190 |
| integrated + FAERS *(separate question)* | 0.876 | [0.832, 0.918] | 0.806 | 0.173 |

Two things to read carefully.

**The cellular block is not useless — it is redundant.** On its own it reaches
0.792, well above the baseline and above chemistry alone. It carries real
signal. It simply carries almost the same signal that chemistry and target
pharmacology already carry, so it adds nothing once they are present. Those are
different statements and the project must not collapse them.

**FAERS looks like the strongest block, and that number must not be read as
prediction.** It is this project's own record of what was *reported* about
these drugs, and DILIrank is built from drug labels, which are written partly
in response to the same reports. The gain (+0.042) is at least partly
circularity, which is exactly why the protocol put it in a model of its own.

## Calibration

The integrated random forest is reasonably calibrated and slightly
under-confident at the top: predicted 0.33 → observed 0.31, 0.51 → 0.57,
0.62 → 0.68, 0.71 → 0.81, 0.82 → 0.87. A model used for triage would need the
top bin corrected; nothing here is used for triage.

## Sensitivity analysis: the stricter label

Pre-specified in the protocol. Positive = most concern only, negative = no
concern, `less` excluded: 343 drugs, 138 positive, prevalence 0.402.

| model | AUPRC | AUROC |
|---|---|---|
| majority class | 0.402 | 0.500 |
| chemistry + pharmacology | 0.719 | 0.799 |
| integrated | 0.728 | 0.808 |
| integrated + FAERS | 0.816 | 0.882 |

Cellular contribution here: logistic +0.025 [+0.006, +0.046] p = 0.007; random
forest +0.009 [−0.007, +0.028] p = 0.29; gradient boosting +0.017 [−0.011,
+0.047] p = 0.24. **One of six comparisons across the two labels and three
algorithms excludes zero**, and it is the one with the most restrictive model
class. That is about what chance produces at six tests, so it is reported as a
hint for a larger sample, not as a finding.

## Post-hoc diagnostics (exploratory, added after seeing the above)

Labelled exploratory because they were not in the protocol.

| diagnostic | AUPRC | AUROC |
|---|---|---|
| pharmacology alone (17 features) | 0.797 | 0.698 |
| number of targets per action class (5 features) | 0.753 | 0.641 |
| "has any target at all" (1 feature) | 0.657 | 0.470 |

**How many targets a drug has is itself predictive** (AUROC 0.64), while merely
*having* one is not. The count is a measure of how studied and how promiscuous a
molecule is, not of its biology, and it travels with both the chemistry and the
cellular blocks. Any future claim about cellular information has to be made
against this, not against a naive baseline.

Restricted to the 412 drugs that *do* have a target, so that missingness cannot
be doing the work: cells only 0.830, chemistry + pharmacology 0.828, integrated
0.836, cellular contribution +0.007 [−0.006, +0.021] p = 0.28. The conclusion
does not change.

## Comparison with published hepatotoxicity models

ProTox-II's hepatotoxicity model reports cross-validated AUROC 0.86 and
external AUROC 0.91, and ProTox 3.0 carries that same model forward. Our best
model without FAERS reaches AUROC 0.752 (0.808 on the strict label).

**This is not a like-for-like comparison, and the gap is not evidence that
their model is better by that margin.** ProTox-II's hepatotoxicity model was
trained on **DILIrank and NIH LiverTox** — the same DILIrank this pilot uses as
its label. Scoring it on DILIrank drugs is scoring it partly on its training
set. The overlap cannot be quantified from the publication, which gives the
compound list only in a supplementary table, so it is reported here as
**unquantified**, as the protocol requires, and no claim is made in either
direction. A fair comparison needs drugs outside both training sets, which is
Phase 5's job, not this one's.

Our evaluation is also harder in one specific way: folds are grouped by
chemical family, so a drug is never predicted from a close analogue in the
training fold. Published figures from random splits are not comparable to
grouped ones.

## Data as built

* 1,085 of the 1,217 pilot drugs have a canonical SMILES from ChEMBL (89.2 %).
  PubChem was still answering 503, so ChEMBL is the only structure source.
  RDKit parsed every one of them; none was dropped.
* 20 descriptors and a 1,024-bit Morgan fingerprint (radius 2) per drug.
* Five liver cell types — hepatocyte, Kupffer, hepatic stellate, cholangiocyte,
  liver sinusoidal endothelial — each from **two independent sources** in
  separate columns (CELLxGENE mean expression, fraction of cells expressing and
  within-liver rank; HPA single-cell nCPM).
* **The 366 drugs with no biological target were examined rather than dropped**
  (`results/dili/untargeted_drugs.csv`): 126 have no mechanism record in
  ChEMBL, 102 have a target in another organism (antibacterials, antifungals,
  antivirals — these have no human cellular route at all, which is biology and
  not a data gap), 91 have a target that did not map to a gene, 43 have a
  mechanism with no protein target (diagnostic agents, osmotic laxatives,
  chelators), and 4 have a protein family rather than one gene.
* **Grouping**: the protocol's own contingency fired. Connected components of
  "shares a generic scaffold **or** a target set" merged 46.2 % of the drugs
  into one component, over the 15 % limit written into the protocol, so the
  pre-specified fallback was used: grouping by generic Bemis-Murcko scaffold
  alone, largest group 9.5 %. Both are in the table (`group`, `component`).

## Limitations, stated rather than worked around

* **No daily dose.** It is one of the strongest known chemical risk factors for
  liver injury and no public source in this project has it. Not imputed.
* 582 drugs with a usable label is a small sample for a 1,170-column table; the
  intervals say so and are wide.
* DILIrank labels come from drug labels, which are written after a drug is
  marketed: a new molecule is not drawn from this distribution.
* The cellular layer describes where a drug's *known* targets are expressed. It
  cannot describe reactive metabolites, mitochondrial toxicity or bile-salt
  export inhibition unless those act through an annotated target — and those
  are among the best understood mechanisms of DILI. A fair reading of the
  negative result is that this representation of "cellular information", not
  cellular information as such, adds nothing here.
* A FAERS association is not causation and not an individual patient's risk.
  This is research software, not a diagnostic or a medical recommendation.

## What would change the answer

A larger labelled set (LiverTox, the ambiguous drugs adjudicated by a
pharmacist, or an external set with no DILIrank overlap); dose; and a cellular
representation that goes beyond target expression — transporters, metabolising
enzymes per zone of the lobule, and mitochondrial pathway membership. Each is a
Phase 4 or Phase 5 question, and none of them is a reason to re-run this phase
until one of them is actually in hand.
