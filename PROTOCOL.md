# Research protocol

**Adverse Cell Map 2.0 — can molecular and cellular evidence anticipate where a drug
will do harm, and suggest why?**

Version 1.0, written 2026-12-29, before any Phase 1 result was looked at.

This document is written first and on purpose. Everything below that is phrased as a
prediction was fixed before the data to test it existed in this repository. Where a
decision is taken later, or changed after seeing a result, it is recorded in
[`DECISIONS.md`](DECISIONS.md) with the date and the reason, and any analysis that follows
such a change is reported as exploratory.

## 0. What came before

Version 1 of this repository asked whether the cell-type expression of a drug's target
predicts the organ in which its adverse effects are reported. On 1,021 approved drugs the
answer was: weakly, for skin, blood, liver and eye; nothing for kidney, nervous system,
muscle and endocrine; and significantly *backwards* for the heart, because drugs scoring
high on the heart are mostly drugs given to cardiac patients. That version is kept as the
reference point. Every result here is reported against it, and a change that does not beat
it is reported as such.

Version 1 also had three faults, found in review and fixed: ties in the expression ranking
were settled by file order, summed openFDA term counts were treated as report counts, and
an event naming two organ systems was counted in both. The third of these is the reason
Phase 1 exists in this form: the unit of analysis was wrong, and no model trained on top of
a wrong unit can be trusted.

## 1. The question

Two questions, in order. The second only becomes askable if the first succeeds.

1. **Prediction.** Given what is public about a drug before it is widely used — its
   targets, their expression across human cell types and tissues, the protein evidence,
   its chemistry and its pharmacokinetics — can we anticipate which organ systems will
   carry its adverse effects, better than the methods already in use?
2. **Mechanism.** Where the prediction succeeds, does the evidence point to a specific,
   checkable biological explanation: a cell type, a pathway, an off-target?

The purpose is knowledge, not an application. A model that predicts well and explains
nothing is a partial result here, and will be reported as one.

## 2. What would count as a result

Stated now, so that it cannot be adjusted later to fit what comes out.

| outcome | what it means | how it is reported |
|---|---|---|
| Integrated evidence beats the version-1 score and the chemistry-only baseline on untouched data | the central claim holds | primary result |
| It beats chemistry alone but not the published liver-toxicity models | a partial, honest advance | reported as such, with the gap |
| It matches but does not beat the simple baselines | the added biology carries no independent information | a negative result, published in full |
| It works only for some organ systems | the likely outcome, given version 1 | reported per organ, with the failures named |

A model is only interesting here if it beats **all** of: the class prior, the drug's
chemistry alone, the version-1 expression score alone, and the best published method that
can be run on the same inputs.

## 3. Hypotheses, pre-specified

**H1 (unit of analysis).** The weak version-1 result is partly an artefact of counting
event *mentions* instead of *reports*, and of ignoring whether the drug was the suspected
cause or merely taken at the same time. Report-level data with the drug's role respected
will change the per-organ correlations materially — by more than the width of their
confidence intervals.

**H2 (disproportionality).** Measuring how much *more* a drug–event pair is reported than
the rest of the database (ROR, PRR) removes most of the "everything causes nausea"
background that made the trivial baseline unbeatable in version 1.

**H3 (liver pilot).** For liver injury, combining target expression in hepatocytes with
protein evidence and physicochemical properties predicts DILIrank severity better than
either chemistry alone or expression alone.

**H4 (mechanism).** Where the model is right for the liver, its evidence concentrates in a
small number of cell types and pathways, rather than being spread evenly.

H1 and H2 are testable in Phase 1 and are the subject of the first report. H3 and H4 wait
for Phases 3 and 4 and must not be examined before Phase 1 is finished and documented.

## 4. Design

### 4.1 Held-out data

A final test set is selected **before** any model is fitted, by a rule fixed here, and is
not looked at until the analysis is otherwise complete. The rule:

- **Liver pilot:** DILIrank drugs are split by *chemical scaffold* and by *target family*,
  not at random. 25 % of scaffolds, chosen by a fixed random seed recorded in
  `DECISIONS.md`, form the untouched set. A drug sharing a scaffold with a development drug
  is never in the test set.
- **Temporal check, separate from the above:** a prediction is made using only information
  dated before a cut-off, and scored on what was reported after it. The cut-off is
  2021-01-01, chosen because it leaves roughly five years of subsequent reporting.

If the held-out set is examined for any reason, that fact is written in `DECISIONS.md` and
the set is retired: it does not get a second use.

### 4.2 What the model may see

Only information that would have been available at the moment of the simulated prediction.
In particular, for the temporal check, no FAERS report dated after the cut-off, no label
text revised after it, and no literature evidence published after it, where the source
carries a date.

### 4.3 Dependence between observations

Drugs are not independent: they share targets, scaffolds and indications. Every confidence
interval and every p value in this project is computed in a way that respects this:

- bootstrap resampling is done over **groups** — target sets and scaffolds — not over
  individual drugs;
- correlations are reported both per drug and collapsed onto distinct target sets, as in
  version 1's test 6, where respiratory and gastrointestinal signals disappeared on
  collapse and liver, blood, skin and heart survived;
- p values are corrected for the number of organ systems tested simultaneously.

### 4.4 Metrics

Reported together, never one alone:

- **AUPRC** as the primary metric wherever the positive class is rare, with the class
  prevalence always printed next to it, since AUPRC is not comparable across datasets with
  different prevalence;
- **AUROC**, precision and recall at a stated threshold;
- **calibration**, as a reliability curve and a Brier score, because a probability that is
  not calibrated cannot be used for screening;
- **confidence intervals** on everything, by grouped bootstrap.

### 4.5 Leakage checks, run before any result is believed

1. No drug appears in both development and test under a different name or salt form.
2. No feature encodes the label: in particular, no label-derived text, no
   post-hoc-annotated indication, no ATC class that exists because of the toxicity.
3. Database overlap: DILIrank, onSIDES and FAERS share drugs; where a label is derived
   from a source that also supplies a feature, that pairing is excluded or declared.
4. Ablation: each feature family removed in turn, to see what is actually carrying the
   prediction.

## 5. What this project does not claim

- FAERS associations are **not** causal and **not** incidence. A disproportionality signal
  says a pair is reported more often than the rest of the database would suggest, nothing
  more. Reporting is voluntary, biased by attention and litigation, and has no denominator
  of treated patients.
- The absence of a report is **not** evidence that an effect does not occur. Unreported,
  unmapped and unknown are kept as distinct states throughout, and reported separately.
- A model's explanation is **not** a demonstrated mechanism. Phase 6 produces hypotheses,
  each checked against the literature and against independent evidence, and each labelled
  as a hypothesis.
- Nothing here is a diagnostic tool or a recommendation about treating a patient.

## 6. Rules of work

1. Scientific rigour before impressive numbers. A result that does not survive a grouped
   bootstrap is not a result.
2. Hypotheses are not revised after seeing the outcome. If a direction changes, it is
   written down as exploratory, with the date.
3. The final test set stays untouched until the end.
4. Negative results and corrections are documented in full, including the three faults of
   version 1.
5. Data source versions are pinned and recorded with each extracted record's provenance.
6. Synthetic data is used for unit tests only, never as biological evidence.
7. Before each major direction, the literature is checked for whether it has been done,
   and the finding is written in `DECISIONS.md`.

## 7. Phases

| phase | content | status |
|---|---|---|
| 1 | Report-level FAERS: deduplication, case versions, drug role, concomitant medication, ingredient normalisation, indications, disproportionality; validated event-to-organ mapping; provenance | in progress |
| 2 | Integrated biological atlas: ChEMBL, CELLxGENE, Human Protein Atlas, PubChem, Open Targets, STRING, Reactome, public pharmacokinetics | not started |
| 3 | Liver pilot on DILIrank 2.0, with the split of §4.1 | not started |
| 4 | Models: logistic regression, random forest, gradient boosting; anything more complex only if justified by the data | not started |
| 5 | Validation: unseen drugs, unseen chemical families, unseen target families, temporal | not started |
| 6 | Mechanistic hypotheses, each checked for originality and independent support | not started |

Phase 1 must be finished, documented and reviewed before Phase 3 is begun, and no model is
trained before the data foundation is validated.
