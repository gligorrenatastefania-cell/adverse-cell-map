# Phase 2 — Integrated Biological Atlas, and the v2.2 audit corrections

Version v2.3, 30 December 2026. Phase 1 is unchanged except for the seven
corrections listed in part B, which were applied and the affected results
recomputed. **No model is trained in this version, and the held-out set has not
been opened.**

---

# Part A — the biological matrix

## A1. What was built

Two tables, both reproducible from pinned sources:

| table | rows | unit |
|---|---|---|
| `gene_organ.parquet` | 241,945 | one gene × organ |
| `drug_organ_features.parquet` | 19,476 | one drug × organ × **action class** |

Seven numeric features per row, each from one named source, each with an
`*_observed` companion. The full column dictionary, with coverage, is
`atlas/FEATURES.md`.

## A2. Sources, pinned

`atlas/SOURCES.json` records the URL, byte count, SHA-256 and retrieval time of
every file. Versions: **Open Targets Platform 26.12**, **STRING v12.0**, HPA
consensus tissue RNA and single-cell RNA, Reactome current release, FDA
DILIrank version 2. CELLxGENE comes through the per-gene cache of v2, which
records its own query date. **PubChem is the one source not integrated**: its
PUG REST endpoint answered 503 on every attempt, and a source that cannot be
fetched reproducibly does not belong in a pinned manifest. It is listed as
missing rather than quietly dropped.

## A3. The three rules the matrix obeys

**Agonist, antagonist and inhibitor are never pooled.** Every feature is
computed per action class, so the matrix can carry the fact that a drug
activating a hepatic receptor and one blocking it are different evidence. From
ChEMBL and Open Targets mechanism data: 4,382 inhibitors, 1,200 agonists, 1,189
antagonists and the rest as `other`, which is kept rather than discarded.

**Missing is not zero.** 32,709 gene-organ pairs are *measured at zero* nTPM —
evidence of absence in that tissue — while 40,907 have no single-cell
measurement at all and 230,785 no CELLxGENE percentile. These are different
facts and the matrix stores them differently; a regression test builds both
cases and checks that the flag separates them.

**Provenance travels with the feature.** One source per column, written down in
`FEATURES.md`.

## A4. Coverage, and the asymmetry that matters

| feature | observed | share |
|---|---|---|
| HPA tissue nTPM | 241,944 | 100.0 % |
| HPA tissue specificity | 237,516 | 98.2 % |
| HPA single-cell nCPM | 201,038 | 83.1 % |
| CELLxGENE percentile | 11,160 | 4.6 % |
| STRING partners (≥ 700) | 190,584 | 78.8 % |
| STRING partners expressed in the organ | 182,701 | 75.5 % |
| Reactome pathways | 136,284 | 56.3 % |

The CELLxGENE layer is narrow by construction: its cache covers the ~1,000
genes that are drug targets here, HPA covers ~20,000. For the drugs the project
actually scores it is present for 835 of the 1,217 pilot drugs. **This is why
the ablation must be run per feature and not per drug** — a model given every
source would otherwise score better simply where CELLxGENE happens to exist.

## A5. The vascular layer

v2 reported a twelfth organ class, `vascular`, with no expression score at all.
It now has one: 728 genes scored, through aorta, coronary artery and tibial
artery in HPA and the corresponding UBERON terms in CELLxGENE. Endothelial
effects were previously invisible to every analysis in this project.

## A6. The hepatic slice and the DILIrank table

`results/atlas/hepatic_pilot.csv` — 1,217 drugs, built first as asked.

* DILIrank version 2 read from the FDA spreadsheet: **1,336 drugs, 217 most
  concern, 351 less, 414 none, 354 ambiguous** — the published figures exactly.
* 1,302 of 1,336 matched to ChEMBL through the Phase 1 normaliser (97.5 %).
* An independent second label source: **100** of those drugs carry an Open
  Targets hepatotoxicity warning (a boxed warning or a withdrawal).
* 1,100 have a FAERS hepatic row. FAERS sits in the table as `faers_*` — an
  **input of a different kind, to be ablated, never a label**.
* Split assigned now, by target set so a drug cannot be predicted from a
  sibling sharing its targets: 914 development, 303 held out, over 801 target
  sets. **Its outcomes were not read**; only these counts were printed.

**The 352 ambiguous drugs in this table are not negatives.** They carry their
own label. Treating undetermined causality as safety would teach a model to
call the unknown benign, which is the one failure this project cannot afford.

## A7. What Phase 2 does not yet contain

Pharmacokinetics (no reproducible public source identified yet, PubChem being
down), protein-level expression, and the mechanistic layer of Phase 6. The
matrix is the input to Phase 3, not a result in itself: **nothing here shows
that cellular information predicts anything.** That is the next phase's
question, and it is still open.

---

# Part B — the seven corrections from her v2.2 audit

### 1. The normalisation audit regenerated over all 49 quarters
It had been computed on the older three-quarter build (5,409,599 mentions).
Over twelve years: exact 16,348 substances / **62,306,259 mentions (93.0 %)**,
unmatched 429,905 / 4,311,408 (6.4 %), refused as ambiguous 436 / 190,923
(0.3 %), matched after stripping a salt 2,186 / 154,540 (0.2 %). 8,877 matched
substances share no word with the ChEMBL preferred name (1,236,993 mentions);
the largest are all correct (ALENDRONATE SODIUM → ALENDRONIC ACID, HUMIRA →
ADALIMUMAB), with the one known error unchanged and documented:
`VITAMIN D NOS` → ERGOCALCIFEROL, 79,952 mentions.

### 2. Missing ROR/PRR pairs, and H2 on identical pairs
A drug-organ pair with no signal row was being given a ratio of 1.0. That is an
imputation, and it made the four measures look more alike than they are. Such
pairs are now **dropped**, and the per-organ counts are printed (e.g. hepatic:
929 of 1,005 drugs have all four). On exactly the same pairs, the four measures
give:

| organ | mentions (v2) | case fraction | ROR | PRR |
|---|---|---|---|---|
| haematologic | +0.201 | **+0.330** | +0.330 | +0.330 |
| hepatic | +0.156 | **+0.191** | +0.192 | +0.192 |
| gastro | +0.123 | +0.176 | +0.176 | +0.176 |
| respiratory | +0.084 | +0.165 | +0.165 | +0.165 |
| ocular | +0.123 | +0.150 | +0.150 | +0.150 |
| skin | +0.189 | +0.144 | +0.144 | +0.144 |
| cardiac | −0.135 | −0.107 | −0.107 | −0.107 |

**H2 is refuted more cleanly than in v2.2.** With the imputation gone and the
pairs identical, ROR and PRR agree with the plain case fraction to three
decimals in every one of the eleven organs. Disproportionality adds nothing to
this question. What *does* change the answer is counting cases instead of
mentions: respiratory +0.081 [+0.016, +0.141], neuro +0.055 [+0.001, +0.109]
and haematologic +0.128 [+0.061, +0.191] all move by more than their interval.

### 3. Evaluated pairs separated from screening-positive pairs
The table now carries `is_screening_signal` and the statistics report both
counts. Drug-organ, suspect role: **24,506 pairs evaluated, 11,037 meeting the
criterion** (a ≥ 3 and ROR lower limit > 1). Drug-event: 1,559,630 evaluated,
802,527 positive. Concomitant: 23,712 evaluated, 15,485 positive. The earlier
reports quoted only the first number and called them signals.

### 4. Anatomy separated from whether there was a reaction at all
A term can name an organ without describing an adverse reaction. `event_nature`
now classifies every term as adverse_event / procedure / normal_finding /
investigation / not_an_event, and the organ column is filled **only** for an
adverse event naming exactly one organ. Over twelve years: 27,840,221 mentions
are adverse events, 352,488 are procedures (LIVER TRANSPLANT, DIALYSIS),
50,115 are investigations without a result, 12,812 are explicitly normal
results, and 19,126,176 are not events at all. Organ-mapped terms fell from
6,871 to **6,368** and the suspect pairs from 24,514 to 24,506 — small, and in
the right direction.

### 5. The data behind the bootstrap exported
`results/bootstrap_input.csv` (drug, target set, organ, expression score, all
four measures, and whether all four are present) and
`results/stratified_input.csv` (every stratum's fractions per drug and organ).
Both bootstraps can be rerun from these two files without FAERS.

### 6. Role differences paired, with multiple testing corrected
The primary-suspect-minus-concomitant difference is now computed **paired per
drug** and Holm-corrected over the eleven organs:

| organ | difference | 95 % interval | p Holm |
|---|---|---|---|
| respiratory | +0.192 | [+0.088, +0.293] | **0.011** |
| hepatic | +0.170 | [+0.082, +0.264] | **0.011** |
| haematologic | +0.139 | [+0.047, +0.227] | **0.027** |
| gastro | +0.107 | [+0.009, +0.207] | 0.304 |
| endocrine | +0.078 | [−0.019, +0.172] | 0.861 |
| renal, ocular, cardiac, neuro, skin, muscular | — | all cross zero | 1.000 |

So the role gradient survives correction for three organs, and gastro — which
looked like a difference before correction — does not. Note what this does
**not** say: the haematologic association is also present among concomitant
drugs alone (+0.179 [+0.089, +0.267]), and so is the cardiac negative
(−0.122 [−0.211, −0.035]). Those two are at least partly about which patients
receive which drugs, and the role gradient does not clear them.

### 7. The `drug_names.json` format repaired
`fetch_chembl.py` wrote a flat `{id: name}` cache while the readers expected
`{id: {"name": ..., "type": ...}}`, so a fresh run crashed with `'dict' object
has no attribute 'upper'`. Both shapes are now accepted (`load_preferred_names`,
`chembl.preferred_name`) and the fetcher writes the nested one.

---

## Tests

68 pass (`python3 -m pytest tests/`), 17 added in this version: the DILIrank
reader's rich-text and header traps, the ambiguous class never being a
negative, each of the five event natures, a procedure on an organ not counting
as a reaction of it, the action classes not pooling, measured-zero against
missing in the aggregation, and each tissue belonging to exactly one organ.

## What is still open

Her pharmacist pass over `results/event_mapping_full.csv`; 18 % of reported
events still unmapped; PubChem; the FDA's independent duplicate reports, which
have no key and are not removed; and the main one — **the matrix has not been
shown to predict anything yet**.

## What this project does not claim

A FAERS association is not causation and not an individual patient's risk. This
is research software, not a diagnostic or a medical recommendation.
