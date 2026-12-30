# adverse-cell-map

**Does the cell-type expression of a drug's target predict the organ where its adverse effects are reported?**

A benchmark on 1,021 approved drugs says: weakly, and only for some organs.

This repository tests an idea that is widely used but, as far as I can tell, rarely
measured at scale. A drug acts where its molecular target is expressed, so if the target
is also expressed in the heart or the kidney, that is where unwanted effects should
appear. Tools such as [drug2cell](https://github.com/Teichlab/drug2cell) score cell types
this way and report convincing case studies; its authors propose applying the idea to
whole-body atlases to predict adverse effects. This repository does that, on every
approved drug whose target could be mapped, and grades the answer against what is actually
reported to regulators.

## Result

![top-1 accuracy against the baselines](results/top1_accuracy.png)

Asked which organ class a drug's reported events mostly fall in, the target-expression
score is right 16.3 % of the time. That beats picking an organ at random (9.2 %), so the
idea is not empty. It is beaten decisively by answering "gastrointestinal" every single
time (41.9 %), because nausea and diarrhoea are reported for almost every drug.

![per-organ correlation](results/per_organ_correlation.png)

Per organ, with p values corrected for testing eleven organs at once, the score holds up
for skin (ρ = 0.189), blood (0.186), liver (0.133), eye (0.125) and the gut (0.118). It is
significantly **negative** for the heart (ρ = −0.130): drugs with a high cardiac score are
largely the drugs given to cardiac patients, so their cardiac reports come from the
disease rather than from the drug. Kidney, nervous system, muscle and endocrine show
nothing at all.

The correlations are real but small. None of them would support a prediction about an
individual drug.

## Six explanations, tested

`confounding_tests.py` and `further_tests.py` run these; the outputs are in `results/`.

**1. Indication confounding.** Dropping, for each organ, the drugs whose ATC class is
prescribed for that organ system should repair the correlation if reports simply follow
the disease. It barely moves: the heart goes from −0.130 to −0.114.

**2. Atlas coverage bias.** An organ represented by many cell types wins a
max-over-cell-types score by chance alone. Scoring organs by a cell-weighted mean and
ranking organs within each gene makes things worse: top-1 drops from 16.3 % to 12.5 %.

**3. Unreliable detection of the target.** Keeping only drugs whose target is clearly
detected somewhere in the atlas changes nothing: 16.1 % against 16.3 %.

**4. A cleaner ground truth.** Spontaneous reports are confounded by the treated disease,
so the study was repeated against the official label, which is the regulator's own
attribution. On 858 drugs with usable label text the score separates labelled from
unlabelled organs at an AUC of 0.45 to 0.59, barely above chance. Labels turn out to be a
poor discriminative truth of their own: they mention gastrointestinal effects for 742 of
823 drugs.

**5. Does the drug reach the organ?** Expression says nothing about distribution. For the
nervous system this is testable: keeping only drugs whose chemistry suggests they cross
into the brain should improve the neurological correlation. It does not (ρ = −0.068 for
penetrant drugs against −0.115 for non-penetrant ones).

**6. Are the drugs independent observations?** Most of these drugs have one mapped target
and many share it, so the correlations count the same biology more than once. Collapsing
the 1,021 drugs into their 416 distinct target sets leaves the main findings standing:
liver 0.233, blood 0.203, skin 0.168, heart −0.127. The respiratory and gut correlations
do not survive, so those two were largely pseudo-replication.

## What this adds up to

The hypothesis is not empty and it is not enough. Target expression carries real
information about skin, blood, liver and eye effects, survives collapsing drugs onto their
targets, and is useless or misleading for the heart, kidney, nervous system and muscle.
None of the five obvious repairs rescues the organs where it fails. The case studies in
the literature are real; what this measures is how far they generalise, which is not very
far.

## Phase 1: the data foundation (`foundation/`)

The results above were computed from openFDA's aggregate term counts, which
count event *mentions* and mix every role a drug can play in a report. The
project is being rebuilt from the FDA's own quarterly case-level files, so that
a case counts once and a drug reported as a suspect is told apart from one taken
alongside. That work lives in `foundation/`, does not touch the code above, and
is documented in:

* [`PROTOCOL.md`](PROTOCOL.md) — the protocol, written before the work
* [`DECISIONS.md`](DECISIONS.md) — every methodological decision and correction, dated
* [`foundation/REPORT.md`](foundation/REPORT.md) — v2.1: what was built, the numbers, the problems found, the tests, and the old methodology against the new one
* [`foundation/REPORT_v2.2.md`](foundation/REPORT_v2.2.md) — v2.2: the seven mapping faults and their fixes, twelve years of FAERS, grouped-bootstrap intervals, hypothesis H2 tested, and the strata

The short version, now on twelve years of FAERS (2014 to 2026Q1, 16.3 million
cases) and 1,019 drugs, with intervals from resampling target sets: blood
+0.302 [0.226, 0.379], liver +0.175 [0.094, 0.258], gut +0.167, lung +0.153,
eye +0.145, skin +0.140 [0.002, 0.262], and the heart negative at −0.118
[−0.206, −0.028]. The expression score names the most reported organ for 19.4 %
of drugs, against 29.7 % for answering "nervous system" every time.

The internal control that matters: when the drug is the report's **primary
suspect** the liver association rises to +0.238, and when the same drug is
merely a **concomitant** medication it falls to +0.059 with an interval crossing
zero. Lung and gut behave the same way. Blood and the heart do not — they hold
up even among concomitant medications, so those two are at least partly about
which patients receive which drugs.

A disproportionality signal is not a causal relation and not a risk for any
individual patient.

## Phase 2: the biological atlas (`atlas/`)

A reproducible matrix of **241,945 gene-organ rows** and **19,476 drug-organ-action-class
rows**, built from pinned releases of the Human Protein Atlas, Open Targets
Platform 26.12, STRING v12.0, Reactome, ChEMBL and CELLxGENE. Agonist,
antagonist and inhibitor effects are kept apart; every feature carries its
provenance (`atlas/FEATURES.md`) and an `observed` flag, so a gene *measured at
zero* in a tissue is never confused with a gene that was never measured. The
vascular layer, reported without a score in v2, now has one.

The hepatic slice was built first: `results/atlas/hepatic_pilot.csv` joins 1,217
drugs to the FDA's **DILIrank v2** (217 most concern / 351 less / 414 none /
**354 ambiguous, which are not negatives**) and to Open Targets hepatotoxicity
warnings. The held-out split is already assigned, by target set, and its
outcomes have not been read. **No model is trained in this version.**

Report: `atlas/REPORT_PHASE2.md`, which also documents the seven corrections
made to the Phase 1 results in v2.3.

## Phase 3: the DILI prediction pilot (`dili/`)

**The answer to the question this phase asked is no.** Cellular information, as
represented here, adds nothing measurable to a model that already knows the
drug's chemistry and its target pharmacology: +0.0008 AUPRC
[−0.008, +0.009], p = 0.84 for the random forest, and the same for the other
two algorithms. Removing the cellular block from the integrated model costs
nothing; removing chemistry costs the most.

The models themselves work — grouped 5-fold cross-validation over 582 drugs,
AUPRC 0.834 against a 0.648 baseline, AUROC 0.752 — and the cellular block on
its own reaches 0.792, above chemistry alone. It carries signal; it carries
*the same* signal. Those are different claims and the report keeps them apart.

![what each feature block buys](results/dili/feature_blocks.png)

The protocol (`dili/PROTOCOL_PHASE3.md`) was committed before the first model
was fitted, the held-out quarter was never opened, the 354 ambiguous DILIrank
drugs were excluded rather than counted as negatives, and the comparison with
ProTox states what matters about it: ProTox's hepatotoxicity model was trained
on DILIrank, so scoring it on DILIrank is not independent validation.

Full results, including the sensitivity analysis and the post-hoc diagnostics:
`dili/REPORT_PHASE3.md`.

## What the pipeline does

| step | source | what comes out |
|---|---|---|
| `build_drug_table.py` | ChEMBL `mechanism` | 1,575 approved drugs → target genes, each signed agonist (+) or inhibitor (−) |
| `fetch_expression.py` | CZ CELLxGENE expression API | mean expression and fraction of expressing cells per (tissue, cell type) for 1,001 target genes, 61 tissues |
| `fetch_faers.py` | openFDA (FAERS) | reported adverse events per drug |
| `fetch_labels.py` | openFDA drug labels | the official adverse-reaction text per drug |
| `run_benchmark.py` | — | organ scores, organ event shares, the accuracy table and per-organ correlations |
| `confounding_tests.py`, `further_tests.py` | ChEMBL ATC and properties | the six tests above |

No atlas download is needed: the expression API answers one gene at a time, about 1 MB
each, so the whole study fits on a laptop. ChEMBL's public API is slow (~25 s per call), so
every step caches to disk and can be stopped and resumed.

### What a "report" is here, exactly

This matters, and it is easy to get wrong. openFDA is asked for the number of reports
mentioning each adverse-event term, and those counts are then added up. **The total counts
mentions, not reports**: one report listing nausea, dizziness and headache contributes
three. The per-organ figures are therefore shares of reported events, not incidence, and
only the 200 most frequent terms per drug are retrieved, so the tail is missing. FDA also
states plainly that a drug and an event appearing in the same report does not establish
that the drug caused the event. Nothing here is a causal claim, and the field is called
`n_event_mentions` rather than `n_reports` for that reason.

### Design decisions worth knowing

- **Scores are percentile ranks, not raw expression**, so a gene that is loud everywhere
  does not win every organ.
- **Equal expression values get equal ranks.** Ranking by position would settle ties by the
  order the atlas happens to return tissues in. This was a bug in the first version: a gene
  with no expression anywhere could be handed the top rank in one organ.
- **Cell types where the gene is not detected are left out, not ranked at the bottom**, and
  an organ with no detected target scores nothing rather than zero.
- **An organ takes its most affected cell type**, and a drug's targets are then averaged,
  so having many targets is not rewarded by itself.
- **Cell types below 100 cells are dropped**, and the ontology root (`CL:0000000`) and the
  per-tissue totals are excluded — both would otherwise outrank every real cell type.
- **An event naming two systems is counted in neither.** `CARDIAC ASTHMA` matches both the
  heart and the lung, and counting it twice would make two organs rise on one report.
- **A drug needs at least 200 event mentions** before it is graded.
- **Adverse event terms are matched by a curated keyword list** (`src/advcell/organs.py`),
  because MedDRA's own hierarchy is licensed and cannot be shipped here.

## Running it

```sh
pip install -r requirements.txt
make            # everything: v2, the data foundation and the atlas
make foundation # Phase 1 only (downloads 49 FAERS quarters, ~12 GB)
make atlas      # Phase 2 only (HPA, Open Targets, STRING, Reactome, DILIrank)
make test       # 68 unit and regression tests
```

The first full run takes a few hours, most of it waiting on ChEMBL and on the
FAERS archives. `make atlas` alone takes about forty minutes. Memory: the FAERS
stages need `DUCKDB_MEMORY` set below the machine's RAM (6 GB works on 15 GB).

## Limitations

These are the ones I know about and have not fixed.

- **Event terms are matched by keyword, not by a medical ontology.** A validated
  term-to-organ mapping would be better than my keyword lists, and ambiguous terms are
  dropped rather than adjudicated.
- **Label text is matched the same way**, so a sentence saying an effect was *not* observed
  counts as if it were.
- **RNA is not protein.** The atlas measures transcripts; the drug binds a protein.
- **The direction of the effect is collected but not used in the score.** Agonist and
  inhibitor are recorded per target and have opposite clinical meaning; the score treats
  them alike.
- **Brain penetration is approximated** from four physicochemical rules of thumb, not from
  measured distribution data.
- **Reports reflect attention, prescription volume and litigation**, not only biology.
- **The data sources are live.** ChEMBL, CELLxGENE and openFDA all change under the same
  URLs, so a rerun months from now will not reproduce these numbers exactly.
- **The drug set is whatever could be mapped**, which skews towards small molecules with a
  single well-annotated target.

## Data sources

Phase 2 adds, with URL, byte count and SHA-256 pinned in `atlas/SOURCES.json`:
Human Protein Atlas (consensus tissue RNA, single-cell RNA, main table), Open
Targets Platform **26.12** (`target_safety_event`, `drug_warning`,
`drug_mechanism_of_action`), STRING **v12.0**, Reactome
(`UniProt2Reactome_All_Levels`) and the FDA's **DILIrank version 2**. PubChem is
not integrated: its REST endpoint answered 503, and a source that cannot be
fetched reproducibly does not belong in a pinned manifest.


[CZ CELLxGENE Discover](https://cellxgene.cziscience.com/) ·
[ChEMBL](https://www.ebi.ac.uk/chembl/) ·
[openFDA](https://open.fda.gov/)

## Licence

All rights reserved. See [LICENSE](LICENSE). Readable, not reusable.
