# Methodological decisions, and the corrections behind them

Every entry is dated, says what was decided, and says what made us decide it. A
correction stays in this file after it is fixed: a project that hides its
corrections cannot be checked.

## Data sources, with the version each result was computed from

| Source | Version used | Pinned how |
|---|---|---|
| FDA FAERS quarterly ASCII files | 2025Q3, 2025Q4, 2026Q1 | downloaded from `fis.fda.gov/content/Exports/faers_ascii_<quarter>.zip`; the quarter is part of the file name, and `foundation/fetch_quarter.py` keeps the archive layout |
| FAERS withdrawn-case lists | `DELETE<q>.txt` shipped inside each quarter | read from the quarter's own archive |
| ChEMBL (names, synonyms, parents, mechanisms) | ChEMBL web service, fetched 2026-12-28/29, cached in `data/chembl_*.json` | the cache files are the record; the API has no version header |
| CZ CELLxGENE expression (WMG v2) | queried 2026-12-28, cached per gene in `data/expression/` | the cache files are the record |
| openFDA `/drug/event.json` counts (old methodology only) | queried 2026-12-28 | kept only for the old-vs-new comparison |

The caches are not in git (they are hundreds of megabytes), so a result can be
reproduced from them but not from a clone alone. `make` rebuilds them.

## Decisions

**2026-12-28 — One organ per reported term, or none.** A term matching the
keyword lists of two organ systems (`CARDIAC ASTHMA`) is counted in neither.
Counting it in both lets one report raise two organs at once.

**2026-12-28 — An organ with no detected target gets no score, not a zero.**
A gene undetected in a tissue is not evidence of absence.

**2026-12-29 (correction) — Percentile ranks must be tie-aware.** The shipped
code ranked equal expression values by their position in the atlas file, so a
gene with zero expression everywhere scored 1.00 in one organ and 0.50 in
another. Ties now share a rank, and cell types where the gene is undetected are
excluded. Regression test:
`test_a_gene_with_no_expression_anywhere_scores_nothing`.

**2026-12-29 (correction) — openFDA counts mentions, not reports.** One report
listing three reactions contributes three. The field was renamed
`n_event_mentions`, and this is the reason the whole foundation was rebuilt from
the FDA's own case-level files.

**2026-12-29 — Fetch order must not select drugs.** FAERS was originally fetched
fewest-targets-first and stopped at 900 drugs, which left 551 of 562 graded
drugs with a single target. The remaining drugs were fetched; the benchmark went
from 562 to 1,021 drugs.

**2026-12-29 — One row per case, highest version, withdrawn cases removed.**
Within a single quarter this changes nothing: a quarter's DEMO file already
holds one row per case, and that quarter's withdrawn list names cases filed
earlier. Across the three quarters it removes 65,807 superseded rows and 2,997
withdrawn cases. So deduplication is a cross-quarter operation, and a pipeline
that only ever reads one quarter will not notice it is missing.

**2026-12-29 — Suspect and concomitant are kept apart.** Signals are computed
separately for cases where the drug was primary suspect, secondary suspect or
interacting, and for cases where it was concomitant. The concomitant table is
published as the comparison, not merged in.

**2026-12-29 — A salt collapses onto its ChEMBL parent; a name two molecules
claim is left unmatched.** `METOPROLOL TARTRATE` becomes `METOPROLOL`'s parent
id; a string that is the preferred name of one molecule and a synonym of another
resolves to the first; anything still ambiguous (121 names) is rejected rather
than guessed. 93.7 % of drug mentions matched, and the unmatched substances are
kept in the table with `match_type = 'unmatched'`.

**2026-12-29 — Events get three states, not two.** The old mapping left 71 % of
reported events in a silent "unmapped" bucket that mixed two different things.
Terms now land in an organ system, in a named non-organ category (medication
error, lack of efficacy, general symptom, psychiatric, infection, immune,
musculoskeletal, laboratory value) or in "unmapped", and the three are reported
separately. After the second pass of keywords: 37.7 % of events in an organ,
44.4 % non-organ, 1.2 % ambiguous, 16.7 % unmapped. The mapping is a keyword
mapping, not MedDRA's own hierarchy, which is licensed and cannot be shipped;
`results/event_mapping_review.csv` lists the 400 most reported terms with their
assignment so a pharmacist can correct it.

**2026-12-29 — A screening signal needs at least 3 cases and a ROR lower limit
above 1.** Both, not either.

**2026-12-29 (correction, v2.2) — keywords match at a word boundary.** Bare
substring matching put `DYSKINESIA` in the skin (it contains `SKIN`) and
`ADRENAL INSUFFICIENCY` in the kidney (it contains `RENAL`). Regression tests
cover both.

**2026-12-29 (correction, v2.2) — anatomy outranks a generic symptom.** Only a
product or usage issue, and a lack of effect, outrank an organ now, because
those name the circumstance. `PULMONARY OEDEMA`, `EYE PAIN`, `EYE SWELLING`,
`RENAL PAIN` and `AUTOIMMUNE HEPATITIS` had all been filed as non-organ events.

**2026-12-29 (v2.2) — medical validation lives outside the code.**
`foundation/medical_review.csv` holds a pharmacist's decisions, which outrank
the keyword lists, and `results/event_mapping_full.csv` lists every term with
the source of its assignment. The keywords are code; the review is evidence that
someone looked.

**2026-12-29 (v2.2) — every correlation is reported with a grouped-bootstrap
interval.** Resampling target sets rather than drugs. The protocol had required
this and v2.1 did not do it.

**2026-12-29 (v2.2, negative result) — hypothesis H2 is not supported.** ROR and
PRR rank drug-organ pairs the same way the plain case fraction does (Spearman
between ROR and PRR 0.998 over 24,514 pairs); their correlations with the
biological score differ by less than one interval width. Disproportionality
adds nothing to this particular question, and the comparison stays in the
report rather than being dropped.

**2026-12-29 (v2.2) — a name two molecules claim is never resolved by stripping
its salt.** The cost is measured: 436 substances refused, coverage 93.7 % to
93.3 %. Prodrug esters (`CILEXETIL`, `MEDOXOMIL`, `AXETIL`, `DISOPROXIL`, ...)
are stripped the way salts are, because FAERS reports the active moiety and
ChEMBL lists the marketed ester.

**2026-12-29 (v2.2) — twelve years, with the schema changes handled explicitly.**
2014Q1-Q2 have no `prod_ai`; before 2014Q3 the sex column is `gndr_cod`; 2014Q1
repeats a column name inside one file. Rows the reader cannot parse are counted
(zero across all 49 quarters) rather than silently ignored, and every archive's
SHA-256 is in `foundation/SOURCES.json`.

**2026-12-29 (v2.2) — what deduplication does NOT do.** It removes superseded
versions of a case and withdrawn cases. It does not remove the independent
duplicate reports the FDA itself warns about, because FAERS gives no reliable
key for them. Stated rather than implied.

## What these numbers are not

A disproportionality signal says that an event is reported more often with a
drug than with the rest of the database. It is not a causal relation, not an
incidence, and not a risk for any individual patient. Reporting is voluntary,
biased by attention, indication and time on the market, and a drug's absence
from a signal table is not evidence that it is safe.

---

## v2.3 — Phase 2 (biological atlas) and the v2.2 audit corrections — 2026-12-30

### Decisions

**2026-12-30 — agonist, antagonist and inhibitor are never pooled.** Every
feature in the matrix is computed per action class. An unrecognised ChEMBL
action type goes to `other` and is kept, because dropping it would silently
remove drugs rather than mark them.

**2026-12-30 — missing is not zero, and the matrix must be able to say which.**
Every numeric feature carries an `*_observed` flag. A gene measured at zero
nTPM in a tissue is evidence of absence there; a gene with no row in that
source is not evidence of anything. Regression test:
`test_a_measured_zero_and_a_missing_value_are_told_apart`.

**2026-12-30 — the pancreas is counted as `endocrine`, not `gastro`.** It is
both; the choice is arbitrary and is written down here rather than left in the
code. Each tissue belongs to exactly one organ, and a test enforces it.

**2026-12-30 — ototoxicity has no organ class in this project.** Open Targets
toxicity classes map to an organ only where one of the twelve classes fits;
otherwise they map to `None`. Inventing an organ would invent a label.

**2026-12-30 — PubChem is recorded as missing, not quietly dropped.** Its PUG
REST endpoint answered HTTP 503 on every attempt. A source that cannot be
fetched reproducibly cannot go into a pinned manifest, so the report says so.

**2026-12-30 — the DILIrank ambiguous class is not a negative.** The 354 drugs
whose causality could not be determined carry their own label and are excluded
from any positive/negative split. Her rule, and the one failure this project
cannot afford: a model that reads "undetermined" as "safe".

**2026-12-30 — the hepatic held-out split is assigned by target set, now,
before any model exists**, so the pilot cannot be tuned against its own test
set later. Only the group counts were printed; the outcomes of the held-out
part were not read. 914 development, 303 held out, 801 target sets, seed
20261230.

**2026-12-30 — FAERS stays in the pilot table as an input of its own kind.**
Columns are prefixed `faers_*`, kept apart from `feature_*` and `label_*`, and
are to be ablated. The project's own pharmacovigilance output is not allowed to
become its label.

### Corrections

**2026-12-30 — the normalisation audit had been computed on the old
three-quarter build.** Regenerated over all 49 quarters: exact 93.0 % of
62.3 M mentions, unmatched 6.4 %, refused as ambiguous 0.3 %, salt-stripped
0.2 %.

**2026-12-30 — a drug-organ pair with no signal row was given a ratio of
1.0.** That is an imputation and it made the four measures look more alike than
they are. Such pairs are now dropped and the per-organ complete counts printed.
On identical pairs, ROR and PRR match the plain case fraction to three decimals
in all eleven organs — H2 is refuted more cleanly than before.

**2026-12-30 — evaluated pairs were being reported as signals.** The table now
carries `is_screening_signal` and both counts are reported: 24,506 drug-organ
pairs evaluated, 11,037 meeting the screening criterion.

**2026-12-30 — a term naming an organ is not necessarily an adverse reaction
of it.** `event_nature` separates adverse_event / procedure / normal_finding /
investigation / not_an_event, and the organ column is filled only for an
adverse event naming exactly one organ. LIVER TRANSPLANT and LIVER FUNCTION
TEST NORMAL no longer count as hepatic reactions. 352,488 mentions are
procedures, 12,812 explicitly normal results.

**2026-12-30 — the role difference was neither paired nor corrected for
multiple testing.** It is now computed paired per drug with a bootstrap p and
Holm correction over eleven organs. Respiratory (+0.192, p Holm 0.011),
hepatic (+0.170, 0.011) and haematologic (+0.139, 0.027) survive; gastro
(+0.107) does not.

**2026-12-30 — `fetch_chembl.py` wrote a flat `{id: name}` cache that the
readers could not parse** (`'dict' object has no attribute 'upper'`). Both
shapes are now accepted and the fetcher writes the nested one.

**2026-12-30 — the DILIrank spreadsheet reader read the wrong columns twice.**
A rich-text shared string holds several `<t>` elements, and counting those
instead of `<si>` shifted every later index, so the header came back as a drug
name; and the published file has a title row above the header. Both are
regression-tested.

### Pinned sources added in this version

Open Targets Platform **26.12**, STRING **v12.0**, HPA consensus tissue RNA and
single-cell RNA, HPA main table, Reactome current release
(`UniProt2Reactome_All_Levels`), FDA **DILIrank version 2**. URL, bytes,
SHA-256 and retrieval time for each are in `atlas/SOURCES.json`.

---

## Phase 3 — the DILI prediction pilot — 2026-12-30

**2026-12-30 — the protocol was written and committed before the first model
was fitted** (`dili/PROTOCOL_PHASE3.md`, commit `8fe919a`). The question, the
labels, the five feature blocks, the splitting rule, the algorithms, the
metrics and what would count as a negative result were all fixed with no
performance number in existence. Nothing in it was changed afterwards.

**2026-12-30 — ChEMBL is the structure source, because PubChem is still
down.** Its gateway answers 504 for batches of 20 or more ids, so structures
are fetched ten at a time; 1,085 of 1,217 drugs (89.2 %) have a canonical
SMILES and RDKit parsed every one of them.

**2026-12-30 — the five liver cell types are built from two independent
sources, in separate columns**: CELLxGENE (mean expression, fraction of cells
expressing, within-liver rank) and HPA single-cell (nCPM). Keeping them apart
means a disagreement between atlases stays visible instead of being averaged
away.

**2026-12-30 — the protocol's grouping contingency fired, and the
pre-specified fallback was used.** Connected components of "shares a generic
scaffold or a target set" put 46.2 % of the drugs in one component, over the
15 % limit the protocol set in advance, because chaining through shared target
sets merges unrelated families. The fallback written into the protocol —
grouping by generic Bemis-Murcko scaffold alone, largest group 9.5 % — is what
the models use. Both are kept in the table (`group`, `component`). This was
decided before any model ran.

**2026-12-30 — the drugs with no target are examined, not dropped.** 366 of
them: 126 with no ChEMBL mechanism record, 102 with a target in another
organism, 91 with a target that did not map to a gene, 43 with a mechanism that
has no protein target, 4 with a protein family. An antibacterial has no human
cellular route; that is biology, and it is never counted as a cellular model's
failure.

**2026-12-30 — the post-hoc diagnostics are labelled exploratory**
(`dili/diagnostics.py`), because they were added after the pre-specified
results were seen. They answer one question those results raised: how many
targets a drug has is itself predictive (AUROC 0.64), which is a measure of how
studied a molecule is rather than of its biology, and any future claim about
cellular information has to be made against that.

### Results, including the negative one

**2026-12-30 — the headline result is negative and is reported as the
headline.** Adding the cellular block to chemistry plus pharmacology changes
AUPRC by +0.0008 [−0.008, +0.009], p = 0.84 (random forest); +0.0002, p = 0.94
(logistic); +0.0069, p = 0.34 (gradient boosting). The cellular block alone
reaches 0.792 against a 0.648 baseline, so it carries signal — it carries
almost the same signal chemistry and pharmacology already carry.

**2026-12-30 — one of six comparisons excludes zero and is reported as a hint,
not a finding.** On the stricter label, logistic regression gives +0.025
[+0.006, +0.046], p = 0.007. With two labels and three algorithms that is about
what chance produces, and it is written down as such rather than promoted.

**2026-12-30 — the FAERS model is kept separate and its gain is not called
prediction.** It reaches 0.876, but DILIrank labels come from drug labels,
which are written partly in response to the same reports, so the gain is at
least partly circular.

**2026-12-30 — the ProTox comparison states an unquantified overlap.**
ProTox-II's hepatotoxicity model (carried into ProTox 3.0) was trained on
DILIrank and NIH LiverTox; its reported AUROC of 0.86 cross-validated and 0.91
external cannot be compared with our 0.752 without knowing the overlap, and the
publication gives the compound list only in a supplementary table. Reported as
unquantified, with no claim in either direction.

### Audit files refreshed, as asked

`results/old_vs_new.json` (recomputed on the corrected signals),
`results/drug_organ_signals_suspect.csv` (24,506 pairs with the evaluated /
screening-positive distinction), and both README figures, which now show the
grouped-bootstrap intervals of v2.3 instead of the old p-values
(`foundation/make_figures_v23.py`).
