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
