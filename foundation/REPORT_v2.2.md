# Phase 1, v2.2 — corrections, validation, and twelve years of FAERS

v2.1 was audited and seven wrong term assignments were found. Every one of them
reproduced by running the shipped code. This version fixes them, puts a
confidence interval on every correlation, tests a hypothesis the protocol had
stated but never tested, and extends the data from three quarters to twelve
years. **No model has been trained and no interface built**, by design: the
point of this version is to show the pharmacovigilance foundation is sound
before the biological atlas is integrated.

---

## 1. The faults, each reproduced and each with a regression test

| Reported term | v2.1 said | cause | v2.2 says |
|---|---|---|---|
| `PULMONARY OEDEMA` | general symptom | a generic word outranked anatomy | respiratory |
| `EYE PAIN` | general symptom | the same | ocular |
| `EYE SWELLING` | general symptom | the same | ocular |
| `RENAL PAIN` | general symptom | the same | renal |
| `BONE MARROW FAILURE` | musculoskeletal | `BONE` matched first | haematologic |
| `DYSKINESIA` | ambiguous | `SKIN` matched inside `DYSKINESIA` | neuro |
| `ADRENAL INSUFFICIENCY` | ambiguous | `RENAL` matched inside `ADRENAL` | endocrine |
| `AUTOIMMUNE HEPATITIS` | immune | a category outranked anatomy | hepatic |

Two root causes, both fixed in `foundation/event_mapping.py`:

1. **Keywords matched bare substrings.** They now match at a word boundary, as
   a whole word or a word prefix: `HEPAT` still reaches `HEPATITIS` and
   `HEPATIC`, while `SKIN` no longer reaches `DYSKINESIA` and `RENAL` no longer
   reaches `ADRENAL`.
2. **Precedence was wrong.** Only the two *circumstance* categories — a product
   or usage issue, and a lack of effect — now outrank an organ, because
   `INJECTION SITE PAIN` is about the injection. Everything else is checked
   after the organ lists.

Three more changes follow from the audit:

* a term may legitimately name **two** systems (`HEPATORENAL SYNDROME`), which
  is recorded, reported and kept out of the primary analysis rather than
  guessed at;
* 32 terms that no keyword can settle are written out by hand in `TERM_RULES`,
  which is the part to read first when checking the mapping;
* **automatic classification and medical validation are now separate.** A
  pharmacist's decisions go in `foundation/medical_review.csv`, outside the
  code, and outrank the keywords. `results/event_mapping_full.csv` lists **all
  23,120 terms** with their assignment and where it came from (`keyword`,
  `explicit_rule`, `medical_review`, `none`), not only the top 400.

Effect on coverage, over twelve years of reporting: organ **41.7 %** of
reported events (was 37.7 % on three quarters), a non-organ category 40.4 %,
unmapped 18.0 %, and no term left in the "matched three systems" bucket.

## 2. The data: 2014 to 2026Q1

Every quarterly release from 2014Q1 to 2026Q1, 49 archives, 2.86 GB, each with
its SHA-256 recorded in `foundation/SOURCES.json` — the FDA reissues quarters,
so a file name does not identify what was processed.

| | |
|---|---|
| DEMO rows read | 19,062,781 |
| rows the reader could not parse | **0** (counted, not ignored) |
| cases kept, one row per case | 16,276,410 |
| superseded versions dropped | 2,786,371 |
| withdrawn case ids listed | 91,385 |
| drug rows | 60,896,910 |
| ingredient rows after splitting combinations | 66,963,130 |
| distinct substances | 448,875 |
| drug mentions matched to ChEMBL | 93.3 % |
| reaction rows | 47,381,812 over 23,120 terms |
| cases with a suspect drug | 16,088,643 |
| drugs appearing as a suspect | 2,658 |
| drug–event signals (suspect) | 1,559,630 |
| drug–organ signals (suspect / concomitant) | 24,514 / 23,726 |

The schema moved over the years and the build handles it explicitly: before
2014Q3 the sex column was `gndr_cod`, 2014Q1–Q2 have no `prod_ai` at all (those
rows fall back to the reported name), and 2014Q1 repeats a column name inside
one file, which no CSV reader accepts — the header is read directly and
duplicate names are made unique.

## 3. Every correlation now has an interval, from resampling target sets

Drugs that share molecular targets are not independent observations. Every
number below comes from a bootstrap that resamples **target sets** (416 of them
across 1,019 drugs), not drugs.

| organ | mentions (v2) | case fraction | ROR | PRR |
|---|---|---|---|---|
| haematologic | +0.187 [0.095, 0.280] | **+0.302 [0.226, 0.379]** | +0.315 [0.240, 0.392] | +0.315 |
| hepatic | +0.133 [0.050, 0.217] | **+0.175 [0.094, 0.258]** | +0.185 [0.103, 0.270] | +0.185 |
| gastro | +0.120 [0.023, 0.213] | **+0.167 [0.077, 0.259]** | +0.175 [0.085, 0.270] | +0.175 |
| respiratory | +0.083 [−0.006, 0.178] | **+0.153 [0.076, 0.232]** | +0.162 [0.084, 0.242] | +0.162 |
| ocular | +0.125 [0.032, 0.208] | **+0.145 [0.059, 0.228]** | +0.145 [0.055, 0.230] | +0.145 |
| skin | +0.190 [0.049, 0.306] | **+0.140 [0.002, 0.262]** | +0.143 [0.010, 0.258] | +0.143 |
| neuro | −0.007 | +0.045 [−0.049, 0.143] | +0.049 | +0.049 |
| renal | −0.006 | +0.012 [−0.128, 0.158] | +0.020 | +0.020 |
| endocrine | −0.002 | +0.007 [−0.100, 0.110] | −0.008 | −0.008 |
| muscular | −0.030 | −0.042 [−0.126, 0.034] | −0.034 | −0.034 |
| cardiac | −0.133 [−0.223, −0.039] | **−0.118 [−0.206, −0.028]** | −0.110 [−0.199, −0.017] | −0.110 |

Six organ systems have an interval clear of zero (blood, liver, gut, lung, eye,
skin), and the heart's **negative** association is clear of zero too. On three
quarters, skin did not survive this test and the heart's negative did not
either; on twelve years both do. Skin's interval still nearly touches zero.

The difference between the old and new methodology, paired on the same drugs
and the same target sets, is certain for only three systems: blood +0.116
[0.055, 0.175], lung +0.070 [0.007, 0.130], and nervous +0.052 [0.000, 0.105].
Everything else, **including skin's apparent fall**, is within the noise. That
corrects what v2.1's report implied.

## 4. Hypothesis H2, tested at last

The protocol predicted that a disproportionality measure would depend less on
events that are simply reported often. v2.1 never tested it: it used the share
of a drug's cases, not ROR or PRR. Tested now, across all four measures:

**H2 is not supported.** ROR and PRR rank drug–organ pairs almost identically
to the plain case fraction — Spearman between ROR and PRR across the 24,514
organ-level pairs is 0.998, and their correlations with the biological score
differ from the case fraction's by less than the width of any interval (e.g.
liver +0.185 vs +0.175, blood +0.315 vs +0.302). For this question, the extra
machinery buys nothing. The reason is structural: when a drug accounts for a
small share of the database, ROR and PRR are monotone transforms of each other
and nearly monotone in the case fraction.

This is a negative result and it stays in the report.

## 5. Does the indication, the role, or the patient change the answer?

| stratum | liver | blood | skin | gut | lung | heart |
|---|---|---|---|---|---|---|
| all suspect roles | +0.175 * | +0.302 * | +0.140 * | +0.167 * | +0.153 * | −0.118 * |
| **primary suspect only** | **+0.238 \*** | +0.319 * | +0.124 * | +0.139 * | +0.165 * | −0.118 * |
| **concomitant only** | +0.059 | +0.179 * | +0.130 | +0.035 | −0.029 | −0.122 * |
| indication's organ dropped | +0.172 * | +0.303 * | +0.105 | +0.150 * | +0.128 * | −0.114 * |
| under 65 / 65 and over | +0.182 * / +0.151 * | +0.311 * / +0.298 * | +0.164 * / +0.074 | +0.178 * / +0.145 * | +0.147 * / +0.148 * | −0.098 * / −0.080 |
| female / male | +0.161 * / +0.161 * | +0.296 * / +0.290 * | +0.149 * / +0.127 * | +0.160 * / +0.185 * | +0.123 * / +0.161 * | −0.120 * / −0.094 * |
| filed 2025 / 2026 | +0.156 * / +0.181 * | +0.277 * / +0.228 * | +0.110 / +0.104 | +0.166 * / +0.144 * | +0.131 * / +0.139 * | −0.055 / −0.042 |

`*` = the interval excludes zero.

**The strongest evidence in the project so far is the first three rows.** When
the drug is the *primary suspect*, the liver association rises to +0.238; when
the same drug is only a *concomitant* medication — present in the report but
not suspected — it falls to +0.059 and the interval crosses zero. Lung and gut
behave the same way (−0.029 and +0.035 as concomitants). An association that
tracks how confidently the report attributes the event is behaving the way a
real effect should, and not the way a reporting artefact would.

Two signals do **not** behave that way, and that is the finding to be careful
about: **blood keeps +0.179 and the heart keeps −0.122 even among concomitant
medications**, where the reporter did not suspect the drug at all. For those
two, the association is at least partly about which patients receive which
drugs, not about what the drugs do.

Dropping every case whose own reported indication names the same organ as the
event changes almost nothing (liver +0.172, blood +0.303), so the therapeutic
indication is not the explanation — except for skin, which loses its
significance under that filter.

Age, sex and filing year do not change the picture. Skin is the least stable
signal across strata, the heart's negative weakens in the two most recent years.

## 6. The drug standardisation, audited

93.3 % is coverage, not accuracy, as the audit pointed out.
`results/drug_mapping_audit.csv` is a stratified sample (most-reported exact
matches, randomly drawn exact matches, every salt-stripped match, every refusal,
most-reported unmatched substances) with ChEMBL's own preferred name beside the
reported string, for manual checking.

Automatic check: 807 matched substances share no word with ChEMBL's preferred
name (64,762 mentions on three quarters). Inspected, nearly all are correct —
`ALENDRONATE SODIUM` → `ALENDRONIC ACID`, `DIVALPROEX SODIUM` → `VALPROIC
ACID`, `CLAVULANATE POTASSIUM` → `CLAVULANIC ACID`. Two classes are genuinely
imperfect and are declared: `VITAMIN D` and `VITAMIN D NOS` resolve to
ergocalciferol (9,959 mentions), which is one form of vitamin D and not the
unspecified one; and `DEUTETRABENAZINE` resolves to `TETRABENAZINE`, a
different product with the same active moiety.

Two changes to the matching itself:

* **a name two molecules claim is never handed to a third by stripping a salt.**
  `match()` now refuses it. The cost is measured: 436 substances refused, and
  coverage fell from 93.7 % to 93.3 %. `TENOFOVIR` and `MYCOPHENOLATE` are
  refused this way, correctly — the two tenofovir prodrugs are not
  interchangeable.
* **prodrug esters are stripped as salts are.** FAERS reports the active moiety
  (`CANDESARTAN`) while ChEMBL lists the marketed ester (`CANDESARTAN
  CILEXETIL`); `CILEXETIL`, `MEDOXOMIL`, `AXETIL`, `DISOPROXIL` and others were
  added, which recovered candesartan, olmesartan and cefuroxime among others.

## 7. What is in the archive, so the audit can go further

The audit could not reproduce the processing because the archive carried no
intermediate data. Three files now travel with it, and every number in sections
3 to 5 can be recomputed from them without downloading 2.86 GB of FAERS:

* `results/drug_organ_signals_suspect.csv` — all 24,514 organ-level signals
  with the full 2x2 table (a, b, c, d) and ROR and PRR with their limits, so
  the disproportionality arithmetic can be checked line by line;
* `results/event_mapping_full.csv` — all 23,120 reported terms with their
  assignment, state and source;
* `results/drug_mapping_audit.csv` — the stratified sample of drug matches.

`results/statistics_v22.json`, `results/stratified.json` and
`results/old_vs_new.json` hold every figure quoted here.

## 8. Reproducibility

* `requirements.txt` now pins `duckdb==2.0.1` and `pytest==9.1.1`.
* `make foundation` runs the whole Phase 1 pipeline; `make quarters` downloads
  every quarter from 2014.
* `foundation/fetch_chembl.py` builds the three ChEMBL caches that v2.1
  consumed but no script produced. Verified against the live API: 4,225
  approved molecules, 43,879 names.
* `foundation/SOURCES.json` records url, size, SHA-256 and fetch date for all
  49 archives.
* Unparsable rows are counted per table and reported (`rejected_*_rows`,
  all zero here) instead of being silently ignored.
* The FAERS fetch no longer orders drugs by their number of targets, the order
  that once filled the benchmark with single-target drugs.
* **51 tests**, 18 of them regression tests written for the faults above.

## 9. What is still open

* The term mapping is keyword-based and awaits a pharmacist's pass over
  `results/event_mapping_full.csv`; 18 % of reported events are still unmapped
  and are reported as such, never as an absence.
* 6.7 % of drug mentions are unmatched (free-text products, cosmetics,
  herbals, misspellings); they are kept and marked.
* Deduplication removes superseded versions of the same case and withdrawn
  cases. It does **not** remove the duplicate reports the FDA itself warns
  about — the same event filed independently by a manufacturer and a
  consumer, which FAERS gives us no reliable key to detect.
* The twelfth organ class, `vascular`, still has no expression score: the
  atlas was built for eleven organs.
* The comparison reuses the v2 expression scores unchanged, so what is tested
  here is the pharmacovigilance side only.
* Everything here is a reporting association. Not causation, not an incidence,
  not a risk for any individual patient.

## 10. Proposal for the next stage

Phase 2, the integrated biological atlas, with two conditions carried over from
this version: the vascular expression layer, so the twelfth organ can be
scored, and a pharmacist's review of the term mapping, which is the one part of
this foundation that no test can validate. The liver pilot on DILIrank 2.0
follows, and the 354 drugs of undetermined causality there must not be treated
as negatives.
