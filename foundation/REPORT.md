# Phase 1 — Data Foundation: validation report

Scope: rebuild the pharmacovigilance side of the project from the FDA's own
case-level files, verify it, and compare it with the aggregate-count
methodology used in v1 and v2. **No model was trained and no interface was
built in this phase, by design.** Version 2 of the project is unchanged;
everything here is new code under `foundation/`.

## 1. What was built

| Script | What it does |
|---|---|
| `fetch_quarter.py` | downloads and unpacks a FAERS quarter from `fis.fda.gov`, keeping the withdrawn-case list separate from the data tables |
| `build_quarter.py` | reads DEMO/DRUG/REAC/INDI/OUTC with DuckDB, keeps one row per case, drops withdrawn cases, maps the role codes, splits combination products into ingredients, writes Parquet |
| `normalise_drugs.py` | standardises substance names and maps them to ChEMBL ids, collapsing salts onto parent molecules |
| `event_mapping.py` | maps a reported term to an organ system, a named non-organ category, or nothing |
| `validate_mapping.py` | measures that mapping against real reported volume and writes the term list for human review |
| `signals.py` | builds the full 2×2 table per (drug, event) and (drug, organ) and computes ROR and PRR with 95 % intervals, separately for suspect and concomitant use |
| `compare_methods.py` | the old methodology against the new one, on the drugs both can grade |

Python, DuckDB and Parquet throughout, as asked.

## 2. The data, as processed

Quarters 2025Q3, 2025Q4 and 2026Q1 (three quarters; the infrastructure was
first verified on 2025Q3 alone).

| | |
|---|---|
| DEMO rows read | 1,221,024 |
| cases kept (one row per case) | 1,152,220 |
| superseded versions dropped | 65,807 |
| withdrawn cases removed | 2,997 (of 15,579 ids listed) |
| drug rows | 5,029,772 |
| ingredient rows after splitting combinations | 5,409,599 |
| distinct substances | 52,968 |
| substances matched to ChEMBL | 4,837 (93.7 % of drug mentions) |
| names rejected as ambiguous | 121 |
| reaction rows | 3,777,823, over 15,942 distinct terms |
| cases with at least one suspect drug | 1,134,043 |
| drugs appearing as a suspect | 2,204 |
| drug–event signals (suspect) | 377,857 |
| drug–organ signals (suspect / concomitant) | 16,700 / 15,766 |

Event terms, by state:

| state | terms | events | share |
|---|---|---|---|
| an organ system | 4,791 | 1,423,848 | 37.7 % |
| a non-organ category | 2,802 | 1,676,929 | 44.4 % |
| two organ systems, counted in neither | 396 | 45,565 | 1.2 % |
| unmapped | 7,953 | 631,481 | 16.7 % |

The non-organ categories are medication errors and product issues, lack of
efficacy, general symptoms, psychiatric events, infections, immune reactions,
musculoskeletal events and laboratory values. They are excluded from the organ
analysis on purpose, not by failure — `OFF LABEL USE` is the single most
reported term in the database and is not an organ effect.

## 3. Problems found

1. **71 % of reported events had no organ.** The v1 keyword lists mapped only
   2,695 of 15,942 terms. Worse, the unmapped bucket mixed events in organs we
   had no words for with events that are not organ effects at all. Fixed by the
   three-state mapping above; unmapped is now 16.7 % of events and is reported,
   never treated as an absence.
2. **Deduplication is invisible within one quarter.** A quarter's DEMO file
   already holds one row per case, and its withdrawn list names cases filed
   earlier, so a single-quarter build drops nothing. The 65,807 superseded rows
   and 2,997 withdrawn cases only appear once quarters are combined. A pipeline
   tested on one quarter alone would look correct and be wrong.
3. **Salts split a drug in two.** `METHOTREXATE` and its sodium salt are
   distinct ChEMBL ids. Collapsing onto parents took matching from 73.5 % to
   91.3 % of mentions, and preferring the molecule whose own preferred name is
   exactly the reported string took it to 93.7 %.
4. **Small cells produce enormous RORs.** Several organ-level signals exceed
   ROR 300 on 50–120 cases, with intervals spanning an order of magnitude. They
   are reported with their intervals and should be read as "worth looking at",
   never as an effect size.
5. **6.3 % of drug mentions are still unmatched** (free-text products, devices,
   herbals, misspellings). They stay in the table marked `unmatched`.

## 4. Tests

`tests/test_foundation.py`, 21 tests, one or more per processing stage, run
against a hand-written miniature of the FDA's file layout whose right answer is
known by construction (a case filed twice, a withdrawn case, a combination
product, one drug in each role, a term reported twice on one case). The
fixtures are test fixtures and are never used as evidence about biology.

What they pin down: every published table is read; only the latest version of a
case survives; a withdrawn case disappears with its drugs and its reactions;
the drugs of a superseded version do not leak in; one term reported twice on a
case counts once; each role code keeps its meaning; a combination product
becomes one row per ingredient; a drug without an active ingredient falls back
to its reported name; a salt reaches its parent id; a name two molecules claim
is left unmatched; mapping keeps every row including the unmatched; ROR and PRR
match a 2×2 table computed by hand; no association gives 1.0 with an interval
spanning 1; intervals widen as counts fall; a signal needs both 3 cases and a
lower limit above 1; an organ term maps to its organ; a term naming two systems
maps to neither; a medication error is not an organ effect; an unknown term
stays unmapped.

Together with the 12 tests of v2: **33 tests, all passing.**

## 5. Old methodology against new

930 drugs can be graded by both. Old = openFDA mention counts, all roles mixed.
New = distinct cases, drug as suspect, three-state event mapping.

| | old | new |
|---|---|---|
| top-1 organ correct | 16.6 % | 18.3 % |
| random organ | 10.0 % | 9.6 % |
| always answer the commonest organ | 41.9 % (`gastro`) | 30.2 % (`neuro`) |

Per organ, Spearman ρ between the target-expression score and the reported
organ share (p corrected for 11 organs, on the new data):

| organ | ρ old | ρ new | p adj (new) | n |
|---|---|---|---|---|
| haematologic | +0.189 | **+0.264** | 8.3e-16 | 928 |
| gastro | +0.115 | +0.140 | 2.7e-4 | 891 |
| ocular | +0.137 | +0.135 | 4.0e-4 | 921 |
| hepatic | +0.154 | +0.134 | 4.5e-4 | 917 |
| respiratory | +0.073 | +0.098 | 0.031 | 927 |
| skin | +0.177 | +0.097 | 0.045 | 871 |
| neuro | +0.004 | +0.040 | 1 | 927 |
| endocrine | +0.015 | +0.026 | 1 | 906 |
| muscular | −0.019 | +0.014 | 1 | 880 |
| renal | −0.029 | +0.003 | 1 | 904 |
| cardiac | **−0.148** | **−0.063** | 0.62 | 907 |

What this says about her three questions:

* **Liver holds** (+0.134, p adj 4.5e-4).
* **Blood holds and strengthens** (+0.189 → +0.264), the strongest association
  in the project.
* **Skin weakens by half** (+0.177 → +0.097) and is now the weakest of the
  surviving signals, significant only just. Part of the old skin signal came
  from counting mentions and from events reported for concomitant drugs.
* **The heart's negative correlation largely disappears** (−0.148 → −0.063,
  not significant). The anomaly we spent five tests explaining in v2 was partly
  an artefact of the old counting, which is the clearest argument for having
  rebuilt the foundation.

The trivial baseline also fell, from 41.9 % to 30.2 %, because `gastro` was
inflated by mention counting; the model still does not beat it.

`vascular` was added as a twelfth organ class (63,461 → 94,435 events once the
haemorrhage and blood-pressure terms were mapped), and is deliberately left
**without an expression score**: the v2 atlas was built for eleven organs. It
is reported as an organ the model cannot score yet.

## 6. Limits of this phase

Three quarters is roughly nine months of reporting, not the whole database; the
quarterly loop is built, so extending it is a download, not new code. The
organ mapping is keyword-based and awaits a pharmacist's review of
`results/event_mapping_review.csv`. The comparison above reuses the v2
expression scores, so it tests the pharmacovigilance side only. And every
number here is a reporting association, not causation and not a risk for any
patient.

## 7. Proposal for the next stage

Phase 2 of the protocol, the biological atlas, with the foundation now trusted:
pin ChEMBL and CELLxGENE versions in the same way, add the Human Protein Atlas
and Open Targets evidence, and extend the expression layer to the twelfth organ
class so `vascular` can be scored. Before that, two short pieces of work that
belong to this phase: the pharmacist review of the term mapping, and extending
the download to the full set of quarters so the signals rest on more than nine
months.
