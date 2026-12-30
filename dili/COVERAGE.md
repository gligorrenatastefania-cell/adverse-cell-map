# What the missing layer would cost: coverage measured before building it

30 December 2026. Phase 3 ended with a negative result whose most likely cause
is named in its report: the cellular layer sees only where a drug's *known
targets* are expressed, and the commonest mechanisms of liver injury —
reactive metabolites, bile-transport inhibition, dose — act elsewhere.

Before building that layer, this is how much of it the public sources can
actually cover, measured on the **780 drugs that carry a usable DILIrank
label**.

| candidate feature | source | drugs covered | usable? |
|---|---|---|---|
| **Daily dose** (defined daily dose) | WHO ATC/DDD index | **596 (76.4 %)**, 593 in milligrams | **yes** |
| **BSEP inhibition** (ABCB11) | ChEMBL activities | **527 (67.6 %)** | **yes, with a caveat** |
| MRP2 (ABCC2) | ChEMBL activities | 313 (40.1 %) | partly |
| OATP1B1 (SLCO1B1) | ChEMBL activities | 259 (33.2 %) | partly |
| P-glycoprotein (ABCB1) | ChEMBL activities | 63 (8.1 %) | no |
| **Metabolising enzymes** (which CYP/UGT/SULT handles the drug) | ChEMBL metabolism | 126 (16.2 %), only **88 (11.3 %)** name an enzyme | **no** |
| Structural alerts for reactive metabolites | computed locally with RDKit | every drug with a structure (1,085) | yes |
| Patient weight | FAERS reports | 17–22 % of reports | descriptive only |
| Patient sex | FAERS reports | nearly all reports | descriptive only |

## What this says

**Dose is available and it matters.** The WHO's defined daily dose is a curated
number per ATC code — a unit for drug-utilisation studies, never a recommended
dose — and it covers three quarters of the labelled drugs. Among them, 77.6 %
of the drugs dosed at ≥ 100 mg/day carry a DILI label against 57.4 % below that
dose; and the published **"rule of two"** (≥ 100 mg/day *and* logP ≥ 3) selects
116 drugs of which **90.5 % are positive**, against 62.3 % for the rest. The
project already has logP. It did not have dose. This is the single clearest
gap, and it is fillable.

**BSEP is available and is the right transporter.** Inhibition of the bile salt
export pump is the classic route to cholestatic injury, and two thirds of the
labelled drugs have a measurement. The caveat is selection: drugs are screened
against BSEP partly *because* they are suspected of causing liver injury, so
"has been tested" is itself informative. Any model using it must carry a
tested/not-tested indicator and be checked against that indicator alone,
exactly as the number of targets was checked in Phase 3.

**The metabolising enzymes are not available at the scale needed.** ChEMBL's
metabolism table holds the paracetamol pathway in full — CYP2E1 → NAPQI, the
glutathione conjugate, the UGT and SULT routes — which is precisely the
mechanism Phase 3 could not see. But it covers 11 % of the labelled drugs.
A feature present for one drug in nine cannot carry a conclusion, and filling
the rest would need DrugBank, whose licence does not allow redistribution in a
public repository. **This is recorded as a blocked route, not as a plan.**

**Weight and sex belong to a different model.** DILIrank labels a *molecule*,
so a patient's weight or sex cannot be a feature of it. They can be studied in
FAERS, where sex is almost always recorded but weight only in about a fifth of
reports — and a weight analysis on that fifth describes who gets *reported*,
not who is at risk, because reporters who record a weight are not a random
sample. The honest form is a stratified description with its bias stated, not a
patient-level prediction. The project's standing rule holds: a FAERS
association is not an individual's risk.

## What would be built, in order

1. **Dose** (596 drugs) and the dose × lipophilicity interaction. One new block,
   immediately testable with the Phase 3 machinery, including the ablation.
2. **BSEP**, with its tested/not-tested indicator and the selection check.
3. **Structural alerts** for reactive metabolites, computed locally, covering
   every drug with a structure.
4. Metabolising enzymes: **left out**, with the coverage figure as the reason.

Nothing here has been added to a model yet. These are coverage counts and two
raw proportions; they justify building the block, not a claim about it.
