# adverse-cell-map

**Does the cell-type expression of a drug's target predict the organ where its adverse effects appear?**

A benchmark on 562 approved drugs says: barely, and only where the effect is local.

This repository is the test of an idea that is widely used but, as far as I can tell,
never measured at scale. A drug acts where its molecular target is expressed, so if the
target is also expressed in the heart or the kidney, that is where unwanted effects
should appear. Tools such as
[drug2cell](https://github.com/Teichlab/drug2cell) score cell types this way and report
convincing case studies; its authors propose applying the idea to whole-body atlases to
predict adverse effects. This repository does that, on every approved drug whose target
could be mapped, and grades the answer against what is actually reported to regulators.

## Result

![top-1 accuracy against the baselines](results/top1_accuracy.png)

Asked which organ class a drug's reports mostly fall in, the target-expression score is
right 15.5 % of the time. That beats picking an organ at random (9.3 %), so the idea is
not empty. It is beaten decisively by answering "gastrointestinal" every single time
(43.1 %), because nausea and diarrhoea are reported for almost every drug.

![per-organ correlation](results/per_organ_correlation.png)

Per organ, the score works where the effect is local and the treated disease does not
produce the same events: skin (ρ = 0.187, p = 1.5·10⁻⁵) and eye (ρ = 0.180, p = 1.6·10⁻⁵).
It is significantly **negative** for the heart (ρ = −0.114, p = 0.007): drugs with a high
cardiac score are largely the drugs given to cardiac patients, so their cardiac reports
come from the disease rather than from the drug.

## Two explanations, both tested, both rejected

`confounding_tests.py` runs them; `results/confounding_tests.json` holds the output.

**1. Indication confounding.** Dropping, for each organ, the drugs whose ATC class is
prescribed for that organ system should repair the correlation if reports simply follow
the disease. It does not: the heart moves only from −0.114 to −0.074, and skin falls from
0.187 to 0.107.

**2. Atlas coverage bias.** An organ represented by many cell types wins a
max-over-cell-types score by chance alone. Scoring organs by a cell-weighted mean and
ranking organs within each gene makes things worse, not better: top-1 drops to 9.1 %,
level with random.

## Three more explanations, also tested, also rejected

`further_tests.py` runs these; `results/further_tests.json` holds the output.

**3. Unreliable detection of the target.** Keeping only drugs whose target is clearly
detected somewhere in the atlas (seen in more than a quarter of the cells of at least one
cell type) changes nothing: top-1 goes from 15.5 % to 15.4 %.

**4. A cleaner ground truth.** Spontaneous reports are confounded by the treated disease,
so the study was repeated against the official label, which is the regulator's own
attribution. On 522 drugs with usable label text, the score separates labelled from
unlabelled organs at an AUC of 0.41 to 0.61, that is barely above chance, and for skin it
is *below* chance. Labels turn out to be a poor discriminative truth of their own: they
mention gastrointestinal effects for 428 of 491 drugs.

**5. Does the drug reach the organ?** Expression says nothing about distribution. For the
nervous system this is testable: keeping only drugs whose chemistry suggests they cross
into the brain should improve the neurological correlation. It does not (ρ = −0.04 for
penetrant drugs, −0.19 for non-penetrant ones), and restricting the whole benchmark to
them drops top-1 to chance.

## What this adds up to

Five explanations, five rejections. On public data at this granularity, the expression of
a drug's target across cell types does not tell you in which organ its adverse effects
will appear — except weakly, for organs where the effect is local and the treated disease
does not produce the same events. The case studies in the literature are real; they do not
generalise. Anyone building on this idea should measure that first, which is what this
repository is for.

## What the pipeline does

| step | source | what comes out |
|---|---|---|
| `build_drug_table.py` | ChEMBL `mechanism` | 1,575 approved drugs → target genes, each signed agonist (+) or inhibitor (−) |
| `fetch_expression.py` | CZ CELLxGENE expression API | mean expression and fraction of expressing cells per (tissue, cell type) for 1,001 target genes, 61 tissues |
| `fetch_faers.py` | openFDA (FAERS) | reported adverse events per drug |
| `run_benchmark.py` | — | organ scores, organ report shares, the accuracy table and per-organ correlations |
| `confounding_tests.py` | ChEMBL ATC | the two tests above |

No atlas download is needed: the expression API answers one gene at a time, about 1 MB
each, so the whole study fits on a laptop. ChEMBL's public API is slow (~25 s per call)
and openFDA allows 1,000 calls a day without a key, so every step caches to disk and can
be stopped and resumed.

### Design decisions worth knowing

- **Scores are percentile ranks, not raw expression**, so a gene that is loud everywhere
  does not win every organ.
- **An organ takes its most affected cell type**, and a drug's targets are then averaged,
  so having many targets is not rewarded by itself.
- **Cell types below 100 cells are dropped**, and the ontology root (`CL:0000000`) and the
  per-tissue totals are excluded — both would otherwise outrank every real cell type.
- **A drug needs at least 200 reports** before it is graded.
- **Organ classes do not share event terms**, so one report is never counted twice; a unit
  test enforces this.
- **Adverse event terms are matched by a curated keyword list** (`src/advcell/organs.py`),
  because MedDRA's own hierarchy is licensed and cannot be shipped here.

## Running it

```sh
pip install -r requirements.txt
make            # the whole pipeline, cached in ./data
make test       # unit tests
```

The first full run takes a few hours, most of it waiting on ChEMBL, and needs two days of
openFDA budget for the full drug list.

## Limitations

- Reports in FAERS name every drug a patient took, so attribution to one drug is noisy.
- Report volume reflects attention and litigation as much as biology.
- The organ-to-event mapping is mine, not an official one.
- The atlas covers some organs far better than others; the enteric nervous system, where
  several of these drugs act, is barely present.

## Data sources

[CZ CELLxGENE Discover](https://cellxgene.cziscience.com/) ·
[ChEMBL](https://www.ebi.ac.uk/chembl/) ·
[openFDA](https://open.fda.gov/)

## Licence

All rights reserved. See [LICENSE](LICENSE). Readable, not reusable.
