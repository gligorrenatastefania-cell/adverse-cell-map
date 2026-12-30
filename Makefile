# Everything is cached on disk, so each step can be re-run safely.
CACHE  ?= data
FAERS  ?= data/faers_quarters
PQ     ?= data/faers_parquet
# every quarter from 2014 to the latest published
QUARTERS ?= $(shell python3 -c "print(' '.join(f'{y}Q{q}' for y in range(2014,2026) for q in range(1,5)))") 2026Q1

all: v2 foundation atlas dili

# ---- v2: the expression side of the project (unchanged) -------------------
v2: table expression faers labels benchmark confounding further figures

table:
	ADVCELL_CACHE=$(CACHE) python3 build_drug_table.py

expression:
	ADVCELL_CACHE=$(CACHE) python3 fetch_expression.py

faers:
	ADVCELL_CACHE=$(CACHE) python3 fetch_faers.py

labels:
	ADVCELL_CACHE=$(CACHE) python3 fetch_labels.py 600

benchmark:
	ADVCELL_CACHE=$(CACHE) python3 run_benchmark.py

confounding:
	ADVCELL_CACHE=$(CACHE) python3 confounding_tests.py

further:
	ADVCELL_CACHE=$(CACHE) python3 further_tests.py

figures:
	python3 make_figures.py

# ---- Phase 1: the pharmacovigilance foundation ----------------------------
foundation: chembl quarters faers-build normalise signals mapping statistics strata compare

chembl:
	ADVCELL_CACHE=$(CACHE) python3 foundation/fetch_chembl.py

quarters:
	FAERS_ROOT=$(FAERS) python3 foundation/fetch_quarter.py $(QUARTERS)

faers-build:
	FAERS_ROOT=$(FAERS) FAERS_OUT=$(PQ) python3 foundation/build_quarter.py

normalise:
	FAERS_OUT=$(PQ) CHEMBL_SYNONYMS=$(CACHE)/chembl_synonyms.json \
	CHEMBL_PARENTS=$(CACHE)/chembl_parents.json \
	CHEMBL_NAMES=$(CACHE)/drug_names.json python3 foundation/normalise_drugs.py

signals:
	FAERS_OUT=$(PQ) SIGNALS_OUT=$(PQ)/signals python3 foundation/signals.py

mapping:
	FAERS_OUT=$(PQ) python3 foundation/validate_mapping.py

statistics:
	FAERS_OUT=$(PQ) ADVCELL_CACHE=$(CACHE) python3 foundation/statistics_v22.py

strata:
	FAERS_OUT=$(PQ) ADVCELL_CACHE=$(CACHE) python3 foundation/stratified.py

audit:
	FAERS_OUT=$(PQ) ADVCELL_CACHE=$(CACHE) python3 foundation/audit_drug_mapping.py

compare:
	FAERS_OUT=$(PQ) python3 foundation/compare_methods.py

# ---------------------------------------------------------------- Phase 2
# The biological atlas. ATLAS_RAW holds the downloaded sources, ATLAS_OUT the
# built matrix. Nothing here trains a model.
ATLAS_RAW ?= data/atlas_raw
ATLAS_OUT ?= data/atlas

atlas: atlas-fetch atlas-prepare atlas-build atlas-hepatic

atlas-fetch:
	ATLAS_RAW=$(ATLAS_RAW) python3 atlas/sources.py

atlas-prepare:
	ATLAS_RAW=$(ATLAS_RAW) ADVCELL_CACHE=$(CACHE) python3 atlas/prepare_inputs.py

atlas-build:
	ATLAS_RAW=$(ATLAS_RAW) ADVCELL_CACHE=$(CACHE) ATLAS_OUT=$(ATLAS_OUT) \
	  python3 atlas/build_atlas.py

atlas-hepatic:
	ATLAS_RAW=$(ATLAS_RAW) ADVCELL_CACHE=$(CACHE) ATLAS_OUT=$(ATLAS_OUT) \
	  FAERS_OUT=$(PQ) python3 atlas/hepatic_pilot.py

# ---------------------------------------------------------------- Phase 3
# The DILI pilot. Trains and evaluates by grouped cross-validation; the
# held-out part of the table is never read by these targets.
dili: dili-structures dili-chemistry dili-cells dili-untargeted dili-dataset \
      dili-evaluate dili-figure

dili-structures:
	ADVCELL_CACHE=$(CACHE) python3 dili/fetch_structures.py

dili-chemistry:
	ADVCELL_CACHE=$(CACHE) python3 dili/chemistry.py

dili-cells:
	ATLAS_RAW=$(ATLAS_RAW) ADVCELL_CACHE=$(CACHE) python3 dili/liver_cells.py

dili-untargeted:
	ADVCELL_CACHE=$(CACHE) python3 dili/untargeted_drugs.py

dili-dataset:
	ADVCELL_CACHE=$(CACHE) ATLAS_OUT=$(ATLAS_OUT) python3 dili/dataset.py

dili-evaluate:
	python3 dili/evaluate.py label
	python3 dili/evaluate.py label_strict
	python3 dili/diagnostics.py

dili-figure:
	python3 dili/make_figure.py
	python3 foundation/make_figures_v23.py

test:
	python3 -m pytest tests -q

.PHONY: all v2 table expression faers labels benchmark confounding further figures \
        foundation chembl quarters faers-build normalise signals mapping statistics \
        strata audit compare test \
        atlas atlas-fetch atlas-prepare atlas-build atlas-hepatic \
        dili dili-structures dili-chemistry dili-cells dili-untargeted \
        dili-dataset dili-evaluate dili-figure
