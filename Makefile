# Everything is cached on disk, so each step can be re-run safely.
CACHE ?= data

all: table expression faers labels benchmark confounding further figures

table:
	ADVCELL_CACHE=$(CACHE) python3 build_drug_table.py

expression:
	ADVCELL_CACHE=$(CACHE) python3 fetch_expression.py

faers:
	ADVCELL_CACHE=$(CACHE) python3 fetch_faers.py 900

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

test:
	python3 -m pytest tests -q

.PHONY: all table expression faers labels benchmark confounding further figures test
