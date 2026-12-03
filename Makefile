SHELL := /bin/bash
CORES ?= 4
SMK := snakemake --use-conda --conda-frontend conda --printshellcmds

.PHONY: help env lint test test-run run dag runlog clean clean-test

help:  ## Show targets
	@grep -E '^[a-z-]+:.*##' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-10s %s\n", $$1, $$2}'

env:  ## Create the driver conda environment (cvsm)
	conda env create -f environment.yml

lint:  ## Ruff lint + format check, Snakemake lint
	ruff check src tests workflow/scripts scripts
	ruff format --check src tests workflow/scripts scripts
	snakemake --lint --configfile config/config.test.yaml
	snakemake --lint --configfile config/config.yaml

test:  ## Unit tests
	pytest -q

test-run:  ## Tiny end-to-end run on .test/ data (minutes)
	$(SMK) -c $(CORES) --configfile config/config.test.yaml

run:  ## Full chr20 run, timed (see docs/RESULTS.md)
	bash scripts/run_full.sh $(CORES)

dag:  ## Regenerate the rule graph image
	snakemake --rulegraph --configfile config/config.yaml | dot -Tsvg > docs/dag.svg
	snakemake --rulegraph --configfile config/config.yaml | dot -Tpng -Gdpi=110 > docs/dag.png

clean-test:  ## Remove tiny-run outputs
	rm -rf .test/results .test/resources

clean:  ## Remove full-run outputs (keeps downloaded resources)
	rm -rf results
