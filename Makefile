# combinatorial_enumeration_posets -- build, test and reproduce.
CC      ?= cc
CFLAGS  ?= -O3 -Wall -Wextra
PYTHON  ?= python3
BUILD   := build

.PHONY: all check test quick reproduce classification formulas paper clean

all: $(BUILD)/pmgen $(BUILD)/pmrs

$(BUILD)/pmgen: csrc/pmgen.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $<

$(BUILD)/pmrs: csrc/pmrs.c | $(BUILD)
	$(CC) $(CFLAGS) -o $@ $<

$(BUILD):
	mkdir -p $(BUILD)

# Full self-test: unit tests (Python reference vs. C tools vs. formulas) and formula check.
check: all
	PYTHONPATH=src $(PYTHON) -m pytest -q
	$(PYTHON) scripts/check_formulas.py data/counts

test: check

# A two-minute subset suitable for laptops and CI.
quick: all
	PYTHONPATH=src $(PYTHON) -m pytest -q -k "not reverse_search_agrees"

# Recompute every count in the paper (about one hour on a laptop; see docs/COMPUTATIONS.md).
reproduce: all
	bash scripts/reproduce_all.sh

formulas:
	$(PYTHON) scripts/check_formulas.py data/counts

classification:
	PYTHONPATH=src $(PYTHON) scripts/reproduce_classification.py 10 data/classification.json

paper:
	cd paper && for i in 1 2 3; do pdflatex -interaction=nonstopmode mwafise_poset_matrices_revised.tex; done

clean:
	rm -rf $(BUILD) .pytest_cache src/posetmatrices/__pycache__ tests/__pycache__
