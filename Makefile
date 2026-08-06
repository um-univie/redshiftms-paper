PYTHON ?= python
SCRIPTS := scripts

.PHONY: help setup figures-selftest figures tables clean

help:
	@echo "setup             create .venv and install dependencies"
	@echo "figures-selftest  regenerate the figures that need no external data"
	@echo "figures           regenerate every figure (needs the data env vars)"
	@echo "tables            regenerate the LaTeX table bodies"
	@echo "clean             remove generated figures and tables"

setup:
	./setup.sh

# Everything here is either seeded-synthetic or driven by a CSV that ships in
# data/, so it runs on a clean checkout with no datasets present. This is the
# target to run to confirm an install works.
figures-selftest:
	$(PYTHON) $(SCRIPTS)/generate_partitioning_figure.py
	$(PYTHON) $(SCRIPTS)/generate_toc_graphic.py
	$(PYTHON) $(SCRIPTS)/generate_performance_metrics.py
	$(PYTHON) $(SCRIPTS)/generate_si_purity_figure.py

figures: figures-selftest
	$(PYTHON) $(SCRIPTS)/generate_fig1_comparison.py
	$(PYTHON) $(SCRIPTS)/generate_astral_purity_completeness.py
	@echo "generate_rubisco_eic.py needs a clusters.csv argument; see the README."

tables:
	$(PYTHON) $(SCRIPTS)/build_si_purity_table.py
	$(PYTHON) $(SCRIPTS)/build_epsilon_table.py --help >/dev/null
	@echo "SI table S4 rebuilt from data/si_purity/. The other builders take"
	@echo "explicit input/output paths; see --help on each."

clean:
	rm -rf figures/*.png figures/*.pdf figures/*.tif figures/si/*.png figures/si/*.pdf tables/*.tex
