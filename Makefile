.PHONY: all cohorts hybrid nopv2 recomb asr fragments prototypes figures render verify clean

PYTHON ?= python3
UV ?= uv

all: cohorts hybrid nopv2 recomb asr fragments prototypes figures verify render

cohorts:
	$(PYTHON) scripts/00_build_cohorts.py

hybrid:
	$(PYTHON) scripts/01_run_hybrid_and_modes.py

nopv2:
	$(PYTHON) scripts/02_run_nopv2_cre_translocation.py

recomb:
	$(PYTHON) scripts/03_run_13region_recombination.py

asr:
	$(PYTHON) scripts/04_run_vdpv_ancestors_and_trees.py

fragments:
	$(PYTHON) scripts/05_run_fragments_frameshifts_bubbles.py

prototypes:
	$(PYTHON) scripts/06_prototype_new_features.py

figures:
	$(UV) run --offline --with matplotlib --with numpy --with scipy $(PYTHON) scripts/07_make_figures.py

verify:
	$(PYTHON) scripts/09_verify_numbers.py

render:
	$(PYTHON) scripts/08_render_manuscript.py
