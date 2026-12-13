.PHONY: all pdf check clean
PYTHON ?= python3
all: pdf check

pdf:
	cd paper && latexmk -pdf -halt-on-error -interaction=nonstopmode deterministic-ilp.tex

check:
	$(PYTHON) -B checks/check_boolean_lp.py
	$(PYTHON) -B checks/check_capacity_ilp.py
	$(PYTHON) -B checks/check_capacity_dual_oracle.py
	$(PYTHON) -B checks/check_gaussian_map.py

clean:
	cd paper && latexmk -c deterministic-ilp.tex
