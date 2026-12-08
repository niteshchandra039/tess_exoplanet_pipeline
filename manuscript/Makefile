SHELL := /bin/bash
# Build the MNRAS manuscript.  Needs mnras.cls and mnras.bst on the TeX path
# (CTAN package "mnras", or copy both files into this folder).
MAIN = main

.PHONY: all pdf tables figures data check clean

all: pdf

LATEXMK := $(shell command -v latexmk 2>/dev/null)
TEX = pdflatex -interaction=nonstopmode -halt-on-error

pdf:
ifdef LATEXMK
	latexmk -pdf -interaction=nonstopmode -halt-on-error $(MAIN).tex
else
	$(TEX) $(MAIN) && bibtex $(MAIN) && $(TEX) $(MAIN) && $(TEX) $(MAIN)
endif

# Regenerate tables / figures from the pipeline outputs (run from repo root paths)
tables:
	cd .. && python scripts/collect_results.py

figures:
	cd .. && python scripts/make_paper_figures.py

data: tables figures

# List remaining draft markers that must go before submission
check:
	@grep -n '\\todo{' $(MAIN).tex sections/*.tex || echo "No \\todo markers left."
	@grep -n 'VERIFY' references.bib || echo "No VERIFY bib entries left."

clean:
	rm -f $(MAIN).{aux,bbl,blg,log,out,fls,fdb_latexmk,synctex.gz,pdf}
