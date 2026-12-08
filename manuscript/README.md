# Manuscript: Paper I (MNRAS)

*Ambiguous no more? A homogeneous Bayesian re-analysis of TESS Ambiguous Planetary Candidates – I. Method, pilot sample and the grazing-geometry problem*

Draft status: written on the v1 pilot run (19 APC TOIs). The pre-submission checklist is at the top of `main.tex`.

```
manuscript/
├── main.tex              preamble, title/authors, \input of each section (MNRAS template layout)
├── macros.tex            notation (\tess, \rhos, \Rearth, ...) and the draft-only \todo marker
├── sections/             00_abstract … 09_data_availability, one file per section
├── tables/               generated: table_parameters.tex, table_diagnostics.tex, pilot_results.csv, summary.txt
├── figures/              generated PDFs + fig_flowchart.tex (TikZ)
├── references.bib        mnras.bst bibliography (entries marked VERIFY need an ADS check)
└── Makefile
```

## Build

```bash
cd manuscript
make            # latexmk → main.pdf (needs mnras.cls + mnras.bst)
make data       # regenerate tables and figures from ../output_* run directories
make check      # list remaining \todo markers and unverified references
```

`mnras.cls` and `mnras.bst` come from the MNRAS LaTeX package (CTAN: `mnras`;
on TeX Live: `tlmgr install mnras`). Either install it or drop the two files into
this folder.

## Rules for editing

* Never type a number from the pipeline into the text by hand if a table or
  `tables/summary.txt` already holds it. Regenerate instead.
* Tables follow MNRAS style (`\hline` rules, no vertical lines).
  Figures are single-column (3.32 in) or double-column (6.97 in) PDFs.
* Use "per cent", `\citet`/`\citep`, and keywords from the MNRAS keyword list.
