# Pipeline review, manuscript and v2 roadmap (December 2026)

| File | Contents |
|---|---|
| [01_pipeline_review.md](01_pipeline_review.md) | Merits and bottlenecks of v1, each tied to a file and line, with evidence from the 19-target APC pilot run |
| [02_science_ideas.md](02_science_ideas.md) | How to raise the science: APC vetting paper, individual targets, population studies, methods papers |
| [03_next_version_plan.md](03_next_version_plan.md) | Phased v2 implementation plan with milestones and a definition of done |
| [../../manuscript/](../../manuscript/README.md) | MNRAS draft (Paper I) built on the pilot results; see its pre-submission checklist |

Regenerate all manuscript tables and figures from the pipeline outputs:

```bash
python scripts/collect_results.py          # -> manuscript/tables/*.tex, pilot_results.csv, summary.txt
python scripts/make_paper_figures.py       # -> manuscript/figures/*.pdf  (needs matplotlib)
cd manuscript && make                      # needs mnras.cls/mnras.bst (CTAN "mnras")
```
