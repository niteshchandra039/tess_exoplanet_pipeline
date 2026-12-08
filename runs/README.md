# Runs

One folder per production run. Each `TIC <id>/` holds that target's products
(`*_metadata.json`, `*_summary.csv`, `data_for_plots/`, `plots/`, report).

| Folder | Pipeline | Contents |
|---|---|---|
| `pilot_v1/` | v1 (`archive/scripts/run_multi.py`) | 23-target APC pilot (first 19 plus 4 later cluster results), longest contiguous sectors, 4 × 3000 draws; cluster logs in `logs/`. Appendix A of the manuscript still quotes the 19-target numbers. |

New v2 runs (`run_apc.py --out runs/<name>`) go here as well, e.g. `runs/apc_v2/`.
Regenerate the paper tables and figures from a run with

```bash
python scripts/collect_results.py --run-dir runs/pilot_v1
python scripts/make_paper_figures.py --run-dir runs/pilot_v1
```
