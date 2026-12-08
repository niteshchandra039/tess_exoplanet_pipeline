# Archive

Files superseded by the current pipeline, moved here on 9 December 2026 so the
repository root only holds what is in use. Nothing was deleted, and `git log --follow <file>` still shows
each file's history. Nothing in `src/`, `tests/` or the current run scripts
imports or calls anything in this folder.

| Folder | Contents | Replaced by |
|---|---|---|
| `scripts/` | One-off driver and test scripts (`run_1*.py`, `run_*_test*.py`, `run_*_only.py`, `batch.py`, `test_pymc.py`, `run_one_madhu.pbs`) and the v1 batch driver `run_multi.py` | `run_apc.py` (v2 batch) and `examples/run_pipeline.py` (single target) |
| `hpc_logs/` | PBS stdout/stderr files (`*.e<jobid>`, `*.o<jobid>`) that used to sit in the repository root | Logs of the current APC pilot run remain in `pbs_query/` |
| `pbs_query/` | Earlier PBS job scripts and their logs, including the v1 `run_multi.pbs` | `pbs_query/run_apc_array.pbs` |
| `src/preprocess_old.py` | Previous preprocessing module (not imported anywhere) | `src/tess_pipeline/data/preprocess.py` |
| `docs/GPT_report/` | Early design notes | `docs/review/` |
| `docs/report/` | Earlier LaTeX pipeline report, including its build files | `docs/review/` and `manuscript/` |
| `notebooks/` | Scratch notebooks (`test`, `new`, `batch`), `batch.py`, and their test outputs | `notebooks/*walkthrough.ipynb`, `notebooks/nk.ipynb` |

| `old_runs/` | Untracked outputs of June–July 2026 test runs (`output*/`) and 132 pipeline logs (`logs/`); git-ignored | `runs/` |
| `docs/report/` (PDF, logs) | Build products of the earlier LaTeX report | `manuscript/` |

Hard-coded cluster paths inside these files (`/mnt/home/project/...`) were left
unchanged. Fix them before re-running any archived script.
