# audit/

Diagnostics for `SCIENTIFIC_CODE_AUDIT.md` (9 Dec 2026). They read production code and
`runs/pilot_v1` but never modify them. Nothing here downloads data or runs MCMC.

```bash
export PYTHONNOUSERSITE=1
python audit/scripts/01_pilot_recompute.py   # -> results/01_pilot_recompute.csv
python audit/scripts/02_v2_bug_checks.py     # -> results/02_v2_bug_checks.txt (blocks A-H)
python audit/scripts/03_tls_out_of_range.py  # -> results/03_tls_out_of_range.txt
python audit/scripts/04_benchmark.py         # -> results/04_benchmark.csv
python audit/scripts/05_sci001_false_secondary.py  # why phase-0.5 masking was rejected for SCI-001
PYTHONPATH=src python -m pytest -q audit/tests -rxX   # 9 pass, 1 xfail (SCI-004, not yet fixed)
```

Each `xfail(strict=True)` test encodes a confirmed defect that is not yet fixed (now only SCI-004).
Once that defect is fixed the test reports XPASS, which counts as an error. Remove the marker at
that point. SCI-001, -002, -005 and -009 were fixed on 9 Dec 2026; their regression tests are in
`tests/` (`test_v2_science.py`, `test_apc_attribution.py`, `test_chain_inits.py`).

Block B of `02_v2_bug_checks.py` still measures the eclipse after `preprocess()` flattening. That
loss is unchanged, but vetting no longer measures the eclipse on that curve.
