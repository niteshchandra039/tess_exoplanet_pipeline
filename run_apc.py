#!/usr/bin/env python3
"""
run_apc.py — v2 batch driver for the TESS Ambiguous Planetary Candidate sample.

Examples
--------
All APCs, one after another (resumable)::

    python run_apc.py --out output_v2

One target per PBS array element (``qsub -J 0-479 pbs_query/run_apc_array.pbs``;
--index counts unique TIC IDs, not rows of the APC list)::

    python run_apc.py --out output_v2 --index $PBS_ARRAY_INDEX

Quick check of specific targets with short chains::

    python run_apc.py --tic 148914726 207081058 --mode quick --out output_v2_quick

A target counts as finished only when ``DONE.json`` exists in its directory
(written after all products are saved), so crashed runs are retried. Each
target logs to ``<out>/TIC <id>/run.log``.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import traceback
from pathlib import Path

import pandas as pd

MODES = {
    "test": dict(chains=2, draws=50, tune=50, ppc_draws=20),
    "quick": dict(chains=2, draws=500, tune=500, ppc_draws=100),
    "science": dict(chains=4, draws=1500, tune=1500, ppc_draws=200),
}


def run_target(tic: int, out: Path, mode: str, sectors: str, eccentric: bool) -> dict:
    from tess_pipeline import TESSAnalysis

    target_dir = out / f"TIC {tic}"
    target_dir.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(target_dir / "run.log", mode="w")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)-7s %(name)s  %(message)s"))
    logging.getLogger("tess_pipeline").addHandler(handler)

    timings: dict[str, float] = {}
    status = {"tic": tic, "mode": mode, "ok": False}
    try:
        a = TESSAnalysis(f"TIC {tic}", sectors=sectors, max_planets=2, eccentric=eccentric,
                         output_dir=str(out), plots=True, verbose=True, **MODES[mode])
        steps = [
            ("resolve", a.resolve_target), ("archive", a.lookup_archive_period),
            ("tic", a.query_tic), ("gaia", a.query_gaia), ("stellar", a.characterize_star),
            ("download", a.load_lightcurves), ("preprocess", a.preprocess),
            ("search", a.search_period), ("fit", a.fit_transit),
            ("derive", a.derive_planet_parameters), ("convergence", a.check_convergence),
            ("vet", a.vet), ("figures", a.generate_figures), ("save", a.save),
        ]
        for name, fn in steps:
            t0 = time.perf_counter()
            fn()
            timings[name] = round(time.perf_counter() - t0, 2)
        status.update(ok=True, timings=timings,
                      dispositions=[p.get("disposition") for p in a.results.vetting.get("planets", [])])
        (target_dir / "DONE.json").write_text(json.dumps(status, indent=2))
    except Exception as exc:  # noqa: BLE001
        status.update(error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc(),
                      timings=timings)
        (target_dir / "FAILED.json").write_text(json.dumps(status, indent=2))
    finally:
        logging.getLogger("tess_pipeline").removeHandler(handler)
        handler.close()
    return status


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--apc", default="apc_list/APC_list.csv")
    ap.add_argument("--out", default="output_v2")
    ap.add_argument("--mode", choices=MODES, default="science")
    ap.add_argument("--sectors", default="all")
    ap.add_argument("--eccentric", action="store_true")
    ap.add_argument("--index", type=int,
                    help="run only the N-th unique TIC of the APC list, 0-based (job arrays)")
    ap.add_argument("--tic", type=int, nargs="*", help="run only these TIC IDs")
    ap.add_argument("--force", action="store_true", help="re-run targets that already have DONE.json")
    args = ap.parse_args()

    out = Path(args.out)
    tics = [int(t) for t in pd.read_csv(args.apc)["tid"].drop_duplicates()]
    if args.tic:
        tics = args.tic
    elif args.index is not None:
        if not 0 <= args.index < len(tics):
            print(f"--index {args.index} out of range: {len(tics)} unique TICs (valid 0..{len(tics) - 1})")
            return 2
        tics = [tics[args.index]]

    n_ok = 0
    for tic in tics:
        if (out / f"TIC {tic}" / "DONE.json").exists() and not args.force:
            print(f"TIC {tic}: done, skipping")
            n_ok += 1
            continue
        print(f"TIC {tic}: running ({args.mode})", flush=True)
        st = run_target(tic, out, args.mode, args.sectors, args.eccentric)
        n_ok += st["ok"]
        print(f"TIC {tic}: {'OK ' + str(st.get('dispositions')) if st['ok'] else 'FAILED ' + st['error']}"
              f"  {st.get('timings', {})}", flush=True)
    print(f"{n_ok}/{len(tics)} targets finished")
    return 0 if n_ok == len(tics) else 1


if __name__ == "__main__":
    sys.exit(main())
