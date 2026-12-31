#!/usr/bin/env python3
"""
P0.6 — How many TOIs per disposition have SPOC 2-min light curves?

MAST *metadata* only (astroquery Observations.query_criteria); no light curves are downloaded.

Counts, per host TIC:
  * spoc2m      : SPOC single-sector 2-min light curves (obs_id ends "-s", t_exptime = 120 s)
                  — what the pipeline fits (author="SPOC", cadence=120).
  * tessspoc_ffi: TESS-SPOC FFI light curves (200/600/1800 s), a possible fallback sample;
                  queried only for hosts without SPOC 2-min data (0 = not queried or none).

Writes  prereqs/p06_tic_availability.csv  (one row per TIC)
        prereqs/p06_summary.csv           (per disposition)
Run:    PYTHONNOUSERSITE=1 python publication_strategy/prereqs/p06_count_2min_availability.py
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DISPS = ["APC", "CP", "KP", "FP"]          # the study and calibration classes
CHUNK = 100


def load_toi() -> pd.DataFrame:
    path = sorted((ROOT / "data").glob("TOI_*.csv"))[-1]
    df = pd.read_csv(path, comment="#", low_memory=False)
    df["tid"] = df["tid"].astype(int)
    print(f"TOI table: {path.name}, {len(df)} rows", file=sys.stderr)
    return df, path.name


def query(tics: list[int], provenance: str, collection: str = "TESS") -> pd.DataFrame:
    from astroquery.mast import Observations

    rows = []
    for i in range(0, len(tics), CHUNK):
        names = [str(t) for t in tics[i:i + CHUNK]]
        for attempt in range(4):
            try:
                t = Observations.query_criteria(obs_collection=collection, dataproduct_type="timeseries",
                                                provenance_name=provenance, target_name=names)
                break
            except Exception as exc:  # noqa: BLE001  network hiccups
                print(f"  retry {attempt + 1} after {type(exc).__name__}", file=sys.stderr)
                time.sleep(5 * (attempt + 1))
        else:
            raise RuntimeError(f"MAST query failed for chunk {i}")
        if len(t):
            rows.append(t["target_name", "sequence_number", "t_exptime", "obs_id"].to_pandas())
        print(f"  {provenance}: {min(i + CHUNK, len(tics))}/{len(tics)}", file=sys.stderr)
    out = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["target_name", "sequence_number", "t_exptime", "obs_id"])
    out["tid"] = out["target_name"].astype(int)
    return out


def main() -> None:
    toi, toi_name = load_toi()
    toi = toi[toi["tfopwg_disp"].isin(DISPS)]
    tics = sorted(toi["tid"].unique().tolist())
    print(f"{len(tics)} unique host TICs in {DISPS}", file=sys.stderr)

    spoc = query(tics, "SPOC")
    single = spoc["obs_id"].str.endswith("-s") & np.isclose(spoc["t_exptime"].astype(float), 120.0)
    n2m = spoc[single].groupby("tid")["sequence_number"].nunique().rename("n_sectors_spoc2m")

    # TESS-SPOC FFI light curves are a high-level science product (obs_collection "HLSP");
    # only needed for hosts without 2-min data.
    no2m = [t for t in tics if t not in n2m.index]
    ffi = query(no2m, "TESS-SPOC", collection="HLSP")
    nffi = ffi.groupby("tid")["sequence_number"].nunique().rename("n_sectors_tessspoc_ffi")

    per_tic = pd.DataFrame({"tid": tics}).set_index("tid").join(n2m).join(nffi).fillna(0).astype(int)
    per_tic.to_csv(HERE / "p06_tic_availability.csv")

    toi = toi.join(per_tic, on="tid")
    rows = []
    for d in DISPS:
        s = toi[toi["tfopwg_disp"] == d]
        rows.append({
            "disposition": d, "n_toi": len(s), "n_tic": s["tid"].nunique(),
            "toi_with_spoc2m": int((s["n_sectors_spoc2m"] > 0).sum()),
            "frac_spoc2m": round(float((s["n_sectors_spoc2m"] > 0).mean()), 3),
            "toi_with_spoc2m_ge2sect": int((s["n_sectors_spoc2m"] >= 2).sum()),
            "toi_ffi_only": int(((s["n_sectors_spoc2m"] == 0) & (s["n_sectors_tessspoc_ffi"] > 0)).sum()),
            "toi_no_spoc_product": int(((s["n_sectors_spoc2m"] == 0) & (s["n_sectors_tessspoc_ffi"] == 0)).sum()),
            "median_spoc2m_sectors_if_any": float(s.loc[s["n_sectors_spoc2m"] > 0, "n_sectors_spoc2m"].median()),
        })
    summ = pd.DataFrame(rows)
    summ.attrs["toi_table"] = toi_name
    summ.to_csv(HERE / "p06_summary.csv", index=False)
    print(f"TOI table {toi_name}; queried MAST {time.strftime('%Y-%m-%d')}")
    print(summ.to_string(index=False))


if __name__ == "__main__":
    main()
