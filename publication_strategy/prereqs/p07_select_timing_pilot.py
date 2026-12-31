#!/usr/bin/env python3
"""
Timing pilot: pick 10 APC hosts that span the main cost drivers of a fit — number of SPOC 2-min
sectors and orbital period (together they set the number of in-transit-window cadences).
One random host (seed 2026) per cell; the last cell is the expected worst case.
Writes apc_list/timing_pilot_APC_list.csv (tracked by git, so the cluster gets it) in the same format as apc_list/APC_list.csv.
"""
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CELLS = [  # (min sectors, max sectors, min P, max P)
    (1, 1, 3, 10), (1, 1, 0, 1), (2, 2, 1, 3), (3, 4, 3, 10), (3, 4, 0, 1),
    (5, 8, 1, 3), (5, 8, 10, 1000), (9, 20, 0, 1), (21, 100, 3, 10), (21, 100, 0, 1),
]

apc = pd.read_csv(ROOT / "apc_list/APC_list.csv")
av = pd.read_csv(HERE / "p06_tic_availability.csv").set_index("tid")
apc = apc.join(av, on="tid")
apc = apc[(apc.groupby("tid")["tid"].transform("size") == 1) & apc["pl_orbper"].notna()]
picks = []
for smin, smax, pmin, pmax in CELLS:
    cell = apc[apc.n_sectors_spoc2m.between(smin, smax) & (apc.pl_orbper > pmin) & (apc.pl_orbper <= pmax)]
    picks.append(cell.sample(1, random_state=2026))
sel = pd.concat(picks)
sel.drop(columns=["n_sectors_spoc2m", "n_sectors_tessspoc_ffi"]).to_csv(ROOT / "apc_list/timing_pilot_APC_list.csv", index=False)
print(sel[["toi", "tid", "pl_orbper", "pl_trandurh", "pl_trandep", "n_sectors_spoc2m"]].to_string(index=False))
