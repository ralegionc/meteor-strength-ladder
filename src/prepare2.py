"""Round 2 inputs.

1. Local density scale height H at peak height (NRLMSIS 2.1 at peak and peak + 1 km) for the good set.
2. A loose-cut set (Qc >= 10, radiant elevation >= 10, no fit-error or both-ends cut) with US Standard
   Atmosphere densities, for the Draconid / tau Herculid checks.
"""
from pathlib import Path

import numpy as np
import pandas as pd

from prepare import DATA, load_all, msis, ussa

g = pd.read_parquet(DATA / "good.parquet")
print("MSIS at peak + 1 km for", len(g), flush=True)
rho_up = msis(g["jd"].to_numpy(), g["lon_pk"].to_numpy(float), g["lat_pk"].to_numpy(float),
              g["peak_ht"].to_numpy(float) + 1.0)
g["H_pk"] = 1.0 / np.log(g["rho_pk"].to_numpy() / rho_up)  # km
print(g["H_pk"].describe(), flush=True)
g[["id", "H_pk"]].to_parquet(DATA / "scale_height.parquet", index=False)

df = load_all().drop_duplicates("id")
m = (df["qc"] >= 10) & (df["elev"] >= 10) & (df["n_stat"] >= 2) & df["vinit"].between(11, 73)
m &= df["ht_beg"].between(60, 160) & (df["peak_ht"] <= df["ht_beg"]) & (df["peak_ht"] >= df["ht_end"])
m &= df["mass"] > 0
lo = df[m].copy()
lo["shower"] = lo["shower"].replace("...", "SPO")
lo["cosz"] = np.sin(np.radians(lo["elev"].to_numpy(float)))
lo["P_pk"] = ussa(lo["peak_ht"].to_numpy(float)) * (lo["vinit"].to_numpy(float) * 1e3) ** 2
lo["day"] = np.floor(lo["jd"] - 0.5).astype(int)
keep = ["id", "shower", "vinit", "vgeo", "mass", "peak_mag", "cosz", "P_pk", "q", "tj", "day"]
lo[keep].to_parquet(DATA / "loose.parquet", index=False)
print("loose meteors:", len(lo), "DRA", (lo.shower == "DRA").sum(), "TAH", (lo.shower == "TAH").sum())
