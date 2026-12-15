"""Apply pre-registered quality cuts and add air density / dynamic pressure columns.

Writes data/good.parquet. Run with the project venv (needs pymsis).
"""
from pathlib import Path

import numpy as np
import pandas as pd
import pymsis

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"

# US Standard Atmosphere 1976 mass density (kg/m^3) at 10 km steps, log-linear interpolation between.
USSA_H = np.array([50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 160, 170], float)
USSA_RHO = np.array([1.027e-3, 3.097e-4, 8.283e-5, 1.846e-5, 3.416e-6, 5.604e-7, 9.708e-8,
                     2.222e-8, 8.152e-9, 3.831e-9, 2.076e-9, 1.233e-9, 7.815e-10])


def ussa(h_km):
    return 10 ** np.interp(h_km, USSA_H, np.log10(USSA_RHO))


def msis(jd, lon, lat, h_km, chunk=200_000):
    t = (pd.to_datetime(jd - 2440587.5, unit="D")).values.astype("datetime64[s]")
    out = np.empty(len(jd))
    for i in range(0, len(jd), chunk):
        s = slice(i, i + chunk)
        r = pymsis.calculate(t[s], lon[s], lat[s], h_km[s])
        out[s] = r[:, pymsis.Variable.MASS_DENSITY]
    return out


def load_all():
    files = sorted(DATA.glob("gmn_*.parquet"))
    return pd.concat([pd.read_parquet(f) for f in files], ignore_index=True)


def cuts(df):
    n0 = len(df)
    steps = {}
    m = df["qc"] >= 15; steps["qc>=15"] = m.copy()
    m &= df["beg_in"] & df["end_in"]; steps["both ends in view"] = m.copy()
    m &= df["n_stat"] >= 2; steps[">=2 stations"] = m.copy()
    med = df.loc[m, "fit_err"].median()
    m &= df["fit_err"] <= med; steps[f"fit_err<=median({med:.1f})"] = m.copy()
    m &= df["vinit"].between(11, 73); steps["11<=v<=73"] = m.copy()
    m &= df["ht_beg"].between(60, 160)
    m &= (df["peak_ht"] <= df["ht_beg"]) & (df["peak_ht"] >= df["ht_end"]); steps["heights sane"] = m.copy()
    m &= df["elev"] >= 15; steps["radiant elev>=15"] = m.copy()
    m &= df["mass"] > 0; steps["mass>0"] = m.copy()
    print(f"start {n0}")
    for k, v in steps.items():
        print(f"  {k:28s} {int(v.sum()):>9d}")
    return df[m].copy()


def main():
    df = load_all()
    df = df.drop_duplicates("id")
    g = cuts(df)
    # peak location by linear interpolation along the path in height
    frac = ((g["ht_beg"] - g["peak_ht"]) / (g["ht_beg"] - g["ht_end"])).clip(0, 1)
    g["lat_pk"] = g["lat_beg"] + frac * (g["lat_end"] - g["lat_beg"])
    dlon = ((g["lon_end"] - g["lon_beg"] + 180) % 360) - 180
    g["lon_pk"] = ((g["lon_beg"] + frac * dlon + 180) % 360) - 180
    jd = g["jd"].to_numpy()
    print("MSIS begin ...", flush=True)
    g["rho_beg"] = msis(jd, g["lon_beg"].to_numpy(float), g["lat_beg"].to_numpy(float), g["ht_beg"].to_numpy(float))
    print("MSIS peak ...", flush=True)
    g["rho_pk"] = msis(jd, g["lon_pk"].to_numpy(float), g["lat_pk"].to_numpy(float), g["peak_ht"].to_numpy(float))
    g["rho_beg_us"] = ussa(g["ht_beg"].to_numpy(float))
    g["rho_pk_us"] = ussa(g["peak_ht"].to_numpy(float))
    v = g["vinit"].to_numpy(float) * 1e3
    g["P_beg"] = g["rho_beg"] * v ** 2
    g["P_pk"] = g["rho_pk"] * v ** 2
    g["P_pk_us"] = g["rho_pk_us"] * v ** 2
    cosz = np.sin(np.radians(g["elev"].to_numpy(float)))
    g["cosz"] = cosz
    # Ceplecha KB in cgs: rho g/cm^3, v cm/s
    g["KB"] = np.log10(g["rho_beg"] * 1e-3) + 2.5 * np.log10(v * 100) - 0.5 * np.log10(cosz)
    g["shower"] = g["shower"].replace("...", "SPO")
    g["year"] = pd.to_datetime(g["jd"] - 2440587.5, unit="D").dt.year
    g["day"] = np.floor(g["jd"] - 0.5).astype(int)
    g.to_parquet(DATA / "good.parquet", index=False)
    print("good meteors:", len(g))


if __name__ == "__main__":
    main()
