"""Round 2 tests (PREREGISTRATION_R2.md): H5, H5b, H6, H7, K1b, K3b, K5, K6, K7, plus the
exploratory band split. Writes results/round2_summary.json and results/round2_showers.csv."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from patsy import dmatrix
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
DATA = ROOT / "data"
rng = np.random.default_rng(20261218)
out = {}

g = pd.read_parquet(DATA / "good.parquet")
g = g.merge(pd.read_parquet(DATA / "scale_height.parquet"), on="id", how="left")
r1 = pd.read_csv(RES / "shower_ladder.csv", index_col=0)
showers = [s for s in r1.index if s != "SPO"]
print("good", len(g), "showers", len(showers), "H_pk median", round(g["H_pk"].median(), 2))


def baseline_resid(d, size="mass", col="P_pk"):
    """S_sm: log10 P minus sporadic baseline spline(log v) + spline(size) + log cos z, fitted on d's sporadics."""
    sz = np.log10(d["mass"].to_numpy(float)) if size == "mass" else d["peak_mag"].to_numpy(float)
    lo_s, hi_s = sz.min() - 0.01, sz.max() + 0.01
    f = ("bs(lv, df=6, lower_bound=lo_v, upper_bound=hi_v) + "
         "bs(sz, df=5, lower_bound=lo_s, upper_bound=hi_s) + lc")
    env = {"lv": np.log10(d["vinit"].to_numpy(float)), "sz": sz, "lc": np.log10(d["cosz"].to_numpy(float)),
           "lo_v": np.log10(10.9), "hi_v": np.log10(73.6), "lo_s": lo_s, "hi_s": hi_s}
    X = dmatrix(f, env, return_type="dataframe").to_numpy()
    y = np.log10(d[col].to_numpy())
    spo = (d["shower"] == "SPO").to_numpy()
    b = np.linalg.lstsq(X[spo], y[spo], rcond=None)[0]
    return y - X @ b


g["S_sm"] = baseline_resid(g)
g["S_phys"] = (np.log10(g["P_pk"]) - np.log10(g["mass"]) / 3 - np.log10(g["cosz"]) + np.log10(g["H_pk"]))
sh = g[g["shower"].isin(showers)]
tab = pd.DataFrame({
    "n": sh.groupby("shower").size(),
    "S_sm": sh.groupby("shower")["S_sm"].median(),
    "S_phys": sh.groupby("shower")["S_phys"].median(),
    "q": sh.groupby("shower")["q"].median(),
    "v": sh.groupby("shower")["vinit"].median(),
    "tj": sh.groupby("shower")["tj"].median(),
    "incl": sh.groupby("shower")["incl"].median(),
})
spo_phys = g.loc[g["shower"] == "SPO", "S_phys"].median()
tab["S_phys_rel"] = tab["S_phys"] - spo_phys
# check S_sm reproduces round 1
out["S_sm_vs_round1_spearman"] = spearmanr(tab["S_sm"], r1.loc[tab.index, "excess_vs_spo"]).statistic
print("S_sm reproduces round 1:", round(out["S_sm_vs_round1_spearman"], 4))

# ---- K7
out["K7_spearman_Ssm_Sphys"] = spearmanr(tab["S_sm"], tab["S_phys"]).statistic
print("K7", round(out["K7_spearman_Ssm_Sphys"], 3))


# ---- H5
def h5(metric):
    X = np.column_stack([np.ones(len(tab)), np.log10(tab["q"]), tab["v"], tab["tj"]])
    y = tab[metric].to_numpy()
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(tab), len(tab))
        bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0][1])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return {"coef_log_q": b[1], "lo": lo, "hi": hi, "coef_v": b[2], "coef_tj": b[3],
            "spearman_q": spearmanr(tab["q"], tab[metric]).statistic,
            "holds": bool(b[1] < 0 and hi < 0)}


out["H5"] = h5("S_sm")
out["H5_on_S_phys"] = h5("S_phys")
print("H5", out["H5"]); print("H5 S_phys", out["H5_on_S_phys"])

# ---- H5b
spo = g[g["shower"] == "SPO"].copy()
spo["tjc"] = pd.cut(spo["tj"], [-np.inf, 2, 3, np.inf], labels=["HTC", "JFC", "AST"])
cells = []
for c in ["HTC", "JFC", "AST"]:
    for v0 in range(11, 73, 5):
        d = spo[(spo["tjc"] == c) & spo["vinit"].between(v0, v0 + 5, inclusive="left")]
        if len(d) < 500:
            continue
        x = np.log10(d["q"].to_numpy(float)); y = d["S_sm"].to_numpy()
        slope = np.polyfit(x, y, 1)[0]
        cells.append({"tj_class": c, "v_bin": f"{v0}-{v0+5}", "n": len(d), "slope_S_on_logq": slope,
                      "q_median": float(np.median(d["q"]))})
cells = pd.DataFrame(cells)
cells.to_csv(RES / "round2_h5b_cells.csv", index=False, float_format="%.4f")
fneg = float((cells["slope_S_on_logq"] < 0).mean())
out["H5b"] = {"cells": len(cells), "frac_negative": fneg, "holds": bool(fneg >= 0.7)}
print(cells.round(3)); print("H5b", out["H5b"])

# ---- H6
def h6(d):
    X = np.column_stack([np.ones(len(d)), np.log10(d["mass"]), np.log10(d["cosz"]), np.log10(d["H_pk"]),
                         np.log10(d["vinit"])])
    b = np.linalg.lstsq(X, np.log10(d["P_pk"].to_numpy()), rcond=None)[0]
    pred = {"mass": (1 / 3, 0.1), "cosz": (1.0, 0.25), "H": (-1.0, 0.25), "v": (0.0, 0.25)}
    est = dict(zip(["mass", "cosz", "H", "v"], b[1:]))
    ok = {k: bool(abs(est[k] - p) <= tol) for k, (p, tol) in pred.items()}
    return {"n": len(d), "coef": est, "within_tolerance": ok, "holds": all(ok.values())}


out["H6"] = {"all": h6(spo)}
for c in ["HTC", "JFC", "AST"]:
    out["H6"][c] = h6(spo[spo["tjc"] == c])
print("H6", json.dumps(out["H6"], default=float, indent=1))


# ---- H7
def h2slope(d):
    X = np.column_stack([np.ones(len(d)), np.log10(d["vinit"]), np.log10(d["mass"]), np.log10(d["cosz"])])
    return np.linalg.lstsq(X, np.log10(d["rho_beg"].to_numpy()), rcond=None)[0][1]


h7 = {}
bins = {"bright (<= -1)": spo["peak_mag"] <= -1, "middle (-1 to +1)": spo["peak_mag"].between(-1, 1, inclusive="right"),
        "faint (> +1)": spo["peak_mag"] > 1}
for vr, vm in [("all v", spo["vinit"] > 0), ("v < 50", spo["vinit"] < 50)]:
    h7[vr] = {}
    for bn, bm in bins.items():
        sl = {c: h2slope(spo[bm & vm & (spo["tjc"] == c)]) for c in ["HTC", "JFC", "AST"]}
        h7[vr][bn] = {"slopes": sl, "spread": max(sl.values()) - min(sl.values()),
                      "n": int((bm & vm).sum())}
    h7[vr]["converges"] = bool(h7[vr]["bright (<= -1)"]["spread"] < h7[vr]["faint (> +1)"]["spread"])
out["H7"] = h7
out["H7"]["holds"] = bool(h7["all v"]["converges"] and h7["v < 50"]["converges"])
print("H7", json.dumps(h7, default=float, indent=1))

# ---- K5 velocity core
core = []
for s in showers:
    d = sh[sh["shower"] == s]
    lo, hi = d["vgeo"].quantile([0.25, 0.75])
    core.append(d.loc[d["vgeo"].between(lo, hi), "S_sm"].median())
tab["S_sm_core"] = pd.Series(core, index=showers)
and_rank = int(tab["S_sm_core"].rank(ascending=True)["AND"])
out["K5"] = {"spearman_core_vs_full": spearmanr(tab["S_sm"], tab["S_sm_core"]).statistic,
             "AND_rank_from_bottom": and_rank}
out["K5"]["passes"] = bool(out["K5"]["spearman_core_vs_full"] >= 0.9 and and_rank <= 5)
print("K5", out["K5"])

# ---- K6 peak magnitude as size control
g["S_sm_mag"] = baseline_resid(g, size="mag")
tab["S_sm_mag"] = g[g["shower"].isin(showers)].groupby("shower")["S_sm_mag"].median()
out["K6"] = {"spearman_mag_vs_round1": spearmanr(tab["S_sm_mag"], r1.loc[tab.index, "excess_vs_spo"]).statistic}
out["K6"]["passes"] = bool(out["K6"]["spearman_mag_vs_round1"] >= 0.9)
out["H5_on_S_sm_mag"] = h5("S_sm_mag")
print("K6", out["K6"]); print("H5 on mag control", out["H5_on_S_sm_mag"])

# ---- K1b, K3b loose set
lo = pd.read_parquet(DATA / "loose.parquet")
lo["S_sm"] = baseline_resid(lo)
cnt = lo["shower"].value_counts()
lsh = [s for s, n in cnt.items() if n >= 100 and s != "SPO"]
lt = lo[lo["shower"].isin(lsh)].groupby("shower")["S_sm"].median().sort_values(ascending=False)
lr = lt.rank(ascending=False)
nL = len(lt)
k1b = {"n_showers_loose": nL, "DRA_n": int(cnt.get("DRA", 0)), "TAH_n": int(cnt.get("TAH", 0)),
       "GEM_rank": int(lr["GEM"])}
k1b["GEM_top_half"] = bool(lr["GEM"] <= nL / 2)
if "DRA" in lr:
    k1b["DRA_rank"] = int(lr["DRA"]); k1b["DRA_bottom_third"] = bool(lr["DRA"] > 2 * nL / 3)
    k1b["passes"] = bool(k1b["GEM_top_half"] and k1b["DRA_bottom_third"])
else:
    k1b["passes"] = None
out["K1b"] = k1b
if "TAH" in lr and "LYR" in lr:
    out["K3b"] = {"TAH_rank": int(lr["TAH"]), "LYR_rank": int(lr["LYR"]), "passes": bool(lr["TAH"] > lr["LYR"])}
else:
    out["K3b"] = {"passes": None}
lt.to_csv(RES / "round2_loose_ladder.csv", header=["S_sm"], float_format="%.4f")
print("K1b", out["K1b"]); print("K3b", out["K3b"])

# ---- exploratory: begin-height bands in JFC sporadics
j = spo[spo["tjc"] == "JFC"].copy()
X = np.column_stack([np.ones(len(j)), np.log10(j["vinit"]), np.log10(j["mass"]), np.log10(j["cosz"])])
yv = np.log10(j["rho_beg"].to_numpy())
j["resid"] = yv - X @ np.linalg.lstsq(X, yv, rcond=None)[0]
j["region"] = pd.cut(j["lon_beg"], [-181, -30, 60, 181], labels=["Americas", "Europe/Africa", "Asia/Oceania"])
j["upper"] = j["resid"] > 0.25
expl = {"by_year": j.groupby("year")["upper"].mean().round(3).to_dict(),
        "by_region": j.groupby("region", observed=True)["upper"].mean().round(3).to_dict(),
        "by_n_stat": j.groupby(j["n_stat"].clip(upper=5))["upper"].mean().round(3).to_dict(),
        "resid_hist": np.histogram(j["resid"], bins=np.arange(-1.5, 1.55, 0.1))[0].tolist()}
out["exploratory_bands"] = expl
print("bands", expl)

tab.sort_values("S_sm", ascending=False).to_csv(RES / "round2_showers.csv", float_format="%.4f")
json.dump(out, open(RES / "round2_summary.json", "w"), indent=2, default=float)
print("done")
