"""Pre-registered tests H1-H4, K1-K3. Reads data/good.parquet, writes results/*.

Every number that the README quotes is printed here and saved to results/summary.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from patsy import dmatrix
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RES.mkdir(exist_ok=True)
MIN_N = 300
rng = np.random.default_rng(20261211)
out = {}


def design(g, col="P_pk", showers=None):
    g = g[g["shower"].isin(showers)] if showers is not None else g
    y = np.log10(g[col].to_numpy())
    lm = np.log10(g["mass"].to_numpy(float))
    lc = np.log10(g["cosz"].to_numpy(float))
    S = dmatrix("bs(lm, df=5) + lc", {"lm": lm, "lc": lc}, return_type="dataframe")
    cats = pd.Categorical(g["shower"])
    D = pd.get_dummies(cats).to_numpy(float)  # one column per shower, no global intercept
    X = np.hstack([D, S.iloc[:, 1:].to_numpy()])  # drop patsy intercept
    ref = dmatrix(S.design_info, {"lm": [np.median(lm)], "lc": [np.median(lc)]}, return_type="dataframe")
    return X, y, ref.iloc[:, 1:].to_numpy()[0], D.shape[1], cats.categories, g["day"].to_numpy()


def solve(X, y, ref, k, cats, w=None):
    if w is not None:
        sw = np.sqrt(w)
        X, y = X * sw[:, None], y * sw
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return pd.Series(beta[:k] + ref @ beta[k:], index=cats)


def adjusted_pressure(g, col="P_pk", showers=None):
    """log10 P ~ shower + spline(log10 m) + log10 cos z; return shower effect at median mass/zenith (log10 Pa)."""
    X, y, ref, k, cats, _ = design(g, col, showers)
    return solve(X, y, ref, k, cats)


g = pd.read_parquet(ROOT / "data" / "good.parquet")
counts = g["shower"].value_counts()
showers = [s for s, n in counts.items() if n >= MIN_N and s != "SPO"]
out["n_good"] = int(len(g))
out["n_sporadic"] = int(counts.get("SPO", 0))
out["n_showers"] = len(showers)
print(f"good {len(g)}, sporadic {out['n_sporadic']}, showers with >= {MIN_N}: {len(showers)}")

fit_set = showers + ["SPO"]
adj = adjusted_pressure(g, "P_pk", fit_set)
adj_us = adjusted_pressure(g, "P_pk_us", fit_set)
adj_beg = adjusted_pressure(g, "P_beg", fit_set)
tab = pd.DataFrame({
    "n": counts.reindex(fit_set),
    "logP_pk_adj": adj.reindex(fit_set),
    "logP_pk_adj_ussa": adj_us.reindex(fit_set),
    "logP_beg_adj": adj_beg.reindex(fit_set),
    "median_v": g.groupby("shower")["vinit"].median().reindex(fit_set),
    "median_F": g.groupby("shower")["F"].median().reindex(fit_set),
    "median_KB": g.groupby("shower")["KB"].median().reindex(fit_set),
    "median_TJ": g.groupby("shower")["tj"].median().reindex(fit_set),
    "median_peak_ht": g.groupby("shower")["peak_ht"].median().reindex(fit_set),
    "median_logm": np.log10(g["mass"]).groupby(g["shower"]).median().reindex(fit_set),
}).sort_values("logP_pk_adj", ascending=False)
tab["rank"] = np.arange(1, len(tab) + 1)
# descriptive 95% intervals: Poisson bootstrap over observing days (not a pre-registered test)
X, y, ref, k, cats, day = design(g, "P_pk", fit_set)
days, inv = np.unique(day, return_inverse=True)
p = X.shape[1]
XtX = np.zeros((len(days), p, p)); Xty = np.zeros((len(days), p))
order = np.argsort(inv); bounds = np.searchsorted(inv[order], np.arange(len(days) + 1))
for j in range(len(days)):  # per-day normal-equation blocks, so each bootstrap draw is a weighted sum
    idx = order[bounds[j]:bounds[j + 1]]
    XtX[j] = X[idx].T @ X[idx]; Xty[j] = X[idx].T @ y[idx]
B = 200
boots = []
for _ in range(B):
    w = rng.poisson(1.0, len(days)).astype(float)
    A = np.tensordot(w, XtX, 1)
    beta = np.linalg.lstsq(A, np.tensordot(w, Xty, 1), rcond=None)[0]
    est = beta[:k] + ref @ beta[k:]
    est[np.diag(A)[:k] == 0] = np.nan  # shower absent from this draw (single-night outbursts)
    boots.append(pd.Series(est, index=cats))
boots = pd.DataFrame(boots)
tab["lo"] = boots.quantile(0.025).reindex(tab.index)
tab["hi"] = boots.quantile(0.975).reindex(tab.index)
del X
tab.to_csv(RES / "shower_ladder.csv", float_format="%.4f")
print(tab.head(15).round(3)); print(tab.tail(10).round(3))

# ---- Deviation 1 (added after the smoke test, not pre-registered): speed-matched excess.
# The sporadic band crosses iso-pressure lines, so P_peak falls with speed for all meteoroids.
# Fit sporadics: log P ~ spline(log v) + spline(log m) + log cos z; a shower's excess is the
# median residual of its meteors against that sporadic baseline.
spo_all = g[g["shower"] == "SPO"]
f_base = "bs(lv, df=6, lower_bound=lo_v, upper_bound=hi_v) + bs(lm, df=5, lower_bound=lo_m, upper_bound=hi_m) + lc"
bounds_kw = {"lo_v": np.log10(11), "hi_v": np.log10(73.5),
             "lo_m": np.log10(g["mass"].min()) - 0.01, "hi_m": np.log10(g["mass"].max()) + 0.01}


def base_X(d, info=None):
    env = {"lv": np.log10(d["vinit"].to_numpy(float)), "lm": np.log10(d["mass"].to_numpy(float)),
           "lc": np.log10(d["cosz"].to_numpy(float)), **bounds_kw}
    return dmatrix(info or f_base, env, return_type="dataframe")


Xs = base_X(spo_all)
bb = np.linalg.lstsq(Xs.to_numpy(), np.log10(spo_all["P_pk"].to_numpy()), rcond=None)[0]
g["resid"] = np.log10(g["P_pk"].to_numpy()) - base_X(g, Xs.design_info).to_numpy() @ bb
exc = g.groupby("shower")["resid"].median()
tab["excess_vs_spo"] = exc.reindex(tab.index)
eb = []
for s in tab.index:
    d = g[g["shower"] == s]
    days_s, inv_s = np.unique(d["day"].to_numpy(), return_inverse=True)
    r = d["resid"].to_numpy()
    bs_ = []
    for _ in range(200):
        w = rng.poisson(1.0, len(days_s))[inv_s]
        rr = np.repeat(r, w)
        bs_.append(np.median(rr) if len(rr) else np.nan)
    eb.append(np.nanpercentile(bs_, [2.5, 97.5]))
tab["exc_lo"], tab["exc_hi"] = np.array(eb).T
tab.to_csv(RES / "shower_ladder.csv", float_format="%.4f")

sh = tab.drop(index="SPO")
# ---- H1
p10, p90 = np.percentile(sh["logP_pk_adj"], [10, 90])
ratio = 10 ** (p90 - p10)
odd = adjusted_pressure(g[g["year"] % 2 == 1], "P_pk", fit_set)
even = adjusted_pressure(g[g["year"] % 2 == 0], "P_pk", fit_set)
both = [s for s in showers if s in odd.index and s in even.index
        and (g[(g.shower == s) & (g.year % 2 == 1)].shape[0] >= 100)
        and (g[(g.shower == s) & (g.year % 2 == 0)].shape[0] >= 100)]
rho_split = spearmanr(odd[both], even[both]).statistic
out["H1"] = {"p90_p10_ratio": ratio, "split_half_spearman": rho_split, "n_split": len(both),
             "holds": bool(ratio > 2 and rho_split >= 0.7)}
print("H1", out["H1"])

# ---- K1
n = len(sh); rank = sh["rank"].rank()
k1 = {"n_showers": n}
k1["GEM_rank"] = int(rank["GEM"]) if "GEM" in rank else None
k1["DRA_rank"] = int(rank["DRA"]) if "DRA" in rank else None
gem_ok = k1["GEM_rank"] is not None and k1["GEM_rank"] <= n / 3
dra_ok = True if k1["DRA_rank"] is None else k1["DRA_rank"] > 2 * n / 3
k1["passes"] = bool(gem_ok and dra_ok)
out["K1"] = k1
print("K1", k1)

# ---- K2
out["K2"] = {"spearman_msis_vs_ussa": spearmanr(sh["logP_pk_adj"], sh["logP_pk_adj_ussa"]).statistic}
out["K2"]["passes"] = bool(out["K2"]["spearman_msis_vs_ussa"] >= 0.9)
print("K2", out["K2"])

# ---- K3: Hemmelgarn et al. 2026 hardness classes, E hardest ... K softest
hard = {"GEM": "E", "SDA": "E", "PER": "G", "ORI": "G", "ETA": "G", "LYR": "I", "TAH": "K"}
present = {s: c for s, c in hard.items() if s in sh.index}
agree = tot = 0; detail = []
for a, ca in present.items():
    for b, cb in present.items():
        if ca < cb:  # a harder than b
            tot += 1
            ok = sh.loc[a, "logP_pk_adj"] > sh.loc[b, "logP_pk_adj"]
            agree += ok; detail.append(f"{a}>{b}:{'y' if ok else 'n'}")
out["K3"] = {"agree": int(agree), "of": tot, "pairs": detail, "missing": [s for s in hard if s not in present]}
print("K3", out["K3"])

# ---- H4
out["H4"] = {"spearman_F_vs_P": spearmanr(sh["median_F"], sh["logP_pk_adj"]).statistic}
out["H4"]["holds"] = bool(out["H4"]["spearman_F_vs_P"] > 0.5)
print("H4", out["H4"])

# ---- Deviation 1 re-run of K1, K3, H4 on the speed-matched excess
r2 = sh["excess_vs_spo"].rank(ascending=False)
dev = {"spearman_excess_vs_prereg": spearmanr(sh["excess_vs_spo"], sh["logP_pk_adj"]).statistic,
       "GEM_rank": int(r2["GEM"]) if "GEM" in r2 else None,
       "DRA_rank": int(r2["DRA"]) if "DRA" in r2 else None,
       "n_showers": n,
       "n_above_spo_CI": int((sh["exc_lo"] > 0).sum()), "n_below_spo_CI": int((sh["exc_hi"] < 0).sum()),
       "H4_spearman_F_vs_excess": spearmanr(sh["median_F"], sh["excess_vs_spo"]).statistic,
       "spearman_excess_vs_speed": spearmanr(sh["median_v"], sh["excess_vs_spo"]).statistic,
       "spearman_prereg_vs_speed": spearmanr(sh["median_v"], sh["logP_pk_adj"]).statistic}
a2 = t2 = 0
for a, ca in present.items():
    for b, cb in present.items():
        if ca < cb:
            t2 += 1; a2 += sh.loc[a, "excess_vs_spo"] > sh.loc[b, "excess_vs_spo"]
dev["K3_agree"] = int(a2); dev["K3_of"] = t2
out["Deviation1_speed_matched"] = dev
print("DEV1", dev)

# ---- H2: begin-height law for sporadics, bootstrap over days (Poisson weights)
spo = g[g["shower"] == "SPO"].copy()
spo["tjc"] = pd.cut(spo["tj"], [-np.inf, 2, 3, np.inf], labels=["HTC (TJ<2)", "JFC (2-3)", "AST (TJ>3)"])
PRED = {"constant pressure": -2.0, "Ceplecha KB": -2.5, "constant heat flux": -3.0}


def slope_fit(d, w=None):
    X = np.column_stack([np.ones(len(d)), np.log10(d["vinit"]), np.log10(d["mass"]), np.log10(d["cosz"])])
    y = np.log10(d["rho_beg"].to_numpy())
    if w is not None:
        sw = np.sqrt(w); X = X * sw[:, None]; y = y * sw
    return np.linalg.lstsq(X, y, rcond=None)[0][1]


def boot_slope(d, B=300):
    days, inv = np.unique(d["day"].to_numpy(), return_inverse=True)
    est = slope_fit(d)
    bs = np.array([slope_fit(d, rng.poisson(1.0, len(days))[inv].astype(float)) for _ in range(B)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    return est, lo, hi


h2 = {}
for sub, d0 in [("all v", spo), ("v < 50 km/s", spo[spo["vinit"] < 50])]:
    for c in spo["tjc"].cat.categories:
        d = d0[d0["tjc"] == c]
        if len(d) < 1000:
            continue
        est, lo, hi = boot_slope(d)
        inside = [k for k, b in PRED.items() if lo <= b <= hi]
        nearest = min(PRED, key=lambda k: abs(PRED[k] - est))
        h2[f"{c} | {sub}"] = {"n": int(len(d)), "slope": est, "lo": lo, "hi": hi,
                              "inside_CI": inside, "nearest": nearest}
        print("H2", c, sub, len(d), round(est, 3), (round(lo, 3), round(hi, 3)), inside, nearest)
out["H2"] = h2

# ---- H3: orbit class at matched speed
h3 = []
for v0 in range(11, 73, 5):
    d = spo[spo["vinit"].between(v0, v0 + 5, inclusive="left")]
    nc = d["tjc"].value_counts()
    if (nc < 200).any():
        continue
    X = pd.get_dummies(d["tjc"]).to_numpy(float)
    X = np.column_stack([X, np.log10(d["mass"]), np.log10(d["cosz"]), np.log10(d["vinit"])])
    y = np.log10(d["P_pk"].to_numpy())
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    htc, jfc, ast = b[0], b[1], b[2]
    cats = list(spo["tjc"].cat.categories)
    h3.append({"v_bin": f"{v0}-{v0+5}", "n_HTC": int(nc[cats[0]]), "n_JFC": int(nc[cats[1]]), "n_AST": int(nc[cats[2]]),
               "AST-JFC": ast - jfc, "JFC-HTC": jfc - htc})
h3 = pd.DataFrame(h3)
h3.to_csv(RES / "h3_orbit_bins.csv", index=False, float_format="%.4f")
print(h3.round(3))
if len(h3):
    frac = float(((h3["AST-JFC"] > 0) & (h3["JFC-HTC"] > 0)).mean())
else:
    frac = float("nan")
out["H3"] = {"bins": len(h3), "frac_bins_both_gaps_positive": frac,
             "frac_AST_gt_JFC": float((h3["AST-JFC"] > 0).mean()) if len(h3) else None,
             "frac_JFC_gt_HTC": float((h3["JFC-HTC"] > 0).mean()) if len(h3) else None,
             "holds": bool(frac >= 0.7)}
print("H3", out["H3"])

json.dump(out, open(RES / "summary.json", "w"), indent=2, default=float)
