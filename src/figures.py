"""Figures for the Meteor Strength Ladder. Reads data/good.parquet and results/*."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize
from scipy.ndimage import gaussian_filter

from prepare import ussa

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "figures"; FIG.mkdir(exist_ok=True)
RES = ROOT / "results"
BG, FG, MUTED = "#07090f", "#e8ecf4", "#7d8799"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#2a3040",
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG})

NAMES = {"GEM": "Geminids", "PER": "Perseids", "ORI": "Orionids", "LEO": "Leonids", "SDA": "S. δ Aquariids",
         "DRA": "Draconids", "QUA": "Quadrantids", "ETA": "η Aquariids", "LYR": "Lyrids", "TAH": "τ Herculids",
         "STA": "S. Taurids", "NTA": "N. Taurids", "MON": "Monocerotids", "HYD": "σ Hydrids", "COM": "Comae Ber.",
         "CAP": "α Capricornids", "URS": "Ursids", "KCG": "κ Cygnids", "AUR": "Aurigids", "EGE": "ε Geminids",
         "SPE": "ε Perseids", "NOO": "Nov. Orionids", "JXA": "July ξ Arietids", "ARI": "Arietids",
         "DSX": "Daytime Sextantids", "PHO": "Phoenicids", "ZPE": "ζ Perseids", "AND": "Andromedids"}
cmap = plt.get_cmap("plasma")

g = pd.read_parquet(ROOT / "data" / "good.parquet",
                    columns=["shower", "vinit", "peak_ht", "ht_beg", "rho_beg", "mass", "cosz", "tj", "P_pk"])
lad = pd.read_csv(RES / "shower_ladder.csv", index_col=0)
summ = json.load(open(RES / "summary.json"))
sh = lad.drop(index="SPO")
HCOL = "excess_vs_spo"  # hero colour: strength beyond what speed alone predicts
norm = Normalize(sh[HCOL].quantile(0.05), sh[HCOL].quantile(0.95))


def iso_height(P, v_kms):
    """height (km) where USSA76 density gives ram pressure P at speed v."""
    h = np.linspace(60, 140, 2000)
    rho = ussa(h)
    return np.array([np.interp(np.log10(P / (v * 1e3) ** 2), np.log10(rho[::-1]), h[::-1]) for v in v_kms])


# ---------------- hero: height-speed plane
fig, ax = plt.subplots(figsize=(13, 8.5))
spo = g[g["shower"] == "SPO"]
H, xe, ye = np.histogram2d(spo["vinit"], spo["peak_ht"], bins=[240, 200], range=[[10, 74], [60, 125]])
ax.imshow(np.log1p(gaussian_filter(H.T, 1.2)), origin="lower", extent=[10, 74, 60, 125], aspect="auto",
          cmap="bone", alpha=0.55, vmin=0.3)
vv = np.linspace(11, 73, 200)
for P, lab in [(300, "0.3 kPa"), (1e3, "1 kPa"), (3e3, "3 kPa"), (1e4, "10 kPa"), (3e4, "30 kPa")]:
    hh = iso_height(P, vv)
    ax.plot(vv, hh, color="#4a5470", lw=0.8, ls=(0, (4, 4)), zorder=2)
    j = 6  # label near the left end, where lines are well separated
    if hh[j] < 63:
        j = int(np.argmin(np.abs(hh - 64)))
    ax.text(vv[j], hh[j] + 0.5, lab, color="#8a94ad", fontsize=8, ha="left", va="bottom", zorder=6)
import matplotlib.patheffects as pe
MAJOR = {  # shower: label offset (dv, dh) from its median point
    "GEM": (-1.0, -6.5), "SDA": (1.5, -5.5), "QUA": (2.5, 2.0), "CAP": (-1.5, 5.5), "AND": (-1.0, 5.5),
    "PER": (-3.0, -7.5), "ORI": (-6.5, 6.0), "ETA": (-4.0, -9.5), "LEO": (-1.0, 6.5), "LYR": (-6.0, 5.5),
    "STA": (-9.0, 2.5), "NTA": (-2.5, -6.5), "HYD": (2.0, -6.0), "URS": (-1.5, -6.5), "MON": (3.0, 3.0),
}
med = g.groupby("shower").agg(v=("vinit", "median"), h=("peak_ht", "median"))
minor = sh.index.difference(list(MAJOR))
ax.scatter(med.loc[minor, "v"], med.loc[minor, "h"], s=np.clip(sh.loc[minor, "n"] / 25, 8, 120),
           c=[cmap(norm(x)) for x in sh.loc[minor, HCOL]], alpha=0.75, edgecolor="none", zorder=3)
halo = [pe.withStroke(linewidth=3, foreground=BG)]
for s in MAJOR:
    if s not in sh.index:
        continue
    d = g[g["shower"] == s]
    c = cmap(norm(sh.loc[s, HCOL]))
    Hs, _, _ = np.histogram2d(d["vinit"], d["peak_ht"], bins=[240, 200], range=[[10, 74], [60, 125]])
    Hs = gaussian_filter(Hs.T, 2.0)
    lev = Hs.max() * 0.35
    ax.contourf(xe[:-1], ye[:-1], Hs, levels=[lev, Hs.max() + 1], colors=[c], alpha=0.22, zorder=4)
    ax.contour(xe[:-1], ye[:-1], Hs, levels=[lev], colors=[c], linewidths=1.4, zorder=5)
    dv, dh = MAJOR[s]
    mv, mh = med.loc[s, "v"], med.loc[s, "h"]
    ax.annotate(NAMES.get(s, s), (mv, mh), (mv + dv, mh + dh), color=c, fontsize=9.5, weight="bold",
                ha="center", zorder=7, path_effects=halo,
                arrowprops=dict(arrowstyle="-", color=c, lw=0.6, alpha=0.7))
ax.set_xlim(10, 74); ax.set_ylim(62, 122)
ax.set_xlabel("entry speed (km/s)"); ax.set_ylabel("height of peak brightness (km)")
ax.set_title("Meteor Strength Ladder: each shower is a cloud, dashed lines are equal ram pressure ρv²",
             loc="left", fontsize=14, color=FG, pad=14)
sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
cb = fig.colorbar(sm, ax=ax, pad=0.01, fraction=0.03)
cb.set_label("log₁₀ pressure vs sporadics at the same speed, mass, angle", color=FG)
cb.ax.yaxis.set_tick_params(color=MUTED)
ax.text(0.01, 0.015, f"Global Meteor Network 2018-2026, {summ['n_good']:,} high-quality trajectories "
        f"(grey: {summ['n_sporadic']:,} sporadics). Outlined: 15 major showers; dots: medians of "
        f"{summ['n_showers'] - 15} minor showers.\nAir density NRLMSIS 2.1; iso-pressure lines US Std. Atm. 1976.",
        transform=ax.transAxes, color=MUTED, fontsize=8)
fig.savefig(FIG / "hero_height_speed.png", dpi=170, bbox_inches="tight")
plt.close(fig)

# ---------------- ladder: pre-registered (left) and speed-matched (right)
shl = sh[(sh["n"] >= 2000) | sh.index.isin(list(MAJOR))]  # full table in results/shower_ladder.csv
fig, axes = plt.subplots(1, 2, figsize=(15, max(6, 0.27 * len(shl))))
for ax, col, lo, hi, ttl, xl in [
    (axes[0], "logP_pk_adj", "lo", "hi", "Pre-registered: adjusted for mass and angle",
     "ram pressure at peak brightness (kPa)"),
    (axes[1], "excess_vs_spo", "exc_lo", "exc_hi", "Deviation 1: compared with sporadics at the same speed",
     "pressure relative to sporadics of same speed, mass, angle (×)")]:
    l2 = shl.sort_values(col)
    yy = np.arange(len(l2))
    nn = Normalize(l2[col].quantile(0.05), l2[col].quantile(0.95))
    cols = [cmap(nn(x)) for x in l2[col]]
    sc = 1e3 if col == "logP_pk_adj" else 1
    ax.hlines(yy, 10 ** l2[lo] / sc, 10 ** l2[hi] / sc, color=cols, lw=2.2, alpha=0.8)
    ax.scatter(10 ** l2[col] / sc, yy, c=cols, s=np.clip(l2["n"] / 80, 12, 160), zorder=3, edgecolor=BG, lw=0.6)
    ref = 10 ** lad.loc["SPO", "logP_pk_adj"] / 1e3 if col == "logP_pk_adj" else 1.0
    ax.axvline(ref, color=MUTED, ls=":", lw=1)
    ax.text(ref, len(l2) - 0.3, " sporadics", color=MUTED, fontsize=8, va="bottom")
    ax.set_yticks(yy, [f"{NAMES[s]} ({s})" if s in NAMES else s for s in l2.index], fontsize=8.5)
    ax.set_xscale("log"); ax.set_xlabel(xl); ax.set_title(ttl, loc="left", fontsize=11.5)
    ax.tick_params(axis="y", colors=FG)
fig.suptitle("The ladder: fragile at the bottom, strong at the top (showers with 2,000+ meteors plus the 15 majors; bars: 95% bootstrap over nights)",
             x=0.01, ha="left", fontsize=13)
fig.tight_layout()
fig.savefig(FIG / "ladder.png", dpi=160, bbox_inches="tight"); plt.close(fig)

# ---------------- H2: begin-height law
fig, axes = plt.subplots(1, 3, figsize=(15, 5), sharey=True)
tjc = pd.cut(spo["tj"], [-np.inf, 2, 3, np.inf], labels=["Halley-type (TJ<2)", "Jupiter-family (2-3)", "asteroidal (TJ>3)"])
h2 = summ["H2"]
keys = ["HTC (TJ<2)", "JFC (2-3)", "AST (TJ>3)"]
for ax, lab, key in zip(axes, tjc.cat.categories, keys):
    d = spo[tjc == lab]
    # remove mass and angle effects with the same regression as the test
    X = np.column_stack([np.ones(len(d)), np.log10(d["vinit"]), np.log10(d["mass"]), np.log10(d["cosz"])])
    yv = np.log10(d["rho_beg"])
    b = np.linalg.lstsq(X, yv, rcond=None)[0]
    yadj = yv - b[2] * (np.log10(d["mass"]) - np.log10(d["mass"]).median()) - b[3] * (np.log10(d["cosz"]) - np.log10(d["cosz"]).median())
    ax.hexbin(np.log10(d["vinit"]), yadj, gridsize=70, bins="log", cmap="magma", mincnt=1)
    x0 = np.log10(d["vinit"]).median(); y0 = np.median(yadj)
    xs = np.linspace(np.log10(12), np.log10(72), 10)
    for slope, c, nm in [(-2, "#5ee6c8", "ρv² const (−2)"), (-2.5, "#ffd166", "Ceplecha (−2.5)"),
                         (-3, "#ff6b9a", "ρv³ const (−3)")]:
        ax.plot(xs, y0 + slope * (xs - x0), color=c, lw=1.3, label=nm)
    r = h2.get(f"{key} | all v")
    if r:
        ax.set_title(f"{lab}\nfitted slope {r['slope']:.2f} [{r['lo']:.2f}, {r['hi']:.2f}]", fontsize=10)
    ax.set_xlabel("log₁₀ entry speed (km/s)")
axes[0].set_ylabel("log₁₀ air density at begin height (kg/m³), mass/angle adjusted")
axes[0].legend(fontsize=8, facecolor=BG, edgecolor="#2a3040", labelcolor=FG)
fig.suptitle("What sets the height where a sporadic meteor first lights up?", x=0.01, y=1.06, ha="left", fontsize=13)
fig.savefig(FIG / "begin_height_law.png", dpi=150, bbox_inches="tight"); plt.close(fig)

# ---------------- H3
h3 = pd.read_csv(RES / "h3_orbit_bins.csv")
if len(h3):
    fig, ax = plt.subplots(figsize=(8, 4.5))
    x = np.arange(len(h3))
    ax.bar(x - 0.2, 10 ** h3["AST-JFC"], 0.4, color="#ffd166", label="asteroidal ÷ Jupiter-family")
    ax.bar(x + 0.2, 10 ** h3["JFC-HTC"], 0.4, color="#5ee6c8", label="Jupiter-family ÷ Halley-type")
    ax.axhline(1, color=MUTED, lw=1)
    ax.set_xticks(x, h3["v_bin"]); ax.set_xlabel("entry-speed bin (km/s)")
    ax.set_ylabel("pressure ratio at peak brightness")
    ax.set_title("Sporadics: does orbit predict strength at the same speed?", loc="left")
    ax.legend(facecolor=BG, edgecolor="#2a3040", labelcolor=FG, fontsize=9)
    fig.savefig(FIG / "orbit_classes.png", dpi=150, bbox_inches="tight"); plt.close(fig)
print("figures written")
