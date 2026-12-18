"""Round 2 figures: Sun-baking across showers, within sporadics, loose-cut known answers, begin-height bands."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import Normalize, TwoSlopeNorm

ROOT = Path(__file__).resolve().parent.parent
FIG, RES, DATA = ROOT / "figures", ROOT / "results", ROOT / "data"
BG, FG, MUTED = "#07090f", "#e8ecf4", "#7d8799"
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": FG, "axes.labelcolor": FG,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.edgecolor": "#2a3040",
                     "figure.facecolor": BG, "axes.facecolor": BG, "savefig.facecolor": BG})
halo = [pe.withStroke(linewidth=3, foreground=BG)]
NAMES = {"GEM": "Geminids", "PER": "Perseids", "ORI": "Orionids", "LEO": "Leonids", "SDA": "S. δ Aquariids",
         "QUA": "Quadrantids", "ETA": "η Aquariids", "LYR": "Lyrids", "STA": "S. Taurids", "NTA": "N. Taurids",
         "MON": "Monocerotids", "HYD": "σ Hydrids", "CAP": "α Capricornids", "URS": "Ursids", "AND": "Andromedids",
         "DRA": "Draconids", "TAH": "τ Herculids", "COM": "Comae Ber.", "EGE": "ε Geminids", "ARI": "Arietids",
         "DAD": "Daytime Arietids?"}
NAMES.pop("DAD")
summ = json.load(open(RES / "round2_summary.json"))
tab = pd.read_csv(RES / "round2_showers.csv", index_col=0)

# ---------------- hero 2: strength vs perihelion distance
OFF = {"QUA": (-8, 8), "ETA": (-10, -22), "CAP": (8, -16), "ORI": (-10, 10), "LYR": (8, -2), "PER": (8, 6),
       "LEO": (8, 0), "URS": (8, -4), "AND": (-8, 6)}
fig, ax = plt.subplots(figsize=(12, 7.5))
cm = plt.get_cmap("viridis")
vn = Normalize(15, 72)
ax.axhline(1, color=MUTED, lw=0.8, ls=":")
ax.text(1.02, 1.0, "sporadics", color=MUTED, fontsize=8, va="bottom", ha="right",
        transform=ax.get_yaxis_transform())
sc = ax.scatter(tab["q"], 10 ** tab["S_sm"], s=np.clip(tab["n"] / 40, 10, 400), c=tab["v"], cmap=cm, norm=vn,
                alpha=0.85, edgecolor=BG, lw=0.6, zorder=3)
# fitted log-q effect at median speed and TJ
h5 = summ["H5"]
qq = np.logspace(np.log10(tab["q"].min()), np.log10(tab["q"].max()), 50)
b0 = (tab["S_sm"] - h5["coef_log_q"] * np.log10(tab["q"]) - h5["coef_v"] * tab["v"] - h5["coef_tj"] * tab["tj"]).mean()
yy = b0 + h5["coef_log_q"] * np.log10(qq) + h5["coef_v"] * tab["v"].median() + h5["coef_tj"] * tab["tj"].median()
ax.plot(qq, 10 ** yy, color="#ffd166", lw=2, zorder=2,
        label=f"fit at median speed and TJ: ×{10 ** (-h5['coef_log_q']):.2f} per tenfold closer to the Sun")
for s in ["SDA", "GEM", "HYD", "QUA", "NTA", "STA", "PER", "ORI", "ETA", "LEO", "LYR", "URS", "AND", "CAP", "MON"]:
    if s in tab.index:
        off = OFF.get(s, (6, 4))
        ax.annotate(NAMES[s], (tab.loc[s, "q"], 10 ** tab.loc[s, "S_sm"]), off, textcoords="offset points",
                    color=FG, fontsize=9, path_effects=halo, zorder=5, ha="right" if off[0] < 0 else "left",
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5) if abs(off[1]) > 10 else None)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("perihelion distance q (AU), closest approach to the Sun")
ax.set_ylabel("strength: pressure at peak vs sporadics of same speed, mass, angle (×)")
ax.set_title("Baked by the Sun: showers that pass closer to the Sun survive deeper into the air",
             loc="left", fontsize=13.5)
cb = fig.colorbar(sc, ax=ax, pad=0.01, fraction=0.03); cb.set_label("median entry speed (km/s)", color=FG)
ax.legend(loc="upper right", facecolor=BG, edgecolor="#2a3040", labelcolor=FG, fontsize=9)
ax.text(0.99, -0.1, f"177 showers, {int(tab['n'].sum()):,} shower meteors. Regression controls speed and TJ; "
        f"log q coefficient {h5['coef_log_q']:.2f} [{h5['lo']:.2f}, {h5['hi']:.2f}]",
        transform=ax.transAxes, ha="right", va="top", color=MUTED, fontsize=8)
fig.savefig(FIG / "r2_sun_baking.png", dpi=170, bbox_inches="tight"); plt.close(fig)

# ---------------- H5b cells
cells = pd.read_csv(RES / "round2_h5b_cells.csv")
piv = cells.pivot(index="tj_class", columns="v_bin", values="slope_S_on_logq").reindex(["AST", "JFC", "HTC"])
piv = piv[sorted(piv.columns, key=lambda s: int(s.split("-")[0]))]
fig, ax = plt.subplots(figsize=(12, 3.4))
im = ax.imshow(piv.to_numpy(float), cmap="RdBu_r", norm=TwoSlopeNorm(0, -0.8, 0.8), aspect="auto")
for (i, j), v in np.ndenumerate(piv.to_numpy(float)):
    if np.isfinite(v):
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if abs(v) > 0.4 else "#111")
ax.set_xticks(range(piv.shape[1]), piv.columns, fontsize=8); ax.set_xlabel("entry speed (km/s)")
ax.set_yticks(range(3), ["asteroidal (TJ>3)", "Jupiter-family", "Halley-type (TJ<2)"])
ax.set_title(f"Sporadics: slope of strength on log q in every cell is negative ({len(cells)} of {len(cells)})",
             loc="left", fontsize=12)
cb = fig.colorbar(im, ax=ax, pad=0.01); cb.set_label("slope (dex per dex q)", color=FG)
fig.savefig(FIG / "r2_sporadic_cells.png", dpi=160, bbox_inches="tight"); plt.close(fig)

# ---------------- loose ladder known answers
lt = pd.read_csv(RES / "round2_loose_ladder.csv", index_col=0)["S_sm"].sort_values()
fig, ax = plt.subplots(figsize=(12, 3.6))
x = np.arange(len(lt))
ax.bar(x, 10 ** lt.values - 1, bottom=1, color="#3a4258", width=1.0)
hl = {"TAH": "#ff6b9a", "DRA": "#ff6b9a", "AND": "#c77dff", "LYR": "#5ee6c8", "GEM": "#ffd166", "SDA": "#ffd166"}
for s, c in hl.items():
    if s in lt.index:
        i = list(lt.index).index(s)
        ax.bar(i, 10 ** lt[s] - 1, bottom=1, color=c, width=1.6)
        rank = len(lt) - i
        dx, dy = {"TAH": (40, -6), "DRA": (40, 9), "AND": (40, 24)}.get(s, (0, 18 if lt[s] > 0 else -30))
        ax.annotate(f"{NAMES[s]} #{rank} of {len(lt)}" if s in ("TAH", "DRA", "AND") else f"{NAMES[s]}\n#{rank} of {len(lt)}",
                    (i, 1.0 if s == "LYR" else 10 ** lt[s]), (dx, 14 if s == "LYR" else dy), textcoords="offset points", ha="left" if dx else "center",
                    color=c, fontsize=8.5, path_effects=halo,
                    arrowprops=dict(arrowstyle="-", color=c, lw=0.6) if dx else None)
ax.set_yscale("log"); ax.set_xlim(-2, len(lt) + 2); ax.set_xticks([])
ax.set_ylabel("strength vs sporadics (×)")
ax.set_title("Known answers with loosened cuts: the softest showers on record sit at the very bottom",
             loc="left", fontsize=12)
fig.savefig(FIG / "r2_known_answers.png", dpi=160, bbox_inches="tight"); plt.close(fig)

# ---------------- begin-height bands vs q (exploratory)
g = pd.read_parquet(DATA / "good.parquet", columns=["shower", "tj", "vinit", "mass", "cosz", "rho_beg", "q"])
j = g[(g.shower == "SPO") & (g.tj > 2) & (g.tj <= 3)].copy()
X = np.column_stack([np.ones(len(j)), np.log10(j.vinit), np.log10(j.mass), np.log10(j.cosz)])
y = np.log10(j.rho_beg.values)
j["r"] = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
fig, ax = plt.subplots(figsize=(9, 5))
qb = [(0, 0.2), (0.2, 0.4), (0.4, 0.7), (0.7, 0.9), (0.9, 1.02)]
cols = plt.get_cmap("plasma")(np.linspace(0.15, 0.85, len(qb)))
for (a, b), c in zip(qb, cols):
    r = j.loc[j.q.between(a, b, inclusive="right"), "r"]
    h, e = np.histogram(r, bins=np.linspace(-1.2, 1.2, 61), density=True)
    ax.plot((e[1:] + e[:-1]) / 2, h, color=c, lw=1.8, label=f"q {a}-{b} AU (n={len(r):,})")
ax.set_xlabel("log₁₀ air density at begin height, relative to fit on speed, mass, angle\n(right = starts deeper)")
ax.set_ylabel("density of meteors")
ax.set_title("Exploratory: Jupiter-family sporadics that pass closer to the Sun\nstart glowing deeper (second band grows)",
             loc="left", fontsize=12)
ax.legend(facecolor=BG, edgecolor="#2a3040", labelcolor=FG, fontsize=8.5)
fig.savefig(FIG / "r2_begin_bands.png", dpi=160, bbox_inches="tight"); plt.close(fig)
print("round 2 figures written")
