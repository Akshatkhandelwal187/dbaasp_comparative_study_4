"""Balanced step 2 - length of Natural vs the 10 Synthetic samples (run 01_sample.py first).

Reads   tables/sampled_ids.csv, ../deliverables/tables/peptide_metadata.csv
Writes  tables/length_by_draw.csv          per draw: n, median, mean, Q1, Q3, % per length category, Mann-Whitney U (Natural vs sample)
        tables/length_summary.csv          Natural, the 10-draw mean / min / max of the sample, and the full Synthetic set (9,164)
        figures/length_histogram_counts.png        Natural vs Synthetic draw 1 as counts; shaded band = min-max of the 10 draws per bin
        figures/length_category_fraction_bar.png   share per length category; Synthetic bar = mean of the draws, whisker = min-max

Mann-Whitney U, two-sided; rank-biserial r = 2U / (n1 n2) - 1 with Natural as the first group (r > 0: Natural longer).
Length categories as in the deliverables: Ultrashort 3-9, Short 10-24, Medium 25-50, Long 51-100 aa.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent.parent
meta = pd.read_csv(HERE.parent / "deliverables" / "tables" / "peptide_metadata.csv")
ids = pd.read_csv(HERE / "tables" / "sampled_ids.csv")
length = meta.set_index("ID")["LENGTH"]
NAT = meta.loc[meta["ORIGIN"] == "Natural", "LENGTH"].to_numpy()
SYN_ALL = meta.loc[meta["ORIGIN"] == "Synthetic", "LENGTH"].to_numpy()
DRAWS = {d: length.loc[g["ID"]].to_numpy() for d, g in ids.groupby("draw")}
CATS = [("Ultrashort 3-9 aa", 3, 9), ("Short 10-24 aa", 10, 24), ("Medium 25-50 aa", 25, 50), ("Long 51-100 aa", 51, 100)]
NATURAL, SYNTHETIC, INK2, MUTED, GRID = "#2a78d6", "#eb6834", "#52514e", "#898781", "#e1e0d9"
plt.rcParams.update({"font.family": "sans-serif", "figure.dpi": 200, "savefig.dpi": 200, "font.size": 10})


def describe(L):
    q1, med, q3 = np.percentile(L, [25, 50, 75])
    out = {"n": len(L), "median": med, "mean": round(L.mean(), 2), "Q1": q1, "Q3": q3}
    for name, lo, hi in CATS:
        out[f"% {name}"] = round(100 * np.mean((L >= lo) & (L <= hi)), 2)
    return out


def mwu(L):
    u = stats.mannwhitneyu(NAT, L, alternative="two-sided")
    return {"rank_biserial_r": round(2 * u.statistic / (len(NAT) * len(L)) - 1, 3), "p_value": u.pvalue}


by_draw = pd.DataFrame([{"draw": d, **describe(L), **mwu(L)} for d, L in DRAWS.items()])
by_draw.to_csv(HERE / "tables" / "length_by_draw.csv", index=False)
cols = [c for c in by_draw.columns if c not in ("draw", "n")]
summary = pd.DataFrame([{"group": "Natural", **describe(NAT)},
                        {"group": "Synthetic sample, mean of 10 draws", "n": len(NAT), **by_draw[cols].mean().round(3)},
                        {"group": "Synthetic sample, min of 10 draws", "n": len(NAT), **by_draw[cols].min()},
                        {"group": "Synthetic sample, max of 10 draws", "n": len(NAT), **by_draw[cols].max()},
                        {"group": "Synthetic, all (not sampled)", **describe(SYN_ALL), **mwu(SYN_ALL)}])
summary.to_csv(HERE / "tables" / "length_summary.csv", index=False)
print(by_draw.to_string(index=False))
print(summary.T.to_string())


def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=0.8, zorder=0)
    ax.tick_params(length=0)


# ---------------------------------------------------------------- histogram (counts)
bins = np.arange(0.5, 101.5, 1)
counts = np.array([np.histogram(L, bins)[0] for L in DRAWS.values()])
centres = np.arange(1, 101)
fig, ax = plt.subplots(figsize=(9, 5.2))
fig.subplots_adjust(left=0.085, right=0.97, top=0.88, bottom=0.12)
ax.fill_between(centres, counts.min(0), counts.max(0), step="mid", color=SYNTHETIC, alpha=0.25, linewidth=0, zorder=2,
                label="Synthetic: min-max of the 10 draws")
ax.hist(DRAWS[1], bins=bins, histtype="step", color=SYNTHETIC, linewidth=1.4, zorder=4,
        label=f"Synthetic, draw 1  (n = {len(DRAWS[1]):,}; median {np.median(DRAWS[1]):g} aa)")
ax.hist(NAT, bins=bins, histtype="stepfilled", color=NATURAL, alpha=0.35, linewidth=0, zorder=3,
        label=f"Natural  (n = {len(NAT):,}; median {np.median(NAT):g} aa)")
for L, c in ((NAT, NATURAL), (DRAWS[1], SYNTHETIC)):
    ax.axvline(np.median(L), color=c, linestyle="--", linewidth=1.4, zorder=5)
ax.set_xlim(0, 100)
ax.set_xticks(range(0, 101, 10))
ax.set_xlabel("Peptide length (amino acids)")
ax.set_ylabel("Number of peptides per 1-aa bin")
style(ax)
ax.legend(frameon=False, fontsize=9.5, labelcolor=INK2, loc="upper right")
fig.text(0.085, 0.95, "Peptide length: Natural vs size-matched Synthetic samples", fontsize=13, fontweight="bold")
fig.savefig(HERE / "figures" / "length_histogram_counts.png")
plt.close(fig)

# ---------------------------------------------------------------- category bars
nat_pct = [describe(NAT)[f"% {c[0]}"] for c in CATS]
syn_pct = np.array([[describe(L)[f"% {c[0]}"] for c in CATS] for L in DRAWS.values()])
x = np.arange(len(CATS))
fig, ax = plt.subplots(figsize=(9, 5.2))
fig.subplots_adjust(left=0.085, right=0.97, top=0.88, bottom=0.15)
w = 0.36
ax.bar(x - w / 2 - 0.01, nat_pct, w, color=NATURAL, zorder=3, label=f"Natural  (n = {len(NAT):,})")
mean = syn_pct.mean(0)
ax.bar(x + w / 2 + 0.01, mean, w, color=SYNTHETIC, zorder=3, label=f"Synthetic samples  (n = {len(NAT):,} each; mean of 10 draws)")
ax.errorbar(x + w / 2 + 0.01, mean, yerr=[mean - syn_pct.min(0), syn_pct.max(0) - mean], fmt="none", ecolor=INK2,
            capsize=4, linewidth=1.2, zorder=4)
for xi, v in zip(x - w / 2 - 0.01, nat_pct):
    ax.annotate(f"{v:.1f}", (xi, v), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=8.5, color=INK2)
for xi, v, hi in zip(x + w / 2 + 0.01, mean, syn_pct.max(0)):
    ax.annotate(f"{v:.1f}", (xi, hi), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=8.5, color=INK2)
ax.set_xticks(x)
ax.set_xticklabels([c[0].replace(" ", "\n", 1) for c in CATS])
ax.set_ylabel("% of the group's peptides")
ax.set_ylim(0, 80)
style(ax)
ax.legend(frameon=False, fontsize=9.5, labelcolor=INK2, loc="upper right")
fig.text(0.085, 0.95, "Length categories (whisker = min-max over the 10 draws)", fontsize=13, fontweight="bold")
fig.savefig(HERE / "figures" / "length_category_fraction_bar.png")
plt.close(fig)
