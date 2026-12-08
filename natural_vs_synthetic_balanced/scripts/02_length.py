"""Balanced step 2 - length of Natural vs the 10 Synthetic samples (run 01_sample.py first).

Reads   tables/sampled_ids.csv, ../dataset/tables/peptide_metadata.csv
Writes  tables/length_by_draw.csv          per draw: n, median, mean, Q1, Q3, % per length category, Mann-Whitney U (Natural vs sample)
        tables/length_summary.csv          Natural and the 10-draw mean / min / max of the sample
        tables/length_category_tests.csv   per draw x length category: counts, % of each group, difference (percentage points),
                                           Fisher's exact test p, Bonferroni-corrected p (x 4 categories), significant yes/no
        tables/length_category_tests_summary.csv  per category: Natural %, sample % min-max, difference min-max, largest corrected p,
                                           number of draws significant
        figures/length_histogram_counts.png        Natural vs Synthetic draw 1 as counts; shaded band = min-max of the 10 draws per bin
        figures/length_category_fraction_bar.png   share per length category; Synthetic bar = mean of the draws, whisker = min-max

Tests
  * overall length: Mann-Whitney U, two-sided; rank-biserial r = 2U / (n1 n2) - 1 with Natural as the first group (r > 0: Natural longer)
  * each length category: Fisher's exact test, two-sided, on the 2 x 2 table (in the category / not) x (Natural / Synthetic sample);
    Bonferroni over the 4 categories (p x 4, capped at 1), significant if the corrected p < 0.05.
    Effect = difference in percentage points, Natural % - Synthetic %.
Length categories: Ultrashort 3-9, Short 10-24, Medium 25-50, Long 51-100 aa.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent.parent
meta = pd.read_csv(HERE.parent / "dataset" / "tables" / "peptide_metadata.csv")
ids = pd.read_csv(HERE / "tables" / "sampled_ids.csv")
length = meta.set_index("ID")["LENGTH"]
NAT = meta.loc[meta["ORIGIN"] == "Natural", "LENGTH"].to_numpy()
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
                        {"group": "Synthetic sample, mean of 10 draws", "n": len(NAT), **by_draw[cols].drop(columns="p_value").mean().round(3)},
                        {"group": "Synthetic sample, min of 10 draws", "n": len(NAT), **by_draw[cols].min()},
                        {"group": "Synthetic sample, max of 10 draws", "n": len(NAT), **by_draw[cols].max()}])
summary.to_csv(HERE / "tables" / "length_summary.csv", index=False)
print(by_draw.to_string(index=False))
print(summary.T.to_string())

# ---------------------------------------------------------------- length-category tests (Fisher, Bonferroni over 4 categories)
def cat_counts(L):
    return [int(((L >= lo) & (L <= hi)).sum()) for _, lo, hi in CATS]


nat_c = cat_counts(NAT)
tests = []
for d, L in DRAWS.items():
    syn_c = cat_counts(L)
    for (name, _, _), a, b in zip(CATS, nat_c, syn_c):
        p = stats.fisher_exact([[a, len(NAT) - a], [b, len(L) - b]])[1]
        p_corr = min(1.0, p * len(CATS))
        tests.append({"draw": d, "category": name, "n_Natural": a, "n_Synthetic": b,
                      "%_Natural": round(100 * a / len(NAT), 2), "%_Synthetic": round(100 * b / len(L), 2),
                      "difference_points": round(100 * (a / len(NAT) - b / len(L)), 2),
                      "p_fisher": p, "p_bonferroni": p_corr, "significant": p_corr < 0.05,
                      "more_in": "Natural" if a / len(NAT) > b / len(L) else "Synthetic"})
tests = pd.DataFrame(tests)
tests.to_csv(HERE / "tables" / "length_category_tests.csv", index=False)
cat_sum = tests.groupby("category", sort=False).agg(
    pct_Natural=("%_Natural", "first"), pct_Synthetic_min=("%_Synthetic", "min"), pct_Synthetic_max=("%_Synthetic", "max"),
    difference_min=("difference_points", "min"), difference_max=("difference_points", "max"),
    p_bonferroni_largest=("p_bonferroni", "max"), draws_significant=("significant", "sum"),
    more_in=("more_in", lambda v: v.iloc[0] if v.nunique() == 1 else "varies")).reset_index()
cat_sum.to_csv(HERE / "tables" / "length_category_tests_summary.csv", index=False)
print(cat_sum.to_string(index=False))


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
for xi, (_, row) in zip(x, cat_sum.iterrows()):
    p = row["p_bonferroni_largest"]
    ax.annotate(f"p < {10 ** np.ceil(np.log10(p)):.0e}\n({int(row['draws_significant'])}/{len(DRAWS)} draws)",
                (xi, max(row["pct_Natural"], row["pct_Synthetic_max"]) + 6), ha="center", fontsize=8.5, color=INK2)
ax.set_xticks(x)
ax.set_xticklabels([c[0].replace(" ", "\n", 1) for c in CATS])
ax.set_ylabel("% of the group's peptides")
ax.set_ylim(0, 85)
style(ax)
ax.legend(frameon=False, fontsize=9.5, labelcolor=INK2, loc="upper right")
fig.text(0.085, 0.955, "Length categories: Natural vs size-matched Synthetic samples", fontsize=13, fontweight="bold")
fig.text(0.085, 0.915, "Whisker = min-max over the 10 draws.  p = Fisher exact test, Bonferroni x 4, largest over the draws.",
         fontsize=9, color=INK2)
fig.savefig(HERE / "figures" / "length_category_fraction_bar.png")
plt.close(fig)
