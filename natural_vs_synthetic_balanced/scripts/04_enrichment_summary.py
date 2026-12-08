"""Balanced step 4 - summary table and figure of the enrichment over the 10 draws (run 03_aa_enrichment.py first).

Reads   tables/aa_enrichment_by_draw.csv, ../deliverables/tables/aa_enrichment.csv (the full 9,164 Synthetic set, for reference)
Writes  tables/aa_enrichment_summary.csv   per background x amino acid: Natural effect, p and result; Synthetic sample effect
                                           mean / min / max over the draws, number of draws significant (and in which direction),
                                           largest p over the draws; the full Synthetic set's effect and result
        figures/amino_acid_enrichment.png  2 x 2 panels like the deliverables figure. Natural: bar = effect, number = p-value.
                                           Synthetic: bar = mean over the 10 draws, whisker = min-max, number = draws significant
                                           (of 10), black tick = full Synthetic set (9,164). Gray = not significant (in no draw).
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent.parent
t = pd.read_csv(HERE / "tables" / "aa_enrichment_by_draw.csv")
full = pd.read_csv(HERE.parent / "deliverables" / "tables" / "aa_enrichment.csv")
full = full[full["origin"] == "Synthetic"].set_index(["background", "amino_acid"])
n_draws = t["draw"].max()

rows = []
for (bg, aa), g in t.groupby(["background", "amino_acid"]):
    nat = g[g["query"] == "Natural"].iloc[0]
    s = g[g["query"] == "Synthetic"]
    sig = s["result"] != "Not significant"
    rows.append({"background": bg, "amino_acid": aa,
                 "Natural_effect": nat["effect"], "Natural_pvalue": nat["pvalue"], "Natural_result": nat["result"],
                 "Synthetic_sample_effect_mean": round(s["effect"].mean(), 4), "Synthetic_sample_effect_min": s["effect"].min(),
                 "Synthetic_sample_effect_max": s["effect"].max(), "Synthetic_sample_n_significant": int(sig.sum()),
                 "Synthetic_sample_n_enriched": int((sig & (s["effect"] > 0)).sum()),
                 "Synthetic_sample_n_depleted": int((sig & (s["effect"] < 0)).sum()),
                 "Synthetic_sample_pvalue_max": s["pvalue"].max(),
                 "Synthetic_full_effect": full.loc[(bg, aa), "effect"], "Synthetic_full_result": full.loc[(bg, aa), "result"]})
summ = pd.DataFrame(rows)
summ.to_csv(HERE / "tables" / "aa_enrichment_summary.csv", index=False)
pd.set_option("display.width", 250)
print(summ.drop(columns=["Natural_result", "Synthetic_full_result"]).to_string(index=False))

# ---------------------------------------------------------------- figure
AA_ORDER = "RKDENQHPYWSTGAMCFLVI"
NS_GRAY, GRID, INK, INK2 = "#c4c3bb", "#e1e0d9", "#0b0b0b", "#52514e"
HYDRO = LinearSegmentedColormap.from_list("hydro", ["#b8421e", "#e0a030", "#6fae7b", "#2a78d6", "#1d3f91"])
plt.rcParams.update({"font.family": "sans-serif", "figure.dpi": 200, "savefig.dpi": 200, "font.size": 10})
TITLE = {"SwissProt": "Background: SwissProt proteins", "Non-AMP": "Background: non-AMP peptides"}
top = np.ceil(max(summ["Natural_effect"].max(), summ["Synthetic_sample_effect_max"].max())) + 1.0
bottom = -1.8
fig, axes = plt.subplots(2, 2, figsize=(15, 8.6), sharex=True, sharey=True)
fig.subplots_adjust(left=0.07, right=0.99, top=0.86, bottom=0.14, hspace=0.12, wspace=0.05)
n_pep = t["n_peptides"].iloc[0]
for c, bg in enumerate(("SwissProt", "Non-AMP")):
    d = summ[summ["background"] == bg].set_index("amino_acid").loc[list(AA_ORDER)]
    for r, origin in enumerate(("Natural", "Synthetic")):
        ax = axes[r, c]
        for i, (aa, row) in enumerate(d.iterrows()):
            if origin == "Natural":
                v, sig = row["Natural_effect"], row["Natural_result"] != "Not significant"
                p = row["Natural_pvalue"]
                label, ytop, ybot = ("<0.0001" if p == 0 else f"{p:.3g}"), v, v
            else:
                v, k = row["Synthetic_sample_effect_mean"], row["Synthetic_sample_n_significant"]
                sig = k > 0
                lo, hi = row["Synthetic_sample_effect_min"], row["Synthetic_sample_effect_max"]
                ax.plot([i, i], [lo, hi], color=INK2, linewidth=1.1, zorder=5)
                ax.plot([i - 0.36, i + 0.36], [row["Synthetic_full_effect"]] * 2, color=INK, linewidth=1.6, zorder=6)
                label, ytop, ybot = f"{k}/{n_draws}", max(hi, v), min(lo, v)
            ax.bar(i, v, width=0.72, color=HYDRO(i / 19) if sig else NS_GRAY, alpha=1 if (origin == "Natural" or k == n_draws or not sig) else 0.45,
                   zorder=3)
            up = v >= 0
            ax.annotate(label, (i, ytop if up else ybot), xytext=(0, 3 if up else -3), textcoords="offset points",
                        ha="center", va="bottom" if up else "top", rotation=90, fontsize=7, color=INK2)
        ax.axhline(0, color=INK2, linewidth=1, zorder=4)
        ax.set_ylim(bottom, top)
        ticks = np.arange(-1, top, 1)
        ax.set_yticks(ticks)
        ax.set_xlim(-0.6, 19.6)
        ax.grid(axis="y", color=GRID, linewidth=0.8, zorder=0)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.tick_params(length=0)
        name = f"Natural  (n = {n_pep:,})" if origin == "Natural" else f"Synthetic samples  (n = {n_pep:,} each, {n_draws} draws)"
        ax.text(0.01, 0.97, name, transform=ax.transAxes, ha="left", va="top", fontsize=11.5, fontweight="bold")
        if r == 0:
            ax.set_title(TITLE[bg], loc="left", fontsize=11, color=INK2, pad=8)
        if c == 0:
            ax.set_ylabel("Fractional difference", color=INK2)
for ax in axes[1]:
    ax.set_xticks(range(20))
    ax.set_xticklabels(list(AA_ORDER), fontsize=11)
fig.text(0.07, 0.965, "Amino acid enrichment: Natural vs size-matched Synthetic samples", fontsize=14, fontweight="bold", va="top")
fig.text(0.07, 0.935, "Natural: number = p-value.   Synthetic: bar = mean of the draws, whisker = min-max, number = draws significant, "
         "black tick = full Synthetic set (9,164).\nPale bar = significant in some draws only; gray = in none.   "
         "Significant: p < 0.05/20.", fontsize=8.8, color=INK2, va="top")
fig.text(0.07, 0.06, "hydrophilic  →  hydrophobic (Kyte-Doolittle order)", fontsize=9, color=INK2)
fig.savefig(HERE / "figures" / "amino_acid_enrichment.png")
plt.close(fig)
