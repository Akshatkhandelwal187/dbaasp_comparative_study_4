"""Balanced Natural vs Synthetic, step 1 - randomly sample as many Synthetic peptides as there are Natural ones.

Why: the cleaned dataset has 2,552 Natural and 9,164 Synthetic peptides. Any pooled number (length curve, amino acid
frequency) is dominated by the bigger group, so we compare groups of EQUAL size.

Reads   deliverables/tables/peptide_metadata.csv      ID, ORIGIN, LENGTH, LENGTH_CLASS, SEQUENCE (after cleaning + CD-HIT 90 %)
Writes  natural_vs_synthetic_balanced/data/natural.csv, sampled_synthetic.csv     same columns
        natural_vs_synthetic_balanced/data/natural.fasta, sampled_synthetic.fasta
Usage   python natural_vs_synthetic_balanced/scripts/01_sample.py [--seed 42]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "natural_vs_synthetic_balanced" / "data"

parser = argparse.ArgumentParser()
parser.add_argument("--seed", type=int, default=42)      # the seed makes the "random" draw repeatable
parser.add_argument("--out", type=Path, default=OUT)     # other seeds can write elsewhere (used for the robustness check)
args = parser.parse_args()
args.out.mkdir(parents=True, exist_ok=True)

meta = pd.read_csv(ROOT / "deliverables" / "tables" / "peptide_metadata.csv")
natural = meta[meta["ORIGIN"] == "Natural"]
synthetic = meta[meta["ORIGIN"] == "Synthetic"]
n = len(natural)                                          # target size = number of Natural peptides (2,552)

# draw n Synthetic rows WITHOUT replacement: every peptide has the same chance and none is picked twice
rng = np.random.default_rng(args.seed)
picked = rng.choice(len(synthetic), size=n, replace=False)
sampled = synthetic.iloc[np.sort(picked)]                 # sorted only so the output file is in the original order

# checks: equal size, no ID in both groups, no ID twice, every sampled ID comes from the Synthetic pool
assert len(sampled) == len(natural) == n
assert sampled["ID"].is_unique and not set(sampled["ID"]) & set(natural["ID"])
assert set(sampled["ID"]) <= set(synthetic["ID"])


def write_fasta(df, path):
    with open(path, "w") as f:
        for pid, seq in zip(df["ID"], df["SEQUENCE"]):
            f.write(f">{pid}\n{seq}\n")


natural.to_csv(args.out / "natural.csv", index=False)
sampled.to_csv(args.out / "sampled_synthetic.csv", index=False)
write_fasta(natural, args.out / "natural.fasta")
write_fasta(sampled, args.out / "sampled_synthetic.fasta")

# what did sampling do? Compare the sample with the full Synthetic pool (shares should barely move)
order = ["Ultrashort (2-9 aa)", "Short (10-24 aa)", "Medium (25-50 aa)", "Long (51-100 aa)"]
table = pd.DataFrame({
    "Natural_n": natural["LENGTH_CLASS"].value_counts().reindex(order, fill_value=0),
    "Sampled_Synthetic_n": sampled["LENGTH_CLASS"].value_counts().reindex(order, fill_value=0),
    "Full_Synthetic_n": synthetic["LENGTH_CLASS"].value_counts().reindex(order, fill_value=0)})
table["Natural_%"] = (100 * table["Natural_n"] / len(natural)).round(1)
table["Sampled_%"] = (100 * table["Sampled_Synthetic_n"] / len(sampled)).round(1)
table["Full_Synthetic_%"] = (100 * table["Full_Synthetic_n"] / len(synthetic)).round(1)
print(f"seed {args.seed}: {len(natural):,} Natural, {len(sampled):,} Synthetic sampled from {len(synthetic):,}")
print(table.to_string())
print(f"median length: Natural {natural['LENGTH'].median():g}, sampled Synthetic {sampled['LENGTH'].median():g}, "
      f"full Synthetic {synthetic['LENGTH'].median():g}")
