"""Balanced step 1 - draw 10 random samples of Synthetic peptides, each the size of the Natural set.

Reads   ../deliverables/tables/peptide_metadata.csv   the 11,716 cleaned, CD-HIT 90 % peptides (2,552 Natural, 9,164 Synthetic)
Writes  tables/sampled_ids.csv                        draw, ID  (2,552 Synthetic IDs per draw)
        fasta/natural.fasta                           all 2,552 Natural peptides (same headers and sequences as the deliverables)
        fasta/synthetic_draw01.fasta ... draw10.fasta one file per draw

Simple random sampling without replacement; draw k uses seed k (numpy default_rng), so every draw can be rebuilt.
The Synthetic peptides are taken in the order of peptide_metadata.csv before sampling, so the result does not depend on file order elsewhere.
"""
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
ROOT = HERE.parent
N_DRAWS = 10

meta = pd.read_csv(ROOT / "deliverables" / "tables" / "peptide_metadata.csv")
nat = meta[meta["ORIGIN"] == "Natural"]
syn = meta[meta["ORIGIN"] == "Synthetic"].reset_index(drop=True)
n = len(nat)
print(f"Natural {n:,}, Synthetic pool {len(syn):,}: drawing {N_DRAWS} samples of {n:,}")


def write_fasta(table, path):
    with open(path, "w") as fh:
        for pid, seq in zip(table["ID"], table["SEQUENCE"]):
            fh.write(f">{pid}\n{seq}\n")


write_fasta(nat, HERE / "fasta" / "natural.fasta")
rows = []
for draw in range(1, N_DRAWS + 1):
    idx = np.random.default_rng(draw).choice(len(syn), size=n, replace=False)
    sample = syn.iloc[np.sort(idx)]
    write_fasta(sample, HERE / "fasta" / f"synthetic_draw{draw:02d}.fasta")
    rows.append(pd.DataFrame({"draw": draw, "ID": sample["ID"].values}))
ids = pd.concat(rows, ignore_index=True)
ids.to_csv(HERE / "tables" / "sampled_ids.csv", index=False)

# overlap between draws (expected share of a sample that is also in another sample: n / pool = 28 %)
sets = [set(g["ID"]) for _, g in ids.groupby("draw")]
shared = [len(a & b) / n for i, a in enumerate(sets) for b in sets[i + 1:]]
print(f"pairwise overlap between draws: mean {100 * np.mean(shared):.1f} %  (expected {100 * n / len(syn):.1f} %)")
print(f"distinct Synthetic peptides used in at least one draw: {ids['ID'].nunique():,} of {len(syn):,}")
