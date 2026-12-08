"""Balanced step 3 - amino acid enrichment of Natural and of each Synthetic sample against two backgrounds (run 01_sample.py first).

Same test as ../deliverables/scripts/04_aa_enrichment.py: the official Composition Profiler (v2.0), 20 amino acids,
10,000 random relabelings of whole sequences, two-tailed, Bonferroni alpha = 0.05 / 20 = 0.0025, seed 1 for every run.
Natural is run once per background (its query does not change); each of the 10 Synthetic samples is run per background.
Runs in parallel (4 processes); about 5 minutes.
Setup (once):  git clone https://github.com/vvacic/cprofiler  &&  pip install -e cprofiler

Reads   fasta/natural.fasta, fasta/synthetic_draw01-10.fasta, ../deliverables/background/*.fasta
Writes  tables/aa_enrichment_by_draw.csv   background, query (Natural | Synthetic), draw (0 = Natural), amino acid,
                                           frequencies, effect (fractional difference), p-value, result
"""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from cprofiler.aminoacid import AminoAcid
from cprofiler.fasta import Fasta
from cprofiler.profile import CompositionProfiler

HERE = Path(__file__).resolve().parent.parent
BG_DIR = HERE.parent / "deliverables" / "background"
BACKGROUNDS = {"SwissProt": BG_DIR / "swissprot51_5k.fasta", "Non-AMP": BG_DIR / "pepbench_nonamp_background.fasta"}
N_DRAWS, ITERATIONS, ALPHA = 10, 10000, 0.05
alphabet = AminoAcid.get_order("alpha")
alpha = ALPHA / len(alphabet)


def read_counts(path):
    return Fasta.count_chars(Fasta.read(str(path)), alphabet)


def run(job):
    bname, qname, draw, qpath = job
    qcounts, bcounts = read_counts(qpath), read_counts(BACKGROUNDS[bname])
    np.random.seed(1)
    table = CompositionProfiler.discover(qcounts, bcounts, alphabet=alphabet, groups={}, group_names={},
                                         iterations=ITERATIONS, alpha_value=alpha)
    fq, fb = 100 * qcounts.sum(axis=0) / qcounts.sum(), 100 * bcounts.sum(axis=0) / bcounts.sum()
    assert np.allclose(table["effect"], (fq - fb) / fb) and list(table["test_name"]) == list(alphabet)
    return pd.DataFrame({"background": bname, "query": qname, "draw": draw, "n_peptides": len(qcounts),
                         "n_residues": int(qcounts.sum()), "amino_acid": list(alphabet), "freq_peptides_%": fq,
                         "freq_background_%": fb, "effect": table["effect"].values, "pvalue": table["pvalue"].values,
                         "result": table["test_result"].values})


if __name__ == "__main__":
    jobs = [(b, "Natural", 0, HERE / "fasta" / "natural.fasta") for b in BACKGROUNDS]
    jobs += [(b, "Synthetic", d, HERE / "fasta" / f"synthetic_draw{d:02d}.fasta") for b in BACKGROUNDS for d in range(1, N_DRAWS + 1)]
    with ProcessPoolExecutor(4) as pool:
        out = pd.concat(pool.map(run, jobs), ignore_index=True)
    out.round({c: 4 for c in ("freq_peptides_%", "freq_background_%", "effect", "pvalue")}).to_csv(
        HERE / "tables" / "aa_enrichment_by_draw.csv", index=False)
    print(out.groupby(["background", "query", "draw"])[["n_peptides", "n_residues"]].first().to_string())
