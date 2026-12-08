# Natural vs Synthetic with size-matched samples (10 random draws)

The Natural vs Synthetic comparison of [`../deliverables/`](../deliverables/README.md), repeated with the Synthetic group **cut down to the size
of the Natural group**: 2,552 Synthetic peptides drawn at random (simple random sampling, without replacement) from the 9,164, **10 times**.
Everything else is unchanged: the same cleaned, CD-HIT 90 % peptides, the same length categories and Mann-Whitney test, the same
Composition Profiler test (v2.0, 10,000 permutations, Bonferroni over 20 amino acids) and the same two backgrounds. No other dataset is used.

```
natural_vs_synthetic_balanced/
  scripts/01_sample.py                 10 draws of 2,552 Synthetic peptides (draw k = seed k)
          02_length.py                 length per draw, tests, length figures
          03_aa_enrichment.py          Composition Profiler: Natural once, each draw, x 2 backgrounds (22 runs, about 1.5 min on 4 cores)
          04_enrichment_summary.py     summary over the draws + enrichment figure
  fasta/natural.fasta                  the 2,552 Natural peptides (as in deliverables/fasta)
  fasta/synthetic_draw01..10.fasta     the 10 samples, 2,552 peptides each
  tables/sampled_ids.csv               draw, ID: which Synthetic peptides are in which draw
  tables/length_by_draw.csv            per draw: median, mean, quartiles, % per length category, Mann-Whitney r and p
  tables/length_summary.csv            Natural, sample mean / min / max over the draws, and the full Synthetic set
  tables/aa_enrichment_by_draw.csv     every Composition Profiler run (background x query x draw x amino acid)
  tables/aa_enrichment_summary.csv     per amino acid: Natural; sample mean / min / max; draws significant (enriched / depleted); full set
  figures/length_histogram_counts.png        Natural vs draw 1 as counts; band = min-max of the 10 draws per 1-aa bin
  figures/length_category_fraction_bar.png   share per length category; whisker = min-max over the draws
  figures/amino_acid_enrichment.png          Natural / Synthetic samples x two backgrounds, with draw spread and the full-set value
```

Run (after `deliverables/scripts/01_remove_redundancy.py`; needs `cprofiler`, see the top-level README):
`python natural_vs_synthetic_balanced/scripts/01_sample.py` then `02_length.py`, `03_aa_enrichment.py`, `04_enrichment_summary.py`.

## Design

* **Pool:** the 11,716 cleaned peptides of the deliverables (after X handling, 3-100 aa, duplicates, CD-HIT 90 % with Natural and Synthetic
  clustered together). Sampling after CD-HIT means the samples are not full of near-identical analogues.
* **Natural:** all 2,552 peptides (Ribosomal + Nonribosomal), never sampled.
* **Synthetic:** 2,552 of 9,164 per draw, simple random (not length-matched), `numpy.random.default_rng(k)` for draw k.
  Two draws share on average 28 % of their peptides (the expected 2,552 / 9,164); 8,778 of the 9,164 Synthetic peptides appear in at least one draw.
* **10 draws:** enough to see whether a result depends on which peptides were drawn. With 10 values the spread is given as **min-max**, not a
  95 % interval, and stability as "significant in k of 10 draws".
* **Equal peptides are not equal residues.** Composition is counted per residue: Natural 68,619 residues, a Synthetic sample 40,583-41,750
  (Synthetic peptides are shorter). The Synthetic tests therefore still have about 60 % of the Natural data.

## Results

### Length: unchanged by balancing

| | Natural | Synthetic sample, mean of 10 (min-max) | Synthetic, all 9,164 |
|---|---|---|---|
| n | 2,552 | 2,552 | 9,164 |
| median (aa) | 24 | 13.95 (13.5-14) | 14 |
| mean (aa) | 26.9 | 16.05 (15.90-16.36) | 16.02 |
| Q1-Q3 | 14-35 | 10-20 in every draw | 10-20 |
| Ultrashort 3-9 aa | 11.2 % | 23.2 % (21.8-24.3) | 23.3 % |
| Short 10-24 aa | 39.2 % | 63.0 % (61.9-64.0) | 63.1 % |
| Medium 25-50 aa | 42.8 % | 13.2 % (12.6-13.9) | 13.0 % |
| Long 51-100 aa | 6.9 % | 0.6 % (0.5-0.9) | 0.6 % |
| Mann-Whitney vs Natural: rank-biserial r | | 0.454 (0.440-0.461) | 0.456 |
| p | | 6e-163 to 2e-179 | < 1e-300 |

Natural peptides are longer in every draw, by the same margin as with the full set (r is about 0.45: a random Natural peptide is longer than a
random Synthetic one about 73 % of the time). The Synthetic spikes at 9, 12-13 and 20 aa are present in every draw.

### Amino acid enrichment

![enrichment](figures/amino_acid_enrichment.png)

Natural is the same run as in the deliverables (identical numbers). For the Synthetic samples, the **effect sizes do not move**: the mean over
the draws is within 0.02 of the full-set value for every amino acid (the largest gap is 0.015, His vs SwissProt), and the min-max range is narrow
(widest for Trp: 3.99 to 4.28 vs SwissProt, an effect of about +4). As expected, smaller samples give larger p-values, so a few **small effects stop being
significant in some draws**:

| Background | Amino acid | Synthetic effect (sample mean, min-max) | Full set | Significant in |
|---|---|---|---|---|
| SwissProt | A | -0.06 (-0.09 to -0.02) | -0.05, significant | 7 of 10 draws |
| Non-AMP | C | -0.15 (-0.21 to -0.08) | -0.16, significant | 9 of 10 |
| Non-AMP | H | -0.12 (-0.17 to -0.09) | -0.14, significant | 6 of 10 |
| Non-AMP | G | +0.07 (+0.02 to +0.11) | +0.07, significant | 5 of 10 |
| Non-AMP | I | +0.05 (+0.02 to +0.09) | +0.04, significant | 2 of 10 |

All other 35 amino acid x background results are significant, in the same direction, in **10 of 10 draws**. The five unstable ones all have
effects within about +-0.15, which the deliverables README already calls negligible; none of the main findings is among them.

**The main findings hold in every draw:**
* vs SwissProt: Synthetic Trp +4.17 (3.99-4.28), Lys +1.75 (1.69-1.78), Arg +1.20 (1.12-1.25); Asp -0.75, Glu -0.73. Natural: Lys +0.63, Trp +0.47, Arg +0.04.
* Natural is marked by Cys (+3.49 vs SwissProt, +1.85 vs non-AMP) and Gly (+0.56 / +1.00); in the Synthetic samples Cys is +0.35 / -0.15 and Gly -0.17 / +0.07.
* vs non-AMP peptides: Synthetic keeps a Lys (+0.61) and Trp (+3.35) excess in every draw; Natural has less Arg (-0.44). Met is low in both.
* The opposite directions of Natural and Synthetic for Gly, Pro, Leu (vs SwissProt) and Cys (vs non-AMP) are the same in every draw.

## What this shows, and what it does not

* **The size difference (2,552 vs 9,164) did not drive any conclusion.** Effect sizes, medians and category shares of a size-matched sample
  are the same as for the full Synthetic set; only p-values grow, and only for effects that were already negligible.
* **It does not remove the length difference.** Simple random samples keep the Synthetic length profile, so Natural and Synthetic still differ in
  length, and the residue-pooled composition still gives long peptides more weight. A length-matched sample would be the test for that (not done here).
* The limits of the deliverables still apply: `X` -> Ala inflates Alanine, D-amino acids count as their L form, the non-AMP background is used as supplied,
  and CD-HIT at 90 % leaves families of 70-89 % identical synthetic analogues in the pool (random sampling keeps their share).
