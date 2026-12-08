# Natural vs Synthetic peptides with size-matched samples (10 random draws)

The cleaned dataset ([`../dataset/`](../dataset/README.md)) has 2,552 Natural and 9,164 Synthetic peptides. To compare groups of the
**same size**, 2,552 Synthetic peptides are drawn at random (simple random sampling, without replacement) from the 9,164, **10 times**.
For Natural and for every Synthetic sample: the **length distribution** (with a test for every length category) and the
**amino acid enrichment** against two backgrounds.

```
natural_vs_synthetic_balanced/
  scripts/01_sample.py                 10 draws of 2,552 Synthetic peptides (draw k = seed k)
          02_length.py                 length per draw, Mann-Whitney U, Fisher exact test per length category, length figures
          03_aa_enrichment.py          Composition Profiler: Natural once, each draw, x 2 backgrounds (22 runs, about 1.5 min on 4 cores)
          04_enrichment_summary.py     summary over the draws + enrichment figure
  fasta/natural.fasta                  the 2,552 Natural peptides
  fasta/synthetic_draw01..10.fasta     the 10 samples, 2,552 peptides each
  tables/sampled_ids.csv               draw, ID: which Synthetic peptides are in which draw
  tables/length_by_draw.csv            per draw: median, mean, quartiles, % per length category, Mann-Whitney r and p
  tables/length_summary.csv            Natural, and the sample mean / min / max over the draws
  tables/length_category_tests.csv     per draw and length category: counts, %, difference, Fisher p, Bonferroni p, significant
  tables/length_category_tests_summary.csv   per length category: ranges over the draws, number of draws significant
  tables/aa_enrichment_by_draw.csv     every Composition Profiler run (background x query x draw x amino acid)
  tables/aa_enrichment_summary.csv     per amino acid: Natural; sample mean / min / max; draws significant (enriched / depleted)
  figures/length_histogram_counts.png        Natural vs draw 1 as counts; band = min-max of the 10 draws per 1-aa bin
  figures/length_category_fraction_bar.png   share per length category; whisker = min-max over the draws; Fisher p per category
  figures/amino_acid_enrichment.png          Natural / Synthetic samples x two backgrounds, with the spread over the draws
```

Run (after `dataset/scripts/01_remove_redundancy.py`):
```bash
python natural_vs_synthetic_balanced/scripts/01_sample.py
python natural_vs_synthetic_balanced/scripts/02_length.py
python natural_vs_synthetic_balanced/scripts/03_aa_enrichment.py     # needs cprofiler, see the top-level README
python natural_vs_synthetic_balanced/scripts/04_enrichment_summary.py
```

## Design

* **Pool:** the 11,716 cleaned peptides (`../dataset/tables/peptide_metadata.csv`): `X` handled, 3-100 aa, duplicates removed,
  CD-HIT 90 % with Natural and Synthetic clustered together. Sampling after CD-HIT means the samples are not full of near-identical analogues.
* **Natural:** all 2,552 peptides (Ribosomal + Nonribosomal), never sampled.
* **Synthetic:** 2,552 of 9,164 per draw, simple random (not length-matched), `numpy.random.default_rng(k)` for draw k.
  Two draws share on average 28 % of their peptides (the expected 2,552 / 9,164); 8,778 of the 9,164 Synthetic peptides appear in at least one draw.
* **10 draws** show whether a result depends on which peptides were drawn. With 10 values the spread is given as **min-max**,
  and stability as "significant in k of 10 draws".
* **Equal peptides are not equal residues.** Composition is counted per residue: Natural 68,619 residues, a Synthetic sample 40,583-41,750
  (Synthetic peptides are shorter).

## Statistical tests

| Test | Question | Effect size | Significant if |
|---|---|---|---|
| Mann-Whitney U, two-sided | Are Natural peptides longer overall? | rank-biserial r (-1 to +1; r > 0 = Natural longer) | p < 0.05 |
| Fisher exact test, two-sided, per length category | Is this category more common in one group? 2 x 2 table: in the category / not x Natural / Synthetic | difference in percentage points | Bonferroni p = 4 x p < 0.05 |
| Composition Profiler permutation test (official tool, v2.0) | Is this amino acid more or less common than in the background? | fractional difference (peptides - background) / background | p < 0.05 / 20 = 0.0025 |

* **Mann-Whitney** ranks all peptides by length and asks whether one group holds the higher ranks. It needs no bell-shaped data
  (lengths are skewed). r = 2U / (n1 n2) - 1; (1 + r) / 2 is the chance that a random Natural peptide is longer than a random Synthetic one.
* **Fisher exact test** gives the exact probability of a split at least this uneven if both groups had the same share in the category.
  It is exact, so it is valid for the small Long counts too. Bonferroni (x 4) because four categories are tested.
* **Permutation test:** the labels of whole sequences (peptide vs background) are shuffled 10,000 times; the p-value is the share of
  shuffles with a difference at least as large as the real one (smallest possible value 1 / 10,000, shown as "<0.0001").
  Seed fixed, so a re-run gives the same table. Bonferroni over the 20 amino acids.
* **Backgrounds** (in `../dataset/background/`): SwissProt (5,002 ordinary proteins: "different from a typical protein?") and
  26,635 non-antimicrobial peptides from PepBench, 2-50 aa ("different from other short peptides?").

## Results

### Length

| | Natural | Synthetic sample, mean of 10 draws (min-max) |
|---|---|---|
| n | 2,552 | 2,552 |
| median (aa) | 24 | 13.95 (13.5-14) |
| mean (aa) | 26.9 | 16.05 (15.90-16.36) |
| Q1-Q3 | 14-35 | 10-20 in every draw |
| Mann-Whitney r | | 0.454 (0.440-0.461) |
| Mann-Whitney p | | 2e-179 to 6e-163 |

Natural peptides are longer in every draw: a random Natural peptide is longer than a random Synthetic one about 73 % of the time.
The Synthetic histogram has spikes at 9, 12-13 and 20 aa in every draw, probably convenient design lengths.

![length categories](figures/length_category_fraction_bar.png)

**Length categories, Fisher exact test (Bonferroni x 4):**

| Category | Natural | Synthetic sample (min-max) | Difference, points (min-max) | Largest corrected p | Significant in | More common in |
|---|---|---|---|---|---|---|
| Ultrashort 3-9 aa | 11.2 % | 21.8-24.3 % | -13.1 to -10.6 | 4e-24 | 10 of 10 draws | Synthetic |
| Short 10-24 aa | 39.2 % | 61.9-64.0 % | -24.8 to -22.7 | 9e-59 | 10 of 10 | Synthetic |
| Medium 25-50 aa | 42.8 % | 12.6-13.9 % | +28.9 to +30.2 | 1e-119 | 10 of 10 | Natural |
| Long 51-100 aa | 6.9 % | 0.5-0.9 % | +6.0 to +6.4 | 1e-30 | 10 of 10 | Natural |

Every length category differs significantly between Natural and Synthetic peptides, in every draw. Synthetic peptides are concentrated in
the Ultrashort and Short categories, Natural peptides in Medium and Long. The biggest shift is Medium (about 30 percentage points);
Long is a small share of both groups but about 10 times more common among Natural peptides.

### Amino acid enrichment

![enrichment](figures/amino_acid_enrichment.png)

**How to read it:** bar = fractional difference from the background (0 = same, +1 = twice as often, -0.5 = half as often).
Natural: the number is the p-value. Synthetic: bar = mean over the 10 draws, whisker = min-max, number = draws significant.
Gray = not significant; pale = significant in some draws only. Amino acids in Kyte-Doolittle order, hydrophilic (R) to hydrophobic (I).

35 of the 40 Synthetic results (20 amino acids x 2 backgrounds) are significant, in the same direction, in **all 10 draws**,
and the effect sizes vary little between draws (widest for Trp vs SwissProt: 3.99 to 4.28). Five small effects are significant in only some draws:

| Background | Amino acid | Synthetic effect, mean (min-max) | Significant in |
|---|---|---|---|
| SwissProt | A | -0.06 (-0.09 to -0.02) | 7 of 10 draws |
| Non-AMP | C | -0.15 (-0.21 to -0.08) | 9 of 10 |
| Non-AMP | H | -0.12 (-0.17 to -0.09) | 6 of 10 |
| Non-AMP | G | +0.07 (+0.02 to +0.11) | 5 of 10 |
| Non-AMP | I | +0.05 (+0.02 to +0.09) | 2 of 10 |

**Main findings (the same in every draw):**
* **vs SwissProt, both groups look like antimicrobial peptides:** more Lys, Arg and Trp, much less Asp and Glu. Synthetic peptides go much further:
  Trp +4.17, Lys +1.75, Arg +1.20 (Natural: Lys +0.63, Trp +0.47, Arg +0.04).
* **Natural peptides are marked by Cys and Gly:** Cys +3.49 vs SwissProt and +1.85 vs non-AMP; Gly +0.56 / +1.00
  (disulfide-rich peptides such as defensins). In the Synthetic samples Cys is +0.35 / -0.15 and Gly -0.17 / +0.07.
* **vs non-AMP peptides** (themselves rich in Lys and Arg), charge alone no longer separates the groups: Natural peptides have *less* Arg (-0.44)
  and no Lys excess, while Synthetic samples keep Lys +0.61 and Trp +3.35. Met is low in both (-0.75 Natural, -0.81 Synthetic).
* **Opposite directions** in Natural and Synthetic for Gly, Pro, Leu (vs SwissProt) and Cys (vs non-AMP).
* With thousands of peptides almost everything is significant: read the size of the bar. Differences within about +-0.1 are negligible.

## Limits

* **Simple random samples keep the Synthetic length profile**, so the two groups still differ in length, and residue-pooled composition gives
  long peptides more weight. A length-matched sample would be the test for that (not done here).
* **`X` -> Ala inflates Alanine** (about 10 % of peptides in both groups carry a former `X`). Read the Ala bars with this in mind.
* D-amino acids count as their L form. The non-AMP background is used as supplied (its high Lys/Arg content suggests charge-matched negatives).
  SwissProt release 51 is old and the sample small (5,002 proteins).
* CD-HIT at 90 % leaves families of 70-89 % identical synthetic analogues in the pool; random sampling keeps their share.
