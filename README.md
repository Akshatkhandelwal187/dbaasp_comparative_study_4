# DBAASP: Natural vs Synthetic antimicrobial peptides

This repository builds a cleaned, redundancy-reduced set of antimicrobial peptides (AMPs) from DBAASP and compares
**Natural** (Ribosomal + Nonribosomal) and **Synthetic** peptides by **length** and **amino acid composition**. The Synthetic group is
cut down to the size of the Natural group by random sampling (10 draws), so both groups have the same number of peptides.

## Folder map

```
data collection/
    downloaded_datasets/peptides *.csv              DBAASP peptide list, 13 export pages (25,542 peptides)
    kingdom-wise_downloaded_natural/peptides *.csv  DBAASP peptide lists per kingdom (natural peptides)
    dbaasp_datasets_generation.ipynb                         the original notebook (annotation and subsets)
    build_datasets.py                                script version of the notebook: rebuilds raw_data/ from the export pages
raw_data/dbaasp_datasets.zip        subsets by origin, length class, domain, kingdom, target group, target object (+ manifest)
manifest.csv                        rows per subset
dataset/                            cleaning + CD-HIT 90 % -> 11,716 peptides (2,552 Natural, 9,164 Synthetic), loss accounting
natural_vs_synthetic_balanced/      Natural vs 10 random Synthetic samples of 2,552: length, length-category tests, amino acid enrichment
```

* How the data were collected and labelled: `data collection/` (below).
* How the dataset was cleaned: [`dataset/README.md`](dataset/README.md).
* The analysis and results: [`natural_vs_synthetic_balanced/README.md`](natural_vs_synthetic_balanced/README.md).

## Data collection

The DBAASP peptide list was exported from the DBAASP website as 13 CSV pages (`data collection/downloaded_datasets/`, 2,000 rows each, the last 1,542):
25,542 peptides, 25,542 distinct IDs, columns `ID, COMPLEXITY, NAME, N TERMINUS, SEQUENCE, C TERMINUS, SYNTHESIS TYPE, TARGET GROUP, TARGET OBJECT`.
The peptide lists per source kingdom were exported separately (`data collection/kingdom-wise_downloaded_natural/`).
`build_datasets.py` (the notebook as a script) adds `ORIGIN` (Ribosomal / Nonribosomal -> Natural, Synthetic -> Synthetic), length and length class,
tokenised target group and target object, kingdom (matched by ID) and domain, and 12 activity flags, and writes the subsets to
`raw_data/dbaasp_datasets.zip`. The analysis uses `by_origin/Natural.csv` (4,178) and `by_origin/Synthetic.csv` (21,364).

## Pipeline

```bash
pip install -r requirements.txt
sudo apt-get install cd-hit                          # tested with 4.8.1
git clone https://github.com/vvacic/cprofiler && pip install -e cprofiler      # -e is required

python "data collection/build_datasets.py"            # export pages -> raw_data/dbaasp_datasets.zip
python dataset/scripts/01_remove_redundancy.py       # cleaning + CD-HIT -> 11,716 peptides (2,552 Natural, 9,164 Synthetic)
python dataset/scripts/02_check_cdhit_result.py      # optional: checks
python dataset/scripts/03_sequences_lost_xlsx.py     # optional: loss table as a spreadsheet
python natural_vs_synthetic_balanced/scripts/01_sample.py
python natural_vs_synthetic_balanced/scripts/02_length.py
python natural_vs_synthetic_balanced/scripts/03_aa_enrichment.py
python natural_vs_synthetic_balanced/scripts/04_enrichment_summary.py
```

## History

* **September-November 2026**: first pass, then the cleaned dataset with the CD-HIT fix; an export page that had been downloaded twice was
  downloaded again (2,000 missing entries, IDs 16253-18252) and everything was re-run.
* **December 2026**: the repository was reduced to Natural vs Synthetic with size-matched samples. Earlier analyses (full-size Natural vs
  Synthetic figures, comparisons by source organism, synthesis type, function and target object, research guide and draft article) were
  removed; they remain in the git history.
