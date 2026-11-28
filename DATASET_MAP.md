# Dataset map: which script produced which file

Read top to bottom: each row is one stage of the pipeline. Paths are relative to the repository root.

| Stage | Input | Script | Output |
|---|---|---|---|
| 0. Raw data | DBAASP website export (13 pages of the peptide list, 25,542 peptides; kingdom lists) | downloaded by hand | `data collection/combined_df/peptides *.csv`, `data collection/kingdom/peptides *.csv` |
| 1. Annotated subsets | the export pages above | `data collection/build_subsets.py` (script version of `data collection/dbaasp_data_final.ipynb`) | `raw_data/dbaasp_datasets_corrected.zip` (subsets by origin, length class, domain, kingdom, target group, target object) and `manifest.csv` (rows per subset) |
| 2. Cleaning + redundancy removal | `raw_data/...zip` -> `by_origin/Natural.csv`, `by_origin/Synthetic.csv` | `deliverables/scripts/01_remove_redundancy.py` (cleaning, then CD-HIT 90 %) | `deliverables/fasta/amp_*cdhit90.fasta` (2,552 Natural + 9,164 Synthetic), `deliverables/tables/peptide_metadata.csv`, `removed_records.csv`, `redundancy_removal_summary.csv`, `deliverables/cdhit/` |
| 3. Length figures | `peptide_metadata.csv` | `deliverables/scripts/02_make_figures.py` | `deliverables/figures/length_*.png`, `tables/length_summary.csv`, `tables/length_category_fractions.csv` |
| 4. CD-HIT checks | stage 2 outputs | `deliverables/scripts/03_check_cdhit_result.py` | `deliverables/tables/cdhit_checks.csv` |
| 5. Amino acid enrichment | the two FASTA files + backgrounds in `deliverables/background/` | `deliverables/scripts/04_aa_enrichment.py` (Composition Profiler), `05_enrichment_figures.py` | `deliverables/tables/aa_enrichment.csv`, `deliverables/figures/amino_acid_enrichment.png` |
| 6. Loss accounting sheet | stage 2 tables | `deliverables/scripts/06_sequences_lost_xlsx.py` | `deliverables/sequences_lost.xlsx` |
| 7. Other class comparisons (extra) | stage 2 FASTA + class labels | `class_comparisons/scripts/01..05` | `class_comparisons/<comparison>/{fasta,tables,figures}` |
| 8. Balanced Natural vs Synthetic (new) | `deliverables/tables/peptide_metadata.csv` | `natural_vs_synthetic_balanced/scripts/` (added step by step) | `natural_vs_synthetic_balanced/` |

Documentation: `deliverables/README.md` (cleaning rules, counts, figures), `class_comparisons/README.md`, `docs/` (research guide, draft article).
`papers_read/` is for the papers you read; `requirements.txt` lists the Python packages.
