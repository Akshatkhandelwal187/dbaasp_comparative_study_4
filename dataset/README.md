# Dataset: DBAASP Natural and Synthetic peptides after cleaning and CD-HIT (90 % identity)

This folder turns the raw DBAASP subsets (`../raw_data/dbaasp_datasets_corrected.zip`, files `by_origin/Natural.csv` and
`by_origin/Synthetic.csv`) into one clean, redundancy-reduced set of **11,716 peptides: 2,552 Natural and 9,164 Synthetic**.
That set is the input of the analysis in [`../natural_vs_synthetic_balanced/`](../natural_vs_synthetic_balanced/README.md).
The zip itself is built from the DBAASP export by `../data collection/build_subsets.py`.

```
dataset/
  scripts/01_remove_redundancy.py         cleaning + CD-HIT -> the FASTA files and tables below
  scripts/02_check_cdhit_result.py        checks on the CD-HIT result and two what-if runs (optional)
  scripts/03_sequences_lost_xlsx.py       the loss table as a spreadsheet (optional)
  fasta/amp_cdhit90.fasta                 11,716 peptides (Natural + Synthetic), ">DBAASP_<ID>" + one-line upper-case sequence
  fasta/amp_natural_cdhit90.fasta         the 2,552 Natural peptides of that file
  fasta/amp_synthetic_cdhit90.fasta       the 9,164 Synthetic peptides of that file
  tables/peptide_metadata.csv             FASTA ID -> origin, length, length category, sequence
  tables/redundancy_removal_summary.csv   step-by-step counts, Natural / Synthetic / Total
  tables/removed_records.csv              every lost record: why, and which kept peptide covers it (+ identity for CD-HIT)
  tables/x_to_alanine_counts.csv          peptides and residues in which X was changed to Alanine
  tables/cdhit_checks.csv                 integrity checks and two what-if runs (section 3)
  sequences_lost.xlsx                     the loss table as a spreadsheet, with a plain-language note for every step
  cdhit/                                  CD-HIT input, output, cluster file (.clstr) and log
  background/swissprot51_5k.fasta         enrichment background 1: SwissProt, 5,002 proteins (the Composition Profiler's own `-D sprot` file)
  background/pepbench_nonamp_background.fasta   enrichment background 2: 26,635 non-antimicrobial peptides (PepBench, 2-50 aa)
```

## 0. Cleaning rules

* **Complete DBAASP export:** 25,542 rows with 25,542 distinct IDs (4,178 Natural, 21,364 Synthetic), no duplicate rows.
  (An earlier export had one page downloaded twice; it was downloaded again in November 2026.)
* **Multi-chain entries** (several chains in one cell) are removed: their length is that of several chains, not one peptide.
* **`X` (non-standard residue):** a sequence made only of `X` is removed; if `X` is **30 % or more** of the peptide it is removed
  (1,293 peptides); below that every `X` becomes **Alanine** (2,832 peptides, 4,969 residues at that step, `tables/x_to_alanine_counts.csv`).
  **In the final files 1,172 peptides (262 Natural, 910 Synthetic, 10.0 %) carry a former `X`**, 2,170 residues, at most 29 % of a peptide.
  The 30 % cutoff is a choice (`X_MAX_FRACTION` in script 01).
* **Minimum length:** at least **3 real (non-`X`) amino acids** (`MIN_REAL`); 832 peptides fall below it. The check runs before `X` becomes Ala.
* **Maximum length:** peptides **longer than 100 aa are removed** (`MAX_LEN`; 21 peptides, 18 Natural and 3 Synthetic). The final files hold peptides of 3 to 100 aa.
* Duplicates are searched **after** `X` -> Ala, because the change can make two peptides identical. A sequence in both groups keeps its Natural entry.

## 1. Sequences lost

**CD-HIT (>= 90 % identity) removed 7,246 sequences** (777 Natural, 6,469 Synthetic) of the 16,541 it was given (43.8 %).
Counted from the raw DBAASP export, **13,826 of 25,542 rows are lost, 11,716 remain.**

| Step | what is removed | Natural | Synthetic | **Total lost** | left |
|---|---|---|---|---|---|
| 0 | raw rows | | | | 25,542 |
| 1 | exact duplicate row | 0 | 0 | 0 | 25,542 |
| 2 | multi-chain entry (several chains in one cell, length not reliable) | 102 | 573 | 675 | 24,867 |
| 3 | sequence made only of `X` | 27 | 332 | 359 | 24,508 |
| 4 | **fewer than 3 real (non-`X`) amino acids** | 199 | 633 | 832 | 23,676 |
| 5 | **longer than 100 aa** | 18 | 3 | 21 | 23,655 |
| 6 | **`X` is >= 30 % of the peptide** | 265 | 1,028 | 1,293 | 22,362 |
| | (remaining `X` -> Ala: 339 Natural + 2,493 Synthetic peptides, no loss) | | | | |
| 7 | duplicate sequence within the same origin (after X -> Ala) | 238 | 3,036 | 3,274 | 19,088 |
| 8 | same sequence in Natural and in Synthetic (Natural entry kept) | 0 | 126 | 126 | 18,962 |
| 9 | **CD-HIT, >= 90 % identity** | **777** | **6,469** | **7,246** | **11,716** |
| | **final** | **2,552** | **9,164** | | |

CD-HIT arithmetic: 18,962 peptides enter step 9. 2,421 of them are shorter than 10 aa and skip CD-HIT (section 2).
The other 16,541 go in, 9,295 representatives come out, 7,246 are removed. 9,295 + 2,421 = 11,716.
Of the cleaned peptides entering step 9, CD-HIT removed 23 % of the Natural (777 of 3,329) and 41 % of the Synthetic ones (6,469 of 15,633):
synthetic libraries are full of single-substitution analogues of a few parent peptides.


## 2. CD-HIT

```
cd-hit -i input_ge10aa.fasta -o cdhit_ge10aa.fasta -c 0.9 -n 5 -d 0 -l 9 -M 0 -T 1
```
* `-c 0.9 -n 5`: 90 % identity, word size 5. cd-hit keeps the longest peptide of each cluster.
* **Natural and Synthetic are clustered together**, so the 90 % cut-off applies across both groups. When the same sequence is in both groups, the Natural entry is kept.
* **Peptides shorter than 10 aa are not sent to CD-HIT**: two different peptides of up to 9 aa cannot be 90 % identical (one mismatch in 9 = 88.9 %), and identical ones were already removed.
* **`-l 9` matters.** cd-hit's default `-l 10` silently discards every sequence of 10 aa or fewer. The script checks that
  cd-hit read exactly as many sequences as it was sent (16,541), and stops if not. (The first-pass analysis of September 2026 had this problem; it has been removed from the repository.)
* `-T 1`: one thread, so the result is reproducible. Tested with cd-hit 4.8.1.
* FASTA headers use the DBAASP ID (`>DBAASP_11`), so every entry can be traced back to the database.
  Sequences are upper case (D-amino acids are lower case in the csv files); `X` no longer occurs.


## 3. Things to know

1. **Combined vs separate clustering.** Clustering together removed 1,754 Synthetic peptides because a Natural peptide covers
   them, and 136 Natural ones because a Synthetic peptide does. Clustering each origin on its own would keep
   12,418 peptides (2,645 / 9,773) but the FASTA would still hold Natural/Synthetic near-duplicates. The medians do not change
   (Natural 24, Synthetic 14 either way), so the length conclusions do not depend on this choice.
2. **CD-HIT is greedy**, so which peptide is kept depends a little on the input order. The numbers are for the input order of script 01 and are reproducible.
3. **Peptides of 5-9 aa are not clustered.** A short peptide can be an exact fragment of a longer one. If the 5-9 aa peptides are clustered too
   (cd-hit cannot read anything under 5 aa), **512 more are removed** (504 Synthetic, 8 Natural). The final FASTA has 2,168 peptides of 5-9 aa,
   253 of 3-4 aa and none shorter.
4. **Length categories** follow the `Length_Class` column of the data. The data labels the class "Long (50-100 aa)", but
   50-aa peptides are in Medium; Long is 51-100 aa and is labelled so here. "Ultrashort" is 3-9 aa here, because peptides under 3 real residues are removed.
5. **Checks** (`tables/cdhit_checks.csv`): every removed peptide has >= 90.2 % identity to a kept representative that is at least as long;
   re-clustering the final >= 10 aa set removes nothing; 13,826 removed + 11,716 kept = 25,542 raw rows.


## 4. Reproduce

```bash
pip install -r requirements.txt
sudo apt-get install cd-hit                                # or: conda install -c bioconda cd-hit   (tested with 4.8.1)
python "data collection/build_subsets.py"                  # only when the export changes: rebuilds raw_data/dbaasp_datasets_corrected.zip
python dataset/scripts/01_remove_redundancy.py
python dataset/scripts/02_check_cdhit_result.py            # optional: checks and what-ifs
python dataset/scripts/03_sequences_lost_xlsx.py           # optional: the loss table as a spreadsheet
```
`tables/removed_records.csv` columns: `STEP` (as in the table above), `COVERED_BY` (kept peptide with the same or a >= 90 % identical
sequence, for steps 7, 8 and 9), `IDENTITY_%` (CD-HIT only).
