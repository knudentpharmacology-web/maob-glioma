# MAOB in diffuse glioma

Analysis code for *MAOB detection in astrocyte-like malignant cells is lower in IDH-mutant gliomas than in glioblastomas*.

The article has four main figures and eight supplementary figures. The initial
pipeline also writes intermediate figures with their original numbering. See
[the mapping below](#article-figures-and-paired-analysis) for the article figures
and [the donor and gene comparisons](#post-hoc-donor-and-gene-comparisons-table-s2e)
for Table S2e. Run the commands from the repository root. Store inputs,
patient-level files and generated results outside the repository.

## Environment

Linux, Python 3.12, R 4.5.0, C++17, zlib headers, curl, Liberation Sans and Liberation Serif (regular, bold, italic and bold italic). R package versions are listed in [R_versions.csv](verification/R_versions.csv). Use the same versions for the embedding, enrichment tests and graphics.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
Rscript scripts/check_packages.R
```

## Inputs

Keep study files outside this directory. Two sources require local paths.

| Path | Source |
| --- | --- |
| `../SCP1985/` | [Single Cell Portal](https://singlecell.broadinstitute.org/single_cell/study/SCP1985) · `Meta_GBM.txt.gz` and `Cluster_GBM.txt.gz` |
| `../atlas.h5ad` | [CELLxGENE, Zaman et al.](https://datasets.cellxgene.cziscience.com/b840a9b5-0dbf-4760-969f-8bb73c19b87b.h5ad) · 7,253,526,062 bytes |

The remaining sources are downloaded by `prepare.py`. Access and reuse are subject to each repository's terms.

```sh
python prepare.py --work ../study --scp ../SCP1985 --atlas ../atlas.h5ad
python run.py --inputs ../study/inputs --out ../analysis
```

The first command prepares the inputs. The second runs offline and requires a new output directory. Both commands accept `--rscript PATH`. For a partial download, repeat the affected step with the same work directory, e.g. `python prepare.py --work ../study --only tcga`.

| Step | Source |
| --- | --- |
| sets | Neftel et al. Table S2, msigdbr 7.5.1 |
| genes | Ensembl 116, GRCh38 |
| portal | cBioPortal, TCGA, GLASS and CPTAC |
| smartseq | GSE131928, GSE89567 and GSE70630 |
| cells | GSE84465, GSE182109 and SCP1985 |
| visium | GSE237183 and GSE341225 · [section mapping](code/spatial/METADATA.md) |
| atlas | CELLxGENE, donor summaries by assay |
| tcga | GDC STAR counts and HM450 beta values, UCSC Xena ASCAT, TCGAbiolinks annotations |

## Analysis exports and manuscript figures

The analysis pipeline retains the original panel IDs in its 42 CSV exports. Its five primary and six supplementary plates are intermediate results. The article uses four main figures and eight supplementary figures. The mapping below refers to the current manuscript. The tables produced by the original pipeline precede the paired and post hoc analyses.

## Independent atlas matching

The matching analysis writes the data, estimates and Fig. S8 under `../study/matching/`. It requires the original atlas H5AD and the additional Python packages in [matching/requirements.txt](matching/requirements.txt). The [matching documentation](matching/README.md) specifies the source, checksum, weighting, checks and output files. Keep the output outside this repository.

```sh
python -m pip install -r matching/requirements.txt
python matching/run.py ../atlas.h5ad --out ../study/matching
```

## Article figures and paired analysis

Run this step offline from the repository root after `run.py`. Choose a new directory outside the repository for the output.

```sh
python article.py --analysis ../analysis --inputs ../study/inputs --matched ../study/matching/results/main.csv --out ../article
```

For a combined study directory containing `inputs/`, `source_data/csv/` and `tables/`, use its path for `--analysis` and omit `--inputs`. The matching run supplies both the unmatched and weighted means for Fig. 3a. Provide its complete `results/main.csv` with `--matched` or put it under `ANALYSIS/matching/results/`. To read the estimates for the main panels and the S5–S7 plots from formatted Tables S2 and S2b, add `--workbook /path/to/ESM_2.xlsx`. Figure S3 always reads `tables/TableS2.csv` and `source_data/csv/FigureS3D.csv` alongside the original donor summaries. Install both requirements files before running the article step. The supplementary captions use the Liberation Sans and Liberation Serif fonts in `/usr/share/fonts/truetype/liberation`.

| Article output | Files under `../article/` |
| --- | --- |
| Figure 1 | `fig1/Fig1.pdf` and PNG |
| Figures 2–4 | `fig23/Fig2.pdf`, `fig23/Fig3.pdf` and `fig23/Fig4.pdf`, with PNG and TIFF files |
| Figure S3 | `suppfigs/FigS3.pdf` including its caption |
| Table S2c estimates | `fig23/paired_results.csv` and `fig23/paired_summary.csv` |
| Fig. 3a and Table S2d | `fig23/data/Fig3a_matched.csv` and the companion tables under `../study/matching/results/` |
| Figure S8 | `../study/matching/results/FigS8.pdf` including the caption |
| Figures S5–S7 | `suppfigs/FigS5.pdf`, `suppfigs/FigS6.pdf` and `suppfigs/FigS7.pdf` |

The starting plots for Figures S1, S2 and S4 come from `../analysis/final/figures/`. The analytical exports use their original panel numbers. The article step maps them to the figures above and saves the selected data and plotting scripts alongside each set of plots. The two formatted supplementary files are assembled separately.

For Fig. 2b and Table S2c, the script reads `Zaman/zaman_donor_counts.csv` from the prepared inputs. It subtracts upper-tertile counts from whole-cell totals for each donor. Both groups must contain at least 20 malignant cells. Paired differences are upper minus lower two tertiles, in percentage points or MAOB UMIs per million total UMIs. The donor file retains ineligible donors and identifies them in the `eligible` column. The summary uses eligible donors only.

Keep the input and output directories private. They contain individual-level records.

## Diagnosis and gene comparisons

Run from the repository root with the same private output from `run.py`. If the donor file is in the prepared inputs outside that directory, pass `--inputs` as shown.

```sh
python additional_comparisons.py --analysis ../analysis --inputs ../study/inputs --out ../article/additional_comparisons.csv
```

The script checks the original atlas estimates and the pooled Smart-seq2 estimate, then computes the seven additional comparisons in Table S2b, rows 17–23. The upper tertile uses a ten-gene score for diagnosis comparisons. The paired difference in gene detection uses a nine-gene score excluding both MAOB and GFAP. Holm adjustment is separate for the two Smart-seq2 diagnosis contrasts, the three atlas diagnosis contrasts and the two atlas gene contrasts. The script requires a new output filename.

| Manuscript | Original CSV labels after Figure |
| --- | --- |
| 1a–f | 1C, 1D, 1E, 2A, 2C, 2D |
| 2a–c | 4B, donor counts, Table S2 and S3D |
| 3a | Upper-tertile matching from `../study/matching/results/main.csv` |
| 3b | S3D, nine-gene score |
| 3c–d | Zaman summary for each donor, Table S2 |
| 4a | 3D |
| 4b | 4E with S6A, 5E and 3D for rank-based verification |
| 4c | 3C |
| S3a–d | 4B, donor counts, S3D and Table S2 |
| S5a–f | 4A, 4C, 4D, 4E, S6A, S6B |
| S6a–d | 3A, 3B, 3E, 3F |
| S7a–e | 5A, 5B, 5C, 5D, 5E |

The analytical panels for S1, S2 and S4 are produced in the primary pipeline. The script `fig4.py` reuses the original export keys `Fig3c_purity` and `Fig3d_protein` for panels 4a and 4c. The article uses an updated colour scheme and the deposited H&E images with the credits given in Online Resource 1. Typesetting, H&E placement and the formatted supplement are separate from these scripts. Table S2c contains the whole-cell donor counts and formulas for the paired analysis. The study used published data and generated no new primary observations.

## Checks

`run.py` checks the table statistics and grade-specific TCGA shifts. See `../analysis/logs/statistics.log` and `../analysis/logs/rank_checks.log`. Recomputing variance-stabilised counts can shift a Wilcoxon estimate slightly within the same median interval (Table S2, grade 4 and Fig. S6d).

```sh
python scripts/check_results.py --tables ../analysis/final/tables.xlsx
```

`article.py` checks upper-tertile group sizes and medians against tumour and donor records. It checks agreement between the whole-cell results in the two summary sources. Figure 4b checks all six partial correlations against the complete-case records, adjusting for purity rank and grade indicators within each sex and molecular group.

## Post hoc donor and gene comparisons (Table S2e)

Use the same private study directory as in the steps above. The matching run
writes `../study/matching/data/cells.parquet` and `../study/matching/results/`.
The atlas step of `prepare.py` writes
`../study/inputs/Zaman/zaman_donor_counts.csv`. For an atlas-only run, use
`python prepare.py --only atlas --work ../study --atlas ../atlas.h5ad`
and run the independent atlas matching commands above. Skip those preparation
steps if the inputs already exist.

Run both scripts with the output directory outside the repository. Use a fresh
output directory if you want to preserve an earlier run. Both commands work
offline once the study files exist.

```sh
python freeze/donor_checks.py --root ../study --out ../table_s2e
python freeze/panel.py --root ../study --out ../table_s2e
```

| Output under `../table_s2e/` | Contents |
| --- | --- |
| `panel.csv` | Matched differences for each gene in whole cells and nuclei (A–B) |
| `checks.csv` | Atlas transcript ratios, MAOA abundance, age adjustment and correlations (C–E) |
| `range.csv` | Detection ranges, profile counts and recurrence status (F) |
| `donor_values.csv` | Individual donor summaries used for checking calculations. Keep this file private. |

The Smart-seq2 transcript ratios in section C come from the original Table S2
analysis. The atlas ratios use all eligible malignant profiles per donor.
The age models use unmatched upper-tertile detection rates. Each score gene
is omitted in turn before estimating its matched difference. MAOB uses the
original 10,000 donor bootstrap draws and each additional gene uses 4,000.
The intervals are pointwise. See Online Resource 1, pages 7 and 17, for
eligibility and estimation details. The scripts generate the analytical
tables. The publication workbook is formatted separately.
