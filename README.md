# MAOB in diffuse glioma

Analysis code for *MAOB expression varies with malignant cell state in glioblastoma and correlates inversely with promoter methylation in IDH-mutant gliomas*.

## Environment

Linux, Python 3.12, R 4.5.0, C++17, zlib headers, curl and Liberation Sans (regular, bold, italic, bold italic). R package versions are listed in [R_versions.csv](verification/R_versions.csv). Use the same versions for the embedding, enrichment tests and graphics.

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

## Outputs

| Directory | Files |
| --- | --- |
| `final/figures/` | Figures 1–5 and S1–S6, PDF and 600 dpi PNG |
| `final/tables.xlsx` | Supplementary Tables S1–S4, including S2b |
| `source_data/csv/` | 42 panel tables |
| `tables/` | Four supplementary data exports |
| `logs/` | Per-step output and checks |

Use the final figure numbers in `final/` and `source_data/csv/`. The files in `intermediate/` retain analysis indices. Work and output directories contain individual-level records.

## Checks

`run.py` checks the table statistics and the grade-specific TCGA shifts. Results are in `logs/statistics.log` and `logs/rank_checks.log`. The Wilcoxon solver can return slightly different shifts within the same median interval after VST recomputation (Table S2, grade 4 and Fig. 3f).

To repeat the checks on the summary tables:

```sh
python scripts/check_results.py --tables ../analysis/final/tables.xlsx
```
