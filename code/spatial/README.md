# Visium analysis

Run from the repository root with Python 3.12 and the packages in `requirements.txt`. Allow 3 GB of free disk space for downloaded files, temporary arrays and results.

```sh
python -B scripts/neftel.py --cache ../visium-cache --out ../visium-ref/neftel_modules.csv
python -B code/spatial/rebuild_spatial.py --cache ../visium-cache \
    --modules ../visium-ref/neftel_modules.csv --verify-patient-key --out ../visium-run
```

Use a new output directory. If `verification/prepare_state_sets.R` has already generated `neftel_modules.csv`, pass that file to `--modules` and omit the first command.

The driver reads the raw archives and series matrices for GSE237183 and GSE341225. Six profiles occur in both series. Their GSE341225 records are retained, leaving 31 sections from 20 patients. The patient key is checked against Hoefflin et al., Table S1. See [METADATA.md](METADATA.md) for the mapping and [ENSEMBL116.md](ENSEMBL116.md) for the protein-coding gene table.

For an offline run, add `--offline` to both commands and replace `--verify-patient-key` with `--pdf PATH` pointing to the [Hoefflin et al. supplement](https://ars.els-cdn.com/content/image/1-s2.0-S153561082600382X-mmc1.pdf). The cache must contain the following files.

- [Neftel et al., Table S2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867419306877-mmc2.xlsx) under its original filename if running `scripts/neftel.py`
- `GSE237183_RAW.tar` and `GSE341225_RAW.tar`
- `GSE237183_series_matrix.txt.gz` and `GSE341225_series_matrix.txt.gz`
- The two Ensembl 116 BioMart tables, unless a prepared TSV is supplied with `--genes PATH`

The folder `../visium-run/inputs/Visium` is the argument to `run.py --visium`. Six panel tables are in `source_data/csv` under the run directory. The S4 and S5 plates in `figures` precede the journal formatting applied by `run.py`. The analysis uses individual spot counts. Maps display pooled counts within 200 µm. The internal codes `malignant` and `non-malignant` denote regions with high and low scores for the specified copy-number event.

For an independent check of patient counts, medians and exact tests, run the following from the repository root.

```sh
cp verification/check_visium_ratios.py ../visium-run/verification/
python -B ../visium-run/verification/check_visium_ratios.py
```
