# MAOB detection after matching astrocytic score and sequencing depth

Post hoc sensitivity analysis for Fig. 3a, Fig. S8 and Table S2d. The original ten-gene comparison is shown in Fig. 2c.

## Key results

The primary matched contrast was +10.64 percentage points in whole cells (95% CI +6.21 to +15.31) and +22.28 points in nuclei (95% CI +4.23 to +41.38). All 35 and 18 eligible donors, respectively, retained positive weight. Whole-cell and nuclear profiles came from different people. In the separate 1:1 analysis, WT detection exceeded mutant detection in 12 of 16 whole-cell donor pairs (one tie) and in 7 of 7 nuclear donor pairs. The original 35/35 result in Fig. 2b concerns higher versus lower scores within the same patient. It is not a matched WT versus mutant comparison.

## Files to start with

- `results/FigS8.pdf` contains the deletion analysis, balance, signed differences in matched donor pairs and alternative matching specifications.
- `results/main.csv` contains the main estimates and diagnostics. Detection rates are percentages. Differences and interval endpoints are percentage points, IDH-wildtype minus IDH-mutant. A positive difference indicates more frequent detection in IDH-wildtype tumours.
- `results/pair_summary.csv` and `results/pairs.csv` report the separate disjoint 1:1 matching analysis. A row of `pairs.csv` is one pair of patients. Nuclear and whole-cell measurements came from different donors.
- `results/balance.csv` gives the covariate means and signed standardized mean differences, using the pre-match within-group pooled SD as denominator. The plot uses their absolute values. Log UMI is the natural log of 1 + total UMI. Gene count is the number of detected genes. Age and recurrence are diagnostic checks.
- `results/comparisons.csv` covers the main and alternative matching specifications. `results/donors.csv` lists donor weights normalized to one within each group. `results/leave_one_out.csv` deletes one donor and repeats matching. `results/bootstrap.csv` gives main resamples.
- `results/input_check.json`, `method_check.txt` and `pair_check.txt` document checks on input provenance, the main estimate and the 1:1 analysis. If a reference donor table is provided at data/ref.csv, the extractor checks it against the H5AD results.
- `analysis/PLAN.md` records the analytical decisions. No inferential claim is based on treating cells as independent biological replicates.

## Interpretation

The analysis isolates the joint distribution of astrocytic score and capture depth that is represented in both groups. Each donor starts with mass 1 / group size and splits that mass equally among its eligible profiles. For each joint bin, take the smaller of the two IDH group masses and discard bins populated by just one group. Divide the retained masses by their sum. Within each group and bin, keep the relative starting weights. The two groups therefore have the same joint histogram but can still differ slightly within bins. Donor weights after matching can change.

The reported support mass is the sum of the minima before normalization. It measures weighted overlap, not the percentage of cells retained. Donor ESS is 1 / sum of squared normalized donor weights. For the main analysis, n is the number of eligible or contributing donors and profiles retained include every profile with positive weight. Matching does not create additional independent donors.

The before and matched columns compare an arithmetic mean of donor detection rates with an overlap-weighted proportion. Original medians and the Hodges–Lehmann shift from Fig. 2c appear separately in the main table. They have a different interpretation. A change in the point estimate can reflect both adjustment and a change in the represented population.

The literal 1:1 analysis uses no replacement and no outcome to match donors or profiles. Eligible donor edges have at least 20 possible profile matches. The assignment maximizes cardinality, then summed joint-histogram overlap. All available matches within each paired bin are used after seeded random selection of the excess profiles. Each paired donor contrast has equal weight. The expected difference column averages analytically over random sampling within bins with the same assignment. Conditional pair intervals resample pairs. Donor sign flips assume symmetry under the null. Only the two sign-flip tests are Holm-adjusted. Other intervals are pointwise and exploratory.

The cell-type labels, disease definitions and primary/recurrent annotations come from the atlas. Higher UMI capture, tissue composition, disease class, age, grade and prior treatment can affect detection. The comparisons address measured RNA detection, not genotype causality, enzyme activity or the cellular origin of protein in bulk tissue. The same original donors contribute to multiple sensitivity analyses.

## Source and reproduction

Zaman et al. MedComm (2026) 7:e71022. https://doi.org/10.1002/mco2.71022
CZ CELLxGENE Discover dataset 8f3cb9c4-38d5-4b9c-b309-bcccd76d0075.
Pinned raw H5AD, 7,253,526,062 bytes, https://datasets.cellxgene.cziscience.com/b840a9b5-0dbf-4760-969f-8bb73c19b87b.h5ad
SHA-256 77916738458db86c48feb1d9e8f3fa5425046d7803b0501a2d491279d29a18d9

The extractor uses the same adult selection, one specimen per donor and raw/X as the primary analysis. Run from the repository root with a private output path. Download the H5AD separately under the source terms.

    python -m pip install -r matching/requirements.txt
    python matching/run.py ../atlas.h5ad --out ../study/matching

A full run creates the file data/cells.parquet, matching ledgers with zero-based atlas row indices and the results directory under the private output path. Keep these files private. Reuse the derived profiles for a new run with the following command.

    python matching/run.py --cached --out ../study/matching

Repeated runs overwrite generated files in that private directory. The profile and pair-level checks run automatically. Use results/main.csv for the --matched argument to article.py. The Fig. S8 script builds the complete supplementary page with its caption from the matching CSV files.
