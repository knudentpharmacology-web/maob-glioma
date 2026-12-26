# Visium sample selection and patient identifiers

The section manifest contains 31 sections from 20 patients. The analysis uses the study identifiers published by the investigators. The `grade` field refers to the tumour. For the 18 IDH-mutant sections, the separate `section_grade` column records the histological grade assigned to the profiled section by Hoefflin and colleagues. It is not used for grouping.

## Glioblastoma

The 13 glioblastoma entries in [GSE237183](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE237183) form five groups by GEO sample title. MGH258 appears once, ZH881 five times, ZH916 three times, ZH1007 twice and ZH1019 twice. We retained GEO region annotations. The MGH258 region is unannotated in GEO.

[Greenwald et al., Cell 2024](https://doi.org/10.1016/j.cell.2024.03.029) profiled multiple regions of the same glioblastoma. We grouped specimens by the GEO title prefix. The earlier [Table S1, page 2](https://ars.els-cdn.com/content/image/1-s2.0-S0092867424003209-mmc1.pdf) uses the same Patient-ID field for the ZH1007 and ZH1019 rows despite the distinct sample prefixes. We retained separate groups because the two sets of rows differ in age, tumour site and MGMT status. The regional profiles, ages, sites and sex of the five groups are consistent with the following records in the previous cohort of [Hoefflin et al., Table S1, page 12](https://ars.els-cdn.com/content/image/1-s2.0-S153561082600382X-mmc1.pdf).

| GSE237183 prefix | Inferred patient in Hoefflin Table S1 | Consistent sample IDs | Visium sections |
| --- | --- | --- | --- |
| MGH258 | P34 | GBM01 | 1 |
| ZH881 | P33 | GBM19 to GBM23 | 5 |
| ZH916 | P50 | GBM24 to GBM26 | 3 |
| ZH1007 | P48 | GBM15 and GBM16 | 2 |
| ZH1019 | P49 | GBM17 and GBM18 | 2 |

This is a cross-study comparison of patient and region profiles. Neither publication supplies a direct barcode crosswalk between the two naming schemes. The three bulk specimens from ZH881 are compared as a group. GBM14 does not match MGH258. The latter is consistent with GBM01, labelled bulk in the original publication. We did not impute the missing region in GEO.

## IDH-mutant glioma

We selected all 18 entries in [GSE341225](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE341225). We used the PatientID field from [Hoefflin et al., Cancer Cell 2026](https://doi.org/10.1016/j.ccell.2026.08.005), [Table S1, page 12](https://ars.els-cdn.com/content/image/1-s2.0-S153561082600382X-mmc1.pdf). The GradeTumor column agrees with the GEO field labelled “tumor stage” for all 18 entries. Three patients contributed two sections each.

| PatientID | SampleID | Tumour grade | Section grades in the same order |
| --- | --- | --- | --- |
| P7 | IDHA08, IDHA09 | 4 | 4, 4 |
| P8 | IDHA10, IDHA11 | 3 | 3, 3 |
| P9 | IDHA12, IDHA13 | 3 | 4, 3 |

The resulting groups contain seven patients with grade 2–3 astrocytoma, three with grade 4 astrocytoma and five with oligodendroglioma. The GEO subset covers only part of the original cohorts.

## Overlap between series

Six IDH-mutant sections occur in both deposits. The GSE237183 count matrices, barcode files and feature files match the filtered GSE341225 files exactly after gzip decompression. Each appears once in the analysis under the GSE341225 accession. The file `spatial_section_overlap.csv` lists both identifiers and the three SHA-256 values per match. The remaining 13 sections from GSE237183 are glioblastomas.

## Verification

Run these commands from this directory. The first command retrieves the two GEO series matrices if absent. The second requires PyMuPDF and downloads the publication supplement in memory unless a local copy is provided with `--pdf`. The final command expects the two downloaded GEO tar files.

```sh
python build_patient_manifest.py --out .
python verify_patient_key.py --manifest spatial_maob_sections_patient.csv
python verify_section_overlap.py --gbm GSE237183_RAW.tar --mut GSE341225_RAW.tar
```

The [first series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE237nnn/GSE237183/matrix/GSE237183_series_matrix.txt.gz) and [second series matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/GSE341225/matrix/GSE341225_series_matrix.txt.gz) supply specimen identifiers, diagnostic labels, regions and tumour grades. Patient mapping in the IDH-mutant set requires the supplementary table.
