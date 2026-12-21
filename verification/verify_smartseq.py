"""Tumour-level Smart-seq2 detection and marker controls."""

import argparse
import gzip
import hashlib
import re
import shutil
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
import openpyxl
from scipy.stats import mannwhitneyu

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
FILES = {
    "GBM_IDHwt": (
        "samples/GSM3828nnn/GSM3828672/suppl/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
        "73be3319fb0b026dcae9dc33582ced9fef00a8e6470f63df3a7cbbf7daf960f5",
    ),
    "metadata": (
        "series/GSE131nnn/GSE131928/suppl/GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx",
        "4bcee2ff8b093c699adaffcf1fc0872b618241be2c3be882ceea3c142dd3e45b",
    ),
    "IDH_A": (
        "series/GSE89nnn/GSE89567/suppl/GSE89567_IDH_A_processed_data.txt.gz",
        "b768cd207193e9f0363c20ccc259ad1e82a791cb87a33ee68cffc139e1bff947",
    ),
    "IDH_O": (
        "series/GSE70nnn/GSE70630/suppl/GSE70630_OG_processed_data_v2.txt.gz",
        "44f57ea4f7920d61f5237b155a1f22f02fd7a2fd71423de8458387630de40be4",
    ),
}
GROUPS = {"GBM_IDHwt": "IDHwt", "IDH_A": "IDHmut-non-codel", "IDH_O": "IDHmut-codel"}
MARKERS = {
    "Macrophage": "CD14 AIF1 FCER1G FCGR3A TYROBP CSF1R".split(),
    "T cell": "CD2 CD3D CD3E CD3G".split(),
    "Oligodendrocyte": "MBP TF PLP1 MAG MOG CLDN11".split(),
}
ASTRO = "GFAP AQP4 SLC1A3 SLC1A2 ALDOC CLU APOE SPARCL1 GJA1 ATP1A2".split()
GENES = "MAOB MAOA GFAP LDHA RBP1 ACTB".split()
KEEP = set(sum(MARKERS.values(), []) + ASTRO + GENES)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def geo_files(cache, offline, out):
    cache.mkdir(exist_ok=True, parents=True)
    files = {}
    manifest = []
    for key, (tail, digest) in FILES.items():
        p = cache / Path(tail).name
        if not p.exists() and not offline:
            print("Downloading", BASE + tail, flush=True)
            tmp = p.with_name(p.name + ".part")
            with urllib.request.urlopen(BASE + tail, timeout=600) as src, tmp.open("wb") as dest:
                shutil.copyfileobj(src, dest, 1024 * 1024)
            check(sha(tmp) == digest, "SHA-256 mismatch in " + str(tmp))
            tmp.replace(p)
        check(p.is_file(), "Missing GEO file " + str(p))
        check(sha(p) == digest, "SHA-256 mismatch in " + str(p))
        files[key] = p
        manifest.append([key, p.name, p.stat().st_size, digest, BASE + tail])
    pd.DataFrame(manifest, columns=["dataset", "file", "bytes", "sha256", "url"]).to_csv(
        out / "smartseq_inputs.csv", index=False
    )
    return files


def parse_meta(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    rows = wb.worksheets[0].iter_rows(values_only=True)
    header = next(row for row in rows if row[0] == "Sample name")
    a, b = header.index("tumour name"), header.index("adult/pediatric")
    vals = [(row[0], row[a], row[b]) for row in rows if row[0] and row[b] in ("adult", "pediatric")]
    wb.close()
    return pd.DataFrame(vals, columns=["cell", "tumour", "age"]).set_index("cell")


def patient(cell):
    name = re.sub("[-_]P[0-9]+[-_].*$", "", cell).upper()
    name = re.sub("(NEG|POS)$", "", name)
    return "MGH" + name if name.isdecimal() else name


def load(path, dataset, metadata):
    # Stream through all rows to validate gzip integrity, parse only required genes.
    genes = {}
    with gzip.open(path, "rb") as stream:
        cells = next(stream).rstrip(b"\r\n").decode("utf8").split("\t")[1:]
        check(len(set(cells)) == len(cells), "Duplicate cell identifiers")
        for raw in stream:
            sym, _, values = raw.partition(b"\t")
            g = sym.strip(b"\"'").decode("utf8")
            if g not in KEEP:
                continue
            check(g not in genes, "Duplicate target gene " + g)
            x = np.fromstring(values.strip(), dtype=np.float64, sep="\t")
            check(len(x) == len(cells) and np.isfinite(x).all(), "Invalid target values " + g)
            genes[g] = x
    check(set(genes) == KEEP, "Required genes missing " + str(KEEP - set(genes)))
    d = pd.DataFrame(genes, index=pd.Index(cells, name="cell"))
    d["dataset"] = dataset
    if dataset == "GBM_IDHwt":
        meta = metadata.loc[metadata.index.isin(cells)]
        check(meta.index.is_unique and len(meta) == len(d), "GBM annotation match failed")
        d = d.join(meta, validate="one_to_one")
    else:
        d["tumour"] = [patient(s) for s in cells]
        d["age"] = "adult"
    d["group"] = GROUPS[dataset]
    # Same precedence as the reference R analysis in case of overlapping markers.
    high = {k: d[gs].mean(axis=1) > 4 for k, gs in MARKERS.items()}
    d["assignment"] = np.select(list(high.values()), list(high), default="Malignant")
    return d.reset_index()


def rates(data, strata, genes):
    keys = ["tumour", "group"] + strata
    d = data[keys].copy()
    d[genes] = (data[genes] > 0).astype(int)
    long = d.groupby(keys)[genes].sum().stack().rename("positive_cells").reset_index()
    long = long.rename(columns={"level_" + str(len(keys)): "gene"})
    denom = d.groupby(keys).size().rename("cells").reset_index()
    result = long.merge(denom, on=keys, validate="many_to_one")
    result["pct_detected"] = 100 * (result.positive_cells / result.cells)
    return result


def tertile(data, score):
    s = data[score].mean(axis=1)
    # Quantiles across pooled cells, equivalent to R type 7. Ties go to lower bin.
    cuts = np.quantile(s, [1 / 3, 2 / 3], method="linear")
    coded = np.digitize(s, cuts, right=True)
    d = data.assign(astrocytic_tertile=np.array(["Low", "Middle", "High"])[coded])
    tab = rates(d, ["astrocytic_tertile"], ["MAOB", "GFAP"])
    tab["included"] = tab.cells >= 20
    return tab, cuts


def reconstruct(files, out):
    metadata = parse_meta(files["metadata"])
    parts = []
    for name in GROUPS:
        x = load(files[name], name, metadata)
        print(name, "cells", len(x), "unique tumours", x.tumour.nunique(), flush=True)
        parts.append(x)
    allcells = pd.concat(parts, ignore_index=True)
    check(allcells.groupby("tumour").dataset.nunique().max() == 1, "Tumour IDs overlap across cohorts")
    qc = (
        allcells.groupby(["dataset", "age", "tumour", "assignment"])
        .size()
        .unstack(fill_value=0)
        .reset_index()
    )
    qc.to_csv(out / "smartseq_cell_assignments.csv", index=False)
    x = allcells.query("age=='adult' and assignment=='Malignant'").copy()
    x = x[x.groupby("tumour").cell.transform("size") >= 50]
    print(
        "Tumours and retained cells per cohort:",
        x.groupby("group").tumour.agg(["nunique", "size"]).to_dict("index"),
    )
    allrates = rates(x, [], GENES)
    allrates.to_csv(out / "smartseq_all_cells.csv", index=False)
    primary, cuts = tertile(x, ASTRO)
    reduced, cuts9 = tertile(x, ASTRO[1:])
    primary.to_csv(out / "smartseq_tertiles_10.csv", index=False)
    reduced.to_csv(out / "smartseq_tertiles_9.csv", index=False)
    pd.DataFrame(
        [[10, *cuts], [9, *cuts9]], columns=["astrocytic_genes", "lower_cut", "upper_cut"]
    ).to_csv(out / "smartseq_cutpoints.csv", index=False)
    return qc, allrates, primary, reduced


def summary(rate, gene, analysis, comparator="Pooled IDH-mutant"):
    from scipy.stats import norm

    wt = rate.loc[(rate.gene == gene) & (rate.group == "IDHwt")]
    mutant = (rate.group != "IDHwt") if comparator == "Pooled IDH-mutant" else (rate.group == comparator)
    mt = rate.loc[(rate.gene == gene) & mutant]
    check(wt.tumour.is_unique and mt.tumour.is_unique, "A tumour has multiple rows in one test")
    x, y = wt.pct_detected.to_numpy(), mt.pct_detected.to_numpy()
    test = mannwhitneyu(x, y, alternative="two-sided", use_continuity=True, method="asymptotic")
    # Hodges-Lehmann shift in percentage points. Retain the median interval
    # because the R implementation can choose any root within the central gap.
    dif = np.sort(np.subtract.outer(x, y).ravel())
    n, m = len(x), len(y)
    N = n + m
    # Invert the normal-approximation U test. Between successive pairwise
    # differences only within-group ties affect the rank variance.
    ties = np.hstack([np.unique(v, return_counts=True)[1] for v in (x, y)])
    sd = np.sqrt((n * m / 12) * (N + 1 - np.sum(ties**3 - ties) / (N * (N - 1))))
    k = int(np.ceil(n * m / 2 - 0.5 - norm.ppf(0.975) * sd))
    check(1 <= k <= n * m // 2, "Rank interval unavailable for these sample sizes")
    return dict(
        analysis=analysis,
        gene=gene,
        comparator=comparator,
        n_wt=n,
        n_mut=m,
        cells_wt=wt.cells.sum(),
        cells_mut=mt.cells.sum(),
        median_wt_pct=np.median(x),
        median_mut_pct=np.median(y),
        hl_pp=np.median(dif),
        ci_low_pp=dif[k - 1],
        ci_high_pp=dif[-k],
        u_wt=test.statistic,
        p_two_sided=test.pvalue,
        p_holm=np.nan,
        median_interval_lower=dif[(n * m - 1) // 2],
        median_interval_upper=dif[(n * m) // 2],
    )


def holm2(res):
    a, b = sorted(res, key=lambda x: x["p_two_sided"])
    a["p_holm"] = min(1.0, 2 * a["p_two_sided"])
    b["p_holm"] = min(1.0, max(a["p_holm"], b["p_two_sided"]))


def compute(allrates, primary, alt, out):
    full = [summary(allrates, g, "All eligible cells") for g in GENES]
    pair = [
        summary(allrates, "MAOB", "All eligible cells", label)
        for label in ("IDHmut-non-codel", "IDHmut-codel")
    ]
    holm2(pair)
    upper = lambda z: z[(z.astrocytic_tertile == "High") & z.included]
    high = [summary(upper(primary), "MAOB", "High tertile, 10 genes")]
    exploratory = [
        summary(upper(alt), g, "High tertile, 9 genes excluding GFAP") for g in ("MAOB", "GFAP")
    ]
    holm2(exploratory)
    stats = pd.DataFrame(full + pair + high + exploratory)
    stats.to_csv(out / "smartseq_tests.csv", index=False)
    upper(alt).to_csv(out / "smartseq_high_no_GFAP.csv", index=False)
    return stats


def audit(qc, allrates, primary, stats, package, out):
    # Reference values are opened only after all results have been generated.
    # Use all five controls from the intermediate panel.
    archive = package / "intermediate"
    panels = (archive if archive.is_dir() else package) / "source_data" / "csv"
    refs = package / "inputs" / "recalc"

    def read(file):
        return pd.read_csv(file, float_precision="round_trip")

    checks = []

    def compare(title, keys, calculated, reference, name):
        x = calculated.set_index(keys)[name].sort_index()
        y = reference.set_index(keys)[name].sort_index()
        check(
            x.index.is_unique and y.index.is_unique and x.index.equals(y.index), "Row mismatch: " + title
        )
        err = np.abs(x.to_numpy() - y.to_numpy()).max()
        check(err < 1e-10, "Value mismatch: " + title)
        checks.append((title, len(x), float(err)))

    calls = qc.groupby("dataset")[list(MARKERS) + ["Malignant"]].sum().reset_index()
    for label in list(MARKERS) + ["Malignant"]:
        compare("Cells: " + label, ["dataset"], calls, read(refs / "idh_scrna_qc.csv"), label)
    compare(
        "Fig. 4A",
        ["group", "tumour"],
        allrates.loc[allrates.gene == "MAOB"],
        read(panels / "Figure4A.csv").rename(columns={"pct_MAOB_positive": "pct_detected"}),
        "pct_detected",
    )
    compare(
        "Fig. 4B",
        ["group", "tumour", "astrocytic_tertile"],
        primary.loc[(primary.gene == "MAOB") & primary.included],
        read(panels / "Figure4B.csv").rename(columns={"pct_MAOB_positive": "pct_detected"}),
        "pct_detected",
    )
    compare(
        "Intermediate Fig. S3C controls",
        ["group", "tumour", "gene"],
        allrates.loc[allrates.gene != "RBP1"],
        read(panels / "FigureS3C.csv"),
        "pct_detected",
    )
    controls = read(refs / "idh_scrna_controls.csv").set_index("gene")
    study = read(refs / "idh_scrna_stats.csv").set_index("analysis")
    testrows = []
    for row in stats.itertuples(index=False):
        if row.analysis.startswith("High tertile, 9"):
            continue
        if row.analysis.startswith("High tertile, 10"):
            ref = study.loc["top astrocytic-score tertile only"]
        elif row.comparator == "IDHmut-non-codel":
            ref = study.loc["wt vs astrocytoma only"]
        elif row.comparator == "IDHmut-codel":
            ref = study.loc["wt vs oligodendroglioma only"]
        else:
            ref = controls.loc[row.gene]
        check((row.n_wt, row.n_mut) == (ref.n_wt, ref.n_mut), "Group sizes")
        check(
            np.allclose(
                [row.median_wt_pct, row.median_mut_pct],
                [ref.median_wt, ref.median_mut],
                rtol=0,
                atol=1e-10,
            ),
            "Medians",
        )
        check(np.isclose(row.p_two_sided, ref.P, atol=1e-15, rtol=1e-10), "Rank-sum P")
        if pd.notna(row.p_holm):
            check(np.isclose(row.p_holm, ref.P_holm, atol=1e-15, rtol=1e-10), "Holm P")
        # R wilcox.test reports an approximate zero of the rank statistic.
        # With no unique median the zero may differ from the arithmetic midpoint.
        outside = max(
            0.0, row.median_interval_lower - ref.estimate, ref.estimate - row.median_interval_upper
        )
        ci_err = max(abs(row.ci_low_pp - ref.CI_low), abs(row.ci_high_pp - ref.CI_high))
        check(max(outside, ci_err) < 0.0002, "Rank interval mismatch")
        testrows.append(
            (row.analysis, row.gene, row.comparator, abs(row.p_two_sided - ref.P), outside, ci_err)
        )
    pd.DataFrame(checks, columns=["comparison", "matched_rows", "max_absolute_error"]).to_csv(
        out / "smartseq_panel_checks.csv", index=False
    )
    pd.DataFrame(
        testrows,
        columns=[
            "analysis",
            "gene",
            "comparator",
            "abs_p_error",
            "hl_distance_from_median_interval_pp",
            "max_abs_ci_error_pp",
        ],
    ).to_csv(out / "smartseq_test_checks.csv", index=False)
    print("Matched counts and every plotted value:", checks)
    print("Verified reference medians, sample sizes and tests:", len(testrows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package", type=Path, default=Path("."), help="Analysis directory")
    parser.add_argument("--cache", type=Path, default=Path("../geo_cache"))
    parser.add_argument("--out", type=Path, default=Path("../geo_audit"))
    parser.add_argument("--offline", action="store_true")
    parser.add_argument(
        "--compute-only", action="store_true", help="Skip all comparisons with the supplied results"
    )
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    files = geo_files(args.cache, args.offline, out)
    qc, allrates, primary, alt = reconstruct(files, out)
    stats = compute(allrates, primary, alt, out)
    if not args.compute_only:
        audit(qc, allrates, primary, stats, args.package, out)
    print(stats.drop(columns=["median_interval_lower", "median_interval_upper"]).to_string(index=False))
    print("Sampling unit: tumour.")


if __name__ == "__main__":
    main()
