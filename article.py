"""Assemble the article plots and paired donor estimates from completed study outputs."""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd

CODE = Path(__file__).resolve().parent / "code" / "article"
sys.path.insert(0, str(CODE / "fig23"))
from paired import extract

ASSAYS = {"Smart-seq2":"Smart-seq2", "cell":"Atlas whole cells", "nucleus":"Atlas nuclei"}
MEASURES = ["n_wt","n_mut","median_wt","median_mut","HL_shift_pp","CI_low_pp","CI_high_pp"]
ORIGINAL = ["n_a","n_b","value_a","value_b","estimate","ci_low","ci_high"]
S3D = ["n_wt","n_mut","median_wt_pct","median_mut_pct","hl_pp","ci_low_pp","ci_high_pp"]


def estimates(rows, fields, label):
    if len(rows) != 1:
        raise ValueError(f"{label}: expected one record, found {len(rows)}")
    vals = rows[fields].iloc[0].to_numpy(dtype=float)
    if not np.isfinite(vals).all() or not vals[5] <= vals[4] <= vals[6]:
        raise ValueError(f"Invalid shift or interval for {label}")
    return [int(vals[0]), int(vals[1]), *vals[2:]]


def tables(root, workbook):
    """Prefer the numerical pipeline exports. Accept the reader-facing tables as a fallback."""
    path = root/"tables"/"TableS2.csv"
    s3d = root/"source_data"/"csv"/"FigureS3D.csv"
    if workbook or not path.exists():
        book = workbook or root/"final"/"tables.xlsx"
        tests = pd.read_excel(book, sheet_name="Table S2")
    else:
        tests = pd.read_csv(path)
    if workbook or not s3d.exists():
        atlas = pd.read_excel(workbook or root/"final"/"tables.xlsx", sheet_name="Table S2b")
    else:
        atlas = pd.read_csv(s3d)
    if "Analysis or figure" in tests:
        tests = tests.rename(columns=dict(zip(tests.columns[:18], [
            "source","cohort","analysis","estimate_type","variable","subset","group_a","group_b",
            *ORIGINAL,"p","p_holm","note"])))
        normalise(tests)
    if "Assay" in atlas:
        atlas = atlas.rename(columns=dict(zip(atlas.columns[:14], [
            "modality","family","analysis","gene","comparator","n_wt","n_mut","cells_wt","cells_mut",
            *S3D[2:]])))
        atlas["modality"] = atlas.modality.replace({"Atlas cells":"cell","Atlas whole cells":"cell",
                                                   "Atlas nuclei":"nucleus"})
        atlas["analysis"] = atlas.analysis.replace({"Upper tertile, 9 genes":"high_ac9",
                                                   "Upper tertile, 10 genes":"high_ac10"})
    return tests, atlas


def normalise(t):
    """Recover the analytical keys used by the plotting code, leaving all estimates unchanged."""
    groups = {"IDH-wildtype":"IDHwt", "IDH-mutant, 1p/19q non-codeleted":"IDHmut-non-codel",
              "IDH-mutant, 1p/19q codeleted":"IDHmut-codel"}
    for c in ["group_a","group_b"]:
        t[c] = t[c].replace(groups)
    for i,r in t.iterrows():
        if r.subset == "IDH and 1p/19q subtype" and str(r.variable).startswith("MAOB expression"):
            t.loc[i,["variable","subset"]] = ["MAOB","IDH / 1p19q groups"]
        elif r.variable == "MAOB gene-level methylation" and r.subset == "Male":
            t.loc[i,["variable","subset"]] = ["MAOB_meth","male"]
        elif r.source == "Smart-seq2 detection" and str(r.variable).startswith("MAOB-positive"):
            key = {"Astrocytoma comparator":"wt vs astrocytoma only",
                   "Oligodendroglioma comparator":"wt vs oligodendroglioma only",
                   "Upper tertile of the astrocytic score":"top astrocytic-score tertile only"}
            if r.subset in key:
                t.at[i,"analysis"] = key[r.subset]
        elif r.source in ("Fig. 3e","Fig. S6c"):
            t.loc[i,["source","variable"]] = ["Figure 3E",r.subset]
        elif r.source in ("Fig. 4d","Fig. S5c"):
            t.loc[i,["source","variable"]] = ["Figure 4D",f"{r.subset}, IDH-wt vs {r.group_b}"]
        elif r.source == "Atlas donor comparisons":
            t.at[i,"variable"] = {"Upper tertile of the ten-gene astrocytic score":"Upper tertile",
                                  "Malignant cells excluding ALPCs":"Excluding ALPC"}.get(r.variable,r.variable)
            t.at[i,"subset"] = {"Donors eligible for this comparison":"Eligible per definition",
                                "Donors eligible for both comparisons":"Eligible for both"}.get(r.subset,r.subset)


def summaries(t, a, counts, d):
    def atlas(assay, score, gene):
        return estimates(a[(a.modality == assay) & (a.analysis == score) & (a.gene == gene)],
                         S3D, (assay, score, gene))

    smart = estimates(t[t.analysis == "top astrocytic-score tertile only"], ORIGINAL, "Smart-seq2")
    upper = [[ASSAYS[k], *(smart if k == "Smart-seq2" else atlas(k,"high_ac10","MAOB"))] for k in ASSAYS]
    # Check sample sizes and medians directly against the per-tumour and per-donor inputs.
    s = pd.read_csv(d/"Fig2a_tertiles.csv")
    s = s[s.astrocytic_tertile == "High"].copy()
    s["idh"] = s.group.str.split("-").str[0]
    h = pd.read_csv(counts)
    h = h[(h.stratum == "high_ac10") & (h.n >= 20)].copy()
    h["pct_MAOB_positive"] = 100*h.MAOB_positive/h.n
    for k, row in zip(ASSAYS, upper):
        subset = s if k == "Smart-seq2" else h[h.modality == k]
        rates = [subset.loc[subset.idh == group,"pct_MAOB_positive"] for group in ("IDHwt","IDHmut")]
        np.testing.assert_allclose([len(x) for x in rates]+[x.median() for x in rates], row[1:5])
    nine = [[ASSAYS[k],gene,*atlas(k,"high_ac9",gene)] for k in ASSAYS for gene in ("MAOB","GFAP")]
    alpc = []
    for label, var, group in [
        ("Upper tertile","Upper tertile","Eligible per definition"),
        ("Upper tertile, shared donors","Upper tertile","Eligible for both"),
        ("ALPCs, shared donors","ALPC","Eligible for both"),
        ("All cells except ALPCs","Excluding ALPC","All donors")]:
        record = t[(t.variable == var) & (t.subset == group)]
        alpc.append([label,"MAOB",*estimates(record, ORIGINAL, label)])
    np.testing.assert_allclose(alpc[0][2:],upper[1][1:])
    for name, rows, prefix in [("Fig2c_high",upper,["assay"]),
                                ("Fig3a_nine_genes",nine,["Subset","Gene"]),
                                ("Fig3b_ALPC",alpc,["Subset","Gene"])]:
        pd.DataFrame(rows,columns=prefix+MEASURES).to_csv(d/f"{name}.csv",index=False)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--analysis", type=Path, required=True, help="Completed run.py directory")
    cli.add_argument("--inputs", type=Path, help="Prepared inputs, defaults to ANALYSIS/inputs")
    cli.add_argument("--out", type=Path, required=True, help="New directory outside the code repository")
    cli.add_argument("--workbook", type=Path, help="Optional workbook with Tables S2 and S2b")
    cli.add_argument("--matched", type=Path, help="Full matching results/main.csv including unmatched and matched donor means")
    args = cli.parse_args()
    root = args.analysis.resolve()
    source = root/"source_data"/"csv"
    counts = (args.inputs or root/"inputs")/"Zaman"/"zaman_donor_counts.csv"
    out = args.out.resolve()
    if out.is_relative_to(Path(__file__).resolve().parent):
        cli.error("Choose a private output directory outside the repository.")
    if out.exists():
        cli.error("Choose a new output directory.")
    t, a = tables(root, args.workbook)
    donors = extract(counts)
    out.mkdir(parents=True)
    for folder, panels in [("fig1","1C 1D 1E 2A 2C 2D"), ("fig23","4E S6A 5E"),
                           ("suppfigs","3A 3B 3E 3F 4A 4C 4D 4E 5A 5B 5C 5D 5E S6A S6B")]:
        d = out/folder/"data"
        d.mkdir(parents=True)
        for script in (CODE/folder).glob("*.py"):
            shutil.copyfile(script, d.parent/script.name)
        for panel in panels.split():
            name = f"Figure{panel}.csv"
            shutil.copyfile(source/name,d/name)
    d = out/"fig23"/"data"
    for panel, name in [("4B","Fig2a_tertiles"),("3D","Fig3c_purity"),("3C","Fig3d_protein")]:
        shutil.copyfile(source/f"Figure{panel}.csv",d/f"{name}.csv")
    donors.to_csv(d/"Fig2b_counts.csv", index=False)
    summaries(t,a,counts,d)
    # Original panel filenames are stable export keys. Matched differences are separate from HL shifts.
    shutil.copyfile(counts,d/"atlas.csv")
    f = args.matched if args.matched else root/"matching"/"results"/"main.csv"
    if not f.is_file():
        raise FileNotFoundError("Run matching/run.py first and pass --matched /path/to/results/main.csv")
    matches = pd.read_csv(f, float_precision="round_trip")
    if not {"raw_wt_mean_pct","raw_mut_mean_pct","analysis"}.issubset(matches):
        raise ValueError("The full matching results/main.csv is required to plot both group means.")
    shutil.copyfile(f,d/"main.csv")
    if "analysis" in matches:
        matches = matches[matches.analysis == "upper"]
    cols = ["modality","wt_donors_retained","mut_donors_retained","wt_pct","mut_pct","diff_pp","ci_low","ci_high"]
    matches = matches[cols].set_index("modality", verify_integrity=True).loc[["cell","nucleus"]]
    np.testing.assert_allclose(matches.wt_pct - matches.mut_pct, matches.diff_pp)
    np.testing.assert_array_equal(matches.iloc[:,:2].to_numpy(), [[19,16],[11,7]])
    if not ((matches.ci_low<=matches.diff_pp) & (matches.diff_pp<=matches.ci_high)).all():
        raise ValueError("Invalid matched interval")
    matches.to_csv(d/"Fig3a_matched.csv")
    t.to_csv(out/"suppfigs"/"data"/"TableS2.csv",index=False)
    for folder, script in [("fig1","fig1.py"),("fig23","fig23.py"),("fig23","fig4.py"),("suppfigs","build.py")]:
        subprocess.run([sys.executable,"-B",script],cwd=out/folder,check=True)
    # S3 includes post hoc diagnostic displays and detailed estimates. Use the same
    # unformatted export keys for both the workbook and CSV routes.
    sub = out/"suppfigs"
    subprocess.run([sys.executable,"-B",str(sub/"fig_s3.py"),"--atlas",str(counts.resolve()),
                    "--tertiles",str(source/"Figure4B.csv"),"--s3d",str(source/"FigureS3D.csv"),
                    "--tests",str(root/"tables"/"TableS2.csv"),"--output",str(sub/"FigS3.pdf")],check=True)
    x = pd.read_csv(out/"fig23"/"paired_results.csv")
    rows = []
    for status in ("IDHwt","IDHmut"):
        z = x[(x.idh == status) & x.eligible]
        for measure,delta in [("detection_pct","change_pp"),("MAOB_per_million_UMI","change_per_million")]:
            rows.append([status,measure,len(z),(z[delta]>0).sum(),(z[delta]==0).sum(),(z[delta]<0).sum(),
                         z["other_"+measure].median(),z["upper_"+measure].median(),z[delta].median()])
    pd.DataFrame(rows,columns=["idh","measure","donors","higher","equal","lower","median_other",
                              "median_upper","median_paired_difference"]).to_csv(out/"fig23"/"paired_summary.csv",index=False)
    print(f"Article figures and donor summaries are in {out}")


if __name__ == "__main__":
    main()
