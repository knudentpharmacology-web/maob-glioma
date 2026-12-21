"""Visium spot counts, RNA chromosome scores and patient-level contrasts."""

import argparse, gzip, io, json, re, tarfile, pathlib
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import rankdata, mannwhitneyu, wilcoxon

MIN_UMI, N_TOP, WIN, CAP, SEED = 500, 6000, 100, 3.0, 20261218
AC_GENES = ["GFAP", "AQP4", "SLC1A3", "SLC1A2", "ALDOC", "CLU", "APOE", "SPARCL1", "GJA1", "ATP1A2"]
EXTRA_SETS = {
    "Astro_markers": AC_GENES,
    "Neuron": ["SNAP25", "SYT1", "RBFOX3", "SYN1", "GABRA1", "SLC17A7", "GAD1", "GAD2", "NRGN"],
    "Oligodendrocyte": ["MBP", "TF", "PLP1", "MAG", "MOG", "CLDN11"],
    "Macrophage": ["CD14", "AIF1", "FCER1G", "FCGR3A", "TYROBP", "CSF1R"],
}
KIND = re.compile(
    r"_(filtered_)?(matrix\.mtx|barcodes\.tsv|features\.tsv)\.gz$|_tissue_positions(_list)?\.csv\.gz$|_scalefactors_json\.json\.gz$"
)


def read_mtx(fh):
    line = fh.readline()
    while line.startswith("%"):
        line = fh.readline()
    nr, nc, nnz = map(int, line.split())
    df = pd.read_csv(
        fh,
        sep=r"\s+",
        header=None,
        names=["r", "c", "v"],
        dtype={"r": np.int64, "c": np.int64, "v": np.float64},
    )
    assert len(df) == nnz and df.r.between(1, nr).all() and df.c.between(1, nc).all()
    assert np.allclose(df.v, np.round(df.v)) and (df.v >= 0).all()
    m = sp.coo_matrix((df.v.astype(np.int32), (df.c - 1, df.r - 1)), shape=(nc, nr)).tocsr()
    m.sum_duplicates()
    return m


def read_sections(tars, gsms):
    """counts (spots x genes, in-tissue), spot table and scale factors per GSM, read from the tars"""
    found, features = {}, None
    for path in tars:
        with tarfile.open(path) as tf:
            members = {m.name: m for m in tf.getmembers() if m.isfile()}
            for gsm in gsms:
                names = [n for n in members if n.startswith(gsm + "_") and KIND.search(n)]
                if not names:
                    continue

                def pick(kind):
                    pref = [n for n in names if "_filtered_" in n and kind in n]
                    plain = [n for n in names if "_filtered_" not in n and kind in n]
                    hit = pref or plain
                    assert len(hit) == 1, (gsm, kind, names)
                    return gzip.open(tf.extractfile(members[hit[0]]), "rt")

                bc = pd.read_csv(pick("barcodes"), header=None)[0].astype(str).values
                ft = pd.read_csv(pick("features"), sep="\t", header=None).iloc[:, :2]
                ft.columns = ["gene_id", "symbol"]
                m = read_mtx(pick("matrix.mtx"))
                assert m.shape == (len(bc), len(ft))
                if features is None:
                    features = ft
                assert (ft.gene_id.values == features.gene_id.values).all()
                txt = pick("tissue_positions").read()
                pos = pd.read_csv(io.StringIO(txt), header=None)
                if not str(pos.iloc[0, 1]).strip().lstrip("-").isdigit():
                    pos = pd.read_csv(io.StringIO(txt))
                pos = pos.iloc[:, :6]
                pos.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
                pos = pos.set_index("barcode").reindex(bc)
                keep = pos.in_tissue.fillna(0).astype(int).values == 1
                m, pos = m[keep], pos[keep]
                tot = np.asarray(m.sum(1)).ravel()
                ok = tot >= MIN_UMI
                sf = json.loads(pick("scalefactors").read())
                found[gsm] = (m[ok].astype(np.float64), pos[ok].assign(total=tot[ok]), sf)
    missing = [g for g in gsms if g not in found]
    assert not missing, f"sections not found in the tars: {missing}"
    return found, features


def logE(m):
    tot = np.asarray(m.sum(1)).ravel()
    cp = (sp.diags(1e5 / tot) @ m).tocsr()
    mean_cp = np.asarray(cp.mean(0)).ravel()
    cp.data = np.log2(cp.data + 1)
    return cp, mean_cp


def pspear(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    Z = np.column_stack([np.ones_like(rz), rz])
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return np.corrcoef(ex, ey)[0, 1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tar", action="append", required=True)
    ap.add_argument("--sections", required=True)
    ap.add_argument("--genes", required=True)
    ap.add_argument("--modules", required=True)
    ap.add_argument("--out", default="spatial_out")
    a = ap.parse_args()
    out = pathlib.Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(a.sections)[
        ["gsm", "group", "patient", "grade", "region", "sample", "section_grade", "series"]
    ]
    assert len(meta) == 31 and meta.patient.nunique() == 20 and meta.gsm.is_unique
    assert not (meta.groupby("patient").grade.nunique() > 1).any()
    assert meta.groupby("group").patient.nunique().to_dict() == {"GBM": 5, "IDH-A": 10, "IDH-O": 5}
    data, feat = read_sections(a.tar, list(meta.gsm))
    G = len(feat)
    sym2idx = pd.Series(np.arange(G), index=feat.symbol.values)
    sym2idx = sym2idx[~sym2idx.index.duplicated()]

    # gene positions and arms
    gp = pd.read_csv(a.genes, sep="\t", dtype=str)
    gp = gp[gp.chromosome_name.isin([str(i) for i in range(1, 23)]) & gp.band.notna()]
    gp = gp[gp.band.str[0].isin(["p", "q"])].drop_duplicates("ensembl_gene_id")
    gp = gp.assign(
        chr=gp.chromosome_name.astype(int),
        start=gp.start_position.astype(int),
        arm=gp.chromosome_name + gp.band.str[0],
    )
    pos = feat.assign(idx=np.arange(G)).merge(
        gp[["ensembl_gene_id", "chr", "start", "arm"]], left_on="gene_id", right_on="ensembl_gene_id"
    )

    # pooled per-gene means, each section weighted equally
    mean_cp, mean_E = np.zeros(G), np.zeros(G)
    for gsm in meta.gsm:
        E, mc = logE(data[gsm][0])
        mean_cp += mc / len(meta)
        mean_E += np.asarray(E.mean(0)).ravel() / len(meta)
    top = pos.assign(mcp=mean_cp[pos.idx.values]).sort_values("mcp", ascending=False).head(N_TOP)
    top = top.sort_values(["chr", "start"]).reset_index(drop=True)
    tidx, tchr, tarm = top.idx.values, top.chr.values, top.arm.values
    base_top = mean_E[tidx]
    lo, hi = np.empty(len(top), int), np.empty(len(top), int)
    for c in np.unique(tchr):
        ii = np.where(tchr == c)[0]
        k = np.arange(len(ii))
        lo[ii] = ii[0] + np.maximum(0, k - WIN // 2)
        hi[ii] = ii[0] + np.minimum(len(ii), k + WIN - WIN // 2)
    arms = [f"{c}{s}" for c in range(1, 23) for s in "pq" if (tarm == f"{c}{s}").sum() >= 20]

    # gene sets and expression-matched controls
    mods = pd.read_csv(a.modules)
    sets = {m: list(g) for m, g in mods.groupby("module").gene}
    sets.update(EXTRA_SETS)
    sets = {k: [g for g in v if g != "MAOB" and g in sym2idx.index] for k, v in sets.items()}
    rng = np.random.default_rng(SEED)
    expr = np.where(mean_E > 0)[0]
    bins = pd.qcut(pd.Series(mean_E[expr]).rank(method="first"), 30, labels=False).values
    bin_of = dict(zip(expr, bins))
    ctrl = {}
    for k, v in sets.items():
        gi = sym2idx[v].values
        ctrl[k] = np.concatenate(
            [
                rng.choice(
                    expr[
                        (bins == bin_of.get(g, -1)) & ~np.isin(expr, gi) & (expr != int(sym2idx["MAOB"]))
                    ],
                    100,
                    replace=False,
                )
                for g in gi
            ]
        )

    heat_rng = np.random.default_rng(SEED)
    heat_rows, heat_meta = [], []
    ref_sum = np.zeros(len(tidx), dtype=float)
    ref_n = 0
    top[["gene_id", "symbol", "chr", "start", "arm"]].to_csv(out / "heatmap_genes.csv", index=False)
    # per spot: copy number, scores, MAOB
    gmaob, gmaoa, ggfap = (int(sym2idx[g]) for g in ["MAOB", "MAOA", "GFAP"])
    gac = sym2idx[AC_GENES].values
    rows = []
    for _, r in meta.iterrows():
        m, s, sf = data[r.gsm]
        E, _ = logE(m)
        rel = np.clip(E[:, tidx].toarray() - base_top, -CAP, CAP)
        cs = np.concatenate([np.zeros((rel.shape[0], 1)), np.cumsum(rel, axis=1)], axis=1)
        sm = (cs[:, hi] - cs[:, lo]) / (hi - lo)
        sm -= np.median(sm, axis=1, keepdims=True)
        d = pd.DataFrame(
            {
                "gsm": r.gsm,
                "barcode": s.index,
                "pxl_row": s.pxl_row.values,
                "pxl_col": s.pxl_col.values,
                "total": s.total.values,
            }
        )
        for arm in arms:
            d["arm_" + arm] = sm[:, tarm == arm].mean(1)
        d["s710"] = sm[:, tchr == 7].mean(1) - sm[:, tchr == 10].mean(1)
        d["s1p19q"] = (d["arm_1p"] + d["arm_19q"]) / 2
        for k, v in sets.items():
            gi = sym2idx[v].values
            d["sc_" + k.replace("/", "")] = (E[:, gi].toarray() - mean_E[gi]).mean(1) - (
                E[:, ctrl[k]].toarray() - mean_E[ctrl[k]]
            ).mean(1)
        for nm, gi in [("MAOB", gmaob), ("MAOA", gmaoa), ("GFAP", ggfap)]:
            d[nm + "_n"] = np.asarray(m[:, gi].todense()).ravel()
            d[nm + "_E"] = np.asarray(E[:, gi].todense()).ravel()
        d["astro_n"] = np.asarray(m[:, gac].sum(1)).ravel()
        # One deterministic random sample per section. Store complete profiles
        # only for the display rows. Retain high precision for event calling.
        choice = heat_rng.choice(len(d), 40, replace=False)
        heat_rows.append(sm[choice].astype(np.float32))
        heat_meta.append(d[["gsm", "barcode"]].iloc[choice])
        if r.group != "IDH-A":
            np.save(out / (r.gsm + ".tmp.npy"), sm)
        rows.append(d)
        print(r.gsm, r.patient, len(d), flush=True)
    S = pd.concat(rows, ignore_index=True).merge(meta, on="gsm")

    # Quantile thresholds for relative evidence of each event
    idhm = S.group.isin(["IDH-A", "IDH-O"])
    n710 = S.loc[idhm, "s710"]
    n1p19q = S.loc[S.group.isin(["IDH-A", "GBM"]), "s1p19q"]
    t710_hi, t710_lo = n710.quantile(0.99), n710.quantile(0.90)
    t1p_lo, t1p_hi = n1p19q.quantile(0.01), n1p19q.quantile(0.10)
    cls = pd.Series("", index=S.index)
    g = S.group.eq("GBM")
    o = S.group.eq("IDH-O")
    cls[g] = np.where(
        S.s710[g] > t710_hi, "malignant", np.where(S.s710[g] < t710_lo, "non-malignant", "mixed")
    )
    cls[o] = np.where(
        S.s1p19q[o] < t1p_lo, "malignant", np.where(S.s1p19q[o] > t1p_hi, "non-malignant", "mixed")
    )
    S["cls_event"] = cls
    pd.DataFrame(
        [["GBM", t710_hi, t710_lo], ["IDH-O", t1p_lo, t1p_hi]],
        columns=["group", "high_evidence_boundary", "low_evidence_boundary"],
    ).to_csv(out / "thresholds.csv", index=False)
    print(f"thresholds: chr7-chr10 {t710_hi:.3f} / {t710_lo:.3f}; 1p/19q {t1p_lo:.3f} / {t1p_hi:.3f}")

    # For display only, recenter each gene column on low-evidence spots.
    for g, d in S[S.group.ne("IDH-A")].groupby("gsm", sort=False):
        fname = out / (g + ".tmp.npy")
        mat = np.load(fname, mmap_mode="r")
        pick = d.cls_event.eq("non-malignant").to_numpy()
        ref_sum += mat[pick].sum(axis=0)
        ref_n += int(pick.sum())
        del mat
        fname.unlink()
    heat = np.vstack(heat_rows)
    assert ref_n > 0
    heat -= ref_sum / ref_n
    np.savez_compressed(out / "heatmap.npz", profiles=heat)
    pd.concat(heat_meta, ignore_index=True).to_csv(out / "heatmap_rows.csv", index=False)
    print("Low-evidence profiles for display normalisation:", ref_n)
    print("MAOB in control draws (must be zero):", {k: int((v == gmaob).sum()) for k, v in ctrl.items()})
    # exploratory section-specific events in astrocytomas
    ref = S.cls_event.eq("non-malignant").values
    A = S[["arm_" + x for x in arms]].values
    mu, sd = A[ref].mean(0), A[ref].std(0, ddof=1)
    Z = (A - mu) / sd
    S["cls_astro"] = ""
    ev = []
    for gsm, idx in S[S.group.eq("IDH-A")].groupby("gsm").groups.items():
        ii = S.index.get_indexer(idx)
        z = Z[ii]
        sign = np.where((z > 2).mean(0) >= 0.3, 1, np.where((z < -2).mean(0) >= 0.3, -1, 0))
        if not sign.any():
            continue
        comp = (z[:, sign != 0] * sign[sign != 0]).mean(1)
        cr = (Z[ref][:, sign != 0] * sign[sign != 0]).mean(1)
        lab = np.where(
            comp > np.quantile(cr, 0.99),
            "event+",
            np.where(comp < np.quantile(cr, 0.90), "event-", "mixed"),
        )
        S.loc[idx, "cls_astro"] = lab
        for L in ["event+", "event-"]:
            dd = S.loc[idx][lab == L]
            ev.append(
                dict(
                    gsm=gsm,
                    patient=dd.patient.iloc[0] if len(dd) else "",
                    set=L,
                    spots=len(dd),
                    events=" ".join(("+" if sg > 0 else "-") + x for x, sg in zip(arms, sign) if sg),
                    MAOB_cp100k=1e5 * dd.MAOB_n.sum() / dd.total.sum() if len(dd) else np.nan,
                )
            )
    pd.DataFrame(ev).to_csv(out / "idha_events.csv", index=False)
    S.to_csv(
        out / "spots.csv.gz", index=False, compression={"method": "gzip", "mtime": 0, "compresslevel": 4}
    )

    # per patient pseudobulk
    S["set"] = np.where(S.group.eq("IDH-A"), "all spots", S.cls_event)

    def summ(d):
        return pd.Series(
            {
                "spots": len(d),
                "MAOB_cp100k": 1e5 * d.MAOB_n.sum() / d.total.sum(),
                "MAOB_per_1k_astro": 1e3 * d.MAOB_n.sum() / max(d.astro_n.sum(), 1),
                "GFAP_cp100k": 1e5 * d.GFAP_n.sum() / d.total.sum(),
                "median_umi": d.total.median(),
            }
        )

    P = (
        S.groupby(["group", "patient", "set"])[["MAOB_n", "total", "astro_n", "GFAP_n"]]
        .apply(summ)
        .reset_index()
    )
    P["grade"] = P.patient.map(meta.groupby("patient").grade.max())
    P.to_csv(out / "patients.csv", index=False)
    tests = []
    for metric in ["MAOB_cp100k", "MAOB_per_1k_astro"]:
        gb = P[P.group == "GBM"].pivot(index="patient", columns="set", values=metric)
        ref_v = gb["malignant"]
        for name, sel in [
            ("IDH-A grade 2-3, all spots", (P.group == "IDH-A") & P.grade.isin([2, 3])),
            ("IDH-A grade 4, all spots", (P.group == "IDH-A") & P.grade.eq(4)),
            ("IDH-O malignant", (P.group == "IDH-O") & (P.set == "malignant")),
        ]:
            v = P[sel][metric]
            tests.append(
                dict(
                    metric=metric,
                    comparison=f"GBM malignant vs {name}",
                    test="Wilcoxon rank-sum, exact",
                    n_a=len(ref_v),
                    n_b=len(v),
                    median_a=ref_v.median(),
                    median_b=v.median(),
                    p_exact=mannwhitneyu(ref_v, v, alternative="two-sided", method="exact").pvalue,
                )
            )
        tests.append(
            dict(
                metric=metric,
                comparison="GBM malignant vs GBM non-malignant",
                test="Wilcoxon signed-rank, paired by patient, exact",
                n_a=len(gb),
                n_b=len(gb),
                median_a=ref_v.median(),
                median_b=gb["non-malignant"].median(),
                p_exact=wilcoxon(
                    ref_v, gb["non-malignant"], alternative="two-sided", method="exact"
                ).pvalue,
            )
        )
    pd.DataFrame(tests).to_csv(out / "tests.csv", index=False)

    # within-section correlations in tumour spots
    feats = {
        "AC": "sc_AC",
        "MES1": "sc_MES1",
        "MES2": "sc_MES2",
        "OPC": "sc_OPC",
        "NPC1": "sc_NPC1",
        "NPC2": "sc_NPC2",
        "Astro markers": "sc_Astro_markers",
        "Neuron": "sc_Neuron",
        "Oligodendrocyte": "sc_Oligodendrocyte",
        "Macrophage": "sc_Macrophage",
    }
    rr = []
    for gsm, d in S.groupby("gsm"):
        grp = d.group.iloc[0]
        sub = d[d.cls_event.eq("malignant")] if grp in ("GBM", "IDH-O") else d
        if len(sub) < 200:
            continue
        cols = dict(feats)
        if grp != "IDH-A":
            cols = {"purity": None, **cols}
        for k, c in cols.items():
            v = (sub.s710 if grp == "GBM" else -sub.s1p19q) if k == "purity" else sub[c]
            rr.append(
                dict(
                    gsm=gsm,
                    group=grp,
                    patient=d.patient.iloc[0],
                    spots=len(sub),
                    feature=k,
                    rho=pspear(sub.MAOB_E, v, np.log(sub.total)),
                )
            )
    pd.DataFrame(rr).to_csv(out / "within_section_rho.csv", index=False)
    print("done:", out)


if __name__ == "__main__":
    main()
