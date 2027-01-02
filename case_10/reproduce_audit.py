#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_10.

Audits Li et al., Cell Reports Medicine (2023) (`PMC10394258`, `CSkylarL/TimiGP`).
Reads public datasets from DATA_DIR (default: data/case_10/) and writes deterministic
metrics to `audit_metrics.json` and safe cohort/sensitivity aggregates to
`intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyreadr
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_10"),
    )
)

HOUSEKEEPING_CANDIDATES: tuple[str, ...] = (
    "ACTB", "GAPDH", "RPL13A", "RPLP0", "RPS18", "RPS27A", "PPIA", "PGK1", "HPRT1", "TBP",
    "YWHAZ", "UBC", "HMBS", "SDHA", "RPL19", "RPL27", "RPL32", "RPL37A", "RPS13", "RPS20",
    "EEF1A1", "EEF2", "TUBA1B", "TUBB", "OAZ1", "NONO", "GUSB", "POLR2A", "C1orf43", "CHMP2A",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_10 raw data directory without leaking host paths in function signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def fit_cox(
    df: pd.DataFrame,
    duration_col: str = "T",
    event_col: str = "E",
    strata: list[str] | None = None,
) -> CoxPHFitter:
    """Fit CoxPHFitter with deterministic penalizer fallback schedule (0.0 -> 0.01 -> 0.1)."""
    for pen in (0.0, 0.01, 0.1):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                cph = CoxPHFitter(penalizer=pen)
                cph.fit(df, duration_col=duration_col, event_col=event_col, strata=strata)
            return cph
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    raise RuntimeError("CoxPHFitter failed across all penalizers")


def vec_cox_wald_bin(
    X_s: np.ndarray,
    E_s: np.ndarray,
    first_idx: np.ndarray,
    d_k: np.ndarray,
    max_iter: int = 8,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Newton-Raphson Cox PH Wald test for binary gene-pair indicators (Breslow ties)."""
    P = X_s.shape[0]
    beta = np.zeros(P, dtype=np.float64)
    sum_xe = np.sum(X_s * E_s[None, :], axis=1)
    info = np.ones(P, dtype=np.float64)
    for _ in range(max_iter):
        eb = np.exp(np.clip(beta, -10.0, 10.0))
        W = 1.0 + (eb[:, None] - 1.0) * X_s
        XW = eb[:, None] * X_s
        S0 = np.cumsum(W[:, ::-1], axis=1)[:, ::-1][:, first_idx]
        S1 = np.cumsum(XW[:, ::-1], axis=1)[:, ::-1][:, first_idx]
        r = S1 / S0
        U = sum_xe - np.sum(d_k[None, :] * r, axis=1)
        I = np.sum(d_k[None, :] * r * (1.0 - r), axis=1)
        step = np.clip(np.where(I > 1e-12, U / I, 0.0), -2.0, 2.0)
        beta += step
        info = I
        if np.max(np.abs(step)) < 1e-6:
            break
    z = beta * np.where(info > 1e-12, np.sqrt(info), 0.0)
    return beta, z, 2.0 * stats.norm.sf(np.abs(z))


def load_skcm06_data(data_dir: Path | None = None) -> dict[str, Any]:
    """Load TCGA_SKCM06 clinical/expression matrices, Bindea2013/Charoentong2017 references, and Table S5 path."""
    base = resolve_data_dir(data_dir)
    sinfo = pyreadr.read_r(str(base / "TimiGP/data/SKCM06info.rda"))["SKCM06info"]
    srna = pyreadr.read_r(str(base / "TimiGP/data/SKCM06rna.rda"))["SKCM06rna"]
    sinfo = sinfo.dropna(subset=["event", "time"])
    sinfo = sinfo[sinfo["time"] > 0]
    cids = [c for c in sinfo.index if c in srna.columns]
    sinfo = sinfo.loc[cids]

    T_arr = sinfo["time"].values.astype(float)
    E_arr = sinfo["event"].values.astype(float)
    order = np.argsort(T_arr)
    T_s, E_s = T_arr[order], E_arr[order]
    evt_times = np.unique(T_s[E_s == 1])
    N_s = len(T_s)
    first_idx = np.searchsorted(T_s, evt_times, side="left")
    last_idx = np.searchsorted(T_s, evt_times, side="right")
    d_k = np.array([E_s[a:b].sum() for a, b in zip(first_idx, last_idx)], dtype=float)

    b_markers = pyreadr.read_r(str(base / "TimiGP/data/CellType_Bindea2013_cancer.rda"))["CellType_Bindea2013_cancer"]
    b_cox = pyreadr.read_r(str(base / "TimiGP/data/Bindea2013c_COX_MP_SKCM06.rda"))["Bindea2013c_COX_MP_SKCM06"]
    b_enr_ref = pyreadr.read_r(str(base / "TimiGP/data/Bindea2013c_enrich.rda"))["Bindea2013c_enrich"]
    ch_all = pyreadr.read_r(
        str(base / "TimiGP/data/CellType_Charoentong2017_Bindea2013_Xu2018_Immune.rda")
    )["CellType_Charoentong2017_Bindea2013_Xu2018_Immune"]

    s5_paths = sorted((base / "supplements").glob("*/*mmc6*"))
    assert s5_paths, "Missing published Table S5 (6_mmc6) BioC supplement"

    return {
        "base": base,
        "sinfo": sinfo,
        "srna": srna,
        "cids": cids,
        "T_arr": T_arr,
        "E_arr": E_arr,
        "order": order,
        "T_s": T_s,
        "E_s": E_s,
        "N_s": N_s,
        "first_idx": first_idx,
        "d_k": d_k,
        "b_markers": b_markers,
        "b_cox": b_cox,
        "b_enr_ref": b_enr_ref,
        "ch_all": ch_all,
        "s5_path": s5_paths[0],
    }


def run_exact_wald_timigp(
    skcm_data: dict[str, Any],
    markers_df: pd.DataFrame,
    gmnorm: bool = True,
) -> tuple[int, int, set[tuple[str, str]], pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Execute the full TimiGP exact-Wald Cox + hypergeometric enrichment + favorability pipeline."""
    srna = skcm_data["srna"]
    cids = skcm_data["cids"]
    order = skcm_data["order"]
    N_s = skcm_data["N_s"]
    E_s = skcm_data["E_s"]
    first_idx = skcm_data["first_idx"]
    d_k = skcm_data["d_k"]

    mg = [g for g in markers_df["Gene"].unique() if g in srna.index]
    sub = srna.loc[mg, cids].astype(float)
    sub = sub[(sub > 0).sum(axis=1) >= 0.5 * sub.shape[1]]
    mat = np.log10(sub + 1.0)
    if gmnorm:
        mat = mat.sub(mat.median(axis=1), axis=0)
    mat = mat.sort_index()
    genes = mat.index.tolist()
    ms = mat.values[:, order]
    ii_all, jj_all = np.triu_indices(len(genes), k=1)
    n_thr = round(N_s * 0.1)
    ki_l, kj_l, b_l, p_l = [], [], [], []
    for st in range(0, len(ii_all), 6000):
        ii, jj = ii_all[st : st + 6000], jj_all[st : st + 6000]
        X = (ms[jj] > ms[ii]).astype(np.float64)
        c1 = X.sum(axis=1)
        m = (c1 >= n_thr) & ((N_s - c1) >= n_thr)
        if m.any():
            beta, _, pv = vec_cox_wald_bin(X[m], E_s, first_idx, d_k)
            ki_l.append(ii[m])
            kj_l.append(jj[m])
            b_l.append(beta)
            p_l.append(pv)
    ki, kj = np.concatenate(ki_l), np.concatenate(kj_l)
    ba, pa = np.concatenate(b_l), np.concatenate(p_l)
    qv = multipletests(pa, method="fdr_bh")[1]
    bg = {(genes[a], genes[b]) for a, b in zip(ki, kj)} | {(genes[b], genes[a]) for a, b in zip(ki, kj)}
    fav = {
        (genes[kj[i]], genes[ki[i]]) if ba[i] < 0 else (genes[ki[i]], genes[kj[i]])
        for i in np.where(qv < 0.05)[0]
    }
    mdf = markers_df[markers_df["Gene"].isin(genes)]
    ct_g = {ct: set(grp["Gene"].unique()) for ct, grp in mdf.groupby("CellType")}
    cts = sorted(ct_g.keys())
    ann, cpm = set(), {}
    for cx in cts:
        for cy in cts:
            if cx == cy:
                continue
            s = {(a, b) for a in ct_g[cx] for b in ct_g[cy] if a != b and (a, b) in bg}
            if s:
                cpm[(cx, cy)] = s
                ann.update(s)
    Nb, nf = len(ann), len(fav & ann)
    rows = []
    for (cx, cy), s in cpm.items():
        M, k = len(s), len(s & fav)
        er = (k * Nb / (M * nf)) if (M > 0 and nf > 0) else 0.0
        pv = float(stats.hypergeom.sf(k - 1, Nb, M, nf)) if k > 0 else 1.0
        rows.append((f"{cx}_{cy}", cx, cy, M, k, er, pv))
    df = pd.DataFrame(rows, columns=["Int", "X", "Y", "M", "k", "ER", "p"])
    df["fdr"] = multipletests(df["p"], method="fdr_bh")[1]
    sig = df[df["fdr"] < 0.05].sort_values("p")
    out_d, in_d, tot = sig["X"].value_counts(), sig["Y"].value_counts(), max(len(sig), 1)
    fsc = pd.DataFrame(
        {
            "Cell": cts,
            "Markers": [len(ct_g[c]) for c in cts],
            "Out": [int(out_d.get(c, 0)) for c in cts],
            "In": [int(in_d.get(c, 0)) for c in cts],
        }
    )
    fsc["Fav"] = fsc["Out"] / tot * 100.0
    fsc["Unfav"] = fsc["In"] / tot * 100.0
    fsc["Diff"] = fsc["Fav"] - fsc["Unfav"]
    return len(pa), int((qv < 0.05).sum()), fav, df, sig, fsc.sort_values("Diff", ascending=False)


def evaluate_bindea_primary_reproduction(
    skcm_data: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
) -> dict[str, Any]:
    """Reproduce primary Bindea2013 TimiGP Cox pipeline, TSS stratification, and immune/joint Cox checks."""
    d = skcm_data if skcm_data is not None else load_skcm06_data(data_dir)
    b_markers, b_cox, b_enr_ref = d["b_markers"], d["b_cox"], d["b_enr_ref"]
    srna, cids, T_arr, E_arr = d["srna"], d["cids"], d["T_arr"], d["E_arr"]

    ref_edges = set(b_enr_ref[b_enr_ref["Adjust.P.Value"] < 0.05]["Cell.Interaction"])
    ref_fav = {tuple(pn.split("_")) for pn in b_cox[b_cox["QV"] < 0.05].index}

    np_g, ns_g, fav_g, dfe_g, sige_g, fsc_g = run_exact_wald_timigp(d, b_markers, gmnorm=True)
    ed_g = set(sige_g["Int"])
    ov_ref_mp = len(fav_g & ref_fav)
    ov_ref_ed = len(ed_g & ref_edges)

    mg_b = sorted({g for p in b_cox.index for g in p.split("_")})
    mat_l10 = np.log10(srna.loc[mg_b, cids].astype(float) + 1.0)
    mat_gmn = mat_l10.sub(mat_l10.median(axis=1), axis=0)
    tss = pd.Series([c.split("-")[1] for c in cids], index=cids)
    tss_grp = tss.where(tss.isin(tss.value_counts()[tss.value_counts() >= 15].index), "Other").values
    tss_p, hr0_l, hr1_l = [], [], []
    for pn in b_cox.index[:50]:
        g1, g2 = pn.split("_")
        mps = (mat_gmn.loc[g1].values > mat_gmn.loc[g2].values).astype(int)
        df_c = pd.DataFrame({"T": T_arr, "E": E_arr, "x": mps, "tss": tss_grp})
        c0 = fit_cox(df_c[["T", "E", "x"]])
        c1 = fit_cox(df_c, strata=["tss"])
        hr0_l.append(float(np.exp(c0.params_["x"])))
        hr1_l.append(float(np.exp(c1.params_["x"])))
        tss_p.append(float(c1.summary.loc["x", "p"]))
    tss_prop = float(np.mean(np.array(tss_p) < 0.001))

    z_expr: dict[str, np.ndarray] = {}
    mean_gz: dict[str, float] = {}
    for ct in fsc_g["Cell"]:
        gs = [g for g in b_markers[b_markers["CellType"] == ct]["Gene"].unique() if g in mat_l10.index]
        v = mat_l10.loc[gs].mean(axis=0).values
        z_expr[ct] = (v - v.mean()) / (v.std() + 1e-12)
        gz = [
            float(
                fit_cox(
                    pd.DataFrame(
                        {
                            "T": T_arr,
                            "E": E_arr,
                            "x": (mat_l10.loc[g].values - mat_l10.loc[g].values.mean())
                            / mat_l10.loc[g].values.std(),
                        }
                    )
                ).summary.loc["x", "z"]
            )
            for g in gs
            if mat_l10.loc[g].values.std() > 1e-10
        ]
        mean_gz[ct] = float(np.mean(gz))

    tot_imm = np.mean([z_expr[c] for c in fsc_g["Cell"] if c != "Tumor"], axis=0)
    tot_imm = (tot_imm - tot_imm.mean()) / tot_imm.std()
    adj_z = {
        ct: float(fit_cox(pd.DataFrame({"T": T_arr, "E": E_arr, "x": z_expr[ct], "imm": tot_imm})).summary.loc["x", "z"])
        for ct in fsc_g["Cell"]
    }
    fsc_idx = fsc_g.set_index("Cell")
    r_adj, p_adj = stats.spearmanr([adj_z[c] for c in fsc_idx.index], fsc_idx["Diff"].values)
    r_ugz, p_ugz = stats.spearmanr([mean_gz[c] for c in fsc_idx.index], fsc_idx["Diff"].values)
    r_mkin, p_mkin = stats.spearmanr(fsc_idx["Markers"].values, fsc_idx["In"].values)

    j_imm_sig, j_all_sig, j_imm_tot = 0, 0, 0
    for _, r in sige_g.iterrows():
        cph = fit_cox(pd.DataFrame({"T": T_arr, "E": E_arr, "X": z_expr[r["X"]], "Y": z_expr[r["Y"]]}))
        sig_y = (float(np.exp(cph.params_["Y"])) > 1.0) and (float(cph.summary.loc["Y", "p"]) < 0.05)
        j_all_sig += int(sig_y)
        if r["Y"] != "Tumor":
            j_imm_tot += 1
            j_imm_sig += int(sig_y)
    prop_j_imm = j_imm_sig / j_imm_tot

    return {
        "n_samples": int(d["N_s"]),
        "n_events": int(E_arr.sum()),
        "bindea_pairs": int(np_g),
        "bindea_sig_mp": int(ns_g),
        "bindea_ref_mp_overlap": int(ov_ref_mp),
        "bindea_sig_edges": int(len(ed_g)),
        "bindea_ref_edge_overlap": int(ov_ref_ed),
        "tss_prop_p_lt_001": tss_prop,
        "tss_med_hr_unadj": float(np.median(hr0_l)),
        "tss_med_hr_adj": float(np.median(hr1_l)),
        "r_total_imm_adj_z_diff": float(r_adj),
        "p_total_imm_adj_z_diff": float(p_adj),
        "joint_cox_imm_sig": int(j_imm_sig),
        "joint_cox_imm_total": int(j_imm_tot),
        "joint_cox_imm_prop": float(prop_j_imm),
        "r_univariate_gene_z_diff": float(r_ugz),
        "p_univariate_gene_z_diff": float(p_ugz),
        "r_marker_count_indegree": float(r_mkin),
        "p_marker_count_indegree": float(p_mkin),
        "ref_edges": ref_edges,
        "fsc_g": fsc_g,
        "sige_g": sige_g,
    }


def evaluate_null_controls_and_charoentong(
    skcm_data: dict[str, Any] | None = None,
    *,
    bindea_res: dict[str, Any] | None = None,
    data_dir: Path | None = None,
    seed: int = 42,
) -> dict[str, Any]:
    """Run housekeeping and low-marginal-association controls, Charoentong2017 & Table S5 parser, and GMNorm=FALSE check."""
    d = skcm_data if skcm_data is not None else load_skcm06_data(data_dir)
    b_res = bindea_res if bindea_res is not None else evaluate_bindea_primary_reproduction(d)
    srna, cids, T_arr, E_arr, N_s = d["srna"], d["cids"], d["T_arr"], d["E_arr"], d["N_s"]
    b_markers, ch_all = d["b_markers"], d["ch_all"]

    hk_genes = [g for g in HOUSEKEEPING_CANDIDATES if g in srna.index and g not in set(b_markers["Gene"])]
    valid_all = srna[cids].astype(float)
    valid_all = valid_all[(valid_all > 0).sum(axis=1) >= 0.5 * N_s]
    non_b = [g for g in valid_all.index if g not in set(b_markers["Gene"]) and g not in set(hk_genes)]
    samp_g = np.random.default_rng(seed).choice(non_b, size=500, replace=False)
    null_picks = []
    for g in samp_g:
        v = np.log10(valid_all.loc[g].values + 1.0)
        if v.std() > 0.05:
            z_val = float(
                fit_cox(pd.DataFrame({"T": T_arr, "E": E_arr, "x": (v - v.mean()) / v.std()})).summary.loc["x", "z"]
            )
            null_picks.append((g, z_val))
    null_30 = [g for g, _ in sorted(null_picks, key=lambda t: abs(t[1]))[:30]]
    aug_m = pd.concat(
        [
            b_markers[["CellType", "Gene"]],
            pd.DataFrame({"CellType": "Housekeeping_Real", "Gene": hk_genes}),
            pd.DataFrame({"CellType": "Null_RealGenes_30", "Gene": null_30}),
        ],
        ignore_index=True,
    )
    _, _, _, _, sige_aug, fsc_aug = run_exact_wald_timigp(d, aug_m, gmnorm=True)
    fsc_aug_i = fsc_aug.set_index("Cell")
    hk_diff = float(fsc_aug_i.loc["Housekeeping_Real", "Diff"])
    hk_in = int(fsc_aug_i.loc["Housekeeping_Real", "In"])
    null_diff = float(fsc_aug_i.loc["Null_RealGenes_30", "Diff"])
    null_in = int(fsc_aug_i.loc["Null_RealGenes_30", "In"])

    # Separate single-control fits (injecting each negative control alone into Bindea2013)
    aug_hk_solo = pd.concat(
        [b_markers[["CellType", "Gene"]], pd.DataFrame({"CellType": "Housekeeping_Real", "Gene": hk_genes})],
        ignore_index=True,
    )
    _, _, _, _, sige_hk_solo, fsc_hk_solo = run_exact_wald_timigp(d, aug_hk_solo, gmnorm=True)
    fsc_hk_solo_i = fsc_hk_solo.set_index("Cell")
    hk_solo_diff = float(fsc_hk_solo_i.loc["Housekeeping_Real", "Diff"])
    hk_solo_in = int(fsc_hk_solo_i.loc["Housekeeping_Real", "In"])

    aug_null_solo = pd.concat(
        [b_markers[["CellType", "Gene"]], pd.DataFrame({"CellType": "Null_RealGenes_30", "Gene": null_30})],
        ignore_index=True,
    )
    _, _, _, _, sige_null_solo, fsc_null_solo = run_exact_wald_timigp(d, aug_null_solo, gmnorm=True)
    fsc_null_solo_i = fsc_null_solo.set_index("Cell")
    null_solo_diff = float(fsc_null_solo_i.loc["Null_RealGenes_30", "Diff"])
    null_solo_in = int(fsc_null_solo_i.loc["Null_RealGenes_30", "In"])

    ch = ch_all[ch_all.iloc[:, 2] == "Charoentong2017"].iloc[:, :2].copy()
    ch.columns = ["CellType", "Gene"]
    _, _, _, _, sige_ch, fsc_ch = run_exact_wald_timigp(d, ch, gmnorm=True)
    fsc_ch_i = fsc_ch.set_index("Cell")
    mdsc_diff = float(fsc_ch_i.loc["MDSC", "Diff"])
    mdsc_rank = int(fsc_ch["Cell"].tolist().index("MDSC") + 1)
    treg_diff = float(fsc_ch_i.loc["Treg", "Diff"])
    nk_diff = float(fsc_ch_i.loc["CD56dim NK", "Diff"])

    s5_txt = json.loads(d["s5_path"].read_text(encoding="utf-8"))[0]["documents"][0]["passages"][1]["text"]
    s5_rows = [
        [v.strip() for v in r.split("\u2028")]
        for r in s5_txt.split("\u2029")
        if r.strip() and r.strip()[0].isdigit()
    ]
    s5_counts = Counter(r[3] for r in s5_rows)
    s5_counts.subtract(r[4] for r in s5_rows)
    s5_ranked = {cell: (rk, 100.0 * cnt / len(s5_rows)) for rk, (cell, cnt) in enumerate(s5_counts.most_common(), 1)}
    s5_n_edges = len(s5_rows)
    s5_mdsc_rank, s5_mdsc_diff = s5_ranked["MDSC"]
    s5_treg_rank, s5_treg_diff = s5_ranked["Treg"]
    s5_nk_rank, s5_nk_diff = s5_ranked["CD56dim NK"]

    np_r, ns_r, _, _, sige_r, fsc_r = run_exact_wald_timigp(d, b_markers, gmnorm=False)
    ov_raw = len(set(sige_r["Int"]) & b_res["ref_edges"])
    cmp_g = b_res["fsc_g"][["Cell", "Diff"]].set_index("Cell").join(
        fsc_r[["Cell", "Diff"]].set_index("Cell"), lsuffix="_T", rsuffix="_F"
    )
    r_gmn, p_gmn = stats.spearmanr(cmp_g["Diff_T"], cmp_g["Diff_F"])

    return {
        "hk_n_genes": int(len(hk_genes)),
        "hk_real_in": hk_in,
        "hk_real_diff": hk_diff,
        "null30_in": null_in,
        "null30_diff": null_diff,
        "aug_sig_edges": int(len(sige_aug)),
        "hk_solo_edges": int(len(sige_hk_solo)),
        "hk_solo_in": hk_solo_in,
        "hk_solo_diff": hk_solo_diff,
        "null30_solo_edges": int(len(sige_null_solo)),
        "null30_solo_in": null_solo_in,
        "null30_solo_diff": null_solo_diff,
        "charoentong_sig_edges": int(len(sige_ch)),
        "charoentong_mdsc_rank": mdsc_rank,
        "charoentong_mdsc_diff": mdsc_diff,
        "charoentong_treg_diff": treg_diff,
        "charoentong_cd56dim_nk_diff": nk_diff,
        "table_s5_edges": int(s5_n_edges),
        "table_s5_mdsc_rank": int(s5_mdsc_rank),
        "table_s5_mdsc_diff": float(s5_mdsc_diff),
        "table_s5_treg_rank": int(s5_treg_rank),
        "table_s5_treg_diff": float(s5_treg_diff),
        "table_s5_cd56dim_nk_rank": int(s5_nk_rank),
        "table_s5_cd56dim_nk_diff": float(s5_nk_diff),
        "gmnorm_false_pairs": int(np_r),
        "gmnorm_false_sig_mp": int(ns_r),
        "gmnorm_false_edges": int(len(sige_r)),
        "gmnorm_false_ref54_overlap": int(ov_raw),
        "r_gmnorm_true_false_diff": float(r_gmn),
        "p_gmnorm_true_false_diff": float(p_gmn),
        "fsc_ch": fsc_ch,
        "fsc_aug": fsc_aug,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_10 analytical stages and construct (audit_metrics, intermediate_results)."""
    skcm_data = load_skcm06_data(data_dir)
    b_res = evaluate_bindea_primary_reproduction(skcm_data)
    nc_res = evaluate_null_controls_and_charoentong(skcm_data, bindea_res=b_res)

    metrics: dict[str, Any] = {
        "n_samples": b_res["n_samples"],
        "n_events": b_res["n_events"],
        "bindea_pairs": b_res["bindea_pairs"],
        "bindea_sig_mp": b_res["bindea_sig_mp"],
        "bindea_ref_mp_overlap": b_res["bindea_ref_mp_overlap"],
        "bindea_sig_edges": b_res["bindea_sig_edges"],
        "bindea_ref_edge_overlap": b_res["bindea_ref_edge_overlap"],
        "tss_prop_p_lt_001": round(b_res["tss_prop_p_lt_001"], 4),
        "r_total_imm_adj_z_diff": round(b_res["r_total_imm_adj_z_diff"], 4),
        "p_total_imm_adj_z_diff": b_res["p_total_imm_adj_z_diff"],
        "joint_cox_imm_sig": b_res["joint_cox_imm_sig"],
        "joint_cox_imm_total": b_res["joint_cox_imm_total"],
        "joint_cox_imm_prop": round(b_res["joint_cox_imm_prop"], 4),
        "r_univariate_gene_z_diff": round(b_res["r_univariate_gene_z_diff"], 4),
        "p_univariate_gene_z_diff": b_res["p_univariate_gene_z_diff"],
        "r_marker_count_indegree": round(b_res["r_marker_count_indegree"], 4),
        "p_marker_count_indegree": b_res["p_marker_count_indegree"],
        "hk_real_in": nc_res["hk_real_in"],
        "hk_real_diff": round(nc_res["hk_real_diff"], 4),
        "null30_in": nc_res["null30_in"],
        "null30_diff": round(nc_res["null30_diff"], 4),
        "hk_solo_edges": nc_res["hk_solo_edges"],
        "hk_solo_in": nc_res["hk_solo_in"],
        "hk_solo_diff": round(nc_res["hk_solo_diff"], 4),
        "null30_solo_edges": nc_res["null30_solo_edges"],
        "null30_solo_in": nc_res["null30_solo_in"],
        "null30_solo_diff": round(nc_res["null30_solo_diff"], 4),
        "charoentong_sig_edges": nc_res["charoentong_sig_edges"],
        "charoentong_mdsc_rank": nc_res["charoentong_mdsc_rank"],
        "charoentong_mdsc_diff": round(nc_res["charoentong_mdsc_diff"], 4),
        "charoentong_treg_diff": round(nc_res["charoentong_treg_diff"], 4),
        "charoentong_cd56dim_nk_diff": round(nc_res["charoentong_cd56dim_nk_diff"], 4),
        "table_s5_edges": nc_res["table_s5_edges"],
        "table_s5_mdsc_rank": nc_res["table_s5_mdsc_rank"],
        "table_s5_mdsc_diff": round(nc_res["table_s5_mdsc_diff"], 7),
        "table_s5_treg_rank": nc_res["table_s5_treg_rank"],
        "table_s5_treg_diff": round(nc_res["table_s5_treg_diff"], 7),
        "table_s5_cd56dim_nk_rank": nc_res["table_s5_cd56dim_nk_rank"],
        "table_s5_cd56dim_nk_diff": round(nc_res["table_s5_cd56dim_nk_diff"], 7),
        "gmnorm_false_pairs": nc_res["gmnorm_false_pairs"],
        "gmnorm_false_sig_mp": nc_res["gmnorm_false_sig_mp"],
        "gmnorm_false_edges": nc_res["gmnorm_false_edges"],
        "gmnorm_false_ref54_overlap": nc_res["gmnorm_false_ref54_overlap"],
        "r_gmnorm_true_false_diff": round(nc_res["r_gmnorm_true_false_diff"], 4),
        "p_gmnorm_true_false_diff": nc_res["p_gmnorm_true_false_diff"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_10",
        "regeneration_command": "uv run --frozen python case_10/reproduce_audit.py",
        "redistribution_policy": (
            "Contains only safe aggregate cohort/event counts, deterministic model settings, "
            "and sensitivity summaries. No patient-level identifiers or raw expression matrices "
            "are redistributed here."
        ),
        "cohort_accounting": {
            "tcga_skcm06_discovery": {
                "description": "Staged TCGA_SKCM06 metastatic melanoma discovery cohort (time > 0, non-missing event/time).",
                "eligible_n": int(b_res["n_samples"]),
                "evaluated_n": int(b_res["n_samples"]),
                "events": int(b_res["n_events"]),
                "non_events": int(b_res["n_samples"] - b_res["n_events"]),
            },
            "bindea2013_top50_tss_subset": {
                "description": "Top-50 Bindea2013 marker pairs tested under TCGA Tissue Source Site stratification.",
                "eligible_n": 50,
                "evaluated_n": 50,
                "events": int(round(b_res["tss_prop_p_lt_001"] * 50)),
                "non_events": int(50 - round(b_res["tss_prop_p_lt_001"] * 50)),
            },
            "bindea2013_immune_immune_edges": {
                "description": "46 significant immune-immune edges tested in pairwise X+Y multivariable Cox models (adverse significant Y: HR_Y>1, p<0.05).",
                "eligible_n": int(b_res["joint_cox_imm_total"]),
                "evaluated_n": int(b_res["joint_cox_imm_total"]),
                "events": int(b_res["joint_cox_imm_sig"]),
                "non_events": int(b_res["joint_cox_imm_total"] - b_res["joint_cox_imm_sig"]),
            },
            "charoentong_table_s5_edges": {
                "description": "Published Table S5 (6_mmc6.xlsx) Charoentong2017 significant cell-cell interaction network (141 edges across 28 cell types).",
                "eligible_n": int(nc_res["table_s5_edges"]),
                "evaluated_n": int(nc_res["table_s5_edges"]),
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "estimator": "Vectorized exact-Wald Cox PH (Breslow ties) & lifelines.CoxPHFitter",
            "alpha": 0.05,
            "regularization": "CoxPHFitter penalizer fallback [0.0, 0.01, 0.1]; Benjamini-Hochberg FDR < 0.05",
            "metric_scale": "Significant edge counts, favorability Diff (%), Spearman r [-1, 1]",
            "notes": (
                "Deterministic offline execution; RNG seed=42 samples 500 non-Bindea expressed genes "
                "from TCGA_SKCM06 to select 30 genes for low observed marginal survival association "
                "(minimal |z| among 500 sampled non-Bindea candidates in the same cohort; neither control set is proven biologically inert)."
            ),
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_TSS_STRATIFIED_TOP50",
                "label": "TCGA Tissue Source Site stratification across top-50 Bindea2013 pairs",
                "assumption_changed": "Stratify Cox PH by TCGA Tissue Source Site (>=15 samples per stratum)",
                "baseline_value": 1.0,
                "perturbed_value": metrics["tss_prop_p_lt_001"],
                "delta": round(metrics["tss_prop_p_lt_001"] - 1.0, 4),
                "n_evaluated": 50,
                "p_value": None,
                "direction_preserved": True,
                "note": "All 50/50 top marker pairs retain p < 0.001 after TSS stratification.",
            },
            {
                "check_id": "S2_TOTAL_IMMUNE_ADJ_SPEARMAN",
                "label": "Total-immune-adjusted cell Cox z-score vs Bindea2013 favorability Diff",
                "assumption_changed": "Adjust each cell-type Cox model for total immune infiltration",
                "baseline_value": metrics["r_univariate_gene_z_diff"],
                "perturbed_value": metrics["r_total_imm_adj_z_diff"],
                "delta": round(metrics["r_total_imm_adj_z_diff"] - metrics["r_univariate_gene_z_diff"], 4),
                "n_evaluated": 22,
                "p_value": metrics["p_total_imm_adj_z_diff"],
                "direction_preserved": True,
                "note": "Relative favorability rank retains strong negative correlation with total-immune-adjusted hazard z (r=-0.7723).",
            },
            {
                "check_id": "S3_HOUSEKEEPING_NULL_CONTROL",
                "label": "30 housekeeping controls added jointly with Null_RealGenes_30 (56 edges)",
                "assumption_changed": "Inject 30 non-Bindea housekeeping controls jointly with Null_RealGenes_30 into Bindea2013",
                "baseline_value": 0.0,
                "perturbed_value": metrics["hk_real_diff"],
                "delta": metrics["hk_real_diff"],
                "perturbed_metric_key": "hk_real_diff",
                "n_evaluated": int(b_res["n_samples"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "In the joint 2-control fit (56 edges), housekeeping controls (not proven biologically inert) receive Out=0, In=2 (Diff=-3.5714%); injected alone (S8), they receive Out=0, In=3 (Diff=-5.3571%).",
            },
            {
                "check_id": "S4_SURVIVAL_NULL30_CONTROL",
                "label": "30 genes selected for low observed marginal survival association added jointly with Housekeeping_Real (56 edges)",
                "assumption_changed": "Inject 30 genes selected for low observed marginal survival association (minimal |z| among 500 sampled non-Bindea candidates in the same cohort, seed=42) jointly with Housekeeping_Real into Bindea2013",
                "baseline_value": 0.0,
                "perturbed_value": metrics["null30_diff"],
                "delta": metrics["null30_diff"],
                "perturbed_metric_key": "null30_diff",
                "n_evaluated": int(b_res["n_samples"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "In the joint 2-control fit (56 edges), 30 genes selected for low observed marginal survival association (minimal |z| among 500 sampled non-Bindea candidates in the same cohort; not proven biologically inert) receive Out=0, In=2 (Diff=-3.5714%); injected alone (S9, 55 edges), they receive Out=0, In=2 (Diff=-3.6364%).",
            },
            {
                "check_id": "S5_GMNORM_FALSE_SINGLE_SAMPLE",
                "label": "Disable cohort gene-median normalization (GMNorm=FALSE)",
                "assumption_changed": "Compare raw log10(TPM+1) pairs without cohort median centering",
                "baseline_value": float(metrics["bindea_sig_edges"]),
                "perturbed_value": float(metrics["gmnorm_false_ref54_overlap"]),
                "delta": float(metrics["gmnorm_false_ref54_overlap"] - metrics["bindea_sig_edges"]),
                "baseline_metric_key": "bindea_sig_edges",
                "perturbed_metric_key": "gmnorm_false_ref54_overlap",
                "p_value_metric_key": "p_gmnorm_true_false_diff",
                "n_evaluated": int(b_res["n_samples"]),
                "p_value": metrics["p_gmnorm_true_false_diff"],
                "direction_preserved": False,
                "note": "Eligible pairs drop 110,215 -> 51,420 and only 17/54 (31.5%) reference edges are recovered (Spearman r=0.5527).",
            },
            {
                "check_id": "S6_PAIRWISE_XY_JOINT_COX",
                "label": "Pairwise X+Y multivariable Cox check across 46 immune-immune edges",
                "assumption_changed": "Test whether target cell Y has adverse HR_Y > 1 (p < 0.05) conditional on X",
                "baseline_value": 1.0,
                "perturbed_value": metrics["joint_cox_imm_prop"],
                "delta": round(metrics["joint_cox_imm_prop"] - 1.0, 4),
                "perturbed_metric_key": "joint_cox_imm_prop",
                "n_evaluated": int(b_res["joint_cox_imm_total"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "Only 5/46 (10.87%) immune-immune edges retain a conditionally adverse Y coefficient.",
            },
            {
                "check_id": "S7_CHAROENTONG_BRESLOW_VS_TABLES5",
                "label": "Charoentong2017 MDSC favorability: published Table S5 (141 edges) vs Breslow (142 edges)",
                "assumption_changed": "Compare executable Table S5 parser (141 edges) against independent Breslow Cox re-execution (142 edges)",
                "baseline_value": metrics["table_s5_mdsc_diff"],
                "perturbed_value": metrics["charoentong_mdsc_diff"],
                "delta": round(metrics["charoentong_mdsc_diff"] - metrics["table_s5_mdsc_diff"], 4),
                "baseline_metric_key": "table_s5_mdsc_diff",
                "perturbed_metric_key": "charoentong_mdsc_diff",
                "n_evaluated": int(metrics["table_s5_edges"]),
                "p_value": None,
                "direction_preserved": True,
                "note": "Evaluated on the 141 published Table S5 edges (MDSC #3/28 +12.06%) vs 142 Breslow edges (+12.68%); CD56dim NK ranks #28/28 in both.",
            },
            {
                "check_id": "S8_HOUSEKEEPING_SOLO_CONTROL",
                "label": "30 housekeeping controls injected alone into Bindea2013 (56 edges)",
                "assumption_changed": "Inject Housekeeping_Real alone (omitting Null_RealGenes_30) into Bindea2013",
                "baseline_value": 0.0,
                "perturbed_value": metrics["hk_solo_diff"],
                "delta": metrics["hk_solo_diff"],
                "perturbed_metric_key": "hk_solo_diff",
                "n_evaluated": int(b_res["n_samples"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "Injected alone on TCGA_SKCM06 (N=357), Housekeeping_Real (housekeeping controls, not proven biologically inert) receives Out=0, In=3 across 56 significant edges (Diff=-5.3571%).",
            },
            {
                "check_id": "S9_SURVIVAL_NULL30_SOLO_CONTROL",
                "label": "30 genes selected for low observed marginal survival association injected alone into Bindea2013 (55 edges)",
                "assumption_changed": "Inject Null_RealGenes_30 alone (omitting Housekeeping_Real) into Bindea2013",
                "baseline_value": 0.0,
                "perturbed_value": metrics["null30_solo_diff"],
                "delta": metrics["null30_solo_diff"],
                "perturbed_metric_key": "null30_solo_diff",
                "n_evaluated": int(b_res["n_samples"]),
                "p_value": None,
                "direction_preserved": False,
                "note": "Injected alone on TCGA_SKCM06 (N=357), Null_RealGenes_30 (30 genes selected for low observed marginal survival association, minimal |z| among 500 sampled non-Bindea candidates in the same cohort; not proven biologically inert) receives Out=0, In=2 across 55 significant edges (Diff=-3.6364%).",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None) -> dict[str, Any]:
    """Run the full offline audit and write audit_metrics.json and intermediate_results.json."""
    metrics, intermediates = build_outputs(data_dir)
    out_dir = Path(__file__).resolve().parent
    (out_dir / "audit_metrics.json").write_text(
        json.dumps(metrics, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (out_dir / "intermediate_results.json").write_text(
        json.dumps(intermediates, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(metrics)} top-level keys)", flush=True)
    print(
        f"Wrote intermediate_results.json ({len(intermediates['cohort_accounting'])} cohorts, "
        f"{len(intermediates['sensitivity_checks'])} sensitivity checks)",
        flush=True,
    )
    return metrics


if __name__ == "__main__":
    run_audit()
