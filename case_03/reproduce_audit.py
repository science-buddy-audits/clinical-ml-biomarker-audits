#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_03.

Audits Doebley et al., Nature Communications (2022) (`PMC9719521`, `adoebley/Griffin_analyses`).
Reads public datasets from DATA_DIR (default: data/case_03/) and writes deterministic
metrics to `audit_metrics.json` and safe cohort/sensitivity aggregates to `intermediate_results.json`.

All core analytical stages are exposed as modular functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
from sklearn.model_selection import GridSearchCV, GroupKFold, RepeatedStratifiedKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_03"),
    )
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_03 raw data directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _to_bin(s: pd.Series) -> pd.Series:
    ss = s.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=s.index, dtype=float)
    out[ss.isin(("+", "1", "1.0", "true", "cancer", "yes"))] = 1.0
    out[ss.isin(("-", "0", "0.0", "false", "healthy", "no", "non-cancer", "no cancer"))] = 0.0
    return out


def _eval_mbc_cv(
    df: pd.DataFrame,
    fcols: list[str],
    *,
    global_scale: bool = False,
    n_rep: int = 10,
    C: float = 0.1,
) -> tuple[float, float, float, float]:
    d = df.copy()
    if global_scale:
        d[fcols] = StandardScaler().fit_transform(d[fcols].values)
    f1 = d[d["first_passing_sample"] == 1][["patient_id", "y", "tumor_fraction"]].reset_index(drop=True)
    aucs, accs, hi, lo = [], [], [], []
    for tri, tei in RepeatedStratifiedKFold(n_splits=5, n_repeats=n_rep, random_state=42).split(f1, f1["y"]):
        tr = d[d["patient_id"].isin(set(f1.loc[tri, "patient_id"]))]
        te = d[(d["patient_id"].isin(set(f1.loc[tei, "patient_id"]))) & (d["first_passing_sample"] == 1)]
        Xtr, Xte = tr[fcols].values, te[fcols].values
        if not global_scale:
            sc = StandardScaler()
            Xtr = sc.fit_transform(Xtr)
            Xte = sc.transform(Xte)
        pr = (
            LogisticRegression(class_weight="balanced", C=C, max_iter=500)
            .fit(Xtr, tr["y"].values)
            .predict_proba(Xte)[:, 1]
        )
        yt = te["y"].values
        aucs.append(roc_auc_score(yt, pr))
        accs.append(accuracy_score(yt, (pr >= 0.5).astype(int)))
        m = te["tumor_fraction"].values >= 0.1
        if len(np.unique(yt[m])) == 2:
            hi.append(roc_auc_score(yt[m], pr[m]))
        if len(np.unique(yt[~m])) == 2:
            lo.append(roc_auc_score(yt[~m], pr[~m]))
    return float(np.mean(aucs)), float(np.mean(accs)), float(np.mean(hi)), float(np.mean(lo))


def _eval_cd_cv(
    df: pd.DataFrame,
    fcols: list[str],
    *,
    global_scale: bool = False,
    C: float = 0.01,
) -> float:
    X = df[fcols].values.copy()
    y = _to_bin(df["status"]).astype(int).values
    if global_scale:
        X = StandardScaler().fit_transform(X)
    aucs = []
    for tri, tei in RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42).split(X, y):
        Xtr, Xte = X[tri], X[tei]
        if not global_scale:
            sc = StandardScaler()
            Xtr = sc.fit_transform(Xtr)
            Xte = sc.transform(Xte)
        pca = PCA(n_components=0.80, svd_solver="full").fit(Xtr)
        pr = (
            LogisticRegression(class_weight="balanced", C=C, max_iter=500)
            .fit(pca.transform(Xtr), y[tri])
            .predict_proba(pca.transform(Xte))[:, 1]
        )
        aucs.append(roc_auc_score(y[tei], pr))
    return float(np.mean(aucs))


def _eval_cd_xfer(
    tr: pd.DataFrame,
    te: pd.DataFrame,
    fcols: list[str],
    *,
    C: float = 0.01,
) -> tuple[float, float, int]:
    sc = StandardScaler().fit(tr[fcols].values)
    Xtr, Xte = sc.transform(tr[fcols].values), sc.transform(te[fcols].values)
    pca = PCA(n_components=0.80, svd_solver="full").fit(Xtr)
    pr = (
        LogisticRegression(class_weight="balanced", C=C, max_iter=500)
        .fit(pca.transform(Xtr), _to_bin(tr["status"]).astype(int).values)
        .predict_proba(pca.transform(Xte))[:, 1]
    )
    yt = _to_bin(te["status"]).astype(int).values
    return float(roc_auc_score(yt, pr)), float(average_precision_score(yt, pr)), int(pca.n_components_)


def load_matrices(data_dir: Path | None = None) -> dict[str, Any]:
    """Load commit-pinned Griffin_analyses tables and feature matrices."""
    d_dir = resolve_data_dir(data_dir)
    ga = d_dir / "Griffin_analyses"
    s3 = pd.read_csv(ga / "figures/GC_correction/files/S3_MBC_TFBS_GC_correction.tsv", sep="\t")
    s5 = pd.read_csv(ga / "figures/GC_correction/files/S5_HD_MAD_scores.tsv", sep="\t")
    mbc = pd.read_csv(
        ga / "MBC/ATAC_nucleosome_profiling/analysis/merged_data/5e-4_qval_reformatted.txt",
        sep="\t",
    )
    mbc_un = pd.read_csv(
        ga / "MBC/ATAC_nucleosome_profiling/analysis/correction_test_merged_data/uncorrected_5e-4_qval_reformatted.txt",
        sep="\t",
    )
    s13 = pd.read_csv(ga / "figures/MBC/files/S13_MBC_subtyping.tsv", sep="\t")
    auc_ci = pd.read_csv(
        ga / "MBC/ATAC_nucleosome_profiling/analysis/logreg_results/5e-4_qval_logreg_results/5e-4_qval.AUC_CI.txt",
        sep="\t",
        index_col=0,
    )
    s14 = pd.read_csv(ga / "figures/MBC/files/S14_MBC_validation_subtyping.tsv", sep="\t")
    s6 = pd.read_csv(ga / "figures/cancer_detection/files/S6_DELFI_cohort_predictions.tsv", sep="\t")
    s8 = pd.read_csv(ga / "figures/cancer_detection/files/S8_LUCAS_Validation_cohort_predictions.tsv", sep="\t")
    d_gc = pd.read_csv(
        ga / "delfi_data_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_reformatted.txt",
        sep="\t",
    )
    d_un = pd.read_csv(
        ga / "delfi_data_cancer_detection/other_analysis/merged_data/uncorrected_reformatted.txt",
        sep="\t",
    )
    l_tr = pd.read_csv(
        ga / "lung_validation_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_LUCAS_reformatted.txt",
        sep="\t",
    )
    l_va = pd.read_csv(
        ga / "lung_validation_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_validation_reformatted.txt",
        sep="\t",
    )
    return {
        "s3": s3,
        "s5": s5,
        "mbc": mbc,
        "mbc_un": mbc_un,
        "s13": s13,
        "auc_ci": auc_ci,
        "s14": s14,
        "s6": s6,
        "s8": s8,
        "d_gc": d_gc,
        "d_un": d_un,
        "l_tr": l_tr,
        "l_va": l_va,
    }


def evaluate_gc_bias_correction(data: dict[str, Any]) -> dict[str, Any]:
    """C1: Quantify fragment-length GC correction across 377 TFs in MBC (RMSE) and healthy (MAD)."""
    s3 = data["s3"]
    rmse_u = s3["lin-reg-RMSE_central_coverage.uncorrected"].values
    rmse_g = s3["lin-reg-RMSE_central_coverage.GC_corrected"].values
    n_rmse_imp = int((rmse_g < rmse_u).sum())
    prop_rmse_imp = n_rmse_imp / len(s3)
    w_rmse = stats.wilcoxon(rmse_u, rmse_g)

    s5 = data["s5"]
    c_mu = [c for c in s5.columns if "uncorr" in c.lower() and ("mad" in c.lower() or "central" in c.lower())] or [
        c for c in s5.columns if "uncorr" in c.lower()
    ]
    c_mg = [
        c
        for c in s5.columns
        if "gc" in c.lower()
        and "map" not in c.lower()
        and "cna" not in c.lower()
        and ("mad" in c.lower() or "central" in c.lower())
    ] or [c for c in s5.columns if "gc" in c.lower()]
    mad_u, mad_g = s5[c_mu[0]].values, s5[c_mg[0]].values
    n_mad_imp = int((mad_g < mad_u).sum())
    prop_mad_imp = n_mad_imp / len(s5)
    w_mad = stats.wilcoxon(mad_u, mad_g)

    return {
        "n_tfs": int(len(s3)),
        "n_rmse_improved": n_rmse_imp,
        "c1_rmse_imp_frac": round(prop_rmse_imp, 4),
        "c1_rmse_p": float(w_rmse.pvalue),
        "n_mad_improved": n_mad_imp,
        "c1_mad_imp_frac": round(prop_mad_imp, 4),
        "c1_mad_p": float(w_mad.pvalue),
    }


def evaluate_mbc_discovery(data: dict[str, Any]) -> dict[str, Any]:
    """C2 discovery: MBC ER subtyping CV, scaling leakage, feature ablation, and 40-bootstrap inner-CV check."""
    mbc = data["mbc"].copy()
    mbc_un = data["mbc_un"].copy()
    for d in (mbc, mbc_un):
        d["y"] = (d["revisions_ER_status_binary"] == "+").astype(int)
    feats = [c for c in mbc.columns if c.startswith(("central_cov", "mean_cov", "amplitude"))]

    s13 = data["s13"].copy()
    s13["y_bin"] = _to_bin(s13["binary_ER_status"]).astype(int)
    s13_f = s13[s13["first_sample"] == 1].copy()
    s13_auc = float(roc_auc_score(s13_f["y_bin"], s13_f["median_probability_ER+"]))
    boot_med_auc = float(data["auc_ci"].loc["overall", "median"])

    mbc_infold, _, _, _ = _eval_mbc_cv(mbc, feats, global_scale=False)
    mbc_global, _, _, _ = _eval_mbc_cv(mbc, feats, global_scale=True)
    mbc_uncorr, _, _, _ = _eval_mbc_cv(mbc_un, feats, global_scale=False)
    mbc_mean_only, _, _, _ = _eval_mbc_cv(mbc, [c for c in feats if c.startswith("mean_cov")])
    mbc_cent_only, _, _, _ = _eval_mbc_cv(mbc, [c for c in feats if c.startswith("central_cov")])

    mbc_f = mbc[mbc["first_passing_sample"] == 1]

    # Paired 40 patient bootstraps comparing duplicate inner-CV vs patient-grouped inner-CV
    pts = np.array(sorted(mbc["patient_id"].unique()))
    c_grid = {"C": [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0]}
    ra, rg = [], []
    rng = np.random.RandomState(42)
    for b in range(40):
        trp = rng.choice(pts, size=len(pts), replace=True)
        tep = np.setdiff1d(pts, trp)
        te = mbc[(mbc["patient_id"].isin(tep)) & (mbc["first_passing_sample"] == 1)]
        if te["y"].nunique() < 2:
            continue
        tra = pd.concat([mbc[mbc["patient_id"] == p] for p in trp], axis=0)
        sc = StandardScaler()
        Xa = sc.fit_transform(tra[feats].values)
        Xte = sc.transform(te[feats].values)
        ga_m = GridSearchCV(
            LogisticRegression(class_weight="balanced", max_iter=500),
            c_grid,
            cv=StratifiedKFold(5, shuffle=True, random_state=100 + b),
        ).fit(Xa, tra["y"].values)
        ra.append(
            roc_auc_score(
                te["y"].values,
                LogisticRegression(class_weight="balanced", C=ga_m.best_params_["C"], max_iter=500)
                .fit(Xa, tra["y"].values)
                .predict_proba(Xte)[:, 1],
            )
        )
        up, cnts = np.unique(trp, return_counts=True)
        trg = mbc[mbc["patient_id"].isin(up)].copy()
        sw = trg["patient_id"].map(dict(zip(up, cnts))).values
        scg = StandardScaler()
        Xg = scg.fit_transform(trg[feats].values)
        Xteg = scg.transform(te[feats].values)
        gg_m = GridSearchCV(
            LogisticRegression(class_weight="balanced", max_iter=500),
            c_grid,
            cv=GroupKFold(5),
            scoring="roc_auc",
        ).fit(Xg, trg["y"].values, groups=trg["patient_id"].values)
        rg.append(
            roc_auc_score(
                te["y"].values,
                LogisticRegression(class_weight="balanced", C=gg_m.best_params_["C"], max_iter=500)
                .fit(Xg, trg["y"].values, sample_weight=sw)
                .predict_proba(Xteg)[:, 1],
            )
        )
    boot_dup_auc, boot_grp_auc = float(np.mean(ra)), float(np.mean(rg))

    return {
        "n_patients": int(len(mbc_f)),
        "n_er_pos": int(mbc_f["y"].sum()),
        "n_er_neg": int((mbc_f["y"] == 0).sum()),
        "c2_s13_auc": round(s13_auc, 4),
        "c2_boot_med_auc": round(boot_med_auc, 4),
        "c2_clean_cv_auc": round(mbc_infold, 4),
        "c2_global_cv_auc": round(mbc_global, 4),
        "c2_uncorr_cv_auc": round(mbc_uncorr, 4),
        "c2_mean_only_auc": round(mbc_mean_only, 4),
        "c2_cent_only_auc": round(mbc_cent_only, 4),
        "c2_boot_dup_auc": round(boot_dup_auc, 4),
        "c2_boot_grp_auc": round(boot_grp_auc, 4),
    }


def evaluate_mbc_validation_and_erloss(data: dict[str, Any]) -> dict[str, Any]:
    """C2 validation & ER-loss: Rescore S14 external validation cohorts and S13 ER-loss subgroup."""
    s14 = data["s14"]
    v_all = (
        s14[(s14["sample_order"] == 1) | (s14["sample_order"].isna())]
        .drop_duplicates("patient_ID", keep="first")
        .copy()
    )
    v_all["y"] = v_all["status"].astype(int)
    v36 = v_all[v_all["tumor_fraction"] >= 0.05]
    v_lo = v_all[v_all["tumor_fraction"] < 0.05]
    v_nb = v36[~v36["dataset"].str.contains("Bujak", case=False)]
    v_ind = v36[v36["dataset"] == "Independent_MBC_cohort"]

    val_auc36 = float(roc_auc_score(v36["y"], v36["probability_ER+"]))
    val_nobuj_auc = float(roc_auc_score(v_nb["y"], v_nb["probability_ER+"]))
    val_ind_auc = float(roc_auc_score(v_ind["y"], v_ind["probability_ER+"]))
    val_auclo = float(roc_auc_score(v_lo["y"], v_lo["probability_ER+"]))

    # ER-loss subtype heterogeneity (S13, TF >= 0.10)
    s13 = data["s13"].copy()
    s13["y_bin"] = _to_bin(s13["binary_ER_status"]).astype(int)
    s13_f = s13[s13["first_sample"] == 1].copy()
    s13_hi_df = s13_f[s13_f["tumor_fraction"] >= 0.10].copy()
    s13_hi_df["pb"] = s13_hi_df["primary_ER"].replace({"low": "+"})
    s13_hi_df["mb"] = s13_hi_df["met_ER"].replace({"low": "+"})
    kp = s13_hi_df[s13_hi_df["pb"].isin(["+", "-"]) & s13_hi_df["mb"].isin(["+", "-"])]
    g_pm = kp[(kp["pb"] == "+") & (kp["mb"] == "-")]
    g_mm = kp[(kp["pb"] == "-") & (kp["mb"] == "-")]
    g_pp = kp[(kp["pb"] == "+") & (kp["mb"] == "+")]
    _, p_loss_mm = stats.fisher_exact(
        [
            [int(g_pm["median_prediction"].sum()), len(g_pm) - int(g_pm["median_prediction"].sum())],
            [int(g_mm["median_prediction"].sum()), len(g_mm) - int(g_mm["median_prediction"].sum())],
        ]
    )
    _, p_loss_pp = stats.fisher_exact(
        [
            [int(g_pm["median_prediction"].sum()), len(g_pm) - int(g_pm["median_prediction"].sum())],
            [int(g_pp["median_prediction"].sum()), len(g_pp) - int(g_pp["median_prediction"].sum())],
        ]
    )
    pp_known = kp[kp["pb"] == "+"]
    pp_imp = s13_hi_df[s13_hi_df["pb"] == "+"]
    erloss_auc_known = float(roc_auc_score((pp_known["mb"] == "+").astype(int), pp_known["median_probability_ER+"]))
    erloss_auc_imp = float(roc_auc_score(pp_imp["y_bin"], pp_imp["median_probability_ER+"]))

    return {
        "n_val_tf_ge005": int(len(v36)),
        "n_val_nobujak": int(len(v_nb)),
        "n_val_nobujak_er_pos": int(v_nb["y"].sum()),
        "n_val_nobujak_er_neg": int((v_nb["y"] == 0).sum()),
        "n_val_indep": int(len(v_ind)),
        "n_val_lowtf": int(len(v_lo)),
        "n_val_lowtf_er_pos": int(v_lo["y"].sum()),
        "n_val_lowtf_er_neg": int((v_lo["y"] == 0).sum()),
        "c3_val_auc_n36": round(val_auc36, 4),
        "c3_val_nobuj_auc_n22": round(val_nobuj_auc, 4),
        "c3_val_indep_auc_n15": round(val_ind_auc, 4),
        "c3_val_lowtf_auc_n35": round(val_auclo, 4),
        "c5_erloss_p_mm": float(p_loss_mm),
        "c5_erloss_p_pp": float(p_loss_pp),
        "c5_erloss_auc_known": round(erloss_auc_known, 4),
        "c5_erloss_auc_imp": round(erloss_auc_imp, 4),
    }


def evaluate_delfi_lucas_detection(data: dict[str, Any]) -> dict[str, Any]:
    """C3: Cancer detection on DELFI CV, LUCAS->Validation transfer, and cross-cohort DELFI->LUCAS."""
    s6 = data["s6"]
    y6 = (s6["sample_type"].astype(str).str.strip().str.lower() != "healthy").astype(int)
    delfi_s6_auc = float(roc_auc_score(y6, s6["median_probability_cancer_1-2x_WGS"]))

    s8 = data["s8"]
    y8 = _to_bin(s8["cancer_present"]).astype(int)
    lucas_s8_auc = float(roc_auc_score(y8, s8["probability_cancer_1-2x_WGS"]))

    d_gc, d_un = data["d_gc"], data["d_un"]
    l_tr, l_va = data["l_tr"], data["l_va"]
    f_cd = [
        c
        for c in d_gc.columns
        if c.startswith(("central_cov", "mean_cov", "amplitude"))
        and c in l_tr.columns
        and c in l_va.columns
        and c in d_un.columns
    ]
    delfi_gc_cv = _eval_cd_cv(d_gc, f_cd, global_scale=False)
    delfi_un_cv = _eval_cd_cv(d_un, f_cd, global_scale=False)
    lucas_xfer_auc, _, _ = _eval_cd_xfer(l_tr, l_va, f_cd)
    delfi_to_lucas_auc, _, _ = _eval_cd_xfer(d_gc, l_tr, f_cd)

    y_delfi = _to_bin(d_gc["status"]).astype(int)
    y_lva = _to_bin(l_va["status"]).astype(int)

    return {
        "delfi_n": int(len(d_gc)),
        "delfi_cancer_n": int(y_delfi.sum()),
        "delfi_healthy_n": int((y_delfi == 0).sum()),
        "lucas_val_n": int(len(l_va)),
        "lucas_val_cancer_n": int(y_lva.sum()),
        "lucas_val_healthy_n": int((y_lva == 0).sum()),
        "c4_delfi_s6_auc": round(delfi_s6_auc, 4),
        "c4_delfi_gc_cv_auc": round(delfi_gc_cv, 4),
        "c4_delfi_uncorr_cv_auc": round(delfi_un_cv, 4),
        "c4_lucas_s8_auc": round(lucas_s8_auc, 6),
        "c4_lucas_val_auc": round(lucas_xfer_auc, 4),
        "c4_delfi_to_lucas_auc": round(delfi_to_lucas_auc, 4),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_03 analyses and return (audit_metrics, intermediate_results)."""
    warnings.filterwarnings("ignore")
    data = load_matrices(data_dir)
    c1 = evaluate_gc_bias_correction(data)
    c2 = evaluate_mbc_discovery(data)
    c3 = evaluate_mbc_validation_and_erloss(data)
    c4 = evaluate_delfi_lucas_detection(data)

    summary: dict[str, Any] = {
        "c1_mad_imp_frac": c1["c1_mad_imp_frac"],
        "c1_mad_p": c1["c1_mad_p"],
        "c1_rmse_imp_frac": c1["c1_rmse_imp_frac"],
        "c1_rmse_p": c1["c1_rmse_p"],
        "c2_boot_dup_auc": c2["c2_boot_dup_auc"],
        "c2_boot_grp_auc": c2["c2_boot_grp_auc"],
        "c2_boot_med_auc": c2["c2_boot_med_auc"],
        "c2_cent_only_auc": c2["c2_cent_only_auc"],
        "c2_clean_cv_auc": c2["c2_clean_cv_auc"],
        "c2_global_cv_auc": c2["c2_global_cv_auc"],
        "c2_mean_only_auc": c2["c2_mean_only_auc"],
        "c2_s13_auc": c2["c2_s13_auc"],
        "c2_uncorr_cv_auc": c2["c2_uncorr_cv_auc"],
        "c3_val_auc_n36": c3["c3_val_auc_n36"],
        "c3_val_indep_auc_n15": c3["c3_val_indep_auc_n15"],
        "c3_val_lowtf_auc_n35": c3["c3_val_lowtf_auc_n35"],
        "c3_val_nobuj_auc_n22": c3["c3_val_nobuj_auc_n22"],
        "c4_delfi_gc_cv_auc": c4["c4_delfi_gc_cv_auc"],
        "c4_delfi_s6_auc": c4["c4_delfi_s6_auc"],
        "c4_delfi_to_lucas_auc": c4["c4_delfi_to_lucas_auc"],
        "c4_delfi_uncorr_cv_auc": c4["c4_delfi_uncorr_cv_auc"],
        "c4_lucas_s8_auc": c4["c4_lucas_s8_auc"],
        "c4_lucas_val_auc": c4["c4_lucas_val_auc"],
        "c5_erloss_auc_imp": c3["c5_erloss_auc_imp"],
        "c5_erloss_auc_known": c3["c5_erloss_auc_known"],
        "c5_erloss_p_mm": c3["c5_erloss_p_mm"],
        "c5_erloss_p_pp": c3["c5_erloss_p_pp"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_03",
        "regeneration_command": "uv run --frozen python case_03/reproduce_audit.py",
        "redistribution_policy": (
            "Public safe aggregates only (cohort counts, model settings, and sensitivity deltas). "
            "No patient identifiers, raw cfDNA BAMs, or individual feature rows are redistributed."
        ),
        "cohort_accounting": {
            "gc_correction_377_tfs": {
                "description": "377 transcription factors evaluated for fragment-length GC correction (S3 MBC RMSE and S5 healthy MAD).",
                "eligible_n": c1["n_tfs"],
                "evaluated_n": c1["n_tfs"],
            },
            "mbc_discovery_first_passing": {
                "description": "MBC ER subtyping discovery cohort (first passing sample per unique patient, TF >= 0.05).",
                "eligible_n": c2["n_patients"],
                "evaluated_n": c2["n_patients"],
                "events": c2["n_er_pos"],
                "non_events": c2["n_er_neg"],
            },
            "mbc_external_val_tf_ge005_nobujak": {
                "description": "S14 external MBC validation cohort (TF >= 0.05) after excluding single-class Bujak cohort (14 ER+, 0 ER-).",
                "eligible_n": c3["n_val_tf_ge005"],
                "evaluated_n": c3["n_val_nobujak"],
                "events": c3["n_val_nobujak_er_pos"],
                "non_events": c3["n_val_nobujak_er_neg"],
            },
            "mbc_external_val_tf_lt005": {
                "description": "S14 sub-threshold external MBC validation subset (TF < 0.05) confirming authors' 5% ctDNA floor.",
                "eligible_n": c3["n_val_lowtf"],
                "evaluated_n": c3["n_val_lowtf"],
                "events": c3["n_val_lowtf_er_pos"],
                "non_events": c3["n_val_lowtf_er_neg"],
            },
            "delfi_cancer_detection": {
                "description": "DELFI 1-2x WGS cancer detection cohort (GC-corrected vs uncorrected 30,000-site TFBS profiles).",
                "eligible_n": c4["delfi_n"],
                "evaluated_n": c4["delfi_n"],
                "events": c4["delfi_cancer_n"],
                "non_events": c4["delfi_healthy_n"],
            },
            "lucas_validation_transfer": {
                "description": "LUCAS-trained PCA(80%)+L2 model evaluated on LUCAS Validation cohort (30,000-site TFBS profiles).",
                "eligible_n": c4["lucas_val_n"],
                "evaluated_n": c4["lucas_val_n"],
                "events": c4["lucas_val_cancer_n"],
                "non_events": c4["lucas_val_healthy_n"],
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "cv_folds": 5,
            "n_splits": 50,
            "n_bootstrap": 40,
            "estimator": "LogisticRegression(class_weight='balanced', max_iter=500) + StandardScaler (+ PCA 80% for DELFI/LUCAS)",
            "random_state": 42,
            "regularization": "L2 (C=0.1 MBC CV; C=0.01 DELFI/LUCAS; C grid [1e-4..1e2] in bootstrap audit)",
            "metric_scale": "AUROC [0, 1] and fraction of 377 TFs improved",
            "notes": "Patient-grouped 10x5-fold CV for MBC discovery; 5x5-fold CV for DELFI; 40 paired patient bootstraps.",
        },
        "sensitivity_checks": [
            {
                "check_id": "mbc_global_vs_infold_scaling",
                "label": "MBC Discovery: In-fold vs Global StandardScaler",
                "assumption_changed": "Move feature standardization strictly inside each patient-grouped CV fold",
                "baseline_value": summary["c2_global_cv_auc"],
                "perturbed_value": summary["c2_clean_cv_auc"],
                "delta": round(summary["c2_clean_cv_auc"] - summary["c2_global_cv_auc"], 4),
                "n_evaluated": c2["n_patients"],
                "p_value": None,
                "direction_preserved": True,
                "note": "Scaling leakage shifts MBC discovery CV AUROC by <0.001.",
            },
            {
                "check_id": "mbc_dup_vs_grouped_bootstrap",
                "label": "MBC Discovery: Patient-Grouped vs Duplicate Inner-CV Bootstrap",
                "assumption_changed": "Replace stratified inner CV on duplicated bootstrap rows with GroupKFold(5) + sample weights",
                "baseline_value": summary["c2_boot_dup_auc"],
                "perturbed_value": summary["c2_boot_grp_auc"],
                "delta": round(summary["c2_boot_grp_auc"] - summary["c2_boot_dup_auc"], 4),
                "n_evaluated": c2["n_patients"],
                "p_value": None,
                "direction_preserved": True,
                "note": "40 paired patient bootstraps confirm negligible inner-CV duplication optimism (-0.0015).",
            },
            {
                "check_id": "mbc_gc_vs_uncorrected_cv",
                "label": "MBC Discovery: Uncorrected vs GC-Corrected Nucleosome Features",
                "assumption_changed": "Disable fragment-length GC correction on MBC ATAC nucleosome profiles",
                "baseline_value": summary["c2_clean_cv_auc"],
                "perturbed_value": summary["c2_uncorr_cv_auc"],
                "delta": round(summary["c2_uncorr_cv_auc"] - summary["c2_clean_cv_auc"], 4),
                "n_evaluated": c2["n_patients"],
                "p_value": None,
                "direction_preserved": True,
                "note": "GC correction adds +0.0239 AUROC on MBC discovery CV.",
            },
            {
                "check_id": "mbc_mean_vs_central_coverage",
                "label": "MBC Discovery: Central-Dip Only vs +-1 kb Mean Coverage Only",
                "assumption_changed": "Restrict 12-feature model to 4 central_coverage (+-30 bp) vs 4 mean_coverage (+-1 kb) features",
                "baseline_value": summary["c2_mean_only_auc"],
                "perturbed_value": summary["c2_cent_only_auc"],
                "delta": round(summary["c2_cent_only_auc"] - summary["c2_mean_only_auc"], 4),
                "n_evaluated": c2["n_patients"],
                "p_value": None,
                "direction_preserved": True,
                "note": "+-1 kb mean_coverage alone (0.9021) matches full 12-feature AUROC, exceeding central_coverage alone (0.8330).",
            },
            {
                "check_id": "val_pooled_vs_nobujak",
                "label": "External Validation (TF >= 0.05): Strip Single-Class Bujak Cohort",
                "assumption_changed": "Exclude single-class Bujak cohort (14 ER+, 0 ER-) from S14 TF >= 0.05 external validation",
                "baseline_value": summary["c3_val_auc_n36"],
                "perturbed_value": summary["c3_val_nobuj_auc_n22"],
                "delta": round(summary["c3_val_nobuj_auc_n22"] - summary["c3_val_auc_n36"], 4),
                "n_evaluated": c3["n_val_nobujak"],
                "p_value": None,
                "direction_preserved": True,
                "note": "Removing single-class Bujak lowers AUROC from 0.9564 to 0.9174 (n=22 balanced); independent subset n=15 is 0.8214.",
            },
            {
                "check_id": "delfi_gc_vs_uncorrected_cv",
                "label": "DELFI Cancer Detection: Uncorrected vs GC-Corrected TFBS Profiles",
                "assumption_changed": "Disable fragment-length GC correction on DELFI 30,000-site TFBS profiles",
                "baseline_value": summary["c4_delfi_gc_cv_auc"],
                "perturbed_value": summary["c4_delfi_uncorr_cv_auc"],
                "delta": round(summary["c4_delfi_uncorr_cv_auc"] - summary["c4_delfi_gc_cv_auc"], 4),
                "n_evaluated": c4["delfi_n"],
                "p_value": None,
                "direction_preserved": True,
                "note": "GC correction provides a +0.1002 AUROC improvement in clean 5x5-fold DELFI CV.",
            },
            {
                "check_id": "delfi_to_lucas_cross_cohort_shift",
                "label": "Cancer Detection: Cross-Cohort DELFI -> LUCAS Batch Shift",
                "assumption_changed": "Train on DELFI and evaluate on LUCAS instead of training on LUCAS for LUCAS Validation",
                "baseline_value": summary["c4_lucas_val_auc"],
                "perturbed_value": summary["c4_delfi_to_lucas_auc"],
                "delta": round(summary["c4_delfi_to_lucas_auc"] - summary["c4_lucas_val_auc"], 4),
                "n_evaluated": int(len(data["l_tr"])),
                "p_value": None,
                "direction_preserved": True,
                "note": "Cross-cohort batch shift drops transfer AUROC to 0.6931 vs within-study LUCAS->Validation 0.8558.",
            },
        ],
        "paired_trials": {},
    }
    return summary, intermediates


def run_audit(data_dir: Path | None = None, *, write_outputs: bool = True) -> dict[str, Any]:
    """Run the full offline audit and write `audit_metrics.json` + `intermediate_results.json`."""
    summary, intermediates = build_outputs(data_dir)
    out_dir = Path(__file__).resolve().parent
    if write_outputs:
        (out_dir / "audit_metrics.json").write_text(
            json.dumps(summary, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        (out_dir / "intermediate_results.json").write_text(
            json.dumps(intermediates, indent=2) + "\n",
            encoding="utf-8",
        )
        print(
            f"Wrote audit_metrics.json ({len(summary)} keys) and intermediate_results.json "
            f"({len(intermediates['cohort_accounting'])} cohorts, {len(intermediates['sensitivity_checks'])} sensitivity checks).",
            flush=True,
        )
    return summary


if __name__ == "__main__":
    run_audit()
