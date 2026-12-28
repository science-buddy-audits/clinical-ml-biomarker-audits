#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_05.

Audits Cheong et al., Nature Communications (2022) (`PMC8828873`, `hwanglab/Yonsei_gastric_cancer_32genes`).
Reads public datasets from DATA_DIR (default: data/case_05/) and writes deterministic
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
import pyreadr
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.utils import concordance_index
from scipy.io import loadmat
from scipy.stats import chi2 as chi2_dist
from scipy.stats import chi2_contingency, fisher_exact
from sklearn.svm import SVC

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_05"),
    )
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_05 raw data directory without leaking host paths in signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _fit_cox_safe(
    df: pd.DataFrame,
    t_col: str = "T",
    e_col: str = "E",
    strata: list[str] | None = None,
    init_pen: float = 0.0,
) -> tuple[CoxPHFitter, float]:
    for pen in (init_pen, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen)
            cph.fit(df, duration_col=t_col, event_col=e_col, strata=strata)
            if np.all(np.isfinite(cph.summary["coef"].values)):
                return cph, float(pen)
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    raise RuntimeError("CoxPHFitter failed at all penalizers")


def _build_cox_X(d_in: pd.DataFrame, covs: list[str], ref_st: int = 1) -> tuple[pd.DataFrame, pd.DataFrame]:
    d = d_in[["surv_time_m", "vital_sign_1_d"] + covs].dropna().copy()
    if "Regimen" in covs:
        d = d[d["Regimen"] != "NA"].copy()
    X = pd.DataFrame(index=d.index)
    X["T"] = d["surv_time_m"].astype(float)
    X["E"] = d["vital_sign_1_d"].astype(int)
    if "Age" in covs:
        X["Age_gt60"] = (d["Age"].astype(str) == "60older").astype(int)
    if "Stage" in covs:
        st = d["Stage"].astype(str).astype(int)
        for s in (1, 2, 3, 4):
            if s != ref_st and (st == s).any():
                X[f"Stage_{s}"] = (st == s).astype(int)
    if "LaurenType" in covs:
        for v in ("Intestinal", "Mixed", "Other"):
            if (d["LaurenType"].astype(str) == v).any():
                X[f"Lauren_{v}"] = (d["LaurenType"].astype(str) == v).astype(int)
    if "Perineural_Invasion" in covs:
        X["PNI_Pos"] = (d["Perineural_Invasion"].astype(str) == "Positive").astype(int)
    if "group" in covs:
        for g in (2, 3, 4):
            X[f"Group_{g}"] = (d["group"] == g).astype(int)
    if "Regimen" in covs:
        for rn in ("5-FU alone", "5-FU + platinum", "5-FU + others"):
            if (d["Regimen"] == rn).any():
                X[f"Reg_{rn}"] = (d["Regimen"] == rn).astype(int)
    return X, d


def load_matrices(data_dir: Path | None = None) -> dict[str, Any]:
    """Load Yonsei, ACRG, Sohn, TCGA, ComBat, LIBSVM, and BioC MOESM8 inputs."""
    d_dir = resolve_data_dir(data_dir)
    repo = d_dir / "Yonsei_gastric_cancer_32genes"
    supp = d_dir / "supplements" / "PMC8828873"

    df_y = list(pyreadr.read_r(str(repo / "data/data_Yonsei_5Fu_comparison.R")).values())[0].copy()
    df_y["group"] = df_y["group_inof"].astype(str).map({"black": 1, "green": 2, "blue": 3, "red": 4})
    xctx, xrc = df_y["CTx"].values, df_y["Regimen.Code"].values
    reg = np.array(["NA"] * len(df_y), dtype=object)
    reg[xctx == 0] = "None"
    reg[np.isin(xrc, [1, 3, 5])] = "5-FU alone"
    reg[np.isin(xrc, [2, 6])] = "5-FU + platinum"
    reg[np.isin(xrc, [7, 9])] = "5-FU + others"
    df_y["Regimen"] = reg

    m_yon = loadmat(repo / "data/data_Yonsei.mat", squeeze_me=True, struct_as_record=False)["mc_data"]
    m_acrg = loadmat(repo / "data/data_ACRG.mat", squeeze_me=True, struct_as_record=False)["mc_data"]
    m_shon = loadmat(repo / "data/data_Shon_etal.mat", squeeze_me=True, struct_as_record=False)["mc_data"]
    m_call = loadmat(repo / "data/Combat_data_All.mat", squeeze_me=True, struct_as_record=False)["mc_data"]
    m_svm = loadmat(
        repo / "data/RiskPrediction/RiskscoreSVMPred_trn_Yonsei_tst_ALL_thres_25_75__predSVMres.mat",
        squeeze_me=True,
        struct_as_record=False,
    )["mc_SVMreslt"]
    df_rs = pd.read_csv(repo / "data/RiskPrediction/RiskScore_trn_Yonsei_tstALL_RiskScores.txt", sep="\t")
    df_yg = pd.read_csv(repo / "data/ConsensusClustering/Yonsei_4_groupInfo.txt", sep="\t")

    with open(supp / "9_41467_2022_28437_MOESM8_ESM.xlsx.bioc.json", encoding="utf-8") as f:
        moesm8_raw = json.load(f)

    return {
        "df_y": df_y,
        "m_yon": m_yon,
        "m_acrg": m_acrg,
        "m_shon": m_shon,
        "m_call": m_call,
        "m_svm": m_svm,
        "df_rs": df_rs,
        "df_yg": df_yg,
        "moesm8_raw": moesm8_raw,
    }


def evaluate_table1_msi_and_table2_cox(data: dict[str, Any]) -> dict[str, Any]:
    """C1: Recalculate Table 1 MSI chi-square/Fisher exact and Yonsei Table 2 multivariable Cox."""
    msi_tab = np.array([[10, 7, 2, 2], [25, 43, 15, 73]])
    msi_chi2, msi_p, _, _ = chi2_contingency(msi_tab)
    msi_g1_g4_or, msi_g1_g4_p = fisher_exact([[10, 2], [25, 73]])

    df_y = data["df_y"]
    Xt2, _ = _build_cox_X(df_y, ["Age", "Stage", "LaurenType", "Perineural_Invasion", "group"], ref_st=1)
    ct2, _ = _fit_cox_safe(Xt2)
    g2_hr = float(ct2.summary.loc["Group_2", "exp(coef)"])
    g3_hr = float(ct2.summary.loc["Group_3", "exp(coef)"])
    g4_hr = float(ct2.summary.loc["Group_4", "exp(coef)"])

    return {
        "msi_tested_n": int(msi_tab.sum()),
        "msi_high_n": int(msi_tab[0].sum()),
        "msi_low_mss_n": int(msi_tab[1].sum()),
        "table1_msi_chi2": round(float(msi_chi2), 4),
        "table1_msi_p": round(float(msi_p), 6),
        "table1_msi_g1_vs_g4_or": round(float(msi_g1_g4_or), 3),
        "table1_msi_g1_vs_g4_p": float(msi_g1_g4_p),
        "table2_n": int(len(Xt2)),
        "table2_events": int(Xt2["E"].sum()),
        "table2_non_events": int((Xt2["E"] == 0).sum()),
        "table2_g2_hr": round(g2_hr, 4),
        "table2_g3_hr": round(g3_hr, 4),
        "table2_g4_hr": round(g4_hr, 4),
    }


def evaluate_external_prognosis_and_acta2(data: dict[str, Any]) -> dict[str, Any]:
    """C2: External risk-score Cox (pooled, cohort-stratified, TCGA/MOESM8), LIBSVM check, ACTA2 dominance, and Yonsei-Sohn non-overlap."""
    m_yon = data["m_yon"]
    m_acrg = data["m_acrg"]
    m_shon = data["m_shon"]
    m_call = data["m_call"]
    m_svm = data["m_svm"]
    df_rs = data["df_rs"].copy()
    df_yg = data["df_yg"]

    shon_ids = {str(x).strip() for x in m_shon.pID}

    def label_cohort(pid: Any) -> str:
        s = str(pid).strip()
        if s.startswith("TCGA-"):
            return "TCGA"
        if s in shon_ids or s.startswith(("KG", "KS_", "KU", "Y")) or "_T" in s:
            return "Sohn"
        return "ACRG"

    df_rs["cohort"] = df_rs["pID"].apply(label_cohort)
    sub_rs = df_rs[["OS_m", "OS_status", "Risk_Score", "cohort"]].dropna().copy()
    sub_rs = sub_rs[sub_rs["OS_m"] > 0]

    c_pool, _ = _fit_cox_safe(sub_rs[["OS_m", "OS_status", "Risk_Score"]], "OS_m", "OS_status")
    c_strat, _ = _fit_cox_safe(sub_rs, "OS_m", "OS_status", strata=["cohort"])
    rs_pool_hr = float(c_pool.summary.loc["Risk_Score", "exp(coef)"])
    rs_strat_hr = float(c_strat.summary.loc["Risk_Score", "exp(coef)"])
    rs_strat_p = float(c_strat.summary.loc["Risk_Score", "p"])

    coh_res: dict[str, dict[str, Any]] = {}
    for coh, gdf in sub_rs.groupby("cohort"):
        cg, _ = _fit_cox_safe(gdf[["OS_m", "OS_status", "Risk_Score"]], "OS_m", "OS_status")
        hr_u = float(cg.summary.loc["Risk_Score", "exp(coef)"])
        p_u = float(cg.summary.loc["Risk_Score", "p"])
        sd = float(gdf["Risk_Score"].std())
        ci = float(concordance_index(gdf["OS_m"], -gdf["Risk_Score"], gdf["OS_status"]))
        coh_res[str(coh)] = {
            "n": int(len(gdf)),
            "ev": int(gdf["OS_status"].sum()),
            "hr_u": hr_u,
            "hr_sd": hr_u**sd,
            "p": p_u,
            "c": ci,
        }

    # Parse BioC MOESM8 TCGA risk scores & check Combat_data_All reproducibility
    txt8 = data["moesm8_raw"][0]["documents"][0]["passages"][1]["text"]
    rows8 = [[c.strip() for c in r.strip().split("\u2028") if c.strip()] for r in txt8.split("\u2029") if r.strip()][1:]
    dm8 = pd.DataFrame([r for r in rows8[1:] if len(r) == len(rows8[0])], columns=rows8[0])
    dm8["T"] = pd.to_numeric(dm8.iloc[:, 1], errors="coerce")
    dm8["E"] = pd.to_numeric(dm8.iloc[:, 2], errors="coerce")
    dm8["RS"] = pd.to_numeric(dm8.iloc[:, 3], errors="coerce")
    dm8 = dm8.dropna(subset=["T", "E", "RS"])
    dm8 = dm8[dm8["T"] > 0]
    c_m8, _ = _fit_cox_safe(dm8[["T", "E", "RS"]], "T", "E")
    m8_hr = float(c_m8.summary.loc["RS", "exp(coef)"])
    m8_p = float(c_m8.summary.loc["RS", "p"])
    m8_merge = dm8.merge(df_rs[df_rs["cohort"] == "TCGA"], left_on=rows8[0][0], right_on="pID", how="inner")
    m8_repo_r = float(m8_merge["RS"].corr(m8_merge["Risk_Score"]))

    mdl = m_svm.model
    SVs = mdl.SVs.toarray() if hasattr(mdl.SVs, "toarray") else np.asarray(mdl.SVs)
    w_lib = mdl.sv_coef.reshape(-1) @ SVs
    b_lib = -float(mdl.rho)
    if int(mdl.Label[0]) == -1:
        w_lib, b_lib = -w_lib, -b_lib
    pred_call = m_call.Xtst @ w_lib + b_lib
    call_sorted_r = float(np.corrcoef(np.sort(pred_call), np.sort(m_svm.PredVal))[0, 1])
    call_sorted_max_diff = float(np.max(np.abs(np.sort(pred_call) - np.sort(m_svm.PredVal))))

    # Leakage-free Z-score SVM & ACTA2 single-gene dominance
    y_genes = [str(x).strip() for x in m_yon.gene]
    a_genes = [str(x).strip() for x in m_acrg.gene]
    s_genes = [str(x).strip() for x in m_shon.gene]
    yg_map = dict(zip(df_yg.iloc[:, 0].astype(str).str.strip(), df_yg.iloc[:, 1].astype(str).str.strip()))
    y_col = np.array([yg_map[str(p).strip()] for p in m_yon.pID])
    mask14 = np.isin(y_col, ["black", "red"])
    y_bin = np.where(y_col[mask14] == "red", 1, -1)

    def zsc(M: np.ndarray) -> np.ndarray:
        return (M - M.mean(axis=0)) / M.std(axis=0, ddof=1)

    Xy_z = zsc(m_yon.X)
    Xa_z = zsc(m_acrg.X[:, [a_genes.index(g) for g in y_genes]])
    Xs_z = zsc(m_shon.X[:, [s_genes.index(g) for g in y_genes]])
    acta_i = y_genes.index("ACTA2")
    no_acta = [i for i in range(32) if i != acta_i]
    svm32 = SVC(kernel="linear", C=1.0).fit(Xy_z[mask14], y_bin)
    svm31 = SVC(kernel="linear", C=1.0).fit(Xy_z[mask14][:, no_acta], y_bin)

    z_res: dict[str, dict[str, Any]] = {}
    for nm, Xz, sv in (("ACRG", Xa_z, m_acrg.surv), ("Sohn", Xs_z, m_shon.surv)):
        v = (~np.isnan(sv[:, 0])) & (~np.isnan(sv[:, 1])) & (sv[:, 0] > 0)
        T, E = sv[v, 0], sv[v, 1]
        s32 = svm32.decision_function(Xz[v])
        s32 = (s32 - s32.mean()) / s32.std()
        s31 = svm31.decision_function(Xz[v][:, no_acta])
        s31 = (s31 - s31.mean()) / s31.std()
        sa = Xz[v, acta_i]
        sa = (sa - sa.mean()) / sa.std()
        c32, _ = _fit_cox_safe(pd.DataFrame({"T": T, "E": E, "S": s32}))
        ca, _ = _fit_cox_safe(pd.DataFrame({"T": T, "E": E, "S": sa}))
        cj, _ = _fit_cox_safe(pd.DataFrame({"T": T, "E": E, "ACTA2": sa, "SVM31": s31}))
        z_res[nm] = {
            "n": int(v.sum()),
            "events": int(E.sum()),
            "svm32_hr": float(c32.summary.loc["S", "exp(coef)"]),
            "svm32_p": float(c32.summary.loc["S", "p"]),
            "acta_hr": float(ca.summary.loc["S", "exp(coef)"]),
            "acta_p": float(ca.summary.loc["S", "p"]),
            "j_acta_hr": float(cj.summary.loc["ACTA2", "exp(coef)"]),
            "j_acta_p": float(cj.summary.loc["ACTA2", "p"]),
            "j_svm31_hr": float(cj.summary.loc["SVM31", "exp(coef)"]),
            "j_svm31_p": float(cj.summary.loc["SVM31", "p"]),
        }

    # Yonsei-Sohn non-overlap benchmark
    Xy_gz = (Xy_z - Xy_z.mean(1, keepdims=True)) / Xy_z.std(1, keepdims=True)
    Xs_gz = (Xs_z - Xs_z.mean(1, keepdims=True)) / Xs_z.std(1, keepdims=True)
    c_ys = (Xy_gz @ Xs_gz.T) / 32.0
    c_yy = (Xy_gz @ Xy_gz.T) / 32.0
    np.fill_diagonal(c_yy, -2.0)
    ys_med_max, yy_med_max = float(np.median(c_ys.max(0))), float(np.median(c_yy.max(0)))

    return {
        "ext_rs_n": int(len(sub_rs)),
        "ext_rs_events": int(sub_rs["OS_status"].sum()),
        "ext_rs_non_events": int((sub_rs["OS_status"] == 0).sum()),
        "ext_rs_pooled_hr": round(rs_pool_hr, 4),
        "ext_rs_strat_hr": round(rs_strat_hr, 4),
        "ext_rs_strat_p": float(f"{rs_strat_p:.3e}"),
        "tcga_n": coh_res["TCGA"]["n"],
        "tcga_events": coh_res["TCGA"]["ev"],
        "tcga_repo_hr": round(coh_res["TCGA"]["hr_u"], 4),
        "tcga_repo_p": round(coh_res["TCGA"]["p"], 4),
        "tcga_moesm8_n": int(len(dm8)),
        "tcga_moesm8_hr": round(m8_hr, 4),
        "tcga_moesm8_p": round(m8_p, 4),
        "moesm8_vs_repo_tcga_r": round(m8_repo_r, 4),
        "combat_all_sorted_predval_r": round(call_sorted_r, 6),
        "combat_all_sorted_predval_max_diff": float(f"{call_sorted_max_diff:.3e}"),
        "acrg_n": z_res["ACRG"]["n"],
        "acrg_events": z_res["ACRG"]["events"],
        "acrg_acta2_hr_sd": round(z_res["ACRG"]["acta_hr"], 4),
        "acrg_joint_svm31_hr": round(z_res["ACRG"]["j_svm31_hr"], 4),
        "acrg_joint_svm31_p": round(z_res["ACRG"]["j_svm31_p"], 4),
        "yonsei_sohn_med_max_r": round(ys_med_max, 4),
        "within_yonsei_med_max_r": round(yy_med_max, 4),
    }


def evaluate_adjuvant_chemo_interaction(data: dict[str, Any]) -> dict[str, Any]:
    """C3: Pooled Group x Regimen LRTs and Group 3 / Group 1 5-FU+Pt sensitivity & LOO checks."""
    df_y = data["df_y"]
    Xa_no, _ = _build_cox_X(df_y, ["Age", "Stage", "LaurenType", "Perineural_Invasion", "group", "Regimen"], ref_st=1)
    Xa_fup = Xa_no.copy()
    for g in (2, 3, 4):
        Xa_fup[f"G{g}_x_fup"] = Xa_fup[f"Group_{g}"] * Xa_fup["Reg_5-FU + platinum"]
    Xa_all = Xa_no.copy()
    for g in (2, 3, 4):
        for rn in ("Reg_5-FU alone", "Reg_5-FU + platinum", "Reg_5-FU + others"):
            Xa_all[f"G{g}_x_{rn}"] = Xa_all[f"Group_{g}"] * Xa_all[rn]

    c_ano, _ = _fit_cox_safe(Xa_no)
    c_afup, _ = _fit_cox_safe(Xa_fup)
    c_aall, _ = _fit_cox_safe(Xa_all)
    lrt_fup = float(2 * (c_afup.log_likelihood_ - c_ano.log_likelihood_))
    p_lrt_fup = float(chi2_dist.sf(lrt_fup, 3))
    lrt_all = float(2 * (c_aall.log_likelihood_ - c_ano.log_likelihood_))
    p_lrt_all = float(chi2_dist.sf(lrt_all, 9))

    sub3 = df_y[df_y["group"] == 3].copy()
    X3_full, d3_full = _build_cox_X(sub3, ["Age", "Stage", "LaurenType", "Perineural_Invasion", "Regimen"], ref_st=1)
    c3_full, _ = _fit_cox_safe(X3_full)
    g3_fup_hr = float(c3_full.summary.loc["Reg_5-FU + platinum", "exp(coef)"])
    g3_fup_p = float(c3_full.summary.loc["Reg_5-FU + platinum", "p"])

    sp3 = d3_full[d3_full["Regimen"].isin(["None", "5-FU + platinum"])].copy()
    sp3["fup"] = (sp3["Regimen"] == "5-FU + platinum").astype(int)
    c3_un, _ = _fit_cox_safe(sp3[["surv_time_m", "vital_sign_1_d", "fup"]], "surv_time_m", "vital_sign_1_d")
    g3_un_hr = float(c3_un.summary.loc["fup", "exp(coef)"])
    g3_un_p = float(c3_un.summary.loc["fup", "p"])

    X3_23, _ = _build_cox_X(
        sub3[sub3["Stage"].astype(str).isin(["2", "3"])],
        ["Age", "Stage", "LaurenType", "Perineural_Invasion", "Regimen"],
        ref_st=2,
    )
    c3_23, _ = _fit_cox_safe(X3_23)
    g3_23_hr = float(c3_23.summary.loc["Reg_5-FU + platinum", "exp(coef)"])
    g3_23_p = float(c3_23.summary.loc["Reg_5-FU + platinum", "p"])
    loo3_ns = sum(
        _fit_cox_safe(X3_23.drop(index=i), init_pen=1e-4)[0].summary.loc["Reg_5-FU + platinum", "p"] >= 0.05
        for i in X3_23.index[X3_23["Reg_5-FU + platinum"] == 1]
    )

    sub1 = df_y[df_y["group"] == 1].copy()
    X1_23, _ = _build_cox_X(
        sub1[sub1["Stage"].astype(str).isin(["2", "3"])],
        ["Age", "Stage", "LaurenType", "Perineural_Invasion", "Regimen"],
        ref_st=2,
    )
    c1_23, _ = _fit_cox_safe(X1_23)
    g1_23_hr = float(c1_23.summary.loc["Reg_5-FU + platinum", "exp(coef)"])
    g1_23_p = float(c1_23.summary.loc["Reg_5-FU + platinum", "p"])

    return {
        "adjuvant_pooled_n": int(len(Xa_no)),
        "adjuvant_pooled_events": int(Xa_no["E"].sum()),
        "adjuvant_pooled_non_events": int((Xa_no["E"] == 0).sum()),
        "g3_full_n": int(len(X3_full)),
        "g3_full_events": int(X3_full["E"].sum()),
        "g3_full_non_events": int((X3_full["E"] == 0).sum()),
        "g3_s23_n": int(len(X3_23)),
        "g3_s23_events": int(X3_23["E"].sum()),
        "g3_s23_non_events": int((X3_23["E"] == 0).sum()),
        "lrt_fup_df3_p": round(p_lrt_fup, 4),
        "lrt_all_df9_p": round(p_lrt_all, 4),
        "g3_fup_full_hr": round(g3_fup_hr, 4),
        "g3_fup_full_p": round(g3_fup_p, 4),
        "g3_fup_unadj_hr": round(g3_un_hr, 4),
        "g3_fup_unadj_p": round(g3_un_p, 4),
        "g3_fup_s23_hr": round(g3_23_hr, 4),
        "g3_fup_s23_p": round(g3_23_p, 4),
        "g3_s23_loo_ns": int(loo3_ns),
        "g1_fup_s23_hr": round(g1_23_hr, 4),
        "g1_fup_s23_p": round(g1_23_p, 4),
    }


def evaluate_ici_response_table(data: dict[str, Any] | None = None) -> dict[str, Any]:
    """Fig. 4 ICI response 2x4 chi-square and Groups 1+3 vs 2+4 Fisher exact odds ratio (published counts, n=90)."""
    _ = data
    ici_tab = np.array([[10, 2, 7, 4], [11, 22, 7, 27]])
    _, ici_p, _, _ = chi2_contingency(ici_tab)
    ici_or, _ = fisher_exact([[17, 6], [18, 49]])
    return {
        "ici_n": int(ici_tab.sum()),
        "ici_responders": int(ici_tab[0].sum()),
        "ici_non_responders": int(ici_tab[1].sum()),
        "ici_chi2_p": round(float(ici_p), 6),
        "ici_fisher_or": round(float(ici_or), 4),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_05 analyses and return (audit_metrics, intermediate_results)."""
    warnings.filterwarnings("ignore")
    data = load_matrices(data_dir)
    c1 = evaluate_table1_msi_and_table2_cox(data)
    c2 = evaluate_external_prognosis_and_acta2(data)
    c3 = evaluate_adjuvant_chemo_interaction(data)
    c4 = evaluate_ici_response_table(data)

    summary: dict[str, Any] = {
        "acrg_acta2_hr_sd": c2["acrg_acta2_hr_sd"],
        "acrg_joint_svm31_hr": c2["acrg_joint_svm31_hr"],
        "acrg_joint_svm31_p": c2["acrg_joint_svm31_p"],
        "combat_all_sorted_predval_max_diff": c2["combat_all_sorted_predval_max_diff"],
        "combat_all_sorted_predval_r": c2["combat_all_sorted_predval_r"],
        "ext_rs_n": c2["ext_rs_n"],
        "ext_rs_pooled_hr": c2["ext_rs_pooled_hr"],
        "ext_rs_strat_hr": c2["ext_rs_strat_hr"],
        "ext_rs_strat_p": c2["ext_rs_strat_p"],
        "g1_fup_s23_hr": c3["g1_fup_s23_hr"],
        "g1_fup_s23_p": c3["g1_fup_s23_p"],
        "g3_fup_full_hr": c3["g3_fup_full_hr"],
        "g3_fup_full_p": c3["g3_fup_full_p"],
        "g3_fup_s23_hr": c3["g3_fup_s23_hr"],
        "g3_fup_s23_p": c3["g3_fup_s23_p"],
        "g3_fup_unadj_p": c3["g3_fup_unadj_p"],
        "g3_s23_loo_ns": c3["g3_s23_loo_ns"],
        "ici_chi2_p": c4["ici_chi2_p"],
        "ici_fisher_or": c4["ici_fisher_or"],
        "lrt_all_df9_p": c3["lrt_all_df9_p"],
        "lrt_fup_df3_p": c3["lrt_fup_df3_p"],
        "moesm8_vs_repo_tcga_r": c2["moesm8_vs_repo_tcga_r"],
        "table1_msi_chi2": c1["table1_msi_chi2"],
        "table1_msi_g1_vs_g4_or": c1["table1_msi_g1_vs_g4_or"],
        "table1_msi_p": c1["table1_msi_p"],
        "table2_g2_hr": c1["table2_g2_hr"],
        "table2_g3_hr": c1["table2_g3_hr"],
        "table2_g4_hr": c1["table2_g4_hr"],
        "table2_n": c1["table2_n"],
        "tcga_moesm8_hr": c2["tcga_moesm8_hr"],
        "tcga_moesm8_p": c2["tcga_moesm8_p"],
        "tcga_repo_hr": c2["tcga_repo_hr"],
        "tcga_repo_p": c2["tcga_repo_p"],
        "within_yonsei_med_max_r": c2["within_yonsei_med_max_r"],
        "yonsei_sohn_med_max_r": c2["yonsei_sohn_med_max_r"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_05",
        "regeneration_command": "uv run --frozen python case_05/reproduce_audit.py",
        "redistribution_policy": (
            "Public safe aggregates only (cohort counts, model settings, and sensitivity deltas). "
            "No patient identifiers or controlled-access EGA immunotherapy records are redistributed."
        ),
        "cohort_accounting": {
            "table1_msi_tested": {
                "description": "Printed Table 1 MSI-tested Yonsei subset (N=177 of 567 patients across Groups 1-4).",
                "eligible_n": c1["msi_tested_n"],
                "evaluated_n": c1["msi_tested_n"],
                "events": c1["msi_high_n"],
                "non_events": c1["msi_low_mss_n"],
            },
            "yonsei_table2_cox": {
                "description": "Yonsei multivariable Cox survival cohort with complete Age, Stage, LaurenType, PNI, and molecular group.",
                "eligible_n": c1["table2_n"],
                "evaluated_n": c1["table2_n"],
                "events": c1["table2_events"],
                "non_events": c1["table2_non_events"],
            },
            "external_validation_pooled": {
                "description": "External validation cohorts (ACRG 300, Sohn 266, TCGA 389) with positive OS time and non-missing risk score.",
                "eligible_n": c2["ext_rs_n"],
                "evaluated_n": c2["ext_rs_n"],
                "events": c2["ext_rs_events"],
                "non_events": c2["ext_rs_non_events"],
            },
            "adjuvant_pooled_interaction": {
                "description": "Yonsei adjuvant chemotherapy cohort with non-missing regimen and clinical covariates (Groups 1-4).",
                "eligible_n": c3["adjuvant_pooled_n"],
                "evaluated_n": c3["adjuvant_pooled_n"],
                "events": c3["adjuvant_pooled_events"],
                "non_events": c3["adjuvant_pooled_non_events"],
            },
            "group3_adjuvant_full": {
                "description": "Yonsei Group 3 adjuvant chemotherapy subset (all stages, complete clinical covariates).",
                "eligible_n": c3["g3_full_n"],
                "evaluated_n": c3["g3_full_n"],
                "events": c3["g3_full_events"],
                "non_events": c3["g3_full_non_events"],
            },
            "group3_adjuvant_stage23": {
                "description": "Yonsei Group 3 Stage II-III restricted adjuvant chemotherapy sensitivity cohort (17 5-FU+Pt treated patients).",
                "eligible_n": c3["g3_s23_n"],
                "evaluated_n": c3["g3_s23_n"],
                "events": c3["g3_s23_events"],
                "non_events": c3["g3_s23_non_events"],
            },
            "ici_response_published_counts": {
                "description": "Published Fig. 4 ICI response counts (n=90; raw EGA EGAD00001008091 controlled-access).",
                "eligible_n": c4["ici_n"],
                "evaluated_n": c4["ici_n"],
                "events": c4["ici_responders"],
                "non_events": c4["ici_non_responders"],
            },
        },
        "model_settings_and_seeds": {
            "estimator": "CoxPHFitter (penalizer schedule [0.0, 0.01, 0.1]; 1e-4 for Stage II-III LOO) + linear SVC(C=1.0)",
            "regularization": "Cox penalizer=0.0 primary (1e-4 in Group 3 Stage II-III LOO); Linear SVM C=1.0",
            "metric_scale": "Hazard Ratio (per unit or per SD), Pearson chi-square p-value, Pearson r",
            "notes": "All Cox PH, chi-square, Fisher exact, and linear SVM calculations are deterministic.",
        },
        "sensitivity_checks": [
            {
                "check_id": "ext_pooled_vs_cohort_stratified_cox",
                "label": "External Validation: Cohort-Stratified vs Pooled Cox HR",
                "assumption_changed": "Stratify baseline hazard by cohort (ACRG, Sohn, TCGA) to adjust for cohort-level baseline differences",
                "baseline_value": summary["ext_rs_pooled_hr"],
                "perturbed_value": summary["ext_rs_strat_hr"],
                "delta": round(summary["ext_rs_strat_hr"] - summary["ext_rs_pooled_hr"], 4),
                "n_evaluated": c2["ext_rs_n"],
                "p_value": summary["ext_rs_strat_p"],
                "direction_preserved": True,
                "note": "Prognostic gradient persists under cohort stratification (HR=1.0584, p=2.17e-7).",
            },
            {
                "check_id": "acrg_svm31_conditional_on_acta2",
                "label": "ACRG: Remaining 31-Gene SVM Conditional on Single-Gene ACTA2",
                "assumption_changed": "Adjust 31-gene non-ACTA2 linear SVM for single-gene ACTA2 expression in joint Cox model",
                "baseline_value": summary["acrg_acta2_hr_sd"],
                "perturbed_value": summary["acrg_joint_svm31_hr"],
                "delta": round(summary["acrg_joint_svm31_hr"] - summary["acrg_acta2_hr_sd"], 4),
                "n_evaluated": c2["acrg_n"],
                "p_value": summary["acrg_joint_svm31_p"],
                "direction_preserved": False,
                "note": "Conditional on ACTA2 (HR/SD=1.5171), the remaining 31-gene SVM adds negligible signal (HR=1.007, p=0.9415).",
            },
            {
                "check_id": "tcga_repo_vs_moesm8_divergence",
                "label": "Within-TCGA: Repo Risk Score vs MOESM8 Risk Score",
                "assumption_changed": "Evaluate TCGA OS using repo risk scores vs supplementary MOESM8 risk scores",
                "baseline_value": summary["tcga_repo_hr"],
                "perturbed_value": summary["tcga_moesm8_hr"],
                "delta": round(summary["tcga_moesm8_hr"] - summary["tcga_repo_hr"], 4),
                "n_evaluated": c2["tcga_n"],
                "p_value": summary["tcga_repo_p"],
                "direction_preserved": True,
                "note": "Both within-TCGA Cox models are non-significant (repo p=0.1139, MOESM8 p=0.0837) and correlate at r=0.2317.",
            },
            {
                "check_id": "g3_fup_full_vs_stage23",
                "label": "Group 3 5-FU+Pt: Full Adjusted vs Stage II-III Restricted Cox",
                "assumption_changed": "Restrict Group 3 adjuvant 5-FU+Pt Cox model to Stage II-III patients",
                "baseline_value": summary["g3_fup_full_hr"],
                "perturbed_value": summary["g3_fup_s23_hr"],
                "delta": round(summary["g3_fup_s23_hr"] - summary["g3_fup_full_hr"], 4),
                "n_evaluated": c3["g3_s23_n"],
                "p_value": summary["g3_fup_s23_p"],
                "direction_preserved": True,
                "note": "Restricting to Stage II-III attenuates significance from p=0.0433 to p=0.0866 (17/17 treated LOO deletions p>=0.05).",
            },
            {
                "check_id": "g3_fup_full_vs_unadjusted",
                "label": "Group 3 5-FU+Pt: Full Adjusted vs Unadjusted Cox",
                "assumption_changed": "Remove clinical covariates (Age, Stage, LaurenType, PNI) from Group 3 5-FU+Pt vs None Cox model",
                "baseline_value": summary["g3_fup_full_hr"],
                "perturbed_value": c3["g3_fup_unadj_hr"],
                "delta": round(c3["g3_fup_unadj_hr"] - summary["g3_fup_full_hr"], 4),
                "n_evaluated": c3["g3_full_n"],
                "p_value": summary["g3_fup_unadj_p"],
                "direction_preserved": True,
                "note": "Unadjusted Group 3 5-FU+Pt vs None is non-significant (p=0.1421).",
            },
            {
                "check_id": "adjuvant_fup_vs_omnibus_lrt",
                "label": "Adjuvant Interaction: 5-FU+Pt (df=3) vs Omnibus 4-Regimen (df=9) LRT",
                "assumption_changed": "Test omnibus Group x 4-regimen interaction (df=9) instead of targeted Group x 5-FU+Pt (df=3)",
                "baseline_value": summary["lrt_fup_df3_p"],
                "perturbed_value": summary["lrt_all_df9_p"],
                "delta": round(summary["lrt_all_df9_p"] - summary["lrt_fup_df3_p"], 4),
                "n_evaluated": c3["adjuvant_pooled_n"],
                "p_value": summary["lrt_all_df9_p"],
                "direction_preserved": False,
                "note": "Targeted 5-FU+Pt interaction reproduces (p=0.0140), whereas omnibus 4-regimen interaction is borderline (p=0.0684).",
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
