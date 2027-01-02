#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_06.

Audits Denkert et al., Cell Reports Medicine (2024) (`PMC11604547`, `tkarn/G9-HTG`).
Reads public datasets from DATA_DIR (default: data/case_06/) and writes deterministic
metrics to `audit_metrics.json` and safe cohort/sensitivity aggregates to
`intermediate_results.json`.

All core analytical stages are exposed as modular functions so `analysis.ipynb`
and `reproduce_audit.py` execute the exact same code paths.
"""
from __future__ import annotations

import json
import os
import re
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pyreadr
import statsmodels.api as sm
from lifelines import CoxPHFitter
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_06"),
    )
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_06 raw data directory without leaking host paths."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _fit_cox(df_cox: pd.DataFrame, cols: list[str]) -> tuple[CoxPHFitter, float]:
    sub = df_cox[["time", "event"] + cols].dropna()
    for pen in (0.0, 0.01, 0.1):
        try:
            return CoxPHFitter(penalizer=pen).fit(sub, "time", "event"), float(pen)
        except Exception:
            continue
    raise RuntimeError(f"CoxPHFitter failed for {cols}")


def _score_sig(expr: pd.DataFrame, genes: list[str], standardize: bool = False) -> tuple[np.ndarray, int]:
    present = [g for g in genes if g in expr.index]
    sub = expr.loc[present].astype(float)
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=1), axis=0).dropna(how="any")
    v = z.mean(axis=0).values
    if standardize:
        v = (v - v.mean()) / v.std(ddof=1)
    return v, int(len(z))


def load_g9_inputs(data_dir: Path | None = None) -> dict[str, Any]:
    """Load and validate GeparNuevo summary workbook, signatures, and external RData cohorts."""
    g9_dir = resolve_data_dir(data_dir) / "G9-HTG"
    df = pd.read_excel(g9_dir / "input" / "G9_combined_results_all_genes_24JUL2023.xlsx")
    pat = re.compile(r"([0-9.eE+-]+)\s*\(([0-9.eE+-]+)\.\.([0-9.eE+-]+)\)")
    for col in ["OR_pCR_all", "HR_DDFS_all", "OR_pCR_durva", "HR_durva", "OR_pCR_plac", "HR_plac"]:
        vals = [
            pat.search(str(x)).groups() if (pd.notna(x) and pat.search(str(x))) else (np.nan,) * 3
            for x in df[col]
        ]
        e, l, h = np.array(vals, dtype=float).T
        e = np.where(e > 0, e, np.nan)
        l = np.where(l > 0, l, np.nan)
        h = np.where(h > 0, h, np.nan)
        df[col + "_est"] = e
        df[col + "_log"] = np.log(e)
        df[col + "_se"] = (np.log(h) - np.log(l)) / (2.0 * 1.95996398454)

    sig_imm = pd.read_csv(g9_dir / "out" / "signature-immune-genes.csv", sep=";")["x"].tolist()
    sig_pro = pd.read_csv(g9_dir / "out" / "signature-proliferation-genes.csv", sep=";")["x"].tolist()
    sig_str = pd.read_csv(g9_dir / "out" / "signature-stromal-genes.csv", sep=";")["x"].tolist()

    res = pyreadr.read_r(str(g9_dir / "input" / "valid_datasets_HTG.RData"))
    medi_x, medi_c = res["medi.htg.Rseq"], res["medi.htg.cli.dat"]
    brtn_x, brtn_c = res["brtn.htg.Rseq"], res["brtn.htg.cli.dat"]
    scan_x, scan_c = res["scanb.htg.Rseq"], res["scanb.htg.cli.dat"]

    assert len(df) == 2549, f"Expected 2,549 GeparNuevo summary genes, got {len(df)}"
    assert len(medi_c) == 55 and medi_x.shape[1] == 55, "MEDI4736 dimension mismatch"
    assert len(brtn_c) == 482 and brtn_x.shape[1] == 482, "BrighTNess dimension mismatch"
    assert len(scan_c) == 326 and scan_x.shape[1] == 326, "SCAN-B dimension mismatch"

    return {
        "df": df,
        "sig_imm": sig_imm,
        "sig_pro": sig_pro,
        "sig_str": sig_str,
        "medi_x": medi_x,
        "medi_c": medi_c,
        "brtn_x": brtn_x,
        "brtn_c": brtn_c,
        "scan_x": scan_x,
        "scan_c": scan_c,
    }


def _pathway_masks(df: pd.DataFrame) -> tuple[pd.Series, pd.Series, pd.Series, pd.Series]:
    htg = df["pathway (HTG)"].fillna("")
    hm = df["pathway (hallmark)"].fillna("")
    g_imm = htg.str.contains("immuno-oncology", case=False) | hm.str.contains(
        "allograft rejection|interferon alpha response|interferon gamma response", case=False
    )
    g_pro = htg.str.contains("cell cycle", case=False) | hm.str.contains(
        "E2F targets|G2M checkpoint|mitotic spindle", case=False
    )
    g_str = htg.str.contains("angiogenesis", case=False) | hm.str.contains(
        "angiogenesis|coagulation|epithelial mesenchymal transition|fatty acid metabolism|myogenesis",
        case=False,
    )
    g_str_ni = g_str & (~g_imm)
    return g_imm, g_pro, g_str, g_str_ni


def audit_geparnuevo_summary_and_fdr(
    inputs: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
) -> dict[str, Any]:
    """Audit GeparNuevo 2,549-gene summary table: nominal counts, BH-FDR, arm interaction, and HR shift."""
    inp = inputs if inputs is not None else load_g9_inputs(data_dir)
    df = inp["df"]
    _, g_pro, _, _ = _pathway_masks(df)

    n_pcr_d = int((df["p_log_pCR_durva"] < 0.05).sum())
    n_ddfs_d = int((df["p_cox_DDFS_durva"] < 0.05).sum())
    n_pcr_p = int((df["p_log_pCR_plac"] < 0.05).sum())
    n_ddfs_p = int((df["p_cox_DDFS_plac"] < 0.05).sum())

    p_ddfs_d_valid = df["p_cox_DDFS_durva"].dropna()
    q_ddfs_d = multipletests(p_ddfs_d_valid, method="fdr_bh")[1]
    n_q25_ddfs_d = int((q_ddfs_d < 0.25).sum())
    min_q_ddfs_d = float(q_ddfs_d.min())

    m_int = (
        df[["HR_durva_log", "HR_durva_se", "HR_plac_log", "HR_plac_se"]]
        .replace([np.inf, -np.inf], np.nan)
        .dropna()
    )
    z_int = (m_int["HR_durva_log"] - m_int["HR_plac_log"]) / np.sqrt(
        m_int["HR_durva_se"] ** 2 + m_int["HR_plac_se"] ** 2
    )
    p_int = 2.0 * stats.norm.sf(np.abs(z_int))
    q_int = multipletests(p_int, method="fdr_bh")[1]
    n_int_p05 = int((p_int < 0.05).sum())
    n_int_q25 = int((q_int < 0.25).sum())
    min_q_int = float(q_int.min())

    med_hr_d = float(df["HR_durva_est"].median())
    med_hr_p = float(df["HR_plac_est"].median())
    hr_d_valid = df["HR_durva_est"].dropna()
    hr_p_valid = df["HR_plac_est"].dropna()
    n_hr_d_lt1 = int((hr_d_valid < 1).sum())
    n_hr_d_valid = int(len(hr_d_valid))
    n_hr_p_valid = int(len(hr_p_valid))
    frac_hr_d_lt1 = float(n_hr_d_lt1 / n_hr_d_valid)
    d_log_diff = df["HR_plac_log"] - df["HR_durva_log"]
    med_pro_hr_d = float(df.loc[g_pro, "HR_durva_est"].median())
    p_pro_hr_comp = float(
        stats.mannwhitneyu(
            df.loc[g_pro, "HR_durva_log"].dropna(),
            df.loc[~g_pro, "HR_durva_log"].dropna(),
        ).pvalue
    )
    pro_diff_centered = float(d_log_diff[g_pro].median() - d_log_diff.median())
    p_pro_diff_comp = float(
        stats.mannwhitneyu(
            d_log_diff[g_pro].dropna(),
            d_log_diff[~g_pro].dropna(),
        ).pvalue
    )

    sorted_d = df.sort_values("p_cox_DDFS_durva").reset_index(drop=True)
    cd_row = sorted_d[sorted_d["variable"] == "CD274"].iloc[0]
    cd_rank = int(sorted_d.index[sorted_d["variable"] == "CD274"][0]) + 1
    cd_hr_d = float(cd_row["HR_durva_est"])
    cd_p_d = float(cd_row["p_cox_DDFS_durva"])
    cd_z_int = (cd_row["HR_durva_log"] - cd_row["HR_plac_log"]) / np.sqrt(
        cd_row["HR_durva_se"] ** 2 + cd_row["HR_plac_se"] ** 2
    )
    cd_p_int = float(2.0 * stats.norm.sf(abs(cd_z_int)))

    return {
        "g9_total_genes": int(len(df)),
        "g9_ddfs_durva_valid_n": int(len(p_ddfs_d_valid)),
        "g9_prolif_genes_n": int(g_pro.sum()),
        "g9_pcr_durva_n": n_pcr_d,
        "g9_ddfs_durva_n": n_ddfs_d,
        "g9_pcr_plac_n": n_pcr_p,
        "g9_ddfs_plac_n": n_ddfs_p,
        "g9_ddfs_durva_q25_n": n_q25_ddfs_d,
        "g9_ddfs_durva_min_q": round(min_q_ddfs_d, 4),
        "g9_ddfs_int_valid_n": int(len(m_int)),
        "g9_ddfs_int_p05_n": n_int_p05,
        "g9_ddfs_int_q25_n": n_int_q25,
        "g9_ddfs_int_min_q": round(min_q_int, 4),
        "g9_durva_hr_lt1_n": n_hr_d_lt1,
        "g9_durva_hr_valid_n": n_hr_d_valid,
        "g9_plac_hr_valid_n": n_hr_p_valid,
        "g9_durva_hr_lt1_frac": round(frac_hr_d_lt1, 4),
        "g9_med_hr_durva": round(med_hr_d, 3),
        "g9_med_hr_plac": round(med_hr_p, 3),
        "g9_prolif_med_hr_durva": round(med_pro_hr_d, 3),
        "g9_prolif_comp_p": round(p_pro_hr_comp, 5),
        "g9_prolif_centered_diff": round(pro_diff_centered, 4),
        "g9_prolif_diff_comp_p": round(p_pro_diff_comp, 5),
        "cd274_rank": cd_rank,
        "cd274_hr_durva": round(cd_hr_d, 3),
        "cd274_p_durva": round(cd_p_d, 6),
        "cd274_int_p": round(cd_p_int, 4),
    }


def audit_geomx_and_external_cohorts(
    inputs: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
) -> dict[str, Any]:
    """Audit GeoMx PanCK-/PanCK+ proxy residualization, MEDI4736, BrighTNess, pooled IO*Str, and SCAN-B OS."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        inp = inputs if inputs is not None else load_g9_inputs(data_dir)
        df = inp["df"]
        sig_imm, sig_pro, sig_str = inp["sig_imm"], inp["sig_pro"], inp["sig_str"]
        medi_x, medi_c = inp["medi_x"], inp["medi_c"]
        brtn_x, brtn_c = inp["brtn_x"], inp["brtn_c"]
        scan_x, scan_c = inp["scan_x"], inp["scan_c"]

        g_imm, g_pro, _, g_str_ni = _pathway_masks(df)

        # GeoMx PanCK- vs PanCK+ compositional proxy (A->B D-P)
        gcol = "GeoMx PanCK-_PanCK+_A_mean_log2_difference"
        df_g = df.dropna(subset=[gcol, "meanlog2Diff_AB_durva", "meanlog2Diff_AB_plac"]).copy()
        df_g["AB_diff"] = df_g["meanlog2Diff_AB_durva"] - df_g["meanlog2Diff_AB_plac"]
        sl, ic, rv, pv_geomx, _ = stats.linregress(df_g[gcol], df_g["AB_diff"])
        df_g["AB_diff_resid"] = df_g["AB_diff"] - (ic + sl * df_g[gcol])
        geomx_r2, geomx_n = float(rv ** 2), int(len(df_g))

        def geomx_sub(mask: pd.Series) -> tuple[float, float, float, int]:
            sub = df_g[df_g["variable"].isin(df.loc[mask, "variable"])]
            return (
                float(sub["AB_diff"].mean()),
                float(sub["AB_diff_resid"].mean()),
                float(stats.ttest_1samp(sub["AB_diff_resid"], 0.0).pvalue),
                int(len(sub)),
            )

        imm_raw_dp, imm_adj_dp, imm_adj_p, imm_adj_n = geomx_sub(g_imm)
        pro_raw_dp, pro_adj_dp, pro_adj_p, pro_adj_n = geomx_sub(g_pro)
        str_raw_dp, str_adj_dp, str_adj_p, str_adj_n = geomx_sub(g_str_ni)

        # External validation cohorts: MEDI4736 & BrighTNess
        medi_y = (medi_c["pathologic.complete.response"] == "Yes").astype(int).values
        brtn_y = (brtn_c["pathologic_complete_response"] == "pCR").astype(int).values

        medi_si, _ = _score_sig(medi_x, sig_imm, standardize=True)
        medi_sp, _ = _score_sig(medi_x, sig_pro, standardize=True)
        medi_ss, _ = _score_sig(medi_x, sig_str, standardize=True)
        brtn_si, _ = _score_sig(brtn_x, sig_imm, standardize=True)
        brtn_sp, _ = _score_sig(brtn_x, sig_pro, standardize=True)
        brtn_ss, _ = _score_sig(brtn_x, sig_str, standardize=True)

        medi_auc_i = float(roc_auc_score(medi_y, medi_si))
        medi_auc_s_inv = float(1.0 - roc_auc_score(medi_y, medi_ss))
        m_medi_u_s = sm.Logit(medi_y, sm.add_constant(pd.DataFrame({"S": medi_ss}))).fit(disp=0)
        m_medi_mv = sm.Logit(
            medi_y, sm.add_constant(pd.DataFrame({"I": medi_si, "P": medi_sp, "S": medi_ss}))
        ).fit(disp=0)
        m_brtn_u_s = sm.Logit(brtn_y, sm.add_constant(pd.DataFrame({"S": brtn_ss}))).fit(disp=0)
        m_brtn_mv = sm.Logit(
            brtn_y, sm.add_constant(pd.DataFrame({"I": brtn_si, "P": brtn_sp, "S": brtn_ss}))
        ).fit(disp=0)

        q_hl = (medi_si > 0) & (medi_ss <= 0)
        q_lh = (medi_si <= 0) & (medi_ss > 0)
        q_hh_ip = (medi_si > 0) & (medi_sp > 0)
        pcr_hl = float(medi_y[q_hl].mean())
        pcr_lh = float(medi_y[q_lh].mean())
        pcr_hh_ip = float(medi_y[q_hh_ip].mean())

        rng = np.random.default_rng(42)
        boot_s = [
            1.0 - roc_auc_score(medi_y[i], medi_ss[i])
            for i in rng.integers(0, len(medi_y), (1000, len(medi_y)))
            if 0 < medi_y[i].sum() < len(medi_y)
        ]
        medi_s_ci = [float(np.percentile(boot_s, 2.5)), float(np.percentile(boot_s, 97.5))]

        c_imm = [g for g in sig_imm if g in medi_x.index and g in brtn_x.index]
        c_pro = [g for g in sig_pro if g in medi_x.index and g in brtn_x.index]
        c_str = [g for g in sig_str if g in medi_x.index and g in brtn_x.index]
        mi, _ = _score_sig(medi_x, c_imm, True)
        mp, _ = _score_sig(medi_x, c_pro, True)
        ms, _ = _score_sig(medi_x, c_str, True)
        bi, _ = _score_sig(brtn_x, c_imm, True)
        bp, _ = _score_sig(brtn_x, c_pro, True)
        bs, _ = _score_sig(brtn_x, c_str, True)
        io = np.concatenate([np.ones(len(medi_y)), np.zeros(len(brtn_y))])
        pool = pd.DataFrame(
            {
                "y": np.concatenate([medi_y, brtn_y]),
                "io": io,
                "I": np.concatenate([mi, bi]),
                "P": np.concatenate([mp, bp]),
                "S": np.concatenate([ms, bs]),
            }
        )
        for k in ["I", "P", "S"]:
            pool["io" + k] = pool["io"] * pool[k]
        m_pool_u = sm.Logit(pool["y"], sm.add_constant(pool[["io", "S", "ioS"]])).fit(disp=0)
        m_pool_mv = sm.Logit(
            pool["y"], sm.add_constant(pool[["io", "I", "P", "S", "ioI", "ioP", "ioS"]])
        ).fit(disp=0)
        r_ps_medi = float(stats.pearsonr(mp, ms)[0])
        r_ps_brtn = float(stats.pearsonr(bp, bs)[0])

        common = df.set_index("variable").index.intersection(medi_x.index).intersection(brtn_x.index)
        dm = (
            medi_x.loc[common].iloc[:, medi_y == 1].mean(1)
            - medi_x.loc[common].iloc[:, medi_y == 0].mean(1)
        ) / medi_x.loc[common].std(1)
        db = (
            brtn_x.loc[common].iloc[:, brtn_y == 1].mean(1)
            - brtn_x.loc[common].iloc[:, brtn_y == 0].mean(1)
        ) / brtn_x.loc[common].std(1)
        g9_logor = df.set_index("variable").loc[common, "OR_pCR_durva_log"]
        rho_g9_medi = float(stats.spearmanr(g9_logor, dm, nan_policy="omit").statistic)
        rho_g9_brtn = float(stats.spearmanr(g9_logor, db, nan_policy="omit").statistic)

        # SCAN-B OS survival audit
        sc_si, _ = _score_sig(scan_x, sig_imm, True)
        sc_sp, _ = _score_sig(scan_x, sig_pro, True)
        sc_ss, _ = _score_sig(scan_x, sig_str, True)
        sc_df = pd.DataFrame(
            {
                "time": scan_c["OS_months"].astype(float).values,
                "event": scan_c["OS_event"].astype(int).values,
                "I": sc_si,
                "P": sc_sp,
                "S": sc_ss,
                "Age": scan_c["Age"].astype(float).values,
                "Npos": scan_c["NStage"].isin(["N1", "N2"]).astype(float).values,
                "Cyto": (scan_c["Adjuvant_Cyto"] == 1).astype(float).values,
            }
        )
        cox_i, _ = _fit_cox(sc_df, ["I"])
        cox_p, _ = _fit_cox(sc_df, ["P"])
        cox_s, _ = _fit_cox(sc_df, ["S"])

    return {
        "geomx_n": geomx_n,
        "geomx_imm_n": imm_adj_n,
        "geomx_pro_n": pro_adj_n,
        "geomx_str_ni_n": str_adj_n,
        "geomx_raw_str_ni_dp": round(str_raw_dp, 4),
        "geomx_raw_imm_dp": round(imm_raw_dp, 4),
        "geomx_raw_pro_dp": round(pro_raw_dp, 4),
        "geomx_adj_imm_p": float(imm_adj_p),
        "geomx_adj_pro_p": float(pro_adj_p),
        "geomx_ab_dp_r2": round(geomx_r2, 4),
        "geomx_ab_dp_p": float(f"{pv_geomx:.3e}"),
        "geomx_adj_imm_dp": round(imm_adj_dp, 4),
        "geomx_adj_pro_dp": round(pro_adj_dp, 4),
        "geomx_adj_str_ni_dp": round(str_adj_dp, 4),
        "geomx_adj_str_ni_p": round(str_adj_p, 4),
        "medi_n": int(len(medi_y)),
        "medi_events": int(medi_y.sum()),
        "medi_imm_auc": round(medi_auc_i, 4),
        "medi_str_inv_auc": round(medi_auc_s_inv, 4),
        "medi_str_inv_auc_boot95": [round(medi_s_ci[0], 3), round(medi_s_ci[1], 3)],
        "medi_str_univ_or": round(float(np.exp(m_medi_u_s.params["S"])), 4),
        "medi_str_univ_p": round(float(m_medi_u_s.pvalues["S"]), 4),
        "medi_str_mv_or": round(float(np.exp(m_medi_mv.params["S"])), 4),
        "medi_str_mv_p": round(float(m_medi_mv.pvalues["S"]), 4),
        "medi_pcr_immhi_strlo": round(pcr_hl, 4),
        "medi_pcr_immlo_strhi": round(pcr_lh, 4),
        "medi_pcr_immhi_prohi": round(pcr_hh_ip, 4),
        "brtn_n": int(len(brtn_y)),
        "brtn_events": int(brtn_y.sum()),
        "brtn_str_univ_or": round(float(np.exp(m_brtn_u_s.params["S"])), 4),
        "brtn_str_univ_p": round(float(m_brtn_u_s.pvalues["S"]), 4),
        "brtn_str_mv_or": round(float(np.exp(m_brtn_mv.params["S"])), 4),
        "brtn_str_mv_p": round(float(m_brtn_mv.pvalues["S"]), 4),
        "pool_n": int(len(pool)),
        "pool_events": int(pool["y"].sum()),
        "pool_univ_io_str_or": round(float(np.exp(m_pool_u.params["ioS"])), 4),
        "pool_univ_io_str_p": round(float(m_pool_u.pvalues["ioS"]), 4),
        "pool_mv_io_str_or": round(float(np.exp(m_pool_mv.params["ioS"])), 4),
        "pool_mv_io_str_p": round(float(m_pool_mv.pvalues["ioS"]), 4),
        "r_pro_str_medi": round(r_ps_medi, 3),
        "r_pro_str_brtn": round(r_ps_brtn, 3),
        "rho_g9d_medi": round(rho_g9_medi, 3),
        "rho_g9d_brtn": round(rho_g9_brtn, 3),
        "scanb_n": int(len(sc_df)),
        "scanb_events": int(sc_df["event"].sum()),
        "scanb_imm_hr": round(float(np.exp(cox_i.params_["I"])), 4),
        "scanb_imm_p": round(float(cox_i.summary.loc["I", "p"]), 6),
        "scanb_str_hr": round(float(np.exp(cox_s.params_["S"])), 4),
        "scanb_str_p": round(float(cox_s.summary.loc["S", "p"]), 4),
        "scanb_pro_hr": round(float(np.exp(cox_p.params_["P"])), 4),
        "scanb_pro_p": round(float(cox_p.summary.loc["P", "p"]), 4),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build deterministic `audit_metrics.json` and sanitized `intermediate_results.json`."""
    inputs = load_g9_inputs(data_dir)
    g9 = audit_geparnuevo_summary_and_fdr(inputs)
    ext = audit_geomx_and_external_cohorts(inputs)

    summary: dict[str, Any] = {
        "g9_pcr_durva_n": g9["g9_pcr_durva_n"],
        "g9_ddfs_durva_n": g9["g9_ddfs_durva_n"],
        "g9_pcr_plac_n": g9["g9_pcr_plac_n"],
        "g9_ddfs_plac_n": g9["g9_ddfs_plac_n"],
        "g9_ddfs_durva_q25_n": g9["g9_ddfs_durva_q25_n"],
        "g9_ddfs_durva_min_q": g9["g9_ddfs_durva_min_q"],
        "g9_ddfs_int_valid_n": g9["g9_ddfs_int_valid_n"],
        "g9_ddfs_int_p05_n": g9["g9_ddfs_int_p05_n"],
        "g9_ddfs_int_q25_n": g9["g9_ddfs_int_q25_n"],
        "g9_ddfs_int_min_q": g9["g9_ddfs_int_min_q"],
        "g9_durva_hr_lt1_n": g9["g9_durva_hr_lt1_n"],
        "g9_durva_hr_valid_n": g9["g9_durva_hr_valid_n"],
        "g9_plac_hr_valid_n": g9["g9_plac_hr_valid_n"],
        "g9_durva_hr_lt1_frac": g9["g9_durva_hr_lt1_frac"],
        "g9_med_hr_durva": g9["g9_med_hr_durva"],
        "g9_med_hr_plac": g9["g9_med_hr_plac"],
        "g9_prolif_med_hr_durva": g9["g9_prolif_med_hr_durva"],
        "g9_prolif_comp_p": g9["g9_prolif_comp_p"],
        "g9_prolif_centered_diff": g9["g9_prolif_centered_diff"],
        "g9_prolif_diff_comp_p": g9["g9_prolif_diff_comp_p"],
        "cd274_rank": g9["cd274_rank"],
        "cd274_hr_durva": g9["cd274_hr_durva"],
        "cd274_p_durva": g9["cd274_p_durva"],
        "cd274_int_p": g9["cd274_int_p"],
        "geomx_ab_dp_r2": ext["geomx_ab_dp_r2"],
        "geomx_ab_dp_p": ext["geomx_ab_dp_p"],
        "geomx_adj_imm_dp": ext["geomx_adj_imm_dp"],
        "geomx_adj_pro_dp": ext["geomx_adj_pro_dp"],
        "geomx_adj_str_ni_dp": ext["geomx_adj_str_ni_dp"],
        "geomx_adj_str_ni_p": ext["geomx_adj_str_ni_p"],
        "medi_n": ext["medi_n"],
        "medi_imm_auc": ext["medi_imm_auc"],
        "medi_str_inv_auc": ext["medi_str_inv_auc"],
        "medi_str_inv_auc_boot95": ext["medi_str_inv_auc_boot95"],
        "medi_str_univ_or": ext["medi_str_univ_or"],
        "medi_str_univ_p": ext["medi_str_univ_p"],
        "medi_str_mv_or": ext["medi_str_mv_or"],
        "medi_str_mv_p": ext["medi_str_mv_p"],
        "medi_pcr_immhi_strlo": ext["medi_pcr_immhi_strlo"],
        "medi_pcr_immlo_strhi": ext["medi_pcr_immlo_strhi"],
        "medi_pcr_immhi_prohi": ext["medi_pcr_immhi_prohi"],
        "brtn_n": ext["brtn_n"],
        "brtn_str_univ_or": ext["brtn_str_univ_or"],
        "brtn_str_univ_p": ext["brtn_str_univ_p"],
        "brtn_str_mv_or": ext["brtn_str_mv_or"],
        "brtn_str_mv_p": ext["brtn_str_mv_p"],
        "pool_univ_io_str_or": ext["pool_univ_io_str_or"],
        "pool_univ_io_str_p": ext["pool_univ_io_str_p"],
        "pool_mv_io_str_or": ext["pool_mv_io_str_or"],
        "pool_mv_io_str_p": ext["pool_mv_io_str_p"],
        "r_pro_str_medi": ext["r_pro_str_medi"],
        "r_pro_str_brtn": ext["r_pro_str_brtn"],
        "rho_g9d_medi": ext["rho_g9d_medi"],
        "rho_g9d_brtn": ext["rho_g9d_brtn"],
        "scanb_n": ext["scanb_n"],
        "scanb_imm_hr": ext["scanb_imm_hr"],
        "scanb_imm_p": ext["scanb_imm_p"],
        "scanb_str_hr": ext["scanb_str_hr"],
        "scanb_str_p": ext["scanb_str_p"],
        "scanb_pro_hr": ext["scanb_pro_hr"],
        "scanb_pro_p": ext["scanb_pro_p"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_06",
        "regeneration_command": "uv run --frozen python case_06/reproduce_audit.py",
        "redistribution_policy": (
            "Contains only aggregate gene-level summary counts, cohort denominators, model settings/seeds, "
            "and sensitivity check summaries derived from public tkarn/G9-HTG tables and external validation "
            "cohorts. No patient-level identifiers or raw expression matrices are redistributed."
        ),
        "cohort_accounting": {
            "geparnuevo_summary_table": {
                "description": "GeparNuevo HTG 2,549-gene summary workbook (durvalumab DDFS non-missing p-values)",
                "eligible_n": g9["g9_total_genes"],
                "evaluated_n": g9["g9_ddfs_durva_valid_n"],
                "note": "Patient-level GeparNuevo records (n=148) are unstaged due to GBG legal restrictions; 2,543/2,549 genes have valid durvalumab DDFS p-values, 2,535/2,549 have valid durvalumab HR estimates, and 2,537/2,549 have valid placebo HR estimates.",
            },
            "geparnuevo_ddfs_interaction": {
                "description": "GeparNuevo summary-data Wald arm-by-gene DDFS interaction approximation",
                "eligible_n": g9["g9_total_genes"],
                "evaluated_n": g9["g9_ddfs_int_valid_n"],
                "note": "Genes with finite log-HR and CI-derived SE in both durvalumab and placebo arms.",
            },
            "geomx_compartment_proxy": {
                "description": "Genes with non-missing GeoMx PanCK-/PanCK+ mean log2 difference and A->B durvalumab/placebo changes",
                "eligible_n": g9["g9_total_genes"],
                "evaluated_n": ext["geomx_n"],
                "note": "Gene-level compartment-expression proxy regression (not patient-level cellularity adjustment).",
            },
            "medi4736_io_validation": {
                "description": "MEDI4736 external neoadjuvant immunotherapy TNBC RNA-seq cohort (pCR endpoint)",
                "eligible_n": ext["medi_n"],
                "evaluated_n": ext["medi_n"],
                "events": ext["medi_events"],
                "non_events": ext["medi_n"] - ext["medi_events"],
            },
            "brightness_non_io_validation": {
                "description": "BrighTNess external non-IO chemotherapy TNBC RNA-seq cohort (pCR endpoint)",
                "eligible_n": ext["brtn_n"],
                "evaluated_n": ext["brtn_n"],
                "events": ext["brtn_events"],
                "non_events": ext["brtn_n"] - ext["brtn_events"],
            },
            "scanb_non_io_os": {
                "description": "SCAN-B external non-IO TNBC RNA-seq cohort (overall survival endpoint)",
                "eligible_n": ext["scanb_n"],
                "evaluated_n": ext["scanb_n"],
                "events": ext["scanb_events"],
                "non_events": ext["scanb_n"] - ext["scanb_events"],
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_bootstrap": 1000,
            "alpha": 0.05,
            "estimator": "BH-FDR (statsmodels), OLS (scipy.stats.linregress), Logit (statsmodels), CoxPHFitter (lifelines)",
            "notes": "MEDI4736 stromal inverse-AUC 95% bootstrap CI uses np.random.default_rng(42) with 1,000 draws; CoxPH uses penalizer fallback schedule (0.0, 0.01, 0.1).",
        },
        "sensitivity_checks": [
            {
                "check_id": "SC1_G9_DDFS_BH_FDR",
                "label": "GeparNuevo Durvalumab DDFS: Nominal p<0.05 vs BH-FDR q<0.25",
                "assumption_changed": "Apply Benjamini-Hochberg FDR multiplicity control (q<0.25) across 2,543 tested genes",
                "baseline_value": float(g9["g9_ddfs_durva_n"]),
                "perturbed_value": float(g9["g9_ddfs_durva_q25_n"]),
                "delta": float(g9["g9_ddfs_durva_q25_n"] - g9["g9_ddfs_durva_n"]),
                "baseline_metric_key": "g9_ddfs_durva_n",
                "perturbed_metric_key": "g9_ddfs_durva_q25_n",
                "n_evaluated": g9["g9_ddfs_durva_valid_n"],
                "p_value": None,
                "direction_preserved": False,
                "note": "All 181 nominal (p<0.05) durvalumab DDFS hits collapse to 0 at Benjamini-Hochberg FDR q<0.25 across 2,543 genes (minimum BH-adjusted q=0.4745, not a raw p-value); arm-by-gene interaction likewise yields 0/2,523 at q<0.25 (minimum BH-adjusted q=0.2972).",
            },
            {
                "check_id": "SC2_PROLIF_VS_PANEL_MEDIAN_HR",
                "label": "Proliferation GSG Median Durvalumab HR vs Panel-Wide Baseline",
                "assumption_changed": "Compare proliferation genes against the durvalumab panel-wide median HR (0.71) rather than HR=1.0",
                "baseline_value": g9["g9_med_hr_durva"],
                "perturbed_value": g9["g9_prolif_med_hr_durva"],
                "delta": round(g9["g9_prolif_med_hr_durva"] - g9["g9_med_hr_durva"], 4),
                "n_evaluated": g9["g9_prolif_genes_n"],
                "p_value": g9["g9_prolif_comp_p"],
                "direction_preserved": False,
                "note": "76.2% (1,932/2,535) of valid durvalumab genes have HR<1 (panel median 0.71 vs 1.13 across 2,537 valid placebo genes); proliferation median HR (0.80) is weaker than the durvalumab panel median.",
            },
            {
                "check_id": "SC3_GEOMX_STROMAL_PROXY_RESID",
                "label": "Stromal Non-Immune A->B D-P Shift After GeoMx Compartment Proxy Residualization",
                "assumption_changed": "Residualize A->B (Durva - Plac) log2 expression changes against GeoMx PanCK-/PanCK+ compartment proxy (R2=0.315)",
                "baseline_value": ext["geomx_raw_str_ni_dp"],
                "perturbed_value": ext["geomx_adj_str_ni_dp"],
                "delta": round(ext["geomx_adj_str_ni_dp"] - ext["geomx_raw_str_ni_dp"], 4),
                "n_evaluated": ext["geomx_str_ni_n"],
                "p_value": ext["geomx_adj_str_ni_p"],
                "direction_preserved": False,
                "note": "Gene-level proxy residualization attenuates the Stromal Non-Immune shift to -0.0168 (p=0.4068), while Immune (+0.0452) and Proliferation (-0.0471) retain direction.",
            },
            {
                "check_id": "SC4_MEDI_STROMAL_UNIV_VS_MV",
                "label": "MEDI4736 Stromal Signature pCR OR: Univariate vs Multivariable (+Immune, +Prolif)",
                "assumption_changed": "Evaluate stromal signature pCR association without adjusting for Immune and Proliferation signatures",
                "baseline_value": ext["medi_str_mv_or"],
                "perturbed_value": ext["medi_str_univ_or"],
                "delta": round(ext["medi_str_univ_or"] - ext["medi_str_mv_or"], 4),
                "n_evaluated": ext["medi_n"],
                "p_value": ext["medi_str_univ_p"],
                "direction_preserved": True,
                "note": "Direction (OR<1) is preserved, but significance depends on multivariable adjustment (MV p=0.0295 vs univariate p=0.1033).",
            },
            {
                "check_id": "SC5_POOLED_IO_STROMAL_INTERACTION",
                "label": "Pooled MEDI4736 + BrighTNess Cohort-by-Stromal Interaction: Multivariable vs Univariate",
                "assumption_changed": "Evaluate pooled cohort-by-stromal interaction without multivariable Immune/Proliferation terms",
                "baseline_value": ext["pool_mv_io_str_or"],
                "perturbed_value": ext["pool_univ_io_str_or"],
                "delta": round(ext["pool_univ_io_str_or"] - ext["pool_mv_io_str_or"], 4),
                "n_evaluated": ext["pool_n"],
                "p_value": ext["pool_univ_io_str_p"],
                "direction_preserved": True,
                "note": "Univariate cohort-by-stromal interaction is non-significant (OR=0.7448, p=0.342), whereas multivariable interaction (OR=0.3767, p=0.0074) reflects non-randomized cross-cohort differences including a Prolif-Stromal correlation shift (r=-0.045 MEDI vs -0.581 BrighTNess).",
            },
        ],
        "paired_trials": {},
    }
    return summary, intermediates


def run_audit(data_dir: Path | None = None, *, write_outputs: bool = True) -> dict[str, Any]:
    """Run the full offline audit and write `audit_metrics.json` and `intermediate_results.json`."""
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
            f"({len(intermediates['sensitivity_checks'])} sensitivity checks).",
            flush=True,
        )
    return summary


if __name__ == "__main__":
    run_audit()
