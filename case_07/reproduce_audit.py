#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_07.

Audits Lehmann et al., Nature Communications (2021) (`PMC8560912`, `TransBioInfoLab/TNBC_analysis`).
Reads public datasets from DATA_DIR (default: data/case_07/) and writes deterministic
metrics to `audit_metrics.json` and safe cohort/sensitivity aggregates to
`intermediate_results.json`.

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
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_07"),
    )
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_07 raw data directory without leaking host paths."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _fit_cox(df: pd.DataFrame, dur_col: str, ev_col: str, label: str) -> CoxPHFitter:
    for pen in (0.0, 0.01, 0.1):
        try:
            return CoxPHFitter(penalizer=pen).fit(df, duration_col=dur_col, event_col=ev_col)
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    raise RuntimeError(f"CoxPH failed to converge for {label}")


def _depmap_scan(y_mat: np.ndarray, c_mat: np.ndarray, n_perm: int = 0) -> dict[str, Any]:
    mask = ~np.isnan(y_mat)
    n = mask.sum(axis=1)
    y_mean = np.nanmean(y_mat, axis=1, keepdims=True)
    dy = y_mat - y_mean
    ssy = np.nansum(dy ** 2, axis=1)

    def eval_c(cm: np.ndarray) -> tuple[int, int, int, float]:
        u_p05 = np.zeros(y_mat.shape[0], dtype=bool)
        u_f10 = np.zeros(y_mat.shape[0], dtype=bool)
        u_f05 = np.zeros(y_mat.shape[0], dtype=bool)
        min_fdr = 1.0
        for j in range(cm.shape[1]):
            xm = np.where(mask, cm[:, j][None, :], np.nan)
            dx = xm - np.nanmean(xm, axis=1, keepdims=True)
            den = np.sqrt(np.nansum(dx ** 2, axis=1) * ssy)
            r = np.where(den > 0, np.nansum(dx * dy, axis=1) / den, np.nan)
            tv = r * np.sqrt((n - 2) / np.maximum(1.0 - r ** 2, 1e-15))
            pv = 2.0 * stats.t.sf(np.abs(tv), df=n - 2)
            ok = (n >= 4) & np.isfinite(pv)
            fdr = np.full_like(pv, np.nan)
            if ok.any():
                fdr[ok] = multipletests(pv[ok], method="fdr_bh")[1]
                min_fdr = min(min_fdr, float(np.nanmin(fdr[ok])))
            u_p05 |= ok & (pv < 0.05)
            u_f10 |= ok & (fdr < 0.10)
            u_f05 |= ok & (fdr < 0.05)
        return int(u_p05.sum()), int(u_f10.sum()), int(u_f05.sum()), float(min_fdr)

    raw, f10, f05, mfdr = eval_c(c_mat)
    perm_mean, perm_sd = None, None
    if n_perm > 0:
        rng = np.random.default_rng(42)
        counts = [eval_c(c_mat[rng.permutation(c_mat.shape[0])])[0] for _ in range(n_perm)]
        perm_mean, perm_sd = float(np.mean(counts)), float(np.std(counts, ddof=1))
    return {
        "raw_p05": raw,
        "fdr10": f10,
        "fdr05": f05,
        "min_fdr": mfdr,
        "perm_mean": perm_mean,
        "perm_sd": perm_sd,
    }


def _load_tcga_table(repo: Path) -> pd.DataFrame:
    s2 = repo / "data/Table_S2_TNBCsubtype clinical information and signatures.xlsx"
    tcga = pd.read_excel(s2, sheet_name="A-TCGA_TNBC_subtype")
    tcga = tcga[tcga["patient"].notna() & tcga["subtype"].isin(["BL1", "BL2", "M", "LAR"])].copy()
    for c in [
        "Age",
        "PFI.time",
        "PFI",
        "OS.time",
        "OS",
        "M",
        "xCell_ImmuneScore",
        "ESTIMATEScore",
        "MutationalLoad_0_low_1_high",
    ]:
        tcga[c] = pd.to_numeric(tcga[c], errors="coerce")
    return tcga


def audit_mesenchymal_biology_and_prc2(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit TCGA M-subtype immune-cold TIME/xCell, GISTIC2 B2M deletions, and cell-line PRC2i HLA-B induction."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        repo = resolve_data_dir(data_dir) / "TNBC_analysis"
        tcga = _load_tcga_table(repo)

        # 1. TCGA Immune-cold TIME_CLASS & xCell/ESTIMATE
        tc = tcga[tcga["TIME_CLASS"].notna()].copy()
        m_cold = int(tc[tc["subtype"] == "M"]["TIME_CLASS"].isin(["ID", "MR"]).sum())
        m_tot = int((tc["subtype"] == "M").sum())
        o_cold = int(tc[tc["subtype"] != "M"]["TIME_CLASS"].isin(["ID", "MR"]).sum())
        o_tot = int((tc["subtype"] != "M").sum())
        p_time = float(stats.fisher_exact([[m_cold, m_tot - m_cold], [o_cold, o_tot - o_cold]])[1])
        m_cold_prop = m_cold / m_tot

        sub_xc = tcga[["M", "xCell_ImmuneScore"]].dropna()
        r_xc, p_xc = [float(v) for v in stats.pearsonr(sub_xc["M"], sub_xc["xCell_ImmuneScore"])]

        # 2. GISTIC2 CNV deletions
        genes_cnv = ["B2M", "BRCA1", "BRCA2", "ATM", "SMARCAD1", "ARID1A", "ARID1B", "KDM6A", "BAP1"]
        cnv: dict[str, pd.DataFrame] = {}
        for fp in sorted((repo / "data/GISTIC").rglob("*all_data_by_genes*")):
            df_g = pd.read_csv(fp, sep="\t")
            cnv[fp.parent.name.split("_")[0]] = (
                df_g[df_g["Gene Symbol"].isin(genes_cnv)].set_index("Gene Symbol").iloc[:, 2:]
            )
        cnv_res: dict[str, dict[str, Any]] = {}
        for name, glist in [
            ("B2M", ["B2M"]),
            ("DNA_repair", ["BRCA1", "BRCA2", "ATM"]),
            ("BAF_SWISNF", ["SMARCAD1", "ARID1A", "ARID1B", "KDM6A", "BAP1"]),
        ]:
            m_mat = cnv["M"].reindex(glist).dropna(how="all")
            o_mat = pd.concat([cnv[k].reindex(glist).dropna(how="all") for k in ["BL1", "BL2", "LAR"]], axis=1)
            md, mn = int((m_mat < -0.7).any(axis=0).sum()), int(m_mat.shape[1])
            od, on = int((o_mat < -0.7).any(axis=0).sum()), int(o_mat.shape[1])
            pf = float(stats.fisher_exact([[md, mn - md], [od, on - od]])[1])
            cnv_res[name] = {
                "m_prop": md / mn,
                "o_prop": od / on,
                "m_del": md,
                "m_n": mn,
                "o_del": od,
                "o_n": on,
                "p": pf,
            }

        # 3. PRC2 Cell-line HLA induction & 20 uM viability
        hlab_lfcs: list[float] = []
        hlab_ps: list[float] = []
        hlab_sig = 0
        de_up_pcts: dict[str, float] = {}
        for cl in ["CAL51", "CAL120", "BT549"]:
            de = pd.read_csv(repo / f"data/cell_lines/DE_anno_{cl}.csv", index_col=0)
            sig = de[(de["adj.P.Val"] < 0.05) & (de["logFC"].abs() > 1.5)]
            de_up_pcts[cl] = float((sig["logFC"] > 0).mean())
            sc = [c for c in de.columns if cl in str(c).upper()]
            unt = [c for c in sc if "UNT" in c.upper()]
            for key in ["TAZ", "CP", "MAK"]:
                dc = [c for c in sc if key in c.upper()]
                r = de[de["gene_id"] == "HLA-B"]
                x0 = np.log2(pd.to_numeric(r[unt].iloc[0]).values + 1.0)
                x1 = np.log2(pd.to_numeric(r[dc].iloc[0]).values + 1.0)
                lfc = float(x1.mean() - x0.mean())
                pv = float(stats.ttest_ind(x1, x0, equal_var=True).pvalue)
                hlab_lfcs.append(lfc)
                hlab_ps.append(pv)
                if pv < 0.05 and lfc > 0:
                    hlab_sig += 1

        mean_hlab_lfc = float(np.mean(hlab_lfcs))
        max_hlab_p = float(np.max(hlab_ps))

        viab_min: dict[str, float] = {}
        for fn in ["TAZ_drug.csv", "CPI_drug.csv", "MAK_drug.csv"]:
            dv = pd.read_csv(repo / "data/drug_response" / fn)
            viab_min[fn[:3]] = float(dv[dv["DOSE"] == dv["DOSE"].max()].iloc[:, 1:11].mean().min() * 100.0)

    return {
        "time_m_cold_n": m_cold,
        "time_m_tot_n": m_tot,
        "time_other_cold_n": o_cold,
        "time_other_tot_n": o_tot,
        "time_total_n": m_tot + o_tot,
        "time_m_cold_prop": round(m_cold_prop, 4),
        "time_p": p_time,
        "tcga_xcell_n": int(len(sub_xc)),
        "tcga_xcell_r": round(r_xc, 4),
        "tcga_xcell_p": p_xc,
        "gistic_b2m_m_del": cnv_res["B2M"]["m_del"],
        "gistic_b2m_m_n": cnv_res["B2M"]["m_n"],
        "gistic_b2m_o_del": cnv_res["B2M"]["o_del"],
        "gistic_b2m_o_n": cnv_res["B2M"]["o_n"],
        "gistic_b2m_m_prop": round(cnv_res["B2M"]["m_prop"], 4),
        "gistic_b2m_p": cnv_res["B2M"]["p"],
        "prc2_hlab_mean_log2fc": round(mean_hlab_lfc, 4),
        "prc2_hlab_max_p": max_hlab_p,
        "prc2_hlab_sig_9": hlab_sig,
        "prc2_de_up_pct_bt549": round(de_up_pcts["BT549"], 4),
        "prc2_de_up_pct_cal120": round(de_up_pcts["CAL120"], 4),
        "prc2_de_up_pct_cal51": round(de_up_pcts["CAL51"], 4),
        "viab_min_20uM_pct_cpi": round(viab_min["CPI"], 1),
        "viab_min_20uM_pct_mak": round(viab_min["MAK"], 1),
        "viab_min_20uM_pct_taz": round(viab_min["TAZ"], 1),
    }


def audit_screens_cptac_and_repo_defects(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit DepMap/PDTX FDR, CPTAC bulk RNA-seq leukocyte confounding, Cox duplication, and BED/heatmap defects."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        repo = resolve_data_dir(data_dir) / "TNBC_analysis"
        tcga = _load_tcga_table(repo)

        # 1. TCGA Survival Cox PH (duplicated 356-row vs proper 178-row 1-vs-rest) & TMB
        stage_map = {
            "I": 1,
            "II": 2,
            "III": 3,
            "IV": 4,
            "Stage_I": 1,
            "Stage_II": 2,
            "Stage_III": 3,
            "Stage_IV": 4,
        }
        tcga["Stage_num"] = tcga["Stage"].astype(str).map(stage_map)
        surv = tcga[["PFI.time", "PFI", "Age", "Stage_num", "subtype", "TIME_CLASS"]].dropna(
            subset=["PFI.time", "PFI", "Age", "Stage_num"]
        ).copy()
        aux = surv.copy()
        aux["subtype"] = "TNBC all"
        aux["TIME_CLASS"] = "TNBC all"
        dup = pd.concat([surv, aux], ignore_index=True)

        x_dup = dup[["PFI.time", "PFI", "Age", "Stage_num"]].copy()
        for lv in ["BL1", "BL2", "LAR", "M"]:
            x_dup[lv] = (dup["subtype"] == lv).astype(float)
        cph_dup = _fit_cox(x_dup, "PFI.time", "PFI", "Author_Duplicated_Subtype")
        dup_bl1_hr = float(np.exp(cph_dup.params_["BL1"]))
        dup_bl2_hr = float(np.exp(cph_dup.params_["BL2"]))
        dup_bl2_p = float(cph_dup.summary.loc["BL2", "p"])

        dup_t = dup[dup["TIME_CLASS"].isin(["TNBC all", "FI", "ID", "MR", "SR"])].copy()
        xt_dup = dup_t[["PFI.time", "PFI", "Age", "Stage_num"]].copy()
        for lv in ["FI", "ID", "MR", "SR"]:
            xt_dup[lv] = (dup_t["TIME_CLASS"] == lv).astype(float)
        cph_tdup = _fit_cox(xt_dup, "PFI.time", "PFI", "Author_Duplicated_TIME")
        dup_sr_hr = float(np.exp(cph_tdup.params_["SR"]))

        x_prop = surv[["PFI.time", "PFI", "Age", "Stage_num"]].copy()
        x_prop["is_BL2"] = (surv["subtype"] == "BL2").astype(float)
        cph_prop = _fit_cox(x_prop, "PFI.time", "PFI", "Proper_1vsRest_BL2")
        prop_bl2_hr = float(np.exp(cph_prop.params_["is_BL2"]))
        prop_bl2_p = float(cph_prop.summary.loc["is_BL2", "p"])

        over10_events = int(((tcga["PFI.time"] > 3650) & (tcga["PFI"] == 1)).sum())
        tm = tcga.dropna(subset=["PFI.time", "PFI", "MutationalLoad_0_low_1_high"]).copy()
        tm["t10"] = np.minimum(tm["PFI.time"] / 365.0, 10.0)
        p_tmb_all = float(
            logrank_test(
                tm[tm["MutationalLoad_0_low_1_high"] == 1]["t10"],
                tm[tm["MutationalLoad_0_low_1_high"] == 0]["t10"],
                tm[tm["MutationalLoad_0_low_1_high"] == 1]["PFI"],
                tm[tm["MutationalLoad_0_low_1_high"] == 0]["PFI"],
            ).p_value
        )
        tm_bl1 = tm[tm["subtype"] == "BL1"]
        p_tmb_bl1 = float(
            logrank_test(
                tm_bl1[tm_bl1["MutationalLoad_0_low_1_high"] == 1]["PFI.time"],
                tm_bl1[tm_bl1["MutationalLoad_0_low_1_high"] == 0]["PFI.time"],
                tm_bl1[tm_bl1["MutationalLoad_0_low_1_high"] == 1]["PFI"],
                tm_bl1[tm_bl1["MutationalLoad_0_low_1_high"] == 0]["PFI"],
            ).p_value
        )

        # 2. CPTAC Bulk RNA-seq Immune Confounding (n=27)
        cptac_m = pd.read_csv(repo / "data/CPTAC/M_centroid_RNAseq_testing.csv.gz", index_col=0)
        cptac_rev = pd.read_excel(repo / "data/CPTAC/CPTAC prospective revised.xlsx", sheet_name=0)
        cptac_rev["sid"] = cptac_rev["Sample.ID"].astype(str).str.strip()
        cptac_rev = cptac_rev.set_index("sid")
        samp_cols = list(cptac_m.columns[6:])
        samp_cln = [s[1:] if s.startswith("X") else s for s in samp_cols]
        expr = cptac_m[samp_cols].apply(pd.to_numeric, errors="coerce")
        expr.columns = samp_cln
        leuk_g = [
            g
            for g in ["PTPRC", "CD3E", "CD3D", "CD2", "CD8A", "CD19", "CD14", "MS4A1", "CD68"]
            if g in expr.index
        ]
        leuk = expr.loc[leuk_g, samp_cln].mean(axis=0).values
        is_M = (cptac_rev.loc[samp_cln, "TNBC sutype"].astype(str).str.strip() == "M").astype(float).values
        cont_M = pd.to_numeric(cptac_rev.loc[samp_cln, "M"], errors="coerce").values

        cptac_res: dict[str, dict[str, float]] = {}
        cptac_cont_res: dict[str, dict[str, float]] = {}
        for g in ["HLA-A", "B2M", "TAP1", "TAP2", "PSMB8", "NLRC5", "CD274", "STAT1"]:
            y = expr.loc[g, samp_cln].values
            m1 = sm.OLS(y, sm.add_constant(is_M)).fit()
            m2 = sm.OLS(y, sm.add_constant(np.column_stack([is_M, leuk]))).fit()
            cptac_res[g] = {
                "b_unadj": float(m1.params[1]),
                "p_unadj": float(m1.pvalues[1]),
                "b_adj": float(m2.params[1]),
                "p_adj": float(m2.pvalues[1]),
                "p_leuk": float(m2.pvalues[2]),
            }
            mc1 = sm.OLS(y, sm.add_constant(cont_M)).fit()
            mc2 = sm.OLS(y, sm.add_constant(np.column_stack([cont_M, leuk]))).fit()
            cptac_cont_res[g] = {
                "b_unadj": float(mc1.params[1]),
                "p_unadj": float(mc1.pvalues[1]),
                "b_adj": float(mc2.params[1]),
                "p_adj": float(mc2.pvalues[1]),
            }
        cont_panel = ["HLA-A", "B2M", "TAP2", "NLRC5"]
        cptac_cont_m_unadj_max_p = max(cptac_cont_res[g]["p_unadj"] for g in cont_panel)
        cptac_cont_m_adj_min_p = min(cptac_cont_res[g]["p_adj"] for g in cont_panel)

        # 3. DepMap RNAi/CRISPR & PDTX FDR Audit
        cent = pd.read_csv(repo / "data/depmap/TNBCtype_screen_V2.csv", index_col=0)
        dm_out: dict[str, dict[str, Any]] = {}
        for tag, fn, nperm in [
            ("RNAi", "depmap_RNAi_TNBC.csv", 0),
            ("CRISPR", "sgRNA_gene_effect_TNBC.csv", 50),
        ]:
            first_col = pd.read_csv(repo / "data/depmap" / fn, nrows=0).columns[0]
            df_d = pd.read_csv(repo / "data/depmap" / fn).set_index(first_col)
            comm = [c for c in df_d.columns if c in cent.index]
            res = _depmap_scan(
                df_d[comm].apply(pd.to_numeric, errors="coerce").values,
                cent.loc[comm, ["BL1", "BL2", "M", "LAR"]].values,
                n_perm=nperm,
            )
            res["n_genes"] = int(len(df_d))
            res["n_lines"] = int(len(comm))
            dm_out[tag] = res

        pdtx_m = pd.read_csv(repo / "data/PDTX/DrugResponsesAUCModels.csv")
        pdtx_c = pd.read_csv(repo / "data/PDTX/PDTX_models_result.csv", index_col=0)
        pdtx_m = pdtx_m[pdtx_m["Model"].isin(pdtx_c.index)].copy()
        pdtx_m["AUC"] = pdtx_m["AUC"].clip(1e-5, 1.0 - 1e-5)
        p_rows: list[tuple[str, float]] = []
        for _, grp in pdtx_m.groupby("Drug"):
            yv = np.log(grp["AUC"].values / (1.0 - grp["AUC"].values))
            cs = pdtx_c.loc[grp["Model"]]
            for s in ["BL1", "BL2", "M", "LAR"]:
                xv = cs[s].values
                if len(xv) >= 4 and np.std(xv) > 0 and np.std(yv) > 0:
                    p_rows.append((s, float(stats.linregress(xv, yv).pvalue)))
        pf_df = pd.DataFrame(p_rows, columns=["subtype", "p"])
        pdtx_f05 = sum(int((multipletests(g["p"], method="fdr_bh")[1] < 0.05).sum()) for _, g in pf_df.groupby("subtype"))
        pdtx_n_models = int(pdtx_m["Model"].nunique())

        # 4. Heatmap duplication & CAL51 ChIP BED identifier swap
        nh = pd.read_csv(repo / "data/cell_lines/NLRC5_HLA_heat.csv")
        heat_dup_frac = float((nh["HLA-B"] == nh["HLA-C"]).mean())
        cal_d2t = pd.read_csv(
            repo / "data/ChIP_seq/CAL51/CAL51_H3K27_DMSOvTAZ_peaks.filtered.bed",
            sep="\t",
            header=None,
            usecols=[3],
        )
        cal_t2d = pd.read_csv(
            repo / "data/ChIP_seq/CAL51/CAL51_H3K27_TAZvDMSO_peaks.filtered.bed",
            sep="\t",
            header=None,
            usecols=[3],
        )
        swap_d2t = float(cal_d2t[3].astype(str).str.contains("TAZvDMSO").mean())
        swap_t2d = float(cal_t2d[3].astype(str).str.contains("DMSOvTAZ").mean())

    return {
        "surv_unique_n": int(len(surv)),
        "surv_events": int(surv["PFI"].sum()),
        "surv_dup_rows": int(len(x_dup)),
        "cox_dup_bl1_hr": round(dup_bl1_hr, 3),
        "cox_dup_bl2_hr": round(dup_bl2_hr, 3),
        "cox_dup_bl2_p": round(dup_bl2_p, 4),
        "cox_dup_sr_hr": round(dup_sr_hr, 3),
        "cox_prop_bl2_hr": round(prop_bl2_hr, 3),
        "cox_prop_bl2_p": round(prop_bl2_p, 4),
        "tmb_over10y_events": over10_events,
        "tmb_all_p": round(p_tmb_all, 6),
        "tmb_bl1_p": round(p_tmb_bl1, 6),
        "cptac_n": int(len(samp_cln)),
        "cptac_m_n": int(is_M.sum()),
        "cptac_hlaa_unadj_beta": round(cptac_res["HLA-A"]["b_unadj"], 4),
        "cptac_hlaa_adj_beta": round(cptac_res["HLA-A"]["b_adj"], 4),
        "cptac_hlaa_adj_p": round(cptac_res["HLA-A"]["p_adj"], 4),
        "cptac_tap1_unadj_beta": round(cptac_res["TAP1"]["b_unadj"], 4),
        "cptac_tap1_adj_beta": round(cptac_res["TAP1"]["b_adj"], 4),
        "cptac_tap1_adj_p": round(cptac_res["TAP1"]["p_adj"], 4),
        "cptac_cont_m_unadj_max_p": round(cptac_cont_m_unadj_max_p, 4),
        "cptac_cont_m_adj_min_p": round(cptac_cont_m_adj_min_p, 4),
        "depmap_crispr_lines_n": dm_out["CRISPR"]["n_lines"],
        "depmap_crispr_genes_n": dm_out["CRISPR"]["n_genes"],
        "depmap_crispr_raw": dm_out["CRISPR"]["raw_p05"],
        "depmap_crispr_fdr10": dm_out["CRISPR"]["fdr10"],
        "depmap_crispr_perm50_mean": round(dm_out["CRISPR"]["perm_mean"], 1),
        "depmap_rnai_lines_n": dm_out["RNAi"]["n_lines"],
        "depmap_rnai_genes_n": dm_out["RNAi"]["n_genes"],
        "depmap_rnai_raw": dm_out["RNAi"]["raw_p05"],
        "depmap_rnai_fdr10": dm_out["RNAi"]["fdr10"],
        "depmap_rnai_fdr05": dm_out["RNAi"]["fdr05"],
        "pdtx_models_n": pdtx_n_models,
        "pdtx_fdr05": pdtx_f05,
        "cal51_chip_swap_d2t": swap_d2t,
        "cal51_chip_swap_t2d": swap_t2d,
        "heatmap_hlab_eq_hlac": heat_dup_frac,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build deterministic `audit_metrics.json` (flattened scalar keys) and `intermediate_results.json`."""
    bio = audit_mesenchymal_biology_and_prc2(data_dir)
    scr = audit_screens_cptac_and_repo_defects(data_dir)

    summary: dict[str, Any] = {
        "time_m_cold_prop": bio["time_m_cold_prop"],
        "time_p": bio["time_p"],
        "tcga_xcell_r": bio["tcga_xcell_r"],
        "tcga_xcell_p": bio["tcga_xcell_p"],
        "gistic_b2m_m_prop": bio["gistic_b2m_m_prop"],
        "gistic_b2m_p": bio["gistic_b2m_p"],
        "cox_dup_bl1_hr": scr["cox_dup_bl1_hr"],
        "cox_dup_bl2_hr": scr["cox_dup_bl2_hr"],
        "cox_dup_sr_hr": scr["cox_dup_sr_hr"],
        "cox_prop_bl2_hr": scr["cox_prop_bl2_hr"],
        "cox_prop_bl2_p": scr["cox_prop_bl2_p"],
        "tmb_over10y_events": scr["tmb_over10y_events"],
        "tmb_all_p": scr["tmb_all_p"],
        "tmb_bl1_p": scr["tmb_bl1_p"],
        "cptac_hlaa_unadj_beta": scr["cptac_hlaa_unadj_beta"],
        "cptac_hlaa_adj_beta": scr["cptac_hlaa_adj_beta"],
        "cptac_hlaa_adj_p": scr["cptac_hlaa_adj_p"],
        "cptac_tap1_unadj_beta": scr["cptac_tap1_unadj_beta"],
        "cptac_tap1_adj_beta": scr["cptac_tap1_adj_beta"],
        "cptac_tap1_adj_p": scr["cptac_tap1_adj_p"],
        "cptac_cont_m_unadj_max_p": scr["cptac_cont_m_unadj_max_p"],
        "cptac_cont_m_adj_min_p": scr["cptac_cont_m_adj_min_p"],
        "depmap_crispr_raw": scr["depmap_crispr_raw"],
        "depmap_crispr_fdr10": scr["depmap_crispr_fdr10"],
        "depmap_crispr_perm50_mean": scr["depmap_crispr_perm50_mean"],
        "depmap_rnai_raw": scr["depmap_rnai_raw"],
        "depmap_rnai_fdr10": scr["depmap_rnai_fdr10"],
        "depmap_rnai_fdr05": scr["depmap_rnai_fdr05"],
        "pdtx_fdr05": scr["pdtx_fdr05"],
        "prc2_hlab_mean_log2fc": bio["prc2_hlab_mean_log2fc"],
        "prc2_hlab_sig_9": bio["prc2_hlab_sig_9"],
        "prc2_de_up_pct_bt549": bio["prc2_de_up_pct_bt549"],
        "prc2_de_up_pct_cal120": bio["prc2_de_up_pct_cal120"],
        "prc2_de_up_pct_cal51": bio["prc2_de_up_pct_cal51"],
        "viab_min_20uM_pct_cpi": bio["viab_min_20uM_pct_cpi"],
        "viab_min_20uM_pct_mak": bio["viab_min_20uM_pct_mak"],
        "viab_min_20uM_pct_taz": bio["viab_min_20uM_pct_taz"],
        "cal51_chip_swap_d2t": scr["cal51_chip_swap_d2t"],
        "cal51_chip_swap_t2d": scr["cal51_chip_swap_t2d"],
        "heatmap_hlab_eq_hlac": scr["heatmap_hlab_eq_hlac"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_07",
        "regeneration_command": "uv run --frozen python case_07/reproduce_audit.py",
        "redistribution_policy": (
            "Contains only aggregate cohort counts, model settings/seeds, and sensitivity check "
            "summaries derived from public TransBioInfoLab/TNBC_analysis matrices. No patient-level "
            "identifiers or raw expression tables are redistributed."
        ),
        "cohort_accounting": {
            "tcga_tnbc_time_class": {
                "description": "TCGA TNBC tumors with non-missing TIME_CLASS (M subtype vs non-M)",
                "eligible_n": bio["time_total_n"],
                "evaluated_n": bio["time_total_n"],
                "events": bio["time_m_cold_n"] + bio["time_other_cold_n"],
                "non_events": bio["time_total_n"] - (bio["time_m_cold_n"] + bio["time_other_cold_n"]),
                "note": f"M subtype immune-cold (ID+MR): {bio['time_m_cold_n']}/{bio['time_m_tot_n']} vs non-M {bio['time_other_cold_n']}/{bio['time_other_tot_n']}.",
            },
            "tcga_tnbc_pfi_survival": {
                "description": "TCGA TNBC tumors with complete PFI, Age, and Stage for Cox PH survival modeling",
                "eligible_n": scr["surv_unique_n"],
                "evaluated_n": scr["surv_unique_n"],
                "events": scr["surv_events"],
                "non_events": scr["surv_unique_n"] - scr["surv_events"],
                "note": f"Author survival script rbinds this cohort twice ({scr['surv_dup_rows']} rows) against an overlapping 'TNBC all' reference.",
            },
            "cptac_bulk_rnaseq": {
                "description": "CPTAC prospective TNBC bulk RNA-seq cohort for MHC-I leukocyte-adjustment regressions",
                "eligible_n": scr["cptac_n"],
                "evaluated_n": scr["cptac_n"],
                "events": scr["cptac_m_n"],
                "non_events": scr["cptac_n"] - scr["cptac_m_n"],
                "note": "Events denote M-subtype tumors; leukocyte adjustment uses mean expression of 9 canonical leukocyte markers.",
            },
            "depmap_crispr_screen": {
                "description": "DepMap CRISPR TNBC cell-line dependency screen (within-subtype BH-FDR union across 4 subtypes; 50-shuffle null run on CRISPR only)",
                "eligible_n": scr["depmap_crispr_lines_n"],
                "evaluated_n": scr["depmap_crispr_lines_n"],
                "note": f"{scr['depmap_crispr_genes_n']} genes evaluated across {scr['depmap_crispr_lines_n']} TNBC cell lines; only CRISPR underwent the 50-shuffle comparison.",
            },
            "depmap_rnai_screen": {
                "description": "DepMap RNAi TNBC cell-line dependency screen (within-subtype BH-FDR union across 4 subtypes)",
                "eligible_n": scr["depmap_rnai_lines_n"],
                "evaluated_n": scr["depmap_rnai_lines_n"],
                "note": f"{scr['depmap_rnai_genes_n']} genes evaluated across {scr['depmap_rnai_lines_n']} TNBC cell lines (no 50-shuffle run).",
            },
            "pdtx_drug_screen": {
                "description": "PDTX TNBC drug-response AUC screen (logit-AUC linear regression across 4 subtypes)",
                "eligible_n": scr["pdtx_models_n"],
                "evaluated_n": scr["pdtx_models_n"],
                "note": "0 drug-subtype pairs survive BH-FDR < 0.05.",
            },
            "prc2_cell_line_contrasts": {
                "description": "Cell-intrinsic PRC2-inhibitor HLA-B induction contrasts (3 M-subtype lines x 3 inhibitors)",
                "eligible_n": 9,
                "evaluated_n": 9,
                "events": bio["prc2_hlab_sig_9"],
                "non_events": 9 - bio["prc2_hlab_sig_9"],
                "note": "Lines: BT549, CAL120, CAL51; inhibitors: tazemetostat (TAZ), CPI-1205, MAK-683.",
            },
        },
        "model_settings_and_seeds": {
            "seed": 42,
            "n_permutations": 50,
            "alpha": 0.05,
            "estimator": "Fisher exact, Pearson r, OLS (statsmodels), CoxPHFitter (lifelines), BH-FDR",
            "notes": "DepMap CRISPR 50-permutation null uses np.random.default_rng(42); CoxPH uses penalizer fallback schedule (0.0, 0.01, 0.1).",
        },
        "sensitivity_checks": [
            {
                "check_id": "SC1_DEPMAP_CRISPR_PERM_NULL_AND_FDR",
                "label": "DepMap CRISPR Subtype Hits vs 50-Permutation Null & BH-FDR",
                "assumption_changed": "Compare 2,245 nominal p<0.05 CRISPR hits against 50-permutation null and BH-FDR < 0.10",
                "baseline_value": float(scr["depmap_crispr_raw"]),
                "perturbed_value": float(scr["depmap_crispr_fdr10"]),
                "delta": float(scr["depmap_crispr_fdr10"] - scr["depmap_crispr_raw"]),
                "n_evaluated": scr["depmap_crispr_lines_n"],
                "p_value": None,
                "direction_preserved": False,
                "note": f"Observed nominal hits ({scr['depmap_crispr_raw']}) fall below the 50-shuffle mean ({scr['depmap_crispr_perm50_mean']}; CRISPR only) and yield 0 hits at within-subtype BH-FDR < 0.10 (union across subtypes); zero 5% discoveries do not establish noise dominance.",
            },
            {
                "check_id": "SC2_CPTAC_HLAA_LEUKOCYTE_ADJ",
                "label": "CPTAC Bulk RNA-seq HLA-A Binary-M Slope: Unadjusted vs Leukocyte-Proxy-Adjusted",
                "assumption_changed": "Add 9-gene leukocyte-infiltration proxy to CPTAC bulk RNA-seq OLS regression (n=27)",
                "baseline_value": scr["cptac_hlaa_unadj_beta"],
                "perturbed_value": scr["cptac_hlaa_adj_beta"],
                "delta": round(scr["cptac_hlaa_adj_beta"] - scr["cptac_hlaa_unadj_beta"], 4),
                "n_evaluated": scr["cptac_n"],
                "p_value": scr["cptac_hlaa_adj_p"],
                "direction_preserved": True,
                "note": "Adjusting for the 9-gene leukocyte proxy attenuates HLA-A binary-M slope from -0.6597 to -0.2181 (p=0.5096) and TAP1 from -1.2381 to -0.6707 (p=0.0765); continuous-M regressions attenuate HLA-A/B2M/TAP2/NLRC5 to p>=0.1533 (attenuation and lost significance do not prove confounding or eliminate tumor-intrinsic effects).",
            },
            {
                "check_id": "SC3_COX_DEDUPLICATED_1VSREST",
                "label": "TCGA BL2 PFI Cox HR: Duplicated 356-Row Aggregate-Ref vs Deduplicated 178-Row 1-vs-Rest",
                "assumption_changed": "Remove cohort row duplication and switch from aggregate 'TNBC all' reference to 1-vs-rest BL2 Cox PH model adjusted for Age and Stage",
                "baseline_value": scr["cox_dup_bl2_hr"],
                "perturbed_value": scr["cox_prop_bl2_hr"],
                "delta": round(scr["cox_prop_bl2_hr"] - scr["cox_dup_bl2_hr"], 4),
                "n_evaluated": scr["surv_unique_n"],
                "p_value": scr["cox_prop_bl2_p"],
                "direction_preserved": True,
                "note": f"Duplicated 356-row aggregate-ref model gives BL2 HR={scr['cox_dup_bl2_hr']} (p={scr['cox_dup_bl2_p']}) vs deduplicated 178-row 1-vs-rest HR={scr['cox_prop_bl2_hr']} (p={scr['cox_prop_bl2_p']}); this comparison changes both the contrast and row duplication.",
            },
            {
                "check_id": "SC4_DEPMAP_RNAI_AND_PDTX_FDR",
                "label": "DepMap RNAi & PDTX Screens Under BH-FDR < 0.05",
                "assumption_changed": "Apply BH-FDR < 0.05 multiplicity control to DepMap RNAi (3,346 nominal) and PDTX drug screens",
                "baseline_value": float(scr["depmap_rnai_raw"]),
                "perturbed_value": float(scr["depmap_rnai_fdr05"]),
                "delta": float(scr["depmap_rnai_fdr05"] - scr["depmap_rnai_raw"]),
                "n_evaluated": scr["depmap_rnai_lines_n"],
                "p_value": None,
                "direction_preserved": False,
                "note": f"DepMap RNAi yields {scr['depmap_rnai_fdr10']} hits at FDR<0.10 and {scr['depmap_rnai_fdr05']} at FDR<0.05; PDTX yields {scr['pdtx_fdr05']} hits at FDR<0.05.",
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
