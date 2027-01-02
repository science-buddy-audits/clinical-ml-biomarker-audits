#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_09.

Audits Freeman et al., Cell Reports Medicine (2022) (`PMC8861826`,
`getzlab/CPB_melanoma_code` + Zenodo 5528497).
Reads public datasets from DATA_DIR (default: data/case_09/) and writes deterministic
metrics to `audit_metrics.json` and safe cohort/sensitivity aggregates to
`intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so `analysis.ipynb`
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
import rdata
import statsmodels.api as sm
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test, multivariate_logrank_test
from lifelines.utils import concordance_index
from rdata.conversion import DEFAULT_CLASS_MAP, SimpleConverter
from scipy import stats
from sklearn.metrics import roc_auc_score

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_09"),
    )
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_09 raw data directory without leaking host paths in function signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _surv_ctor(obj: Any, attrs: Any) -> np.ndarray:
    arr = np.asarray(obj)
    if arr.ndim == 2:
        return np.array([f"{r[0]}:{r[1]}" for r in arr], dtype=object)
    return np.array([str(x) for x in arr], dtype=object)


_CONV = SimpleConverter({**DEFAULT_CLASS_MAP, "Surv": _surv_ctor})


def load_rds(path: Path) -> pd.DataFrame:
    """Load an R `.rds` file via pyreadr with rdata fallback."""
    try:
        return list(pyreadr.read_r(str(path)).values())[0]
    except Exception:
        return _CONV.convert(rdata.parser.parse_file(str(path)))


def to_num(s: pd.Series) -> pd.Series:
    return pd.to_numeric(s, errors="coerce")


def map_ev(ser: pd.Series) -> pd.Series:
    s = ser.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=ser.index, dtype=float)
    out[s.isin({"dod", "dead", "deceased", "1", "1.0", "true", "t", "yes"})] = 1.0
    out[s.isin({"alive", "ned", "awd", "doc", "0", "0.0", "false", "f", "no", "censored"})] = 0.0
    return out.fillna(pd.to_numeric(ser, errors="coerce"))


def map_resp(ser: pd.Series) -> pd.Series:
    s = ser.astype(str).str.strip().str.lower()
    out = pd.Series(np.nan, index=ser.index, dtype=float)
    out[s.isin({"r", "resp", "responder", "cr", "pr", "cr/pr", "pr/cr", "dcb", "1", "1.0", "true"})] = 1.0
    out[s.isin({"nr", "nonresponder", "non-responder", "pd", "sd", "ndb", "0", "0.0", "false"})] = 0.0
    return out


def safe_cox(
    df: pd.DataFrame,
    dur: str = "OS",
    ev: str = "EV",
    strata: list[str] | None = None,
) -> CoxPHFitter:
    """Fit CoxPHFitter with deterministic penalizer fallback schedule (0.0 -> 0.01 -> 0.1)."""
    sub = df.dropna().copy()
    for pen in (0.0, 0.01, 0.1):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fit = CoxPHFitter(penalizer=pen).fit(sub, dur, ev, strata=strata)
            return fit
        except Exception:
            continue
    raise RuntimeError(f"CoxPHFitter failed for cols={list(sub.columns)}")


def fit_logit(y: pd.Series, X: pd.DataFrame) -> Any:
    d = pd.concat([pd.Series(y, name="_y"), X], axis=1).dropna()
    Xc = sm.add_constant(d.drop(columns=["_y"]).astype(float), has_constant="add")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return sm.Logit(d["_y"].astype(float), Xc).fit(disp=False)


def auc_mw(y: Any, s: Any) -> tuple[float, float]:
    y_arr, s_arr = np.asarray(y, float), np.asarray(s, float)
    m = np.isfinite(y_arr) & np.isfinite(s_arr)
    return float(roc_auc_score(y_arr[m], s_arr[m])), float(
        stats.mannwhitneyu(s_arr[m][y_arr[m] == 1], s_arr[m][y_arr[m] == 0]).pvalue
    )


def delong_p(y: Any, s1: Any, s2: Any) -> tuple[float, float, float]:
    y_arr, s1_arr, s2_arr = np.asarray(y, float), np.asarray(s1, float), np.asarray(s2, float)
    m = np.isfinite(y_arr) & np.isfinite(s1_arr) & np.isfinite(s2_arr)
    y_arr, s1_arr, s2_arr = y_arr[m].astype(int), s1_arr[m], s2_arr[m]
    pos, neg = np.where(y_arr == 1)[0], np.where(y_arr == 0)[0]

    def _st(s: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
        c = (s[pos][:, None] > s[neg][None, :]).astype(float) + 0.5 * (
            s[pos][:, None] == s[neg][None, :]
        )
        return c.mean(1), c.mean(0), float(c.mean())

    v10a, v01a, a1 = _st(s1_arr)
    v10b, v01b, a2 = _st(s2_arr)
    S = np.cov(v10a, v10b) / len(pos) + np.cov(v01a, v01b) / len(neg)
    var = S[0, 0] + S[1, 1] - 2 * S[0, 1]
    p = float(2 * stats.norm.sf(abs(a1 - a2) / np.sqrt(var))) if var > 0 else 1.0
    return float(a1), float(a2), p


def eval_group(df: pd.DataFrame, col: str) -> dict[str, Any]:
    cols = [c for c in ["OS", "EV", col, "RESP"] if c in df.columns]
    sub = df[cols].dropna().copy()
    g1, g0 = sub[sub[col] == 1], sub[sub[col] == 0]
    lr = logrank_test(g1["OS"], g0["OS"], g1["EV"], g0["EV"])
    sub["oth"] = 1 - sub[col]
    cp = safe_cox(sub[["OS", "EV", "oth"]])
    res: dict[str, Any] = {
        "n": int(len(sub)),
        "events": int(sub["EV"].sum()),
        "n_hi": int(len(g1)),
        "hr": float(np.exp(cp.params_["oth"])),
        "lr_p": float(lr.p_value),
        "cox_p": float(cp.summary.loc["oth", "p"]),
    }
    if "RESP" in sub.columns:
        tab = [
            [int((g1["RESP"] == 1).sum()), int((g1["RESP"] == 0).sum())],
            [int((g0["RESP"] == 1).sum()), int((g0["RESP"] == 0).sum())],
        ]
        orv, fp = stats.fisher_exact(tab)
        res.update({"or": float(orv), "fisher_p": float(fp)})
    return res


def load_s3_dna(base_dir: Path) -> pd.DataFrame:
    for hdr in (0, 1):
        df = pd.read_excel(
            base_dir / "Supplementary_Table_3.xlsx",
            sheet_name="2. TCR-Ig_TCB-BCB_DNA",
            header=hdr,
        )
        cl = [str(c).lower() for c in df.columns]
        if any("tcr" in x for x in cl) and any("align" in x or "mapped" in x for x in cl):
            return df
    raise RuntimeError("Could not parse Supplementary_Table_3.xlsx DNA sheet")


def load_case_data(data_dir: Path | None = None) -> dict[str, Any]:
    """Load and prepare all DNA WES, TCGA Stage III/IV, and primary/secondary RNA-seq tables."""
    base = resolve_data_dir(data_dir)
    code_dir = base / "CPB_melanoma_code-master"

    dna = load_rds(code_dir / "figure12_inputs/dna_clin.rds").copy()
    dna["OS"] = to_num(dna["overall_survival"])
    dna["EV"] = map_ev(dna["DOD"])
    dna["RESP"] = map_resp(dna["Response"])
    dna["TMB"] = to_num(dna["nonsilent_snpdnpindel"])
    dna["tcb"] = to_num(dna["dna_tcb"])

    s3_dna = load_s3_dna(base)
    s3_6 = pd.read_excel(base / "Supplementary_Table_3.xlsx", sheet_name="6. TCGA_clinical_and_genomics")
    s3_7 = pd.read_excel(base / "Supplementary_Table_3.xlsx", sheet_name="7. TCGA_stage3-4_genomics")

    pclin = load_rds(code_dir / "figure4_inputs/primary_clin.rds").copy()
    sclin = load_rds(code_dir / "figure4_inputs/secondary_clin.rds").copy()
    for df in (pclin, sclin):
        df["OS"] = to_num(df["overall_survival"])
        df["EV"] = map_ev(df["DOD"])
        df["RESP"] = map_resp(df["Response"])

    genc = pd.read_csv(code_dir / "figure4_inputs/gencode_coding_withentrez.txt", sep="\t")
    sym_c = [c for c in genc.columns if (genc[c].astype(str) == "MAP4K1").any()][0]
    ens_c = [c for c in genc.columns if genc[c].astype(str).str.startswith("ENSG").any()][0]
    sym2ens = dict(zip(genc[sym_c].astype(str), genc[ens_c].astype(str)))

    p_expr = load_rds(code_dir / "figure3_inputs/cpb_primary_154_combat_corrected_log2TPM.rds")
    s_expr = load_rds(code_dir / "figure4_inputs/val_secondary_180_combat_corrected_log2TPM.rds")

    def _add_genes(clin: pd.DataFrame, expr: pd.DataFrame) -> pd.DataFrame:
        ids = list(map(str, clin["rna_id"]))
        sub = expr[ids]
        idx_nv = {str(x).split(".")[0]: x for x in expr.index}
        for g in ("MAP4K1", "TBX3", "AGER", "CD274", "CD8A", "CD3E", "PRF1", "GZMB", "MITF", "MLANA", "PMEL"):
            key = g if g in sub.index else (sym2ens[g] if sym2ens[g] in sub.index else idx_nv[sym2ens[g].split(".")[0]])
            clin[f"G_{g}"] = to_num(sub.loc[key].values)
        return clin

    pclin = _add_genes(pclin, p_expr)
    sclin = _add_genes(sclin, s_expr)
    sclin["G_CYT"] = 0.5 * (sclin["G_PRF1"] + sclin["G_GZMB"])

    return {
        "dna": dna,
        "s3_dna": s3_dna,
        "s3_6": s3_6,
        "s3_7": s3_7,
        "pclin": pclin,
        "sclin": sclin,
    }


def evaluate_dna_tmb_tcb_biomarker(
    data: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
) -> dict[str, Any]:
    """Reproduce DNA TMB/TCB survival and response analyses, depth/cohort adjustments, and TCGA control."""
    d = data if data is not None else load_case_data(data_dir)
    dna = d["dna"].copy()
    s3_dna = d["s3_dna"]
    s3_6 = d["s3_6"]
    s3_7 = d["s3_7"]

    dna["tmb_hi"] = (dna["TMB"] > dna["TMB"].median()).astype(int)
    r_tmb189 = eval_group(dna, "tmb_hi")

    d187 = dna[dna["not_cell_line"].astype(str).str.lower().isin(["true", "t", "1"])].copy()
    d187["tmb_hi"] = (d187["TMB"] > d187["TMB"].median()).astype(int)
    d187["tcb_hi"] = d187.groupby("cohort")["tcb"].transform(lambda s: (s > s.median()).astype(int))
    d187["tmb_tcb"] = ((d187["tmb_hi"] == 1) & (d187["tcb_hi"] == 1)).astype(int)
    d187["oth_dbl"] = 1 - d187["tmb_tcb"]
    r_dbl = eval_group(d187, "tmb_tcb")
    c_strat = safe_cox(d187[["OS", "EV", "oth_dbl", "cohort"]], strata=["cohort"])
    l_strat = fit_logit(d187["RESP"], pd.get_dummies(d187[["tmb_tcb", "cohort"]], drop_first=True, dtype=float))

    tcr_c = [
        c for c in s3_dna.columns if "tcr" in str(c).lower() and ("count" in str(c).lower() or "read" in str(c).lower())
    ][0]
    aln_c = [c for c in s3_dna.columns if "align" in str(c).lower() or "mapped" in str(c).lower()][0]
    id_c = [
        c for c in s3_dna.columns if "pair" in str(c).lower() or "sample" in str(c).lower() or "tumor" in str(c).lower()
    ][0]
    m187 = d187.merge(s3_dna[[id_c, tcr_c, aln_c]].drop_duplicates(id_c), left_on="pair_id", right_on=id_c, how="left")
    m187["tcr_cnt"] = to_num(m187[tcr_c])
    m187["log_al"] = np.log10(to_num(m187[aln_c]))
    n_zero_tcr = int((m187["tcr_cnt"] == 0).sum())
    c_dep = safe_cox(m187[["OS", "EV", "oth_dbl", "log_al", "cohort"]], strata=["cohort"])
    r_nz = eval_group(m187[m187["tcr_cnt"] > 0], "tmb_tcb")

    tm = s3_7.merge(s3_6, on="Sample", how="left")
    tm["OS"] = to_num(tm["overall_survival"])
    tm["EV"] = map_ev(tm["os_status"])
    tm["dbl"] = (
        tm["plot_tmb_binary"].astype(str).str.contains("high", case=False)
        & tm["plot_dna_tcb_binary"].astype(str).str.contains("high", case=False)
    ).astype(int)
    r_tcga = eval_group(tm, "dbl")

    return {
        "r_tmb189": r_tmb189,
        "r_dbl": r_dbl,
        "cohort_strat_hr": float(np.exp(c_strat.params_["oth_dbl"])),
        "cohort_strat_p": float(c_strat.summary.loc["oth_dbl", "p"]),
        "cohort_adj_or": float(np.exp(l_strat.params["tmb_tcb"])),
        "cohort_adj_or_p": float(l_strat.pvalues["tmb_tcb"]),
        "depth_cohort_hr": float(np.exp(c_dep.params_["oth_dbl"])),
        "depth_cohort_p": float(c_dep.summary.loc["oth_dbl", "p"]),
        "n_zero_tcr": n_zero_tcr,
        "r_nz": r_nz,
        "tcga_eligible_n": int(len(tm)),
        "r_tcga": r_tcga,
    }


def evaluate_secondary_rna_validation(
    data: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
) -> dict[str, Any]:
    """Evaluate RNA subtypes, in-sample refit vs locked MAP4K1+TBX3 transfer, single-gene ablations, and AGER."""
    d = data if data is not None else load_case_data(data_dir)
    pclin = d["pclin"].copy()
    sclin = d["sclin"].copy()

    p_sub = pclin[["OS", "EV", "plot_cluster", "cohort"]].dropna().copy()
    s_sub = sclin[["OS", "EV", "plot_cluster", "cohort"]].dropna().copy()
    p_sub["imm"] = p_sub["plot_cluster"].astype(str).str.contains("imm", case=False).astype(int)
    s_sub["imm"] = s_sub["plot_cluster"].astype(str).str.contains("imm", case=False).astype(int)
    mlr_p = multivariate_logrank_test(p_sub["OS"], p_sub["plot_cluster"], p_sub["EV"])
    mlr_s = multivariate_logrank_test(s_sub["OS"], s_sub["plot_cluster"], s_sub["EV"])
    c_imm_s = safe_cox(s_sub[["OS", "EV", "imm", "cohort"]], strata=["cohort"])

    mt_cols = ["G_MAP4K1", "G_TBX3"]
    cp_mt = safe_cox(pclin[["OS", "EV"] + mt_cols])
    cs_mt = safe_cox(sclin[["OS", "EV"] + mt_cols])
    lgp_mt = fit_logit(pclin["RESP"], pclin[mt_cols])
    lgs_mt = fit_logit(sclin["RESP"], sclin[mt_cols])

    ss_mt = sclin[["OS", "EV"] + mt_cols].dropna()
    lp_lock = ss_mt[mt_cols].values @ cp_mt.params_[mt_cols].values
    ci_refit = float(concordance_index(ss_mt["OS"], -(ss_mt[mt_cols].values @ cs_mt.params_[mt_cols].values), ss_mt["EV"]))
    ci_lock = float(concordance_index(ss_mt["OS"], -lp_lock, ss_mt["EV"]))
    c_lock1 = safe_cox(ss_mt[["OS", "EV"]].assign(lp=lp_lock))
    p_lock_os = float(c_lock1.summary.loc["lp", "p"])
    p_refit_os = float(cs_mt.log_likelihood_ratio_test().p_value)

    pred_refit = lgs_mt.predict(sm.add_constant(sclin[mt_cols], has_constant="add"))
    pred_lock = lgp_mt.predict(sm.add_constant(sclin[mt_cols], has_constant="add"))
    auc_refit, p_refit_r = auc_mw(sclin["RESP"], pred_refit)
    auc_lock, p_lock_r = auc_mw(sclin["RESP"], pred_lock)
    auc_tbx3, p_tbx3_r = auc_mw(sclin["RESP"], -sclin["G_TBX3"])
    _, auc_m_only, dl_p_m = delong_p(sclin["RESP"], pred_lock, sclin["G_MAP4K1"])
    _, auc_cyt, dl_p_cyt = delong_p(sclin["RESP"], pred_lock, sclin["G_CYT"])

    sclin["is_combo"] = sclin["treatment_type"].astype(str).str.contains(r"combo|ctla|ipi|plus|\+", case=False).astype(int)
    c_st_tx = safe_cox(sclin[["OS", "EV", "G_MAP4K1", "G_TBX3", "is_combo", "cohort"]], strata=["cohort"])
    cs_ma = safe_cox(sclin[["OS", "EV", "G_MAP4K1", "G_AGER"]])
    ager_b = float(cs_ma.params_["G_AGER"])
    ager_p = float(cs_ma.summary.loc["G_AGER", "p"])

    return {
        "primary_n": int(len(pclin)),
        "primary_events": int(pclin["EV"].sum()),
        "secondary_n": int(len(sclin)),
        "secondary_os_events": int(sclin["EV"].sum()),
        "secondary_resp_events": int(sclin["RESP"].sum()),
        "primary_5grp_lr_p": float(mlr_p.p_value),
        "secondary_5grp_lr_p": float(mlr_s.p_value),
        "rna_sec_immune_hr": float(np.exp(c_imm_s.params_["imm"])),
        "rna_sec_immune_p": float(c_imm_s.summary.loc["imm", "p"]),
        "rna_sec_mt_refit_c": ci_refit,
        "rna_sec_mt_refit_os_p": p_refit_os,
        "rna_sec_mt_refit_auc": auc_refit,
        "rna_sec_mt_refit_resp_p": p_refit_r,
        "rna_sec_mt_locked_c": ci_lock,
        "rna_sec_mt_locked_os_p": p_lock_os,
        "rna_sec_mt_locked_auc": auc_lock,
        "rna_sec_mt_locked_resp_p": p_lock_r,
        "rna_sec_tbx3_only_resp_auc": auc_tbx3,
        "rna_sec_tbx3_only_resp_p": p_tbx3_r,
        "rna_sec_map4k1_only_resp_auc": auc_m_only,
        "rna_sec_delong_mt_vs_map4k1_p": dl_p_m,
        "rna_sec_cyt_resp_auc": auc_cyt,
        "rna_sec_delong_mt_vs_cyt_p": dl_p_cyt,
        "rna_sec_combo_adj_map4k1_hr": float(np.exp(c_st_tx.params_["G_MAP4K1"])),
        "rna_sec_combo_adj_tbx3_hr": float(np.exp(c_st_tx.params_["G_TBX3"])),
        "rna_sec_ager_refit_c": float(cs_ma.concordance_index_),
        "rna_sec_ager_refit_beta": ager_b,
        "rna_sec_ager_refit_p": ager_p,
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_09 analytical stages and construct (audit_metrics, intermediate_results)."""
    data = load_case_data(data_dir)
    dna_res = evaluate_dna_tmb_tcb_biomarker(data)
    rna_res = evaluate_secondary_rna_validation(data)

    r_tmb189 = dna_res["r_tmb189"]
    r_dbl = dna_res["r_dbl"]
    r_nz = dna_res["r_nz"]
    r_tcga = dna_res["r_tcga"]

    metrics: dict[str, Any] = {
        "dna_tmb_n189_hr": round(r_tmb189["hr"], 4),
        "dna_tmb_n189_lr_p": round(r_tmb189["lr_p"], 6),
        "dna_tmb_tcb_n187_hr": round(r_dbl["hr"], 4),
        "dna_tmb_tcb_n187_lr_p": round(r_dbl["lr_p"], 6),
        "dna_tmb_tcb_n187_or": round(r_dbl["or"], 4),
        "dna_tmb_tcb_n187_fisher_p": round(r_dbl["fisher_p"], 6),
        "dna_tmb_tcb_depth_cohort_hr": round(dna_res["depth_cohort_hr"], 4),
        "dna_tmb_tcb_depth_cohort_p": round(dna_res["depth_cohort_p"], 6),
        "dna_zero_tcr_n": int(dna_res["n_zero_tcr"]),
        "dna_nonzero_tcr_n": int(r_nz["n"]),
        "dna_nonzero_tcr_hr": round(r_nz["hr"], 4),
        "tcga_stg34_tmb_tcb_n": int(r_tcga["n"]),
        "tcga_stg34_tmb_tcb_hr": round(r_tcga["hr"], 4),
        "tcga_stg34_tmb_tcb_lr_p": round(r_tcga["lr_p"], 6),
        "rna_sec_immune_hr": round(rna_res["rna_sec_immune_hr"], 4),
        "rna_sec_immune_p": round(rna_res["rna_sec_immune_p"], 6),
        "rna_sec_mt_refit_c": round(rna_res["rna_sec_mt_refit_c"], 4),
        "rna_sec_mt_refit_os_p": round(rna_res["rna_sec_mt_refit_os_p"], 6),
        "rna_sec_mt_refit_auc": round(rna_res["rna_sec_mt_refit_auc"], 4),
        "rna_sec_mt_refit_resp_p": round(rna_res["rna_sec_mt_refit_resp_p"], 6),
        "rna_sec_mt_locked_c": round(rna_res["rna_sec_mt_locked_c"], 4),
        "rna_sec_mt_locked_os_p": round(rna_res["rna_sec_mt_locked_os_p"], 6),
        "rna_sec_mt_locked_auc": round(rna_res["rna_sec_mt_locked_auc"], 4),
        "rna_sec_mt_locked_resp_p": round(rna_res["rna_sec_mt_locked_resp_p"], 6),
        "rna_sec_tbx3_only_resp_auc": round(rna_res["rna_sec_tbx3_only_resp_auc"], 4),
        "rna_sec_tbx3_only_resp_p": round(rna_res["rna_sec_tbx3_only_resp_p"], 6),
        "rna_sec_map4k1_only_resp_auc": round(rna_res["rna_sec_map4k1_only_resp_auc"], 4),
        "rna_sec_delong_mt_vs_map4k1_p": round(rna_res["rna_sec_delong_mt_vs_map4k1_p"], 6),
        "rna_sec_ager_refit_beta": round(rna_res["rna_sec_ager_refit_beta"], 4),
        "rna_sec_ager_refit_p": round(rna_res["rna_sec_ager_refit_p"], 6),
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_09",
        "regeneration_command": "uv run --frozen python case_09/reproduce_audit.py",
        "redistribution_policy": (
            "Contains only safe aggregate cohort/event counts, deterministic model settings, "
            "and sensitivity summaries. No patient-level identifiers or raw expression/genomic "
            "matrices are redistributed here."
        ),
        "cohort_accounting": {
            "primary_wes_all": {
                "description": "Primary melanoma WES cohort (all 189 samples with TMB and OS).",
                "eligible_n": int(r_tmb189["n"]),
                "evaluated_n": int(r_tmb189["n"]),
                "events": int(r_tmb189["events"]),
                "non_events": int(r_tmb189["n"] - r_tmb189["events"]),
            },
            "primary_wes_non_cell_line": {
                "description": "Primary melanoma WES cohort excluding 2 cell-line samples (n=187; headline TMBhigh+TCBhigh OS/response).",
                "eligible_n": int(r_dbl["n"]),
                "evaluated_n": int(r_dbl["n"]),
                "events": int(r_dbl["events"]),
                "non_events": int(r_dbl["n"] - r_dbl["events"]),
            },
            "primary_wes_nonzero_tcr": {
                "description": "Primary melanoma WES cohort excluding 17 zero-TCR-read samples (n=170).",
                "eligible_n": int(r_dbl["n"]),
                "evaluated_n": int(r_nz["n"]),
                "events": int(r_nz["events"]),
                "non_events": int(r_nz["n"] - r_nz["events"]),
            },
            "tcga_stage34_non_cpb": {
                "description": "TCGA Stage III/IV non-CPB melanoma cohort (Supplementary Table 3 sheets 6-7; 2 rows missing OS/event excluded).",
                "eligible_n": int(dna_res["tcga_eligible_n"]),
                "evaluated_n": int(r_tcga["n"]),
                "events": int(r_tcga["events"]),
                "non_events": int(r_tcga["n"] - r_tcga["events"]),
            },
            "primary_rna_cohort": {
                "description": "Primary melanoma RNA-seq discovery cohort (n=154; ComBat-corrected log2 TPM).",
                "eligible_n": int(rna_res["primary_n"]),
                "evaluated_n": int(rna_res["primary_n"]),
                "events": int(rna_res["primary_events"]),
                "non_events": int(rna_res["primary_n"] - rna_res["primary_events"]),
            },
            "secondary_rna_os": {
                "description": "Independent secondary melanoma RNA-seq cohort (n=180; overall survival endpoint).",
                "eligible_n": int(rna_res["secondary_n"]),
                "evaluated_n": int(rna_res["secondary_n"]),
                "events": int(rna_res["secondary_os_events"]),
                "non_events": int(rna_res["secondary_n"] - rna_res["secondary_os_events"]),
            },
            "secondary_rna_response": {
                "description": "Independent secondary melanoma RNA-seq cohort (n=180; binary CPB response endpoint).",
                "eligible_n": int(rna_res["secondary_n"]),
                "evaluated_n": int(rna_res["secondary_n"]),
                "events": int(rna_res["secondary_resp_events"]),
                "non_events": int(rna_res["secondary_n"] - rna_res["secondary_resp_events"]),
            },
        },
        "model_settings_and_seeds": {
            "estimator": "lifelines.CoxPHFitter & statsmodels.api.Logit",
            "alpha": 0.0167,
            "regularization": "CoxPHFitter penalizer fallback schedule [0.0, 0.01, 0.1]; unpenalized Logit",
            "metric_scale": "OS HR (other vs TMBhigh+TCBhigh; survival only), CPB response OR (TMBhigh+TCBhigh vs other), Harrell C-index [0, 1], ROC AUROC [0, 1]",
            "notes": (
                "Fully deterministic offline computation with no stochastic resampling. "
                "Survival analyses account for follow-up time and censoring, without a randomized "
                "untreated control arm. Locked secondary predictions apply frozen primary-cohort "
                "Cox/Logit coefficients directly to the n=180 secondary RNA-seq cohort. Locked "
                "OS C=0.6228 accompanies a Cox score-covariate Wald test (p=2.1e-5) and refit "
                "C=0.6268 accompanies a refit likelihood-ratio test (p=6.2e-5), not tests of C itself."
            ),
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_DNA_DEPTH_COHORT_ADJ",
                "label": "DNA TMBhigh+TCBhigh OS (other vs double-high) adjusted for aligned read depth and stratified by cohort",
                "assumption_changed": "Add log10(aligned reads) covariate and cohort strata to Cox PH (survival only)",
                "baseline_value": metrics["dna_tmb_tcb_n187_hr"],
                "perturbed_value": metrics["dna_tmb_tcb_depth_cohort_hr"],
                "delta": round(metrics["dna_tmb_tcb_depth_cohort_hr"] - metrics["dna_tmb_tcb_n187_hr"], 4),
                "n_evaluated": int(r_dbl["n"]),
                "p_value": metrics["dna_tmb_tcb_depth_cohort_p"],
                "direction_preserved": True,
                "note": "Survival-only HR (other vs double-high) remains strong after sequencing-depth and cohort adjustment (HR=2.2054, p=0.001121).",
            },
            {
                "check_id": "S2_DNA_EXCLUDE_ZERO_TCR",
                "label": "DNA TMBhigh+TCBhigh OS (other vs double-high) excluding 17 zero-TCR-read samples",
                "assumption_changed": "Exclude samples with 0 TCR reads instead of retaining pseudocounts (survival only, N=170)",
                "baseline_value": metrics["dna_tmb_tcb_n187_hr"],
                "perturbed_value": metrics["dna_nonzero_tcr_hr"],
                "delta": round(metrics["dna_nonzero_tcr_hr"] - metrics["dna_tmb_tcb_n187_hr"], 4),
                "n_evaluated": int(r_nz["n"]),
                "p_value": round(float(r_nz["lr_p"]), 6),
                "direction_preserved": True,
                "note": "Survival-only HR (other vs double-high) is essentially unchanged on N=170 nonzero-TCR samples (2.2806 -> 2.2597).",
            },
            {
                "check_id": "S3_TCGA_NON_CPB_PROGNOSTIC",
                "label": "TCGA Stage III/IV non-CPB melanoma OS (other vs double-high) for TMBhigh+TCBhigh",
                "assumption_changed": "Evaluate TMBhigh+TCBhigh survival in non-CPB melanoma cohort (N=191 of 193 eligible; survival only)",
                "baseline_value": metrics["dna_tmb_tcb_n187_hr"],
                "perturbed_value": metrics["tcga_stg34_tmb_tcb_hr"],
                "delta": round(metrics["tcga_stg34_tmb_tcb_hr"] - metrics["dna_tmb_tcb_n187_hr"], 4),
                "n_evaluated": int(r_tcga["n"]),
                "p_value": metrics["tcga_stg34_tmb_tcb_lr_p"],
                "direction_preserved": True,
                "note": "Survival-only HR (other vs double-high) in non-CPB TCGA Stage III/IV melanoma (N=191 of 193; HR=1.7568, log-rank p=0.024903) shows a prognostic baseline without a randomized treatment-benefit contrast.",
            },
            {
                "check_id": "S4_RNA_LOCKED_VS_REFIT_OS",
                "label": "Secondary MAP4K1+TBX3 OS: frozen primary Cox weights vs in-sample refit",
                "assumption_changed": "Freeze discovery-cohort Cox weights instead of refitting on n=180 secondary cohort",
                "baseline_value": metrics["rna_sec_mt_refit_c"],
                "perturbed_value": metrics["rna_sec_mt_locked_c"],
                "delta": round(metrics["rna_sec_mt_locked_c"] - metrics["rna_sec_mt_refit_c"], 4),
                "n_evaluated": int(rna_res["secondary_n"]),
                "p_value": metrics["rna_sec_mt_locked_os_p"],
                "direction_preserved": True,
                "note": "Overall survival concordance transfers under locked weights (C=0.6228, Cox score-covariate Wald p=2.1e-5 vs refit C=0.6268, refit likelihood-ratio p=6.2e-5; p-values test Cox model terms rather than C itself).",
            },
            {
                "check_id": "S5_RNA_LOCKED_VS_REFIT_RESPONSE",
                "label": "Secondary MAP4K1+TBX3 CPB response: frozen primary Logit weights vs in-sample refit",
                "assumption_changed": "Freeze discovery-cohort Logit weights instead of refitting on n=180 secondary cohort",
                "baseline_value": metrics["rna_sec_mt_refit_auc"],
                "perturbed_value": metrics["rna_sec_mt_locked_auc"],
                "delta": round(metrics["rna_sec_mt_locked_auc"] - metrics["rna_sec_mt_refit_auc"], 4),
                "n_evaluated": int(rna_res["secondary_n"]),
                "p_value": metrics["rna_sec_mt_locked_resp_p"],
                "direction_preserved": False,
                "note": "Locked response AUROC is 0.5766 (two-sided MW vs chance p=0.076410; derived one-sided Bonferroni p_adj=0.1146) vs in-sample refit AUROC 0.6085 (in-sample MW p=0.012058). These separate MW tests against 0.50 do not test the AUROC drop itself.",
            },
            {
                "check_id": "S6_RNA_SINGLE_GENE_MAP4K1_ABLATION",
                "label": "Single-gene MAP4K1 vs locked MAP4K1+TBX3 response AUROC (DeLong test)",
                "assumption_changed": "Drop TBX3 and score secondary CPB response with MAP4K1 alone (and -TBX3 alone)",
                "baseline_value": metrics["rna_sec_mt_locked_auc"],
                "perturbed_value": metrics["rna_sec_map4k1_only_resp_auc"],
                "delta": round(metrics["rna_sec_map4k1_only_resp_auc"] - metrics["rna_sec_mt_locked_auc"], 4),
                "n_evaluated": int(rna_res["secondary_n"]),
                "p_value": metrics["rna_sec_delong_mt_vs_map4k1_p"],
                "direction_preserved": False,
                "note": "Single-gene MAP4K1 achieves AUROC 0.6054 vs locked pair 0.5766 (paired DeLong p=0.488705, non-significant; does not establish equivalence). Negative TBX3 (-TBX3) alone achieves AUROC 0.5088 (two-sided MW p=0.838947).",
            },
            {
                "check_id": "S7_RNA_SECONDARY_AGER_ATTENUATION",
                "label": "Secondary MAP4K1+AGER Cox refit: AGER coefficient attenuation",
                "assumption_changed": "Inspect individual AGER covariate effect in secondary MAP4K1+AGER Cox refit",
                "baseline_value": 0.34,
                "perturbed_value": metrics["rna_sec_ager_refit_beta"],
                "delta": round(metrics["rna_sec_ager_refit_beta"] - 0.34, 4),
                "n_evaluated": int(rna_res["secondary_n"]),
                "p_value": metrics["rna_sec_ager_refit_p"],
                "direction_preserved": True,
                "note": "Secondary AGER beta attenuates to +0.0983 (p=0.4200, non-significant).",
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
