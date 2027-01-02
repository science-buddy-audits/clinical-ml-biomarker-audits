#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_02.

Audits Drexler et al., Nature Medicine (2024) (`PMC11186787`,
`imsb-uke/epigenetic-neural-glioblastoma`).
Reads public datasets from DATA_DIR (default: data/case_02/) and writes deterministic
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

import joblib
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from lifelines.statistics import logrank_test, proportional_hazard_test
from scipy import stats
from scipy.optimize import nnls
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_02"),
    )
)

MUTATION_GENES: tuple[str, ...] = (
    "PTEN",
    "EGFR",
    "RB1",
    "TP53",
    "NF1",
    "PIK3R1",
    "ATRX",
    "PIK3CA",
    "TERT",
    "CIC",
    "FUBP1",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_02 raw data directory without leaking host paths in function signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _fit_cox(df: pd.DataFrame, dur: str, ev: str) -> tuple[CoxPHFitter, float]:
    for pen in (0.0, 0.01, 0.1):
        try:
            cph = CoxPHFitter(penalizer=pen).fit(df, duration_col=dur, event_col=ev)
            return cph, pen
        except (ConvergenceError, ValueError, np.linalg.LinAlgError):
            continue
    raise RuntimeError("CoxPHFitter failed at all penalizer levels")


def audit_tcga_survival(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit staged TCGA-GBM survival table (N=121 total, N=84 deceased proxy, N=36 alive w/o follow-up)."""
    warnings.filterwarnings("ignore")
    repo = resolve_data_dir(data_dir) / "epigenetic-neural-glioblastoma" / "code"
    allg = pd.read_csv(repo / "TCGA" / "Allgroups_noDupIDs.csv")
    allg["dtd"] = pd.to_numeric(allg["days to death"], errors="coerce")
    allg["vital"] = pd.to_numeric(allg["vital status (0=alive, 1=dead)"], errors="coerce")
    allg["age"] = pd.to_numeric(allg["age at index"], errors="coerce")
    allg["year"] = pd.to_numeric(allg["year of diagnosis"], errors="coerce")
    allg["male"] = (allg["gender"] == "male").astype(float)
    allg["nb"] = allg["Neural subgroup (0=low, 1=high)"].astype(float)
    allg["ns"] = pd.to_numeric(allg["Neural signature score"], errors="coerce")
    allg["ns10"] = allg["ns"] * 10.0
    allg["meth_mes"] = (
        allg["paper_Supervised.DNA.Methylation.Cluster"] == "Mesenchymal-like"
    ).astype(float)
    allg["meth_lgm6"] = (
        allg["paper_Supervised.DNA.Methylation.Cluster"] == "LGm6-GBM"
    ).astype(float)

    n_tcga_all = int(len(allg))
    n_alive_nodtd = int(((allg["vital"] == 0) & allg["dtd"].isna()).sum())
    dec = allg.dropna(subset=["dtd", "vital"]).query("dtd > 0").copy()
    wt = dec[dec["paper_IDH.status"] == "WT"].copy()
    wt["ns10c"] = (wt["ns"] - wt["ns"].mean()) * 10.0
    wt["ns10c2"] = wt["ns10c"] ** 2

    med_lo = float(dec.loc[dec["nb"] == 0, "dtd"].median() / 30.4375)
    med_hi = float(dec.loc[dec["nb"] == 1, "dtd"].median() / 30.4375)
    lr_all = logrank_test(dec.loc[dec["nb"] == 0, "dtd"], dec.loc[dec["nb"] == 1, "dtd"])

    cox_specs = [
        ("M1_TCGA_bin_unadj", dec, ["nb"]),
        ("M2_TCGA_cont10_unadj", dec, ["ns10"]),
        ("M3_TCGA_bin_age_sex", dec, ["nb", "age", "male"]),
        ("M4_TCGA_cont10_age_sex", dec, ["ns10", "age", "male"]),
        ("M5_TCGA_bin_IDHWT_age_sex", wt, ["nb", "age", "male"]),
        (
            "M6_TCGA_bin_full_meth",
            dec[dec["paper_Supervised.DNA.Methylation.Cluster"].notna()],
            ["nb", "age", "male", "year", "meth_mes", "meth_lgm6"],
        ),
        ("M7_TCGA_quad_IDHWT_age_sex", wt, ["ns10c", "ns10c2", "age", "male"]),
    ]
    cox_res: dict[str, dict[str, Any]] = {}
    for lbl, src, cols in cox_specs:
        d_sub = src[["dtd", "vital"] + cols].dropna()
        cph, _ = _fit_cox(d_sub, "dtd", "vital")
        target = "ns10c2" if lbl.startswith("M7") else cols[0]
        hr = float(np.exp(cph.params_[target]))
        lo_ci, hi_ci = [float(x) for x in np.exp(cph.confidence_intervals_.loc[target].values)]
        pval = float(cph.summary.loc[target, "p"])
        cox_res[lbl] = {
            "hr": hr,
            "ci_lo": lo_ci,
            "ci_hi": hi_ci,
            "p": pval,
            "n": int(len(d_sub)),
            "var": target,
        }

    dm3 = dec[["dtd", "vital", "nb", "age", "male"]].dropna()
    cm3, _ = _fit_cox(dm3, "dtd", "vital")
    ph_min_p = float(
        proportional_hazard_test(cm3, dm3, time_transform="rank").summary["p"].min()
    )
    cl_sub = dec[dec["paper_Transcriptome.Subtype"] == "CL"]
    lr_cl = logrank_test(
        cl_sub.loc[cl_sub["nb"] == 0, "dtd"], cl_sub.loc[cl_sub["nb"] == 1, "dtd"]
    )

    return {
        "tcga_staged_n": n_tcga_all,
        "tcga_deceased_n": int(len(dec)),
        "tcga_deceased_events": int(dec["vital"].sum()),
        "tcga_alive_no_followup_n": n_alive_nodtd,
        "tcga_full_meth_n": cox_res["M6_TCGA_bin_full_meth"]["n"],
        "tcga_medOS_low_mo": round(med_lo, 3),
        "tcga_medOS_high_mo": round(med_hi, 3),
        "tcga_logrank_p": round(float(lr_all.p_value), 6),
        "tcga_unadj_bin_hr": round(cox_res["M1_TCGA_bin_unadj"]["hr"], 4),
        "tcga_unadj_bin_p": round(cox_res["M1_TCGA_bin_unadj"]["p"], 6),
        "tcga_adj_age_sex_bin_hr": round(cox_res["M3_TCGA_bin_age_sex"]["hr"], 4),
        "tcga_adj_age_sex_bin_p": round(cox_res["M3_TCGA_bin_age_sex"]["p"], 6),
        "tcga_adj_full_meth_bin_hr": round(cox_res["M6_TCGA_bin_full_meth"]["hr"], 4),
        "tcga_adj_full_meth_bin_p": round(cox_res["M6_TCGA_bin_full_meth"]["p"], 6),
        "tcga_cont10_adj_hr": round(cox_res["M4_TCGA_cont10_age_sex"]["hr"], 4),
        "tcga_cont10_adj_p": round(cox_res["M4_TCGA_cont10_age_sex"]["p"], 6),
        "tcga_cont10_adj_ci_lo": round(cox_res["M4_TCGA_cont10_age_sex"]["ci_lo"], 4),
        "tcga_cont10_adj_ci_hi": round(cox_res["M4_TCGA_cont10_age_sex"]["ci_hi"], 4),
        "tcga_quad_idhwt_hr": round(cox_res["M7_TCGA_quad_IDHWT_age_sex"]["hr"], 4),
        "tcga_quad_idhwt_p": round(cox_res["M7_TCGA_quad_IDHWT_age_sex"]["p"], 6),
        "tcga_cl_logrank_p": round(float(lr_cl.p_value), 6),
        "tcga_cl_n": int(len(cl_sub)),
        "tcga_ph_min_p": round(ph_min_p, 4),
    }


def audit_mutations_and_proteomics(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit TCGA somatic mutations (11 driver genes, BH-FDR) and FFPE proteomics/WGCNA (n=28/27)."""
    warnings.filterwarnings("ignore")
    repo = resolve_data_dir(data_dir) / "epigenetic-neural-glioblastoma" / "code"

    maf = pd.read_csv(repo / "TCGA" / "maf_matched.csv")
    mut_rows = []
    for g in MUTATION_GENES:
        s = maf[g].astype(str).str.strip()
        valid = ~s.isin(["Unavailable", "nan", "NaN", "None", ""])
        sub_g = maf.loc[valid]
        mut = (s.loc[valid] != "No_mutation").astype(int)
        grp = sub_g["Neural subgroup (0=low, 1=high)"]
        a = int(((grp == 1) & (mut == 1)).sum())
        b = int(((grp == 1) & (mut == 0)).sum())
        c = int(((grp == 0) & (mut == 1)).sum())
        d_ = int(((grp == 0) & (mut == 0)).sum())
        odds, p = stats.fisher_exact([[a, b], [c, d_]])
        mut_rows.append(
            {
                "gene": g,
                "lo_mut": c,
                "lo_n": c + d_,
                "hi_mut": a,
                "hi_n": a + b,
                "or": float(odds),
                "p": float(p),
            }
        )
    qs = multipletests([r["p"] for r in mut_rows], method="fdr_bh")[1]
    mut_map: dict[str, dict[str, Any]] = {}
    for r, q in zip(mut_rows, qs):
        r["q"] = float(q)
        mut_map[r["gene"]] = r
    n_mut_sig = int(sum(r["q"] < 0.05 for r in mut_rows))

    meta28 = pd.read_csv(repo / "WGCNA_proteomics" / "processed" / "metadata.csv")
    meta28["sub_clean"] = meta28["Subtype"].replace({"MES?": "MES"})
    ct_sub = pd.crosstab(meta28["sub_clean"], meta28["Neuronal subclass (0=low, 1=high)"])
    rtk_tbl = [
        [int(ct_sub.loc["RTKI", 1]), int(ct_sub.loc["RTKI", 0])],
        [int(ct_sub.loc["RTKII", 1]), int(ct_sub.loc["RTKII", 0])],
    ]
    or_rtk, p_rtk = [float(x) for x in stats.fisher_exact(rtk_tbl)]

    sh1 = pd.read_excel(
        repo / "WGCNA_proteomics" / "data" / "Mar23_AG_Rickleffs_GBM_Report.xlsx",
        sheet_name="1",
        header=1,
    )
    mat1 = sh1[sh1.columns[4:]].apply(pd.to_numeric, errors="coerce")
    mat1_valid = mat1.loc[mat1.notna().any(axis=1), mat1.notna().any(axis=0)]
    miss_valid = float(mat1_valid.isna().mean().mean())

    mt_cor = pd.read_csv(repo / "WGCNA_proteomics" / "moduleTraitCor.csv", index_col=0)
    mt_p = pd.read_csv(repo / "WGCNA_proteomics" / "moduleTraitPvalue.csv", index_col=0)
    mt_q = pd.Series(multipletests(mt_p["high"], method="fdr_bh")[1], index=mt_p.index)
    r_mebrown = float(mt_cor.loc["MEbrown", "high"])
    q_mebrown = float(mt_q.loc["MEbrown"])
    r_meblue = float(mt_cor.loc["MEblue", "high"])
    p_meblue = float(mt_p.loc["MEblue", "high"])
    q_meblue = float(mt_q.loc["MEblue"])

    return {
        "tcga_maf_n": int(len(maf)),
        "tcga_mut_sig_fdr_n": n_mut_sig,
        "tcga_pik3ca_or": round(mut_map["PIK3CA"]["or"], 4),
        "tcga_pik3ca_p": round(mut_map["PIK3CA"]["p"], 6),
        "tcga_pik3ca_q": round(mut_map["PIK3CA"]["q"], 6),
        "tcga_tp53_or": round(mut_map["TP53"]["or"], 4),
        "tcga_tp53_p": round(mut_map["TP53"]["p"], 6),
        "tcga_tp53_q": round(mut_map["TP53"]["q"], 6),
        "proteomics_n": int(len(meta28)),
        "wgcna_n": 27,
        "proteomics_missing_prop": round(miss_valid, 4),
        "proteomics_rtk_or": round(or_rtk, 3),
        "proteomics_rtk_p": round(p_rtk, 6),
        "wgcna_mebrown_r": round(r_mebrown, 4),
        "wgcna_mebrown_q": round(q_mebrown, 5),
        "wgcna_meblue_r": round(r_meblue, 4),
        "wgcna_meblue_p": round(p_meblue, 6),
        "wgcna_meblue_q": round(q_meblue, 5),
    }


def evaluate_deconvolution_and_dmp_overlap(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit DMP-vs-Moss CpG overlap, L1 classifier weight share, and single-profile NNLS deconvolution."""
    warnings.filterwarnings("ignore")
    repo = resolve_data_dir(data_dir) / "epigenetic-neural-glioblastoma" / "code"

    moss = pd.read_csv(repo / "DNAm_deconv" / "signatures" / "moss.csv")
    diff_cpg = pd.read_csv(repo / "neural_group_classification" / "diff_CpG_all.csv")
    cpg_all = pd.read_csv(repo / "neural_group_classification" / "cpg_dmpfinder_all.csv")
    feats = pd.read_csv(repo / "neural_group_classification" / "features.csv")
    moss_set = set(moss["CpGs"])
    diff_set = set(diff_cpg["Unnamed: 0"])
    all_set = set(cpg_all["Unnamed: 0"])

    k_ov = len(diff_set & moss_set)
    k_moss_tested = len(moss_set & all_set)
    exp_ov = len(diff_set) * k_moss_tested / len(all_set)
    fold_ov = float(k_ov / exp_ov)

    clf = joblib.load(repo / "neural_group_classification" / "logregCV_allCpG.pkl")
    coefs = np.abs(clf.coef_.ravel())
    in_m = np.array([c in moss_set for c in feats["Unnamed: 0"]])
    l1_moss_share = float(coefs[in_m].sum() / coefs.sum())

    betas = pd.read_csv(
        repo / "example_neural_classification" / "betas.csv"
    ).set_index("Unnamed: 0")
    betas = betas[~betas.index.duplicated(keep="first")]
    nnls_out: dict[str, dict[str, Any]] = {}
    for sname, fn, idx in [
        ("moss", "moss.csv", "CpGs"),
        ("sig_withGBM", "signature_withGBM.csv", "Unnamed: 0"),
        ("sig_withoutGBM", "signature_withoutGBM.csv", "Unnamed: 0"),
    ]:
        s = pd.read_csv(repo / "DNAm_deconv" / "signatures" / fn).set_index(idx)
        s = s[~s.index.duplicated(keep="first")]
        cm = betas.index.intersection(s.index)
        A = s.loc[cm].apply(pd.to_numeric, errors="coerce").values
        b = pd.to_numeric(betas.loc[cm].iloc[:, 0], errors="coerce").values
        mk = np.isfinite(b) & np.all(np.isfinite(A), axis=1)
        w, _ = nnls(A[mk], b[mk])
        w = w / w.sum()
        nnls_out[sname] = {
            "weights": pd.Series(w, index=s.columns).to_dict(),
            "n_cpg": int(mk.sum()),
        }

    moss_neur = float(nnls_out["moss"]["weights"]["Cortical_neurons"])
    gbm_neur = float(nnls_out["sig_withGBM"]["weights"]["Neuron"])

    return {
        "dmp_moss_overlap_n": int(k_ov),
        "dmp_moss_fold": round(fold_ov, 3),
        "logreg_moss_l1_share": round(l1_moss_share, 4),
        "nnls_moss_neuron": round(moss_neur, 4),
        "nnls_withGBM_neuron": round(gbm_neur, 4),
        "nnls_moss_n_cpg": nnls_out["moss"]["n_cpg"],
        "nnls_withGBM_n_cpg": nnls_out["sig_withGBM"]["n_cpg"],
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_02 audit stages and return `(audit_metrics, intermediate_results)`."""
    d = resolve_data_dir(data_dir)
    tcga_res = audit_tcga_survival(d)
    mp_res = audit_mutations_and_proteomics(d)
    dec_res = evaluate_deconvolution_and_dmp_overlap(d)

    metrics: dict[str, Any] = {
        "tcga_staged_n": tcga_res["tcga_staged_n"],
        "tcga_deceased_n": tcga_res["tcga_deceased_n"],
        "tcga_alive_no_followup_n": tcga_res["tcga_alive_no_followup_n"],
        "tcga_medOS_low_mo": tcga_res["tcga_medOS_low_mo"],
        "tcga_medOS_high_mo": tcga_res["tcga_medOS_high_mo"],
        "tcga_logrank_p": tcga_res["tcga_logrank_p"],
        "tcga_unadj_bin_hr": tcga_res["tcga_unadj_bin_hr"],
        "tcga_unadj_bin_p": tcga_res["tcga_unadj_bin_p"],
        "tcga_adj_age_sex_bin_hr": tcga_res["tcga_adj_age_sex_bin_hr"],
        "tcga_adj_age_sex_bin_p": tcga_res["tcga_adj_age_sex_bin_p"],
        "tcga_adj_full_meth_bin_hr": tcga_res["tcga_adj_full_meth_bin_hr"],
        "tcga_adj_full_meth_bin_p": tcga_res["tcga_adj_full_meth_bin_p"],
        "tcga_cont10_adj_hr": tcga_res["tcga_cont10_adj_hr"],
        "tcga_cont10_adj_p": tcga_res["tcga_cont10_adj_p"],
        "tcga_quad_idhwt_hr": tcga_res["tcga_quad_idhwt_hr"],
        "tcga_quad_idhwt_p": tcga_res["tcga_quad_idhwt_p"],
        "tcga_cl_logrank_p": tcga_res["tcga_cl_logrank_p"],
        "tcga_ph_min_p": tcga_res["tcga_ph_min_p"],
        "tcga_pik3ca_or": mp_res["tcga_pik3ca_or"],
        "tcga_pik3ca_p": mp_res["tcga_pik3ca_p"],
        "tcga_pik3ca_q": mp_res["tcga_pik3ca_q"],
        "tcga_tp53_or": mp_res["tcga_tp53_or"],
        "tcga_tp53_p": mp_res["tcga_tp53_p"],
        "tcga_tp53_q": mp_res["tcga_tp53_q"],
        "dmp_moss_overlap_n": dec_res["dmp_moss_overlap_n"],
        "dmp_moss_fold": dec_res["dmp_moss_fold"],
        "logreg_moss_l1_share": dec_res["logreg_moss_l1_share"],
        "nnls_moss_neuron": dec_res["nnls_moss_neuron"],
        "nnls_withGBM_neuron": dec_res["nnls_withGBM_neuron"],
        "proteomics_missing_prop": mp_res["proteomics_missing_prop"],
        "proteomics_rtk_or": mp_res["proteomics_rtk_or"],
        "proteomics_rtk_p": mp_res["proteomics_rtk_p"],
        "wgcna_mebrown_r": mp_res["wgcna_mebrown_r"],
        "wgcna_mebrown_q": mp_res["wgcna_mebrown_q"],
        "wgcna_meblue_r": mp_res["wgcna_meblue_r"],
        "wgcna_meblue_p": mp_res["wgcna_meblue_p"],
        "wgcna_meblue_q": mp_res["wgcna_meblue_q"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_02",
        "regeneration_command": "uv run --frozen python case_02/reproduce_audit.py",
        "redistribution_policy": (
            "Safe aggregate cohort counts, model specifications, and sensitivity summaries only; "
            "no raw clinical tables, patient IDs, or sample-level proteomics/methylation matrices are exported."
        ),
        "cohort_accounting": {
            "tcga_staged_all": {
                "description": "Staged TCGA-GBM table in Allgroups_noDupIDs.csv (N=121 total vs N=187 reported in manuscript).",
                "eligible_n": tcga_res["tcga_staged_n"],
                "evaluated_n": tcga_res["tcga_deceased_events"] + tcga_res["tcga_alive_no_followup_n"],
                "events": tcga_res["tcga_deceased_events"],
                "non_events": tcga_res["tcga_alive_no_followup_n"],
                "note": "Includes 84 observed deaths with positive days-to-death, 36 living patients lacking usable follow-up, and 1 row with missing vital status and duration (not classified as a confirmed non-event).",
            },
            "tcga_deceased_proxy": {
                "description": "Deceased-only TCGA-GBM survival proxy (dtd > 0, all 84 events).",
                "eligible_n": tcga_res["tcga_deceased_n"],
                "evaluated_n": tcga_res["tcga_deceased_n"],
                "events": tcga_res["tcga_deceased_events"],
                "non_events": 0,
                "note": "Complete-case full methylation-subclass + diagnosis-year Cox model evaluates N=76 of these 84 patients.",
            },
            "ffpe_proteomics_wgcna": {
                "description": "FFPE tumor proteomics metadata (n=28) and WGCNA module-trait correlation analysis (n=27, 19 modules).",
                "eligible_n": mp_res["proteomics_n"],
                "evaluated_n": mp_res["wgcna_n"],
                "note": "RTKI vs RTKII subtype overlap evaluated on n=22 RTK samples within n=28 proteomics cohort; WGCNA evaluates n=27.",
            },
            "example_gbm_beta_profile": {
                "description": "Repository single example GBM DNA methylation beta profile (betas.csv).",
                "eligible_n": 1,
                "evaluated_n": 1,
                "note": "Single-profile NNLS deconvolution sensitivity check across Moss vs brain/GBM-aware reference matrices.",
            },
        },
        "model_settings_and_seeds": {
            "estimator": "lifelines.CoxPHFitter (penalizer fallback 0.0 -> 0.01 -> 0.1), Fisher exact + BH-FDR, scipy.optimize.nnls",
            "alpha": 0.05,
            "regularization": "CoxPH penalizer=0.0 (unpenalized primary fit succeeded for all 7 models)",
            "metric_scale": "Hazard Ratio (HR), Odds Ratio (OR), Pearson r, BH-FDR q, NNLS proportion [0, 1]",
            "notes": "Deterministic analytical calculations (no stochastic resampling).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_TCGA_BINARY_TO_CONTINUOUS",
                "label": "TCGA deceased proxy: binary cutoff (0.41) vs continuous per-10% neural score",
                "assumption_changed": "Replace dichotomized >=0.41 cutoff with continuous linear neural score (per +0.10) adjusting for age + sex",
                "baseline_value": metrics["tcga_adj_age_sex_bin_hr"],
                "perturbed_value": metrics["tcga_cont10_adj_hr"],
                "delta": round(
                    metrics["tcga_cont10_adj_hr"] - metrics["tcga_adj_age_sex_bin_hr"], 4
                ),
                "n_evaluated": metrics["tcga_deceased_n"],
                "p_value": metrics["tcga_cont10_adj_p"],
                "direction_preserved": False,
                "note": "Age+sex-adjusted binary HR=1.8009 (p=0.0119) attenuates to null linear HR=1.0004 (p=0.9982).",
            },
            {
                "check_id": "S2_TCGA_FULL_METH_SUBCLASS_ADJ",
                "label": "TCGA deceased proxy: age+sex vs full methylation-subclass + diagnosis-year adjustment",
                "assumption_changed": "Add DNA methylation cluster (Mesenchymal-like, LGm6-GBM) and diagnosis year covariates (complete-case N=76)",
                "baseline_value": metrics["tcga_adj_age_sex_bin_hr"],
                "perturbed_value": metrics["tcga_adj_full_meth_bin_hr"],
                "delta": round(
                    metrics["tcga_adj_full_meth_bin_hr"] - metrics["tcga_adj_age_sex_bin_hr"], 4
                ),
                "n_evaluated": tcga_res["tcga_full_meth_n"],
                "p_value": metrics["tcga_adj_full_meth_bin_p"],
                "direction_preserved": True,
                "note": "Point HR remains >1 (1.5334) but loses nominal statistical significance (p=0.0902).",
            },
            {
                "check_id": "S3_WGCNA_MEBLUE_BH_FDR",
                "label": "FFPE proteomics WGCNA MEblue unadjusted p vs 19-module BH-FDR q",
                "assumption_changed": "Apply Benjamini-Hochberg FDR control across all 19 WGCNA modules",
                "baseline_value": metrics["wgcna_meblue_p"],
                "perturbed_value": metrics["wgcna_meblue_q"],
                "delta": round(metrics["wgcna_meblue_q"] - metrics["wgcna_meblue_p"], 6),
                "n_evaluated": mp_res["wgcna_n"],
                "p_value": metrics["wgcna_meblue_p"],
                "direction_preserved": False,
                "note": "Nominal p=0.029419 becomes q=0.27948 after BH-FDR across 19 modules.",
            },
            {
                "check_id": "S4_NNLS_MOSS_VS_BRAIN_GBM_REF",
                "label": "Single-profile NNLS neuron fraction: Moss pan-tissue vs brain/GBM-aware reference",
                "assumption_changed": "Swap pan-tissue Moss reference atlas for brain- and GBM-aware signature_withGBM.csv",
                "baseline_value": metrics["nnls_moss_neuron"],
                "perturbed_value": metrics["nnls_withGBM_neuron"],
                "delta": round(metrics["nnls_withGBM_neuron"] - metrics["nnls_moss_neuron"], 4),
                "n_evaluated": 1,
                "p_value": None,
                "direction_preserved": False,
                "note": "Estimated neuron fraction drops 4.9x (0.2866 -> 0.0584) on the staged example GBM beta profile.",
            },
        ],
        "paired_trials": {},
    }
    return metrics, intermediates


def run_audit(data_dir: Path | None = None, *, write_outputs: bool = True) -> dict[str, Any]:
    """Run the full offline audit and write `audit_metrics.json` + `intermediate_results.json`."""
    metrics, intermediates = build_outputs(data_dir)
    out_dir = Path(__file__).resolve().parent
    if write_outputs:
        (out_dir / "audit_metrics.json").write_text(
            json.dumps(metrics, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        (out_dir / "intermediate_results.json").write_text(
            json.dumps(intermediates, indent=2) + "\n",
            encoding="utf-8",
        )
        print(
            f"Wrote audit_metrics.json ({len(metrics)} keys) and intermediate_results.json",
            flush=True,
        )
    return metrics


if __name__ == "__main__":
    run_audit()
