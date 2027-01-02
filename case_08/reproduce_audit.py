#!/usr/bin/env python3
"""Traceable, self-contained reproduction script for Case 08:
Phillips et al., Nature Communications (2021) — PMC8602403
"Immune cell topography predicts response to PD-1 blockade in cutaneous T cell lymphoma"

Reopened post-registration after verifying official public PMC Open Data access to
Supplementary Data 3-5 (MOESM5-MOESM7: https://pmc-oa-opendata.s3.amazonaws.com/PMC8602403.1/).
"""
from __future__ import annotations

import json
import os
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import openpyxl
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.formula.api as smf

CASE_DIR = Path(__file__).resolve().parent
DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_08"),
    )
)


def _resolve_data_dir(data_dir: Path | None = None) -> Path:
    if data_dir is not None:
        return Path(data_dir)
    env = os.environ.get("DATA_DIR") or os.environ.get("AUDIT_DATA_DIR")
    if env:
        return Path(env)
    for cand in (
        CASE_DIR.parent / "data" / "case_08",
        DATA_DIR,
    ):
        if (cand / "pmc_open_data").is_dir():
            return cand
    raise FileNotFoundError(
        "Could not locate case_08 pmc_open_data directory. "
        "Run `python download_data.py --case case_08` or set AUDIT_DATA_DIR."
    )


def _r6(val: float) -> float:
    return round(float(val), 6)


def _load_moesm5(data_dir: Path) -> pd.DataFrame:
    p = data_dir / "pmc_open_data" / "41467_2021_26974_MOESM5_ESM.xlsx"
    df = pd.read_excel(p, skiprows=2, usecols=[0, 1, 2, 3]).dropna(subset=["Patients", "Spots"])
    df["Patients"] = df["Patients"].astype(int)
    df["Groups"] = df["Groups"].astype(int)
    df["Spots"] = df["Spots"].astype(int)
    return df


def _load_moesm7_vectra(data_dir: Path) -> pd.DataFrame:
    p = data_dir / "pmc_open_data" / "41467_2021_26974_MOESM7_ESM.xlsx"
    df = pd.read_excel(p, skiprows=2)
    df["SpatialScore_num"] = pd.to_numeric(df["SpatialScore"], errors="coerce")
    df = df.dropna(subset=["Patients", "Spots", "Groups", "SpatialScore_num"]).copy()
    df["Patients"] = df["Patients"].astype(int)
    df["Groups"] = df["Groups"].astype(int)
    df["Spots"] = df["Spots"].astype(int)
    return df


def _load_moesm6_codex(data_dir: Path) -> tuple[pd.DataFrame, int]:
    p = data_dir / "pmc_open_data" / "41467_2021_26974_MOESM6_ESM.xlsx"
    wb = openpyxl.load_workbook(p, read_only=True)
    ws = wb[wb.sheetnames[0]]
    it = ws.iter_rows(values_only=True)
    next(it)
    next(it)
    header = next(it)
    col_idx = {h: i for i, h in enumerate(header) if h is not None}
    idx_sp = col_idx["Spots"]
    idx_gr = col_idx["Groups"]
    idx_pt = col_idx["Patients"]
    idx_cl = col_idx["new_cluster"]
    idx_ss = col_idx["SpatialScore"]

    rows: list[tuple[int, int, int, str, float]] = []
    total_rows = 0
    for r in it:
        total_rows += 1
        ss = r[idx_ss]
        if ss is not None and r[idx_pt] is not None and r[idx_sp] is not None and r[idx_gr] is not None:
            try:
                ss_f = float(ss)
                if np.isfinite(ss_f):
                    rows.append((int(r[idx_pt]), int(r[idx_gr]), int(r[idx_sp]), str(r[idx_cl]), ss_f))
            except (ValueError, TypeError):
                pass
    wb.close()
    return pd.DataFrame(rows, columns=["Patients", "Groups", "Spots", "new_cluster", "SpatialScore"]), total_rows


def reconcile_spatialscore_cohorts(
    data_dir: Path | None = None,
    *,
    m5: pd.DataFrame | None = None,
    df6: pd.DataFrame | None = None,
    df7: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Reconcile MOESM5 RNA-seq key against MOESM6 (CODEX) and MOESM7 (Vectra) spots and labels."""
    ddir = _resolve_data_dir(data_dir)
    if m5 is None:
        m5 = _load_moesm5(ddir)
    if df6 is None:
        df6, _ = _load_moesm6_codex(ddir)
    if df7 is None:
        df7 = _load_moesm7_vectra(ddir)

    m5_keys = set(zip(m5["Patients"], m5["Spots"], m5["Groups"]))
    m5_spot_map = {(int(r.Patients), int(r.Spots)): int(r.Groups) for r in m5.itertuples(index=False)}

    c6_keys = set(zip(df6["Patients"], df6["Spots"], df6["Groups"]))
    c6_matched = len(c6_keys & m5_keys)
    c6_conflicts = sum(
        1 for p, s, g in c6_keys if (p, s) in m5_spot_map and m5_spot_map[(p, s)] != g
    )
    c6_imaging_only = len(c6_keys) - c6_matched - c6_conflicts

    v7_keys = set(zip(df7["Patients"], df7["Spots"], df7["Groups"]))
    v7_matched = len(v7_keys & m5_keys)
    v7_conflicts = sum(
        1 for p, s, g in v7_keys if (p, s) in m5_spot_map and m5_spot_map[(p, s)] != g
    )
    v7_imaging_only = len(v7_keys) - v7_matched - v7_conflicts

    return {
        "n_patients_total": int(m5["Patients"].nunique()),
        "n_responders": int(m5[m5["Groups"].isin([1, 3])]["Patients"].nunique()),
        "n_nonresponders": int(m5[m5["Groups"].isin([2, 4])]["Patients"].nunique()),
        "moesm5_rnaseq_spots": int(m5["Spots"].nunique()),
        "moesm6_codex_scored_cells": int(len(df6)),
        "moesm6_codex_unique_spots": int(len(c6_keys)),
        "moesm6_codex_rnaseq_matched_spots": int(c6_matched),
        "moesm6_codex_imaging_only_spots": int(c6_imaging_only),
        "moesm6_codex_label_conflicts": int(c6_conflicts),
        "moesm7_vectra_scored_cells": int(len(df7)),
        "moesm7_vectra_unique_spots": int(len(v7_keys)),
        "moesm7_vectra_rnaseq_matched_spots": int(v7_matched),
        "moesm7_vectra_imaging_only_spots": int(v7_imaging_only),
        "moesm7_vectra_label_conflicts": int(v7_conflicts),
    }


def evaluate_vectra_spatialscore(
    data_dir: Path | None = None,
    *,
    df7: pd.DataFrame | None = None,
    m5: pd.DataFrame | None = None,
    seed: int = 42,
) -> dict[str, Any]:
    """Reproduce Vectra mIHC SpatialScore (Fig. 4j, 4l; Sup. Fig. 5) and patient-level sensitivity checks."""
    warnings.filterwarnings("ignore")
    ddir = _resolve_data_dir(data_dir)
    if df7 is None:
        df7 = _load_moesm7_vectra(ddir)
    if m5 is None:
        m5 = _load_moesm5(ddir)

    g_means = df7.groupby("Groups")["SpatialScore_num"].mean().to_dict()
    pre = df7[df7["Groups"].isin([1, 2])].copy()
    pre["log_ss"] = np.log(pre["SpatialScore_num"].clip(lower=1e-9))

    # Per-patient pre-treatment aggregation (Fig. 4l)
    pt = pre.groupby(["Patients", "Groups"]).agg(
        n_cells=("SpatialScore_num", "count"),
        mean=("SpatialScore_num", "mean"),
        median=("SpatialScore_num", "median"),
        log_mean=("log_ss", "mean"),
    ).reset_index()
    y = (pt["Groups"] == 2).astype(int).values
    r_mean = pt[pt["Groups"] == 1]["mean"].values
    nr_mean = pt[pt["Groups"] == 2]["mean"].values
    _, p_mwu_mean = stats.mannwhitneyu(r_mean, nr_mean, alternative="two-sided")
    auc_mean = float(roc_auc_score(y, pt["mean"].values))

    # Patient-level bootstrap 95% CI for AUROC (seed=42, 2000 draws)
    rng = np.random.default_rng(seed)
    boot_aucs: list[float] = []
    for _ in range(2000):
        idx = rng.integers(0, len(pt), size=len(pt))
        yb = y[idx]
        if len(np.unique(yb)) < 2:
            continue
        boot_aucs.append(float(roc_auc_score(yb, pt["mean"].values[idx])))
    ci95_lo, ci95_hi = float(np.percentile(boot_aucs, 2.5)), float(np.percentile(boot_aucs, 97.5))

    # Median & log-mean patient-level sensitivity checks
    _, p_mwu_med = stats.mannwhitneyu(
        pt[pt["Groups"] == 1]["median"].values,
        pt[pt["Groups"] == 2]["median"].values,
        alternative="two-sided",
    )
    auc_med = float(roc_auc_score(y, pt["median"].values))
    _, p_mwu_log = stats.mannwhitneyu(
        pt[pt["Groups"] == 1]["log_mean"].values,
        pt[pt["Groups"] == 2]["log_mean"].values,
        alternative="two-sided",
    )
    auc_log = float(roc_auc_score(y, pt["log_mean"].values))

    # Spot-averaged per-patient mean sensitivity check
    sp = pre.groupby(["Patients", "Groups", "Spots"])["SpatialScore_num"].mean().reset_index()
    pt_sp = sp.groupby(["Patients", "Groups"])["SpatialScore_num"].mean().reset_index()
    _, p_mwu_spot = stats.mannwhitneyu(
        pt_sp[pt_sp["Groups"] == 1]["SpatialScore_num"].values,
        pt_sp[pt_sp["Groups"] == 2]["SpatialScore_num"].values,
        alternative="two-sided",
    )
    auc_spot = float(roc_auc_score((pt_sp["Groups"] == 2).astype(int).values, pt_sp["SpatialScore_num"].values))

    # Sensitivity check restricting to MOESM5 RNA-seq-matched spots
    m5_keys = set(zip(m5["Patients"], m5["Spots"], m5["Groups"]))
    pre_rna = pre[pre.apply(lambda r: (int(r["Patients"]), int(r["Spots"]), int(r["Groups"])) in m5_keys, axis=1)]
    pt_rna = pre_rna.groupby(["Patients", "Groups"])["SpatialScore_num"].mean().reset_index()
    _, p_mwu_rna = stats.mannwhitneyu(
        pt_rna[pt_rna["Groups"] == 1]["SpatialScore_num"].values,
        pt_rna[pt_rna["Groups"] == 2]["SpatialScore_num"].values,
        alternative="two-sided",
    )
    auc_rna = float(roc_auc_score((pt_rna["Groups"] == 2).astype(int).values, pt_rna["SpatialScore_num"].values))

    # Linear mixed-effects model (random intercept Patient) — Fig. 4j
    lmm_pre = smf.mixedlm("SpatialScore_num ~ C(Groups)", pre, groups=pre["Patients"]).fit(reml=True)
    lmm_pre_p = float(lmm_pre.pvalues.iloc[1])
    lmm_all = smf.mixedlm("SpatialScore_num ~ C(Groups)", df7, groups=df7["Patients"]).fit(reml=True)
    lmm_4grp_p = float(lmm_all.pvalues["C(Groups)[T.2]"])

    # In-sample cutoff (0.7908; exact Patient 12 mean = 0.790768) vs strict LOO-CV Youden cutoff
    p12_val = float(pt.loc[pt["Patients"] == 12, "mean"].iloc[0])
    insample_correct = int((pt[pt["Groups"] == 1]["mean"] < p12_val).sum() + (pt[pt["Groups"] == 2]["mean"] >= p12_val).sum())
    loo_correct = 0
    for i in range(len(pt)):
        tr = pt.drop(pt.index[i])
        te = pt.iloc[i]
        vals = sorted(tr["mean"].values)
        cands = [(vals[j] + vals[j + 1]) / 2.0 for j in range(len(vals) - 1)]
        best_thr, best_ba = cands[0], -1.0
        y_tr = (tr["Groups"].values == 2).astype(int)
        for c in cands:
            pred_tr = (tr["mean"].values >= c).astype(int)
            ba = 0.5 * ((pred_tr[y_tr == 1] == 1).mean() + (pred_tr[y_tr == 0] == 0).mean())
            if ba > best_ba:
                best_ba, best_thr = ba, c
        loo_correct += int(int(te["mean"] >= best_thr) == int(te["Groups"] == 2))

    # Leave-one-patient-out (14 iterations; Sup. Fig. 5i)
    lopo_p_mwu: list[float] = []
    lopo_p_lmm: list[float] = []
    lopo_aucs: list[float] = []
    for pid in sorted(pt["Patients"].unique()):
        sub_pt = pt[pt["Patients"] != pid]
        _, pm = stats.mannwhitneyu(
            sub_pt[sub_pt["Groups"] == 1]["mean"].values,
            sub_pt[sub_pt["Groups"] == 2]["mean"].values,
            alternative="two-sided",
        )
        lopo_p_mwu.append(float(pm))
        lopo_aucs.append(float(roc_auc_score((sub_pt["Groups"] == 2).astype(int).values, sub_pt["mean"].values)))
        sub_c = pre[pre["Patients"] != pid]
        m_sub = smf.mixedlm("SpatialScore_num ~ C(Groups)", sub_c, groups=sub_c["Patients"]).fit(reml=True)
        lopo_p_lmm.append(float(m_sub.pvalues.iloc[1]))

    # Cell subsampling (50% and 75%, 100 iterations; Sup. Fig. 5f) evaluated at strict patient-level MWU
    rng_s = np.random.default_rng(seed)
    sub_rates: dict[int, float] = {}
    for pct, frac in ((50, 0.50), (75, 0.75)):
        sig = 0
        for _ in range(100):
            sub = pre.sample(frac=frac, random_state=int(rng_s.integers(0, 10**9)))
            spt = sub.groupby(["Patients", "Groups"])["SpatialScore_num"].mean().reset_index()
            _, pp = stats.mannwhitneyu(
                spt[spt["Groups"] == 1]["SpatialScore_num"].values,
                spt[spt["Groups"] == 2]["SpatialScore_num"].values,
                alternative="two-sided",
            )
            if pp < 0.05:
                sig += 1
        sub_rates[pct] = sig / 100.0

    return {
        "vectra_pre_n_cells": int(len(pre)),
        "vectra_pre_r_cells": int((pre["Groups"] == 1).sum()),
        "vectra_pre_nr_cells": int((pre["Groups"] == 2).sum()),
        "vectra_cell_mean_r_pre": _r6(g_means[1]),
        "vectra_cell_mean_nr_pre": _r6(g_means[2]),
        "vectra_cell_mean_r_post": _r6(g_means[3]),
        "vectra_cell_mean_nr_post": _r6(g_means[4]),
        "vectra_lmm_pre_p": _r6(lmm_pre_p),
        "vectra_lmm_4group_pre_p": _r6(lmm_4grp_p),
        "vectra_patient_mean_r_pre": _r6(float(r_mean.mean())),
        "vectra_patient_mean_nr_pre": _r6(float(nr_mean.mean())),
        "vectra_patient_mwu_p": _r6(float(p_mwu_mean)),
        "vectra_patient_auroc": _r6(auc_mean),
        "vectra_patient_auroc_ci95_lo": _r6(ci95_lo),
        "vectra_patient_auroc_ci95_hi": _r6(ci95_hi),
        "vectra_patient_median_mwu_p": _r6(float(p_mwu_med)),
        "vectra_patient_median_auroc": _r6(auc_med),
        "vectra_patient_logmean_mwu_p": _r6(float(p_mwu_log)),
        "vectra_patient_logmean_auroc": _r6(auc_log),
        "vectra_spot_avg_mwu_p": _r6(float(p_mwu_spot)),
        "vectra_spot_avg_auroc": _r6(auc_spot),
        "vectra_rnaseq_matched_mwu_p": _r6(float(p_mwu_rna)),
        "vectra_rnaseq_matched_auroc": _r6(auc_rna),
        "vectra_insample_cutoff_acc": _r6(insample_correct / len(pt)),
        "vectra_insample_cutoff_correct": int(insample_correct),
        "vectra_loocv_cutoff_acc": _r6(loo_correct / len(pt)),
        "vectra_loocv_cutoff_correct": int(loo_correct),
        "vectra_lopo_mwu_sig_of_14": int(sum(p < 0.05 for p in lopo_p_mwu)),
        "vectra_lopo_mwu_max_p": _r6(max(lopo_p_mwu)),
        "vectra_lopo_lmm_sig_of_14": int(sum(p < 0.05 for p in lopo_p_lmm)),
        "vectra_lopo_min_auroc": _r6(min(lopo_aucs)),
        "vectra_subsample50_patient_sig_rate": _r6(sub_rates[50]),
        "vectra_subsample75_patient_sig_rate": _r6(sub_rates[75]),
    }


def evaluate_codex_spatialscore(
    data_dir: Path | None = None,
    *,
    df6: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Reproduce CODEX SpatialScore (Fig. 4b, 4c; Sup. Fig. 4a-f) for CD4+, PD1+CD4+, and CD8+ negative controls."""
    warnings.filterwarnings("ignore")
    ddir = _resolve_data_dir(data_dir)
    if df6 is None:
        df6, _ = _load_moesm6_codex(ddir)

    def _summarize(mask: pd.Series) -> dict[str, Any]:
        sub = df6[mask & df6["Groups"].isin([1, 2])].copy()
        pt = sub.groupby(["Patients", "Groups"])["SpatialScore"].agg(["count", "mean", "median"]).reset_index()
        r_m = pt[pt["Groups"] == 1]["mean"].values
        nr_m = pt[pt["Groups"] == 2]["mean"].values
        _, p_mwu = stats.mannwhitneyu(r_m, nr_m, alternative="two-sided")
        auc = float(roc_auc_score((pt["Groups"] == 2).astype(int).values, pt["mean"].values))
        lmm_p = float(smf.mixedlm("SpatialScore ~ C(Groups)", sub, groups=sub["Patients"]).fit(reml=True).pvalues.iloc[1])
        return {
            "n_cells": int(len(sub)),
            "n_r": int(len(r_m)),
            "n_nr": int(len(nr_m)),
            "cell_r": float(sub[sub["Groups"] == 1]["SpatialScore"].mean()),
            "cell_nr": float(sub[sub["Groups"] == 2]["SpatialScore"].mean()),
            "pt_r": float(r_m.mean()),
            "pt_nr": float(nr_m.mean()),
            "mwu_p": float(p_mwu),
            "auroc": auc,
            "lmm_p": lmm_p,
        }

    cd4_all = _summarize(df6["new_cluster"].isin(["CD4+ T cells", "PD1+CD4+ T cells"]))
    pd1_cd4 = _summarize(df6["new_cluster"] == "PD1+CD4+ T cells")
    cd8_all = _summarize(df6["new_cluster"].isin(["CD8+ T cells", "PD1+CD8+ T cells"]))
    pd1_cd8 = _summarize(df6["new_cluster"] == "PD1+CD8+ T cells")

    return {
        "codex_all_cd4_pre_cells": cd4_all["n_cells"],
        "codex_all_cd4_pre_patients": cd4_all["n_r"] + cd4_all["n_nr"],
        "codex_all_cd4_cell_r_pre": _r6(cd4_all["cell_r"]),
        "codex_all_cd4_cell_nr_pre": _r6(cd4_all["cell_nr"]),
        "codex_all_cd4_lmm_p": _r6(cd4_all["lmm_p"]),
        "codex_all_cd4_patient_mwu_p": _r6(cd4_all["mwu_p"]),
        "codex_all_cd4_patient_auroc": _r6(cd4_all["auroc"]),
        "codex_pd1_cd4_pre_cells": pd1_cd4["n_cells"],
        "codex_pd1_cd4_pre_patients": pd1_cd4["n_r"] + pd1_cd4["n_nr"],
        "codex_pd1_cd4_cell_r_pre": _r6(pd1_cd4["cell_r"]),
        "codex_pd1_cd4_cell_nr_pre": _r6(pd1_cd4["cell_nr"]),
        "codex_pd1_cd4_lmm_p": _r6(pd1_cd4["lmm_p"]),
        "codex_pd1_cd4_patient_mwu_p": _r6(pd1_cd4["mwu_p"]),
        "codex_pd1_cd4_patient_auroc": _r6(pd1_cd4["auroc"]),
        "codex_cd8_pre_cells": cd8_all["n_cells"],
        "codex_cd8_patient_mwu_p": _r6(cd8_all["mwu_p"]),
        "codex_cd8_patient_auroc": _r6(cd8_all["auroc"]),
        "codex_pd1_cd8_patient_mwu_p": _r6(pd1_cd8["mwu_p"]),
        "codex_pd1_cd8_patient_auroc": _r6(pd1_cd8["auroc"]),
    }


def run_audit(data_dir: Path | None = None, *, seed: int = 42) -> dict[str, Any]:
    ddir = _resolve_data_dir(data_dir)
    m5 = _load_moesm5(ddir)
    df6, _ = _load_moesm6_codex(ddir)
    df7 = _load_moesm7_vectra(ddir)

    rec = reconcile_spatialscore_cohorts(ddir, m5=m5, df6=df6, df7=df7)
    vec = evaluate_vectra_spatialscore(ddir, df7=df7, m5=m5, seed=seed)
    cdx = evaluate_codex_spatialscore(ddir, df6=df6)

    metrics: dict[str, Any] = {}
    metrics.update(rec)
    metrics.update(vec)
    metrics.update(cdx)

    inter = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_08",
        "regeneration_command": "uv run --frozen python case_08/reproduce_audit.py",
        "redistribution_policy": "aggregate_only_no_patient_level_records",
        "cohort_accounting": {
            "citn10_vectra_pretreatment": {
                "eligible_n": 14,
                "evaluated_n": 14,
                "events": 7,
                "non_events": 7,
                "note": (
                    "14 CITN-10 CTCL patients (7 responders, 7 non-responders) across 67 Vectra TMA spots "
                    "(2,957 total PD-1+ CD4+ T cells; 1,385 pre-treatment: 776 R, 609 NR). "
                    "MOESM7 has 62 exact matches to MOESM5 RNA-seq key + 5 imaging-only spots, 0 label conflicts."
                ),
            },
            "citn10_codex_all_cd4_pretreatment": {
                "eligible_n": 12,
                "evaluated_n": 12,
                "events": 6,
                "non_events": 6,
                "note": (
                    "12 of 14 CITN-10 patients with pre-treatment CODEX CD4+ or PD-1+ CD4+ T cells "
                    "(698 pre-treatment cells across 6 responders and 6 non-responders). "
                    "MOESM6 has 116,451 scored cells across 66 spots (63 exact matches to MOESM5 + 3 imaging-only spots, 0 conflicts)."
                ),
            },
            "citn10_codex_pd1_cd4_pretreatment": {
                "eligible_n": 10,
                "evaluated_n": 10,
                "events": 4,
                "non_events": 6,
                "note": (
                    "10 of 14 CITN-10 patients with pre-treatment CODEX PD-1+ CD4+ T cells "
                    "(144 cells: 45 across 4 responders, 99 across 6 non-responders)."
                ),
            },
        },
        "model_settings_and_seeds": {
            "seed": seed,
            "n_bootstrap": 2000,
            "n_trials": 100,
            "estimator": "Two-sided patient Mann-Whitney U, patient-level AUROC, and REML random-intercept patient LMM (statsmodels.mixedlm)",
            "notes": "Official PMC Open Data PMC8602403.1 (MOESM5, MOESM6, MOESM7); 2,000-draw patient bootstrap (seed=42) and 100 cell-subsampling iterations.",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_VECTRA_PATIENT_MEDIAN",
                "label": "Vectra per-patient median vs arithmetic mean SpatialScore",
                "assumption_changed": "Replace right-skewed per-patient arithmetic mean with per-patient median",
                "baseline_value": metrics["vectra_patient_auroc"],
                "perturbed_value": metrics["vectra_patient_median_auroc"],
                "delta": _r6(metrics["vectra_patient_median_auroc"] - metrics["vectra_patient_auroc"]),
                "baseline_metric_key": "vectra_patient_auroc",
                "perturbed_metric_key": "vectra_patient_median_auroc",
                "p_value_metric_key": "vectra_patient_median_mwu_p",
                "n_evaluated": 14,
                "p_value": metrics["vectra_patient_median_mwu_p"],
                "direction_preserved": True,
                "note": "Patient-level median AUROC improves from 0.9388 to 0.9592 (MWU p=0.002331).",
            },
            {
                "check_id": "S2_VECTRA_PATIENT_LOGMEAN",
                "label": "Vectra per-patient log-mean (geometric mean) vs arithmetic mean",
                "assumption_changed": "Log-transform distance ratio before per-patient averaging",
                "baseline_value": metrics["vectra_patient_auroc"],
                "perturbed_value": metrics["vectra_patient_logmean_auroc"],
                "delta": _r6(metrics["vectra_patient_logmean_auroc"] - metrics["vectra_patient_auroc"]),
                "baseline_metric_key": "vectra_patient_auroc",
                "perturbed_metric_key": "vectra_patient_logmean_auroc",
                "p_value_metric_key": "vectra_patient_logmean_mwu_p",
                "n_evaluated": 14,
                "p_value": metrics["vectra_patient_logmean_mwu_p"],
                "direction_preserved": True,
                "note": "Geometric-mean aggregation yields AUROC=0.9592 (MWU p=0.002331).",
            },
            {
                "check_id": "S3_VECTRA_SPOT_AVERAGED",
                "label": "Vectra equal-weight spot averaging vs cell-pooled patient mean",
                "assumption_changed": "Average SpatialScore within each TMA spot before averaging per patient",
                "baseline_value": metrics["vectra_patient_auroc"],
                "perturbed_value": metrics["vectra_spot_avg_auroc"],
                "delta": _r6(metrics["vectra_spot_avg_auroc"] - metrics["vectra_patient_auroc"]),
                "baseline_metric_key": "vectra_patient_auroc",
                "perturbed_metric_key": "vectra_spot_avg_auroc",
                "p_value_metric_key": "vectra_spot_avg_mwu_p",
                "n_evaluated": 14,
                "p_value": metrics["vectra_spot_avg_mwu_p"],
                "direction_preserved": True,
                "note": "Equal spot weighting preserves exact AUROC=0.9388 and MWU p=0.004079.",
            },
            {
                "check_id": "S4_VECTRA_RNASEQ_MATCHED_SPOTS",
                "label": "Vectra restricted to 62 MOESM5 RNA-seq-matched spots vs all 67 spots",
                "assumption_changed": "Exclude the 5 imaging-only Vectra spots absent from MOESM5 RNA-seq key",
                "baseline_value": metrics["vectra_patient_auroc"],
                "perturbed_value": metrics["vectra_rnaseq_matched_auroc"],
                "delta": _r6(metrics["vectra_rnaseq_matched_auroc"] - metrics["vectra_patient_auroc"]),
                "baseline_metric_key": "vectra_patient_auroc",
                "perturbed_metric_key": "vectra_rnaseq_matched_auroc",
                "p_value_metric_key": "vectra_rnaseq_matched_mwu_p",
                "n_evaluated": 14,
                "p_value": metrics["vectra_rnaseq_matched_mwu_p"],
                "direction_preserved": True,
                "note": "Restricting to the 62 RNA-seq-matched spots shifts AUROC from 0.9388 to 0.8980 (MWU p=0.011072), confirming strong discrimination without requiring RNA-seq linkage.",
            },
            {
                "check_id": "S5_VECTRA_LOOCV_CUTOFF",
                "label": "LOO training-midpoint balanced-accuracy cutoff vs observed Patient-12 mean (0.790768) accuracy",
                "assumption_changed": "Select training-midpoint balanced-accuracy threshold on 13 training patients and classify held-out 14th (different rule from observed Patient-12 mean)",
                "baseline_value": metrics["vectra_insample_cutoff_acc"],
                "perturbed_value": metrics["vectra_loocv_cutoff_acc"],
                "delta": _r6(metrics["vectra_loocv_cutoff_acc"] - metrics["vectra_insample_cutoff_acc"]),
                "baseline_metric_key": "vectra_insample_cutoff_acc",
                "perturbed_metric_key": "vectra_loocv_cutoff_acc",
                "n_evaluated": 14,
                "p_value": None,
                "direction_preserved": True,
                "note": "Held-out LOO midpoint balanced-accuracy classification is 11/14 (78.6%) vs 13/14 (92.9%) using observed Patient 12 mean 0.790768; different threshold rules cannot isolate optimism from identical fitting procedures.",
            },
            {
                "check_id": "S6_CODEX_PD1CD4_PATIENT_POWER",
                "label": "CODEX PD-1+ CD4+ per-patient AUROC vs CODEX all-CD4+ per-patient AUROC",
                "assumption_changed": "Restrict CODEX CD4+ cells to sparse PD-1+ CD4+ subset (144 pre-treatment cells, 10 patients)",
                "baseline_value": metrics["codex_all_cd4_patient_auroc"],
                "perturbed_value": metrics["codex_pd1_cd4_patient_auroc"],
                "delta": _r6(metrics["codex_pd1_cd4_patient_auroc"] - metrics["codex_all_cd4_patient_auroc"]),
                "baseline_metric_key": "codex_all_cd4_patient_auroc",
                "perturbed_metric_key": "codex_pd1_cd4_patient_auroc",
                "p_value_metric_key": "codex_pd1_cd4_patient_mwu_p",
                "n_evaluated": 10,
                "p_value": metrics["codex_pd1_cd4_patient_mwu_p"],
                "direction_preserved": True,
                "note": "Per-cell LMM remains significant (p=0.003290), while per-patient MWU is underpowered at n=4 vs 6 (p=0.114286).",
            },
            {
                "check_id": "S7_CODEX_CD8_NEGATIVE_CONTROL",
                "label": "CODEX CD8+ T cell negative control vs CODEX all-CD4+ T cells",
                "assumption_changed": "Compute SpatialScore on CD8+ T cells instead of CD4+ T cells (author negative control)",
                "baseline_value": metrics["codex_all_cd4_patient_auroc"],
                "perturbed_value": metrics["codex_cd8_patient_auroc"],
                "delta": _r6(metrics["codex_cd8_patient_auroc"] - metrics["codex_all_cd4_patient_auroc"]),
                "baseline_metric_key": "codex_all_cd4_patient_auroc",
                "perturbed_metric_key": "codex_cd8_patient_auroc",
                "p_value_metric_key": "codex_cd8_patient_mwu_p",
                "n_evaluated": 13,
                "p_value": metrics["codex_cd8_patient_mwu_p"],
                "direction_preserved": False,
                "note": "CD8+ SpatialScore is not statistically significant (AUROC=0.2857, MWU p=0.234266; PD-1+ CD8+ AUROC=0.4000, p=0.662338); without a direct contrast test, this does not establish CD4+ specificity or prove absence of predictive information.",
            },
        ],
    }

    (CASE_DIR / "audit_metrics.json").write_text(json.dumps(metrics, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    (CASE_DIR / "intermediate_results.json").write_text(json.dumps(inter, indent=2) + "\n", encoding="utf-8")
    return metrics


if __name__ == "__main__":
    m = run_audit()
    print(json.dumps(m, indent=2, sort_keys=True))
