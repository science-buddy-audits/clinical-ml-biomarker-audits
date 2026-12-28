#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_01.

Audits Kong et al., Nature Communications (2022) (`PMC9240063`, `SBIlab/NetBio`).
Reads public datasets from DATA_DIR (default: data/case_01/) and writes deterministic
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
from scipy import stats
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import GridSearchCV, LeaveOneOut
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_01"),
    )
)

CONTROLS_9: tuple[str, ...] = (
    "PD1",
    "PD-L1",
    "CTLA4",
    "PD1_PD-L1_CTLA4",
    "CD8T1",
    "CAF1",
    "T_exhaust_Pos",
    "TAM_M2_M1_Pos",
    "all-TME-Bio",
)
COHORTS_4: tuple[str, ...] = ("Gide", "Liu", "Kim", "IMvigor210")


def _r6(x: float) -> float:
    return round(float(x), 6)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_01 raw data directory without leaking host paths in function signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def _loocv_gcv(
    X: np.ndarray,
    y: np.ndarray,
    *,
    scale_mode: str = "whole",
    select_k: int | None = None,
) -> dict[str, Any]:
    X_use = StandardScaler().fit_transform(X) if scale_mode == "whole" else X.copy()
    preds = np.zeros(len(y), dtype=int)
    probs = np.zeros(len(y), dtype=float)
    c_grid = np.round(np.arange(0.1, 1.01, 0.1), 2)
    for tr, te in LeaveOneOut().split(X_use):
        Xtr, Xte, ytr = X_use[tr], X_use[te], y[tr]
        if scale_mode == "infold":
            sc = StandardScaler()
            Xtr, Xte = sc.fit_transform(Xtr), sc.transform(Xte)
        if select_k is not None and select_k < Xtr.shape[1]:
            skb = SelectKBest(f_classif, k=select_k)
            Xtr, Xte = skb.fit_transform(Xtr, ytr), skb.transform(Xte)
        lr = LogisticRegression(class_weight="balanced", max_iter=1000, solver="lbfgs")
        gcv = GridSearchCV(lr, {"C": c_grid}, scoring="roc_auc", cv=5).fit(Xtr, ytr)
        preds[te[0]] = gcv.best_estimator_.predict(Xte)[0]
        probs[te[0]] = gcv.best_estimator_.predict_proba(Xte)[0, 1]
    tp = int(np.sum((y == 1) & (preds == 1)))
    tn = int(np.sum((y == 0) & (preds == 0)))
    fp = int(np.sum((y == 0) & (preds == 1)))
    fn = int(np.sum((y == 1) & (preds == 0)))
    p_f = float(stats.fisher_exact([[tp, fn], [fp, tn]])[1])
    return {
        "acc": float(accuracy_score(y, preds)),
        "f1": float(f1_score(y, preds)),
        "auc": float(roc_auc_score(y, probs)),
        "p_fish": p_f,
        "preds": preds,
        "probs": probs,
    }


def _loocv_fast(X: np.ndarray, y: np.ndarray, *, C: float = 0.1) -> tuple[np.ndarray, np.ndarray]:
    preds = np.zeros(len(y), dtype=int)
    probs = np.zeros(len(y), dtype=float)
    for i in range(len(y)):
        tr = np.arange(len(y)) != i
        Xtr, Xte = X[tr], X[i : i + 1]
        mu, sd = Xtr.mean(0), Xtr.std(0)
        sd[sd == 0] = 1.0
        m = LogisticRegression(
            C=C, class_weight="balanced", max_iter=500, solver="lbfgs"
        ).fit((Xtr - mu) / sd, y[tr])
        preds[i] = m.predict((Xte - mu) / sd)[0]
        probs[i] = m.predict_proba((Xte - mu) / sd)[0, 1]
    return preds, probs


def _paired_boot_dauc(
    y: np.ndarray,
    p1: np.ndarray,
    p2: np.ndarray,
    *,
    B: int = 4000,
    seed: int = 7,
) -> tuple[float, float, float, float]:
    rr = np.random.default_rng(seed)
    diffs = []
    for _ in range(B):
        idx = rr.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2:
            continue
        diffs.append(roc_auc_score(y[idx], p1[idx]) - roc_auc_score(y[idx], p2[idx]))
    diffs_arr = np.array(diffs)
    obs = float(roc_auc_score(y, p1) - roc_auc_score(y, p2))
    lo, hi = np.percentile(diffs_arr, [2.5, 97.5])
    p2s = float(min(2.0 * min((diffs_arr <= 0).mean(), (diffs_arr >= 0).mean()), 1.0))
    return obs, float(lo), float(hi), p2s


def _mcnemar_p(y: np.ndarray, pr1: np.ndarray, pr2: np.ndarray) -> tuple[int, int, float]:
    b = int(np.sum((pr1 == y) & (pr2 != y)))
    c = int(np.sum((pr1 != y) & (pr2 == y)))
    pval = float(stats.binomtest(min(b, c), b + c, 0.5).pvalue) if (b + c) > 0 else 1.0
    return b, c, pval


def load_kim_cohort(data_dir: Path | None = None) -> dict[str, Any]:
    """Load Kim et al. (N=45) expression, ssGSEA, Reactome GMT, markers, and PD1-NetBio pathways."""
    warnings.filterwarnings("ignore")
    d = resolve_data_dir(data_dir)
    kim_clin = pd.read_csv(d / "NetBio/data/ImmunoTherapy/Kim_et_al/clinical.txt", sep="\t")
    kim_exp = pd.read_csv(
        d / "NetBio/data/ImmunoTherapy/Kim_et_al/expression_mRNA.norm3.txt", sep="\t"
    )
    kim_ssgsea = pd.read_csv(
        d / "NetBio/data/ImmunoTherapy/ssgsea/Kim/msigdb_c2/ssgsea.txt", sep="\t"
    )
    markers = pd.read_csv(d / "NetBio/data/Marker_summary.txt", sep="\t")

    reactome: dict[str, list[str]] = {}
    with open(d / "NetBio/data/c2.all.v7.2.symbols.gmt", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if parts[0].startswith("REACTOME_"):
                reactome[parts[0]] = parts[2:]

    kim_genes = set(kim_exp[kim_exp.columns[0]].astype(str))
    bdf = pd.read_csv(
        d / "NetBio/result/0_data_collection_and_preprocessing/PD1.txt", sep="\t"
    ).dropna(subset=["gene_id"])
    b_genes: list[str] = []
    for g in bdf.sort_values("propagate_score", ascending=False)["gene_id"].astype(str):
        if g in kim_genes and g not in b_genes:
            b_genes.append(g)
            if len(b_genes) >= 200:
                break
    b_set = set(b_genes)
    pw_list = list(reactome.keys())
    pvals = [
        stats.hypergeom.sf(
            len((set(reactome[pw]) & kim_genes) & b_set) - 1,
            len(kim_genes),
            len(set(reactome[pw]) & kim_genes),
            len(b_set),
        )
        for pw in pw_list
    ]
    _, qvals, _, _ = multipletests(pvals, method="holm-sidak")
    kim_nb_pws = {pw for pw, q in zip(pw_list, qvals) if q <= 0.01}

    kim_samples = [
        s
        for s in kim_clin["ID"].astype(str)
        if s in kim_ssgsea.columns and s in kim_exp.columns
    ]
    y_kim = kim_clin.set_index("ID").loc[kim_samples, "response"].values.astype(int)
    exp_mat = kim_exp.set_index(kim_exp.columns[0])[kim_samples]
    r_df = kim_ssgsea[
        kim_ssgsea[kim_ssgsea.columns[0]].isin(reactome.keys())
    ].set_index(kim_ssgsea.columns[0])[kim_samples]
    all_pw = r_df.index.tolist()
    X_all = r_df.T.values.astype(float)
    nb_idx = [i for i, pw in enumerate(all_pw) if pw in kim_nb_pws]
    non_idx = [i for i, pw in enumerate(all_pw) if pw not in kim_nb_pws]
    pw_sizes = np.array([len(set(reactome[pw]) & kim_genes) for pw in all_pw])

    return {
        "y_kim": y_kim,
        "exp_mat": exp_mat,
        "markers": markers,
        "X_all": X_all,
        "nb_idx": nb_idx,
        "non_idx": non_idx,
        "pw_sizes": pw_sizes,
        "n_reactome_total": int(len(all_pw)),
    }


def audit_saved_cv_tables(data_dir: Path | None = None) -> dict[str, Any]:
    """Audit author 4-cohort LOOCV (71/72) and Monte Carlo CV (72 pairs, naive vs Nadeau-Bengio/FDR)."""
    d = resolve_data_dir(data_dir)
    loocv = pd.read_csv(
        d / "NetBio/result/1_within_study_prediction/LOOCV_LogisticRegression_predictProba_False.txt",
        sep="\t",
    )
    pred_df = pd.read_csv(
        d
        / "NetBio/result/1_within_study_prediction/LOOCV_LogisticRegression_predictProba_False_PredictedResponse.txt",
        sep="\t",
    )
    win_acc, win_f1, non_wins = 0, 0, []
    for st in COHORTS_4:
        nb_r = loocv[(loocv["study"] == st) & (loocv["test_type"] == "NetBio")].iloc[0]
        for ct in CONTROLS_9:
            ct_r = loocv[(loocv["study"] == st) & (loocv["test_type"] == ct)].iloc[0]
            if nb_r["accuracy"] > ct_r["accuracy"]:
                win_acc += 1
            else:
                non_wins.append((st, "acc", ct, float(nb_r["accuracy"]), float(ct_r["accuracy"])))
            if nb_r["F1"] > ct_r["F1"]:
                win_f1 += 1
            else:
                non_wins.append((st, "F1", ct, float(nb_r["F1"]), float(ct_r["F1"])))
    loocv_wins = win_acc + win_f1

    liu_pd1_row = loocv[(loocv["study"] == "Liu") & (loocv["test_type"] == "PD1")].iloc[0]
    liu_pd1_acc = float(liu_pd1_row["accuracy"])
    liu_pd1_n = int(
        liu_pd1_row["TP"] + liu_pd1_row["TN"] + liu_pd1_row["FP"] + liu_pd1_row["FN"]
    )
    liu_pd1_events = int(liu_pd1_row["TP"] + liu_pd1_row["FN"])
    liu_pd1_probs = pred_df[
        (pred_df["study"] == "Liu") & (pred_df["test_type"] == "PD1")
    ]["pred_proba"].values

    mc_df = pd.read_csv(
        d / "NetBio/result/1_within_study_prediction/monteCarlo_testsize_0.2_LogisticRegression.txt",
        sep="\t",
    )
    mc_sum = pd.read_csv(
        d / "NetBio/result/1_within_study_prediction/summary_results_LogisticRegression_test_size_0.2.txt",
        sep="\t",
    )
    mc_rows = []
    for r in mc_sum.itertuples():
        a = (
            mc_df[(mc_df["study"] == r.study) & (mc_df["test_type"] == "NetBio")]
            .sort_values("iternum")[r.metric]
            .values
        )
        b = (
            mc_df[(mc_df["study"] == r.study) & (mc_df["test_type"] == r.control)]
            .sort_values("iternum")[r.metric]
            .values
        )
        diff = a - b
        p_naive = float(stats.ttest_ind(a, b)[1])
        se_nb = float(np.sqrt((1.0 / len(diff) + 0.25) * np.var(diff, ddof=1)))
        p_nb = (
            float(2.0 * stats.t.sf(abs(np.mean(diff) / se_nb), df=len(diff) - 1))
            if se_nb > 0
            else 1.0
        )
        mc_rows.append((r.study, r.metric, r.control, float(np.mean(diff)), p_naive, p_nb))
    mc_audit = pd.DataFrame(
        mc_rows, columns=["study", "metric", "control", "mean_diff", "p_naive", "p_nb"]
    )
    _, mc_audit["fdr_nb"], _, _ = multipletests(mc_audit["p_nb"], method="fdr_bh")

    return {
        "loocv_wins_of_72": int(loocv_wins),
        "loocv_win_acc_of_36": int(win_acc),
        "loocv_win_f1_of_36": int(win_f1),
        "mc_naive_sig_better_of_72": int(
            ((mc_audit["p_naive"] < 0.05) & (mc_audit["mean_diff"] > 0)).sum()
        ),
        "mc_naive_sig_worse_of_72": int(
            ((mc_audit["p_naive"] < 0.05) & (mc_audit["mean_diff"] < 0)).sum()
        ),
        "mc_nadeau_bengio_sig_better_of_72": int(
            ((mc_audit["p_nb"] < 0.05) & (mc_audit["mean_diff"] > 0)).sum()
        ),
        "mc_nadeau_bengio_sig_worse_of_72": int(
            ((mc_audit["p_nb"] < 0.05) & (mc_audit["mean_diff"] < 0)).sum()
        ),
        "mc_nadeau_bengio_fdr_better_of_72": int(
            ((mc_audit["fdr_nb"] < 0.05) & (mc_audit["mean_diff"] > 0)).sum()
        ),
        "liu_pd1_n": liu_pd1_n,
        "liu_pd1_events": liu_pd1_events,
        "liu_pd1_loocv_acc": _r6(liu_pd1_acc),
        "liu_pd1_prob_min": _r6(float(liu_pd1_probs.min())),
        "liu_pd1_prob_max": _r6(float(liu_pd1_probs.max())),
        "liu_pd1_prob_std": _r6(float(liu_pd1_probs.std())),
        "mc_total_pairs": int(len(mc_audit)),
    }


def evaluate_kim_netbio_pipeline(
    data_dir: Path | None = None,
    *,
    kim_data: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Re-execute Kim gastric (N=45) PD1-NetBio LOOCV benchmarks and size-matched random-K null."""
    warnings.filterwarnings("ignore")
    kd = kim_data if kim_data is not None else load_kim_cohort(data_dir)
    y_kim = kd["y_kim"]
    X_all = kd["X_all"]
    nb_idx = kd["nb_idx"]
    non_idx = kd["non_idx"]
    pw_sizes = kd["pw_sizes"]
    exp_mat = kd["exp_mat"]
    markers = kd["markers"]

    res_nb_whole = _loocv_gcv(X_all[:, nb_idx], y_kim, scale_mode="whole")
    res_nb_infold = _loocv_gcv(X_all[:, nb_idx], y_kim, scale_mode="infold")
    res_skb_infold = _loocv_gcv(
        X_all, y_kim, scale_mode="infold", select_k=len(nb_idx)
    )

    pr_nb, pb_nb = _loocv_fast(X_all[:, nb_idx], y_kim)
    pr_all, pb_all = _loocv_fast(X_all, y_kim)
    _, pb_non = _loocv_fast(X_all[:, non_idx], y_kim)
    tex_gl = [
        g
        for g in markers[markers["Name"] == "T_exhaust_Pos"]["Gene_list"]
        .values[0]
        .split(":")
        if g in exp_mat.index
    ]
    pr_tex, pb_tex = _loocv_fast(exp_mat.loc[tex_gl].T.values.astype(float), y_kim)

    auc_nb_c01 = float(roc_auc_score(y_kim, pb_nb))
    auc_all_c01 = float(roc_auc_score(y_kim, pb_all))
    auc_tex_c01 = float(roc_auc_score(y_kim, pb_tex))
    dauc_all, lo_all, hi_all, p_boot_all = _paired_boot_dauc(y_kim, pb_nb, pb_all)
    dauc_non, lo_non, hi_non, p_boot_non = _paired_boot_dauc(y_kim, pb_nb, pb_non)
    dauc_tex, lo_tex, hi_tex, p_boot_tex = _paired_boot_dauc(y_kim, pb_nb, pb_tex)
    _, _, p_mcn_tex = _mcnemar_p(y_kim, pr_nb, pr_tex)

    rng = np.random.default_rng(2025)
    qs = np.quantile(pw_sizes, [0, 0.25, 0.5, 0.75, 1.0])
    nb_q_cnt = [
        int(
            np.sum(
                (pw_sizes[nb_idx] >= qs[q])
                & (pw_sizes[nb_idx] < qs[q + 1] + (1 if q == 3 else 0))
            )
        )
        for q in range(4)
    ]
    q_pools = [
        np.where(
            (pw_sizes >= qs[q]) & (pw_sizes < qs[q + 1] + (1 if q == 3 else 0))
        )[0]
        for q in range(4)
    ]
    sm_aucs = []
    for _ in range(80):
        idx = np.concatenate(
            [rng.choice(q_pools[q], size=nb_q_cnt[q], replace=False) for q in range(4)]
        )
        _, pb_r = _loocv_fast(X_all[:, idx], y_kim)
        sm_aucs.append(roc_auc_score(y_kim, pb_r))
    sm_auc_mean = float(np.mean(sm_aucs))
    sm_auc_p_emp = float((np.sum(np.array(sm_aucs) >= auc_nb_c01) + 1) / (len(sm_aucs) + 1))

    return {
        "kim_n": int(len(y_kim)),
        "kim_events": int(y_kim.sum()),
        "kim_non_events": int((y_kim == 0).sum()),
        "kim_netbio_n_pathways": int(len(nb_idx)),
        "kim_netbio_whole_acc": _r6(res_nb_whole["acc"]),
        "kim_netbio_whole_auc": _r6(res_nb_whole["auc"]),
        "kim_netbio_infold_acc": _r6(res_nb_infold["acc"]),
        "kim_netbio_infold_f1": _r6(res_nb_infold["f1"]),
        "kim_netbio_infold_auc": _r6(res_nb_infold["auc"]),
        "kim_netbio_infold_fisher_p": _r6(res_nb_infold["p_fish"]),
        "kim_selectkbest_infold_auc": _r6(res_skb_infold["auc"]),
        "kim_netbio_c01_auc": _r6(auc_nb_c01),
        "kim_all_reactome_c01_auc": _r6(auc_all_c01),
        "kim_dauc_vs_all_reactome": _r6(dauc_all),
        "kim_dauc_vs_all_boot_p": _r6(p_boot_all),
        "kim_dauc_vs_non_netbio": _r6(dauc_non),
        "kim_dauc_vs_non_boot_p": _r6(p_boot_non),
        "kim_size_matched_randk_mean_auc": _r6(sm_auc_mean),
        "kim_size_matched_randk_p_emp": _r6(sm_auc_p_emp),
        "kim_texhaust_c01_auc": _r6(auc_tex_c01),
        "kim_dauc_vs_texhaust": _r6(dauc_tex),
        "kim_dauc_vs_texhaust_boot_p": _r6(p_boot_tex),
        "kim_mcnemar_p_vs_texhaust": _r6(p_mcn_tex),
        "_rng_after_randk": rng,
    }


def simulate_1d_loocv_signflip(
    data_dir: Path | None = None,
    *,
    kim_data: dict[str, Any] | None = None,
    rng: np.random.Generator | None = None,
) -> dict[str, Any]:
    """Run Kim PD-L1 1D balanced LOOCV sign-flip check and 30-trial Liu-sized Gaussian null simulation."""
    warnings.filterwarnings("ignore")
    kd = kim_data if kim_data is not None else load_kim_cohort(data_dir)
    y_kim = kd["y_kim"]
    exp_mat = kd["exp_mat"]

    if rng is None:
        # Advance seed=2025 identically past the 80 size-matched RandK draws for standalone parity
        rng = np.random.default_rng(2025)
        pw_sizes = kd["pw_sizes"]
        nb_idx = kd["nb_idx"]
        qs = np.quantile(pw_sizes, [0, 0.25, 0.5, 0.75, 1.0])
        nb_q_cnt = [
            int(
                np.sum(
                    (pw_sizes[nb_idx] >= qs[q])
                    & (pw_sizes[nb_idx] < qs[q + 1] + (1 if q == 3 else 0))
                )
            )
            for q in range(4)
        ]
        q_pools = [
            np.where(
                (pw_sizes >= qs[q]) & (pw_sizes < qs[q + 1] + (1 if q == 3 else 0))
            )[0]
            for q in range(4)
        ]
        for _ in range(80):
            for q in range(4):
                rng.choice(q_pools[q], size=nb_q_cnt[q], replace=False)

    x_pdl1 = StandardScaler().fit_transform(exp_mat.loc["CD274"].values.reshape(-1, 1))
    pdl1_raw_auc = float(roc_auc_score(y_kim, x_pdl1[:, 0]))
    _, pdl1_raw_p = [float(v) for v in stats.pearsonr(x_pdl1[:, 0], y_kim)]
    pr_pdl1, pb_pdl1 = _loocv_fast(x_pdl1, y_kim)
    pdl1_loocv_acc = float(accuracy_score(y_kim, pr_pdl1))
    pdl1_loocv_auc = float(roc_auc_score(y_kim, pb_pdl1))

    y_liu_sim = np.array([1] * 47 + [0] * 72)
    sim_accs, sim_aucs = [], []
    for _ in range(30):
        xs = rng.normal(size=(119, 1))
        xs = (xs - xs.mean()) / xs.std()
        ps, pbs = _loocv_fast(xs, y_liu_sim)
        sim_accs.append(float(accuracy_score(y_liu_sim, ps)))
        sim_aucs.append(float(roc_auc_score(y_liu_sim, pbs)))

    return {
        "kim_pdl1_raw_auc": _r6(pdl1_raw_auc),
        "kim_pdl1_raw_pearson_p": _r6(pdl1_raw_p),
        "kim_pdl1_loocv_acc": _r6(pdl1_loocv_acc),
        "kim_pdl1_loocv_auc": _r6(pdl1_loocv_auc),
        "noise_sim_liu_min_loocv_acc": _r6(min(sim_accs)),
        "noise_sim_liu_min_loocv_auc": _r6(min(sim_aucs)),
        "noise_sim_liu_mean_loocv_auc": _r6(float(np.mean(sim_aucs))),
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_01 audit stages and return `(audit_metrics, intermediate_results)`."""
    d = resolve_data_dir(data_dir)
    kim_data = load_kim_cohort(d)
    cv_res = audit_saved_cv_tables(d)
    kim_res = evaluate_kim_netbio_pipeline(d, kim_data=kim_data)
    sim_res = simulate_1d_loocv_signflip(
        d, kim_data=kim_data, rng=kim_res["_rng_after_randk"]
    )

    metrics: dict[str, Any] = {
        "loocv_wins_of_72": cv_res["loocv_wins_of_72"],
        "mc_naive_sig_better_of_72": cv_res["mc_naive_sig_better_of_72"],
        "mc_naive_sig_worse_of_72": cv_res["mc_naive_sig_worse_of_72"],
        "mc_nadeau_bengio_sig_better_of_72": cv_res["mc_nadeau_bengio_sig_better_of_72"],
        "mc_nadeau_bengio_fdr_better_of_72": cv_res["mc_nadeau_bengio_fdr_better_of_72"],
        "mc_nadeau_bengio_sig_worse_of_72": cv_res["mc_nadeau_bengio_sig_worse_of_72"],
        "kim_n": kim_res["kim_n"],
        "kim_netbio_n_pathways": kim_res["kim_netbio_n_pathways"],
        "kim_netbio_whole_acc": kim_res["kim_netbio_whole_acc"],
        "kim_netbio_whole_auc": kim_res["kim_netbio_whole_auc"],
        "kim_netbio_infold_acc": kim_res["kim_netbio_infold_acc"],
        "kim_netbio_infold_f1": kim_res["kim_netbio_infold_f1"],
        "kim_netbio_infold_auc": kim_res["kim_netbio_infold_auc"],
        "kim_netbio_infold_fisher_p": kim_res["kim_netbio_infold_fisher_p"],
        "kim_selectkbest_infold_auc": kim_res["kim_selectkbest_infold_auc"],
        "kim_netbio_c01_auc": kim_res["kim_netbio_c01_auc"],
        "kim_all_reactome_c01_auc": kim_res["kim_all_reactome_c01_auc"],
        "kim_dauc_vs_all_reactome": kim_res["kim_dauc_vs_all_reactome"],
        "kim_dauc_vs_all_boot_p": kim_res["kim_dauc_vs_all_boot_p"],
        "kim_dauc_vs_non_netbio": kim_res["kim_dauc_vs_non_netbio"],
        "kim_dauc_vs_non_boot_p": kim_res["kim_dauc_vs_non_boot_p"],
        "kim_size_matched_randk_mean_auc": kim_res["kim_size_matched_randk_mean_auc"],
        "kim_size_matched_randk_p_emp": kim_res["kim_size_matched_randk_p_emp"],
        "kim_texhaust_c01_auc": kim_res["kim_texhaust_c01_auc"],
        "kim_dauc_vs_texhaust": kim_res["kim_dauc_vs_texhaust"],
        "kim_dauc_vs_texhaust_boot_p": kim_res["kim_dauc_vs_texhaust_boot_p"],
        "kim_mcnemar_p_vs_texhaust": kim_res["kim_mcnemar_p_vs_texhaust"],
        "kim_pdl1_raw_auc": sim_res["kim_pdl1_raw_auc"],
        "kim_pdl1_raw_pearson_p": sim_res["kim_pdl1_raw_pearson_p"],
        "kim_pdl1_loocv_acc": sim_res["kim_pdl1_loocv_acc"],
        "kim_pdl1_loocv_auc": sim_res["kim_pdl1_loocv_auc"],
        "liu_pd1_loocv_acc": cv_res["liu_pd1_loocv_acc"],
        "liu_pd1_prob_min": cv_res["liu_pd1_prob_min"],
        "liu_pd1_prob_max": cv_res["liu_pd1_prob_max"],
        "liu_pd1_prob_std": cv_res["liu_pd1_prob_std"],
        "noise_sim_liu_min_loocv_acc": sim_res["noise_sim_liu_min_loocv_acc"],
        "noise_sim_liu_min_loocv_auc": sim_res["noise_sim_liu_min_loocv_auc"],
    }

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_01",
        "regeneration_command": "uv run --frozen python case_01/reproduce_audit.py",
        "redistribution_policy": (
            "Safe aggregate cohort counts, model settings, and sensitivity summaries only; "
            "no raw expression matrices, ssGSEA profiles, or patient identifiers are exported."
        ),
        "cohort_accounting": {
            "kim_gastric_cohort": {
                "description": "Kim et al. gastric cancer anti-PD-1 cohort with matched mRNA and Reactome ssGSEA matrices.",
                "eligible_n": kim_res["kim_n"],
                "evaluated_n": kim_res["kim_n"],
                "events": kim_res["kim_events"],
                "non_events": kim_res["kim_non_events"],
                "note": "Primary expression/ssGSEA matrices staged only for Kim (N=45, 12 responders, 33 non-responders, K=292 PD1-NetBio pathways).",
            },
            "mc_cv_72_comparisons": {
                "description": "Saved 4-cohort (Gide, Liu, Kim, IMvigor210) x 9 controls x 2 metrics (accuracy, F1) Monte Carlo 80/20 CV comparison table.",
                "eligible_n": cv_res["mc_total_pairs"],
                "evaluated_n": cv_res["mc_total_pairs"],
                "n_repeated_evaluations": 100,
                "note": "Each of 72 pairs summarizes 100 repeated 80/20 Monte Carlo splits (n_test/n_train = 0.25 for Nadeau-Bengio correction).",
            },
            "liu_gaussian_null_sim": {
                "description": "30-trial pure Gaussian noise 1D balanced LOOCV simulation sized to Liu melanoma cohort (N=119, 47 responders, 72 non-responders).",
                "eligible_n": cv_res["liu_pd1_n"],
                "evaluated_n": cv_res["liu_pd1_n"],
                "events": cv_res["liu_pd1_events"],
                "non_events": cv_res["liu_pd1_n"] - cv_res["liu_pd1_events"],
                "n_repeated_evaluations": 30,
                "note": "Matches Liu PD-1 saved LOOCV cohort size (N=119, 47 R / 72 NR) to test 1D class-balanced LOOCV sign-flip behavior under zero signal.",
            },
        },
        "model_settings_and_seeds": {
            "estimator": "LogisticRegression(class_weight='balanced', solver='lbfgs')",
            "seed": 2025,
            "n_bootstrap": 4000,
            "n_permutations": 80,
            "n_trials": 30,
            "cv_folds": 5,
            "regularization": "L2 (GridSearchCV C in 0.1..1.0; fixed C=0.1 for paired controls)",
            "alpha": 0.05,
            "metric_scale": "AUROC [0, 1], Accuracy [0, 1], F1 [0, 1]",
            "notes": "Paired bootstrap uses seed=7 (B=4000); size-matched random-K (80 draws) and 30-trial Gaussian null use np.random.default_rng(2025).",
        },
        "sensitivity_checks": [
            {
                "check_id": "S1_KIM_WHOLE_VS_INFOLD_SCALING",
                "label": "Kim PD1-NetBio whole-cohort vs strictly in-fold StandardScaler",
                "assumption_changed": "Move feature standardization strictly inside each LOOCV fold (nested CV)",
                "baseline_value": metrics["kim_netbio_whole_auc"],
                "perturbed_value": metrics["kim_netbio_infold_auc"],
                "delta": _r6(metrics["kim_netbio_infold_auc"] - metrics["kim_netbio_whole_auc"]),
                "n_evaluated": metrics["kim_n"],
                "p_value": metrics["kim_netbio_infold_fisher_p"],
                "direction_preserved": True,
                "note": "In-fold scaling preserves strong Kim PD1-NetBio discrimination (0.820707 -> 0.805556; Acc=84.4%).",
            },
            {
                "check_id": "S2_MC_CV_NADEAU_BENGIO_CORRECTION",
                "label": "Monte Carlo CV naive unpaired t-test vs Nadeau-Bengio corrected t-test",
                "assumption_changed": "Account for overlapping 80/20 training folds via Nadeau-Bengio variance factor (1/n + 0.25)",
                "baseline_value": float(metrics["mc_naive_sig_better_of_72"]),
                "perturbed_value": float(metrics["mc_nadeau_bengio_sig_better_of_72"]),
                "delta": float(
                    metrics["mc_nadeau_bengio_sig_better_of_72"]
                    - metrics["mc_naive_sig_better_of_72"]
                ),
                "n_evaluated": 72,
                "p_value": None,
                "direction_preserved": False,
                "note": "Significant wins drop from 55/72 (76.4%) to 21/72 (29.2%) nominal and 10/72 (13.9%) after BH-FDR.",
            },
            {
                "check_id": "S3_KIM_NETBIO_VS_TEXHAUST_POS",
                "label": "Kim PD1-NetBio (C=0.1) minus existing T_exhaust_Pos signature (C=0.1)",
                "assumption_changed": "Contrast published 46-gene T_exhaust_Pos baseline (0.792929) vs PD1-NetBio (0.818182) on identical Kim LOOCV folds",
                "baseline_value": metrics["kim_texhaust_c01_auc"],
                "perturbed_value": metrics["kim_netbio_c01_auc"],
                "delta": metrics["kim_dauc_vs_texhaust"],
                "baseline_metric_key": "kim_texhaust_c01_auc",
                "perturbed_metric_key": "kim_netbio_c01_auc",
                "p_value_metric_key": "kim_dauc_vs_texhaust_boot_p",
                "n_evaluated": metrics["kim_n"],
                "p_value": metrics["kim_dauc_vs_texhaust_boot_p"],
                "direction_preserved": True,
                "note": "Contrast is PD1-NetBio minus T_exhaust_Pos (+0.025253 AUROC); difference is non-significant by two-sided paired bootstrap (p=0.7775) and McNemar exact test (p=1.000).",
            },
            {
                "check_id": "S4_KIM_PDL1_RAW_VS_1D_LOOCV",
                "label": "Kim PD-L1 (CD274) raw AUROC vs 1D balanced LOOCV AUROC",
                "assumption_changed": "Evaluate null single-gene predictor under class-balanced 1D LOOCV",
                "baseline_value": metrics["kim_pdl1_raw_auc"],
                "perturbed_value": metrics["kim_pdl1_loocv_auc"],
                "delta": _r6(metrics["kim_pdl1_loocv_auc"] - metrics["kim_pdl1_raw_auc"]),
                "n_evaluated": metrics["kim_n"],
                "p_value": metrics["kim_pdl1_raw_pearson_p"],
                "direction_preserved": False,
                "note": "Null PD-L1 (raw AUROC 0.469697, Pearson p=0.396) collapses to LOOCV AUROC 0.060606 due to leave-one-out class-mean shift.",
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
