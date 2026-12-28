#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_04.

Audits Chen et al., Nature Communications (2024) (`PMC10891053`, `Yangzi-Chen2023/GC_NC-Res`).
Reads public datasets from DATA_DIR (default: data/case_04/) and writes deterministic
metrics to `audit_metrics.json` and safe trial/cohort aggregates to `intermediate_results.json`.

All core analytical stages are exposed as modular, pure functions so `analysis.ipynb`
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
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from lifelines.utils import concordance_index
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedShuffleSplit
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

DATA_DIR = Path(
    os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_04"),
    )
)

# Exact ordered 10-metabolite diagnostic panel (10-DM) from GC_diagnosis_model/run.ipynb
# (zero-based cell 8 / one-based cell 9 output table).
PANEL_10DM_NOTEBOOK_ORDER: list[str] = [
    "Succinate_neg-079",
    "Uridine_neg-088",
    "S-Adenosyl-methionine_pos-139",
    "N-Acetyl-D-glucosamine 6-phosphate_neg-061",
    "Serotonin_pos-142",
    "Pyroglutamic acid_neg-072",
    "Neopterin_pos-117",
    "Lactic acid_neg-055",
    "2-Aminooctanoic acid_pos-006",
    "NMN_pos-162",
]

# Complete upstream exclusion list from GC_diagnosis_model/run.ipynb (zero-based cell 4 / one-based cell 5):
# four metabolites excluded due to poor mass-spectrometry peak shapes.
EXCLUDED_DIAG_CANDIDATES: tuple[str, ...] = (
    "Glycerate-2P_Glycerate-3P_neg-006",
    "Citraconic acid_neg-025",
    "Pyridoxine_pos-137",
    "Argininosuccinic acid_pos-039",
)


def resolve_data_dir(data_dir: Path | None = None) -> Path:
    """Resolve the case_04 raw data directory without leaking host paths in function signatures."""
    if data_dir is not None:
        return Path(data_dir)
    env_override = os.environ.get("DATA_DIR")
    if env_override:
        return Path(env_override)
    return DATA_DIR


def bootstrap_auc_intervals(
    y_true: np.ndarray,
    scores: np.ndarray,
    *,
    seed: int = 10,
    n_boot: int = 1000,
) -> dict[str, Any]:
    """Compute bootstrap AUROC intervals with full statistical provenance.

    Computes both the authors' 5th-95th percentile interval (nominal 90%, mislabeled as
    '95%CI' in run.ipynb and RSF_final.ipynb) and the nominal 2.5th-97.5th percentile
    interval (nominal 95%), recording seed, total draws, accepted two-class draws,
    resampling unit, quantile convention, and estimator.
    """
    rng = np.random.RandomState(seed)
    boot_list: list[float] = []
    for _ in range(n_boot):
        idx = rng.randint(0, len(y_true), len(y_true))
        if len(np.unique(y_true[idx])) == 2:
            boot_list.append(float(roc_auc_score(y_true[idx], scores[idx])))
    boot_scores = np.sort(np.asarray(boot_list, dtype=float))
    accepted = int(len(boot_scores))
    ci_90 = [
        float(boot_scores[int(0.05 * accepted)]),
        float(boot_scores[int(0.95 * accepted)]),
    ]
    ci_95 = [
        float(boot_scores[int(0.025 * accepted)]),
        float(boot_scores[int(0.975 * accepted)]),
    ]
    return {
        "estimator": "sklearn.metrics.roc_auc_score",
        "resampling_unit": "participant_prediction_row_with_replacement",
        "quantile_convention": "sorted_index_floor_alpha_times_accepted_draws",
        "seed": int(seed),
        "n_boot_requested": int(n_boot),
        "accepted_draws": accepted,
        "ci_90": ci_90,
        "ci_95": ci_95,
    }


def fit_cox_with_fallback(
    df_train: pd.DataFrame,
    df_test: pd.DataFrame,
    penalizer: float,
    l1_ratio: float = 0.0,
) -> dict[str, Any]:
    """Fit penalized CoxPH with a deduplicated fallback schedule and explicit warning capture.

    Distinguishes primary fits, convergence warnings, successful fallbacks, and
    constant-prediction failures (never classifying constant fallback predictions
    as a successful Cox fit).
    """
    raw_attempts = [
        (float(penalizer), float(l1_ratio)),
        (float(max(penalizer, 0.01)), float(l1_ratio)),
        (0.1, float(l1_ratio)),
        (1.0, 0.0),
    ]
    attempts: list[tuple[float, float]] = []
    for pair in raw_attempts:
        if pair not in attempts:
            attempts.append(pair)

    failures = 0
    warning_messages: list[str] = []
    for idx, (p_try, l1_try) in enumerate(attempts):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                model = CoxPHFitter(penalizer=p_try, l1_ratio=l1_try).fit(df_train, "t", "e")
                ph = model.predict_partial_hazard(df_test).values
            except Exception as exc:
                failures += 1
                warning_messages.append(f"FitException({p_try},{l1_try}): {type(exc).__name__}")
                continue
            finally:
                step_warnings = [
                    f"{w.category.__name__}: {str(w.message).strip()[:160]}"
                    for w in caught
                    if not issubclass(w.category, DeprecationWarning)
                ]
                warning_messages.extend(step_warnings)

            finite_ok = bool(np.all(np.isfinite(ph)))
            non_constant_ok = finite_ok and (len(ph) <= 1 or float(np.std(ph)) > 1e-12)
            if non_constant_ok:
                is_fb = idx > 0
                if is_fb:
                    fit_status = "fallback_with_warnings" if warning_messages else "fallback_ok"
                else:
                    fit_status = "primary_with_warnings" if warning_messages else "primary_ok"
                return {
                    "partial_hazard": ph,
                    "penalizer_used": float(p_try),
                    "l1_ratio_used": float(l1_try),
                    "fallback_used": is_fb,
                    "constant_prediction_fallback": False,
                    "fit_succeeded": True,
                    "fit_status": fit_status,
                    "convergence_failures": failures,
                    "warning_count": len(warning_messages),
                    "warning_messages": list(warning_messages),
                }
            if finite_ok and not non_constant_ok:
                warning_messages.append(
                    f"ConstantPrediction({p_try},{l1_try}): partial_hazard std={float(np.std(ph)):.3e}"
                )
            failures += 1
    return {
        "partial_hazard": np.ones(len(df_test), dtype=float),
        "penalizer_used": 1.0,
        "l1_ratio_used": 0.0,
        "fallback_used": True,
        "constant_prediction_fallback": True,
        "fit_succeeded": False,
        "fit_status": "constant_prediction_failed",
        "convergence_failures": failures,
        "warning_count": len(warning_messages),
        "warning_messages": warning_messages,
    }


class FastRSF:
    """Deterministic log-rank Random Survival Forest approximation for matched within-estimator checks."""

    def __init__(
        self,
        n_estimators: int = 60,
        min_split: int = 10,
        min_leaf: int = 15,
        random_state: int = 20,
    ) -> None:
        self.n_estimators = n_estimators
        self.min_split = min_split
        self.min_leaf = min_leaf
        self.rs = random_state
        self.trees: list[Any] = []
        self.oob: list[np.ndarray] = []

    def _leaf(self, t: np.ndarray, e: np.ndarray, t_all: np.ndarray) -> float:
        ev = t[e == 1]
        if len(ev) == 0:
            return 0.0
        ut, cnt = np.unique(ev, return_counts=True)
        dh = cnt / np.maximum(np.sum(t[:, None] >= ut[None, :], axis=0), 1.0)
        idx = np.searchsorted(ut, t_all, side="right") - 1
        hc = np.cumsum(dh)
        return float(np.where(idx >= 0, hc[np.maximum(idx, 0)], 0.0).sum())

    def _build(
        self,
        X: np.ndarray,
        t: np.ndarray,
        e: np.ndarray,
        t_all: np.ndarray,
        rng: np.random.RandomState,
        mf: int,
    ) -> tuple[Any, ...]:
        n = len(t)
        if n < self.min_split or np.sum(e) == 0 or n < 2 * self.min_leaf:
            return ("L", self._leaf(t, e, t_all))
        tu = np.unique(t[e == 1])
        best_s, best_f, best_thr = -1.0, -1, 0.0
        for f in rng.choice(X.shape[1], size=mf, replace=False):
            xv = X[:, f]
            order = np.argsort(xv, kind="mergesort")
            xs, ts, es = xv[order], t[order], e[order]
            r_mat = (ts[:, None] >= tu[None, :]).astype(float)
            d_mat = ((ts[:, None] == tu[None, :]) & (es[:, None] == 1)).astype(float)
            y_tot, d_tot = r_mat.sum(0), d_mat.sum(0)
            y1 = np.cumsum(r_mat, 0)[self.min_leaf - 1 : n - self.min_leaf]
            d1 = np.cumsum(d_mat, 0)[self.min_leaf - 1 : n - self.min_leaf]
            valid = xs[self.min_leaf - 1 : n - self.min_leaf] < xs[self.min_leaf : n - self.min_leaf + 1]
            if not np.any(valid):
                continue
            e1 = d_tot[None, :] * (y1 / np.maximum(y_tot[None, :], 1.0))
            var = np.where(
                y_tot[None, :] > 1,
                d_tot[None, :]
                * (y_tot[None, :] - d_tot[None, :])
                * y1
                * (y_tot[None, :] - y1)
                / (y_tot[None, :] ** 2 * np.maximum(y_tot[None, :] - 1, 1.0)),
                0.0,
            )
            den = var.sum(1)
            mask = valid & (den > 1e-12)
            num = (d1 - e1).sum(1) ** 2
            stat = np.full(len(den), -1.0, dtype=float)
            np.divide(num, den, out=stat, where=mask)
            bi = int(np.argmax(stat))
            if stat[bi] > best_s:
                best_s = float(stat[bi])
                best_f = int(f)
                best_thr = float(0.5 * (xs[self.min_leaf - 1 + bi] + xs[self.min_leaf + bi]))
        if best_s <= 0:
            return ("L", self._leaf(t, e, t_all))
        lm = X[:, best_f] <= best_thr
        return (
            "N",
            best_f,
            best_thr,
            self._build(X[lm], t[lm], e[lm], t_all, rng, mf),
            self._build(X[~lm], t[~lm], e[~lm], t_all, rng, mf),
        )

    def fit(self, X: np.ndarray, t: np.ndarray, e: np.ndarray) -> FastRSF:
        rng = np.random.RandomState(self.rs)
        n, p = X.shape
        mf = max(1, int(np.sqrt(p)))
        t_all = np.unique(t[e == 1])
        self.trees, self.oob = [], []
        for _ in range(self.n_estimators):
            b = rng.randint(0, n, n)
            self.trees.append(self._build(X[b], t[b], e[b], t_all, rng, mf))
            self.oob.append(np.setdiff1d(np.arange(n), b))
        return self

    def _pt(self, nd: tuple[Any, ...], X: np.ndarray) -> np.ndarray:
        if nd[0] == "L":
            return np.full(len(X), nd[1])
        _, f, thr, left, right = nd
        out = np.empty(len(X))
        lm = X[:, f] <= thr
        if np.any(lm):
            out[lm] = self._pt(left, X[lm])
        if np.any(~lm):
            out[~lm] = self._pt(right, X[~lm])
        return out

    def predict(self, X: np.ndarray) -> np.ndarray:
        return np.mean([self._pt(tr, X) for tr in self.trees], axis=0)

    def predict_oob(self, X: np.ndarray) -> np.ndarray:
        s = np.zeros(len(X))
        c = np.zeros(len(X))
        for tr, ob in zip(self.trees, self.oob):
            if len(ob):
                s[ob] += self._pt(tr, X[ob])
                c[ob] += 1
        return np.where(c > 0, s / np.maximum(c, 1), np.mean(s / np.maximum(c, 1)))


def permutation_importance_cindex(
    model: FastRSF,
    X: np.ndarray,
    t: np.ndarray,
    e: np.ndarray,
    *,
    n_iter: int = 2,
    oob: bool = False,
    seed: int = 20,
) -> np.ndarray:
    """Compute permutation importance by Harrell C-index drop on either OOB or held-out samples."""
    rng = np.random.RandomState(seed)
    base_pred = model.predict_oob(X) if oob else model.predict(X)
    base_c = concordance_index(t, -base_pred, e)
    imps = np.zeros(X.shape[1])
    X_work = X.copy()
    for j in range(X.shape[1]):
        orig = X_work[:, j].copy()
        drops = []
        for _ in range(n_iter):
            X_work[:, j] = rng.permutation(orig)
            perm_pred = model.predict_oob(X_work) if oob else model.predict(X_work)
            drops.append(base_c - concordance_index(t, -perm_pred, e))
        X_work[:, j] = orig
        imps[j] = float(np.mean(drops))
    return imps


def load_matrices(data_dir: Path | None = None) -> dict[str, Any]:
    """Load and validate all diagnostic and prognostic matrices, sample IDs, and outcome alignment."""
    base = resolve_data_dir(data_dir) / "GC_NC-Res"
    d_dir = base / "GC_diagnosis_model" / "Data"
    p_dir = base / "GC_prognosis_model" / "Data"

    Xtr_d = pd.read_excel(d_dir / "Xtrain.xlsx", index_col=0)
    ytr_d = pd.read_excel(d_dir / "ytrain.xlsx", index_col=0)
    Xte_d = pd.read_excel(d_dir / "Xtest.xlsx", index_col=0)
    yte_d = pd.read_excel(d_dir / "ytest.xlsx", index_col=0)
    Xex_d = pd.read_excel(d_dir / "Xexternal_test.xlsx", index_col=0)
    yex_d = pd.read_excel(d_dir / "yexternal_test.xlsx", index_col=0)
    disc_d = pd.read_excel(d_dir / "discovery_set.xlsx", index_col=0)
    pred_te = pd.read_excel(d_dir / "model_prediction_results_for_test.xlsx")
    pred_ex = pd.read_excel(d_dir / "model_prediction_results_for_external_test.xlsx")
    bio_s1 = pd.read_excel(d_dir / "Biomarker_clinical.xlsx", sheet_name="Sheet1")
    bio_s2 = pd.read_excel(d_dir / "Biomarker_clinical.xlsx", sheet_name="Sheet2")

    Xtr_p = pd.read_excel(p_dir / "Xtrain.xlsx", index_col=0)
    ytr_p = pd.read_excel(p_dir / "ytrain.xlsx", index_col=0)
    Xte_p = pd.read_excel(p_dir / "Xtest.xlsx", index_col=0)
    yte_p = pd.read_excel(p_dir / "ytest.xlsx", index_col=0)
    risk_df = pd.read_excel(p_dir / "risk_score.xlsx")
    fimp_df = pd.read_excel(p_dir / "prognosis_feature_importances.xlsx")

    # Diagnostic split uniqueness, alignment, and disjointness
    assert disc_d["sample_id"].is_unique, "discovery_set sample_id not unique"
    assert Xtr_d["sample_id"].is_unique and Xte_d["sample_id"].is_unique and Xex_d["sample_id"].is_unique
    assert len(Xtr_d) == len(ytr_d) and len(Xte_d) == len(yte_d) and len(Xex_d) == len(yex_d)
    assert list(Xtr_d.index) == list(ytr_d.index), "Diagnostic Xtrain/ytrain index mismatch"
    assert list(Xte_d.index) == list(yte_d.index), "Diagnostic Xtest/ytest index mismatch"
    assert [str(x).split("_")[-1] for x in yex_d.index] == list(Xex_d["sample_id"].astype(str)), (
        "Diagnostic Xexternal_test/yexternal_test sample_id alignment mismatch"
    )

    id_tr = set(Xtr_d["sample_id"].astype(str))
    id_te = set(Xte_d["sample_id"].astype(str))
    id_ex = set(Xex_d["sample_id"].astype(str))
    assert id_tr.isdisjoint(id_te) and id_tr.isdisjoint(id_ex) and id_te.isdisjoint(id_ex), (
        "Diagnostic splits overlap"
    )
    assert set(disc_d["sample_id"].astype(str)) == (id_tr | id_te), "discovery_set != Train U Test1"

    # Prognostic sample-ID uniqueness, train/test disjointness, X/y alignment, and risk_score alignment
    assert Xtr_p["Sample"].is_unique and Xte_p["Sample"].is_unique, "Prognostic Sample IDs not unique"
    id_ptr = set(Xtr_p["Sample"].astype(str))
    id_pte = set(Xte_p["Sample"].astype(str))
    assert id_ptr.isdisjoint(id_pte), "Prognostic train/test Sample IDs overlap"
    assert len(Xtr_p) == len(ytr_p) == 121, "Prognostic train X/y length mismatch"
    assert len(Xte_p) == len(yte_p) == len(risk_df) == 60, "Prognostic test X/y/risk_score length mismatch"
    assert list(Xtr_p["Sample"].astype(str)) == list(ytr_p["Sample"].astype(str)), "Prognostic Xtrain/ytrain Sample alignment mismatch"
    assert list(Xte_p["Sample"].astype(str)) == list(yte_p["Sample"].astype(str)), "Prognostic Xtest/ytest Sample alignment mismatch"
    assert list(Xte_p["Sample"].astype(str)) == list(risk_df["Sample"].astype(str)), "Prognostic Xtest/risk_score Sample alignment mismatch"
    assert np.allclose(risk_df["OS"].values.astype(float), yte_p["OS"].values.astype(float)), (
        "risk_score.xlsx OS does not align with ytest.xlsx OS"
    )
    assert np.array_equal(risk_df["State"].values.astype(int), yte_p["OS_State"].values.astype(int)), (
        "risk_score.xlsx State does not align with ytest.xlsx OS_State"
    )

    return {
        "Xtr_d": Xtr_d,
        "ytr_d": ytr_d,
        "Xte_d": Xte_d,
        "yte_d": yte_d,
        "Xex_d": Xex_d,
        "yex_d": yex_d,
        "disc_d": disc_d,
        "pred_te": pred_te,
        "pred_ex": pred_ex,
        "bio_s1": bio_s1,
        "bio_s2": bio_s2,
        "Xtr_p": Xtr_p,
        "ytr_p": ytr_p,
        "Xte_p": Xte_p,
        "yte_p": yte_p,
        "risk_df": risk_df,
        "fimp_df": fimp_df,
    }


def inspect_author_notebooks(data_dir: Path | None = None) -> dict[str, Any]:
    """Static source-code and output inspection of `run.ipynb` and `RSF_final.ipynb`.

    Uses explicit zero-based cell indices (noting 1-based equivalents) to verify:
    - All 6 steps of the prognostic test-outcome selection chain in RSF_final.ipynb
      (zero-based cells 5-10 / one-based cells 6-11).
    - All 4 excluded poor-peak-shape metabolites in run.ipynb (zero-based cell 4 / one-based cell 5).
    - Exact ordered 10-DM panel in run.ipynb output (zero-based cell 8 / one-based cell 9).
    - Authors' displayed external Cohort 2 interval [0.868, 0.965] in run.ipynb (zero-based cell 10 / one-based cell 11).
    """
    base = resolve_data_dir(data_dir) / "GC_NC-Res"
    run_nb = json.loads((base / "GC_diagnosis_model" / "run.ipynb").read_text(encoding="utf-8"))
    rsf_nb = json.loads((base / "GC_prognosis_model" / "RSF_final.ipynb").read_text(encoding="utf-8"))

    run_cells = run_nb.get("cells", [])
    rsf_cells = rsf_nb.get("cells", [])

    diag_src = "\n".join("".join(c.get("source", [])) for c in run_cells)
    rsf_src = "\n".join("".join(c.get("source", [])) for c in rsf_cells)

    run_counters = [c.get("execution_count") for c in run_cells]
    rsf_counters = [c.get("execution_count") for c in rsf_cells]
    non_null_run = [x for x in run_counters if isinstance(x, int)]

    # Verify all 6 steps of the RSF_final.ipynb test-outcome leakage chain (zero-based cells 5-10 / 1-based cells 6-11)
    c5 = "".join(rsf_cells[5].get("source", [])) if len(rsf_cells) > 5 else ""
    c6 = "".join(rsf_cells[6].get("source", [])) if len(rsf_cells) > 6 else ""
    c7 = "".join(rsf_cells[7].get("source", [])) if len(rsf_cells) > 7 else ""
    c8 = "".join(rsf_cells[8].get("source", [])) if len(rsf_cells) > 8 else ""
    c9 = "".join(rsf_cells[9].get("source", [])) if len(rsf_cells) > 9 else ""
    c10 = "".join(rsf_cells[10].get("source", [])) if len(rsf_cells) > 10 else ""

    leakage_chain = {
        "cell_0based_5_perm_fit_on_test": "perm.fit(Xtest, ytest)" in c5,
        "cell_0based_6_sort_test_importances": "feature_importances.sort_values" in c6,
        "cell_0based_7_sweep_feature_counts_on_test": (
            "for i in range(1,len(feature_importances)+1)" in c7 and "Xtest_sel" in c7
        ),
        "cell_0based_8_select_top_28": "feature_importances.iloc[0:28]" in c8,
        "cell_0based_9_refit_on_selected": "rsf_sel.fit(Xtrain_sel,ytrain)" in c9,
        "cell_0based_10_score_on_test": "rsf_sel.score(Xtest_sel,ytest)" in c10,
    }
    leakage_chain_confirmed = all(leakage_chain.values())

    # Verify all 4 upstream diagnostic exclusions in run.ipynb (zero-based cell 4 / one-based cell 5)
    run_c4 = "".join(run_cells[4].get("source", [])) if len(run_cells) > 4 else ""
    exclusions_found = [m for m in EXCLUDED_DIAG_CANDIDATES if m in run_c4]
    all_4_exclusions_verified = len(exclusions_found) == 4

    # Parse exact ordered 10-DM panel from run.ipynb cell 8 (0-based) output table
    run_c8_text = ""
    if len(run_cells) > 8:
        for out in run_cells[8].get("outputs", []):
            txt = "".join(out.get("data", {}).get("text/plain", []))
            if "feature_name" in txt:
                run_c8_text = txt
                break
    upstream_10dm_parsed: list[str] = []
    for line in run_c8_text.splitlines():
        m = re.match(r"^\s*(\d+)\s+(.+?)\s+0\.\d+\s*$", line)
        if m:
            upstream_10dm_parsed.append(m.group(2).strip())
    panel_matches_upstream_output = upstream_10dm_parsed == PANEL_10DM_NOTEBOOK_ORDER

    # Parse authors' displayed external Cohort 2 interval from run.ipynb cell 10 (0-based) output
    author_ext2_ci_lo: float | None = None
    author_ext2_ci_hi: float | None = None
    if len(run_cells) > 10:
        c10_out = "".join(
            "".join(o.get("text", []))
            for o in run_cells[10].get("outputs", [])
            if o.get("output_type") == "stream"
        )
        m_ci = re.search(r"Confidence interval for the score:\s*\[(\d+\.\d+)\s*-\s*(\d+\.\d+)\]", c10_out)
        if m_ci:
            author_ext2_ci_lo = float(m_ci.group(1))
            author_ext2_ci_hi = float(m_ci.group(2))

    return {
        "rsf_test_perm_leak": leakage_chain["cell_0based_5_perm_fit_on_test"],
        "rsf_leakage_chain_confirmed": leakage_chain_confirmed,
        "rsf_leakage_chain_steps": leakage_chain,
        "rsf_cell_indexing_note": "Zero-based cells 5-10 (one-based cells 6-11) of GC_prognosis_model/RSF_final.ipynb",
        "ci90_as_95_rsf": ("0.05 * len(sorted_scores)" in rsf_src and "95%CI" in rsf_src),
        "ci90_as_95_diag": ("0.05 * len(sorted_scores)" in diag_src and "95%CI" in diag_src),
        "diag_lasso_alpha_005_in_notebook": ("alpha=0.005" in diag_src or "alpha = 0.005" in diag_src),
        "run_ipynb_exec_counters": run_counters,
        "rsf_ipynb_exec_counters": rsf_counters,
        "run_ipynb_is_nonsequential": non_null_run != sorted(non_null_run),
        "rsf_notebook_comment_147_c": "0.660458" in rsf_src,
        "upstream_excluded_candidates_verified": exclusions_found,
        "all_4_upstream_exclusions_verified": all_4_exclusions_verified,
        "upstream_10dm_output_order": upstream_10dm_parsed,
        "panel_10dm_matches_upstream_output": panel_matches_upstream_output,
        "diag_ext2_author_displayed_ci_lo": author_ext2_ci_lo,
        "diag_ext2_author_displayed_ci_hi": author_ext2_ci_hi,
    }


def audit_diagnostic_cohorts_and_saved_predictions(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    threshold: float = 0.5,
) -> dict[str, Any]:
    """Audit Cohort 1 differential metabolites, resampling overlap, saved 10-DM scores, and 3-biomarker complete cases."""
    m = matrices if matrices is not None else load_matrices(data_dir)
    Xtr_d, Xte_d, Xex_d = m["Xtr_d"], m["Xte_d"], m["Xex_d"]
    disc_d, pred_te, pred_ex = m["disc_d"], m["pred_te"], m["pred_ex"]
    bio1, bio2 = m["bio_s1"].copy(), m["bio_s2"].copy()

    meta_cols = [c for c in Xtr_d.columns if c != "sample_id"]
    id_tr = set(Xtr_d["sample_id"].astype(str))
    id_te = set(Xte_d["sample_id"].astype(str))
    id_ex = set(Xex_d["sample_id"].astype(str))

    ct_batch = pd.crosstab(disc_d["batch"], disc_d["type"])
    chi2_b, p_b, _, _ = stats.chi2_contingency(ct_batch)
    X_c1 = disc_d[meta_cols].values.astype(float)
    gc_mask = (disc_d["type"] == "P").values
    pvals_c1 = [stats.mannwhitneyu(X_c1[gc_mask, j], X_c1[~gc_mask, j]).pvalue for j in range(len(meta_cols))]
    fc_c1 = np.array([np.mean(X_c1[gc_mask, j]) / np.mean(X_c1[~gc_mask, j]) for j in range(len(meta_cols))])
    _, fdr_c1, _, _ = multipletests(pvals_c1, method="fdr_bh")
    n_diff_c1 = int(np.sum((fdr_c1 < 0.05) & ((fc_c1 > 1.25) | (fc_c1 < 0.8))))

    seen_resamp: set[str] = set()
    for seed in range(20):
        for _, grp in disc_d.groupby("batch"):
            tr_idx, _ = next(
                StratifiedShuffleSplit(n_splits=1, test_size=0.33, random_state=seed).split(grp, grp["type"])
            )
            seen_resamp.update(grp.iloc[tr_idx]["sample_id"].astype(str))
    test1_in_20_resamples_n = len(seen_resamp & id_te)

    yt1 = pred_te["clinical_state"].isin([1, "GC", "P"]).astype(int).values
    sc1 = pred_te["pred_score"].values.astype(float)
    yt2 = pred_ex["clinical_state"].isin([1, "GC", "P"]).astype(int).values
    sc2 = pred_ex["pred_score"].values.astype(float)

    auc_t1 = float(roc_auc_score(yt1, sc1))
    boot_t1 = bootstrap_auc_intervals(yt1, sc1, seed=10, n_boot=1000)
    auc_t2 = float(roc_auc_score(yt2, sc2))
    boot_t2 = bootstrap_auc_intervals(yt2, sc2, seed=10, n_boot=1000)
    p_t2 = float(stats.mannwhitneyu(sc2[yt2 == 1], sc2[yt2 == 0]).pvalue)

    sens_t1 = float(np.mean(sc1[yt1 == 1] > threshold))
    spec_t1 = float(np.mean(sc1[yt1 == 0] <= threshold))
    n_ext_gc_gt = int(np.sum(sc2[yt2 == 1] > threshold))
    n_ext_gc_ge = int(np.sum(sc2[yt2 == 1] >= threshold))
    n_ext_ngc_le = int(np.sum(sc2[yt2 == 0] <= threshold))
    sens_t2_gt = float(np.mean(sc2[yt2 == 1] > threshold))
    sens_t2_ge = float(np.mean(sc2[yt2 == 1] >= threshold))
    spec_t2 = float(np.mean(sc2[yt2 == 0] <= threshold))

    mask_ia2 = pred_ex["stage"].isin(["N", "IA"]).values
    auc_ia2 = float(roc_auc_score(yt2[mask_ia2], sc2[mask_ia2]))
    stage_ia_gc = (pred_ex["stage"] == "IA").values
    stage_ia_n = int(np.sum(stage_ia_gc))
    stage_ia_pos_n = int(np.sum(sc2[stage_ia_gc] > threshold))

    bt_map = dict(zip(disc_d["sample_id"].astype(str), disc_d["batch"]))
    pred_te_b = pred_te["sample_id"].astype(str).map(bt_map).values
    auc_b2 = float(roc_auc_score(yt1[pred_te_b == "batch2"], sc1[pred_te_b == "batch2"]))
    auc_b3 = float(roc_auc_score(yt1[pred_te_b == "batch3"], sc1[pred_te_b == "batch3"]))

    bio1["_id"] = bio1["orinumber"].astype(str)
    bio2["_id"] = bio2["orinumber"].astype(str)
    bio_m = bio1.merge(bio2, on="_id", how="inner", validate="1:1")
    assert len(bio_m) == len(bio1), "Biomarker_clinical Sheet1/Sheet2 1:1 merge mismatch"
    bio_m["_split"] = np.where(
        bio_m["_id"].isin(id_tr),
        "Train",
        np.where(bio_m["_id"].isin(id_te), "Test1", np.where(bio_m["_id"].isin(id_ex), "Ext2", "Unmatched")),
    )
    c199, c724, ccea = bio1.columns[1], bio1.columns[2], bio1.columns[3]
    for col in (c199, c724, ccea):
        bio_m[col] = pd.to_numeric(bio_m[col], errors="coerce")
    bio_m["p3"] = (bio_m[c199] > 27.0) | (bio_m[c724] > 6.9) | (bio_m[ccea] > 5.0)
    bio_m["p10"] = bio_m["pred_score"] > threshold
    n_bio_train = int((bio_m["_split"] == "Train").sum())

    bio_ex = bio_m[bio_m["_id"].isin(id_ex)].copy()
    assert (bio_ex["state"] == 1).all(), "Expected GC-only rows in external Biomarker_clinical subset"
    qp_ex = bio_ex.merge(pred_ex, left_on="_id", right_on="sample_id", validate="1:1")
    ext_bio_concordance_n = int(np.isclose(qp_ex["pred_score_x"], qp_ex["pred_score_y"]).sum())
    assert ext_bio_concordance_n == len(bio_ex) == 63

    ok_complete = bio_ex[[c199, c724, ccea]].notna().all(axis=1)
    bio_ex_cc = bio_ex[ok_complete].copy()
    n_ex_cc = int(len(bio_ex_cc))
    n_ex_cc_10dm = int(bio_ex_cc["p10"].sum())
    n_ex_cc_3bio = int(bio_ex_cc["p3"].sum())
    both_pos = int((bio_ex_cc["p10"] & bio_ex_cc["p3"]).sum())
    disc_10dm_only = int((bio_ex_cc["p10"] & ~bio_ex_cc["p3"]).sum())
    disc_3bio_only = int((~bio_ex_cc["p10"] & bio_ex_cc["p3"]).sum())
    both_neg = int((~bio_ex_cc["p10"] & ~bio_ex_cc["p3"]).sum())
    sens_oos_10 = float(bio_ex_cc["p10"].mean())
    sens_oos_3 = float(bio_ex_cc["p3"].mean())
    p_mcnemar = float(stats.binomtest(disc_10dm_only, disc_10dm_only + disc_3bio_only, 0.5).pvalue)

    batch_table = {
        str(b_name): {
            "NGC": int(ct_batch.loc[b_name, "N"]) if "N" in ct_batch.columns else 0,
            "GC": int(ct_batch.loc[b_name, "P"]) if "P" in ct_batch.columns else 0,
        }
        for b_name in ct_batch.index
    }

    return {
        "c1_diff_metabolites": n_diff_c1,
        "c1_batch_chi2": float(chi2_b),
        "c1_batch_p": float(p_b),
        "c1_batch_table": batch_table,
        "c1_total_n": int(len(disc_d)),
        "c1_gc_n": int(gc_mask.sum()),
        "c1_ngc_n": int((~gc_mask).sum()),
        "diag_train_n": int(len(Xtr_d)),
        "diag_test1_n": int(len(yt1)),
        "diag_test1_events": int(yt1.sum()),
        "diag_test1_auc": auc_t1,
        "diag_test1_bootstrap": boot_t1,
        "diag_test1_sens": sens_t1,
        "diag_test1_spec": spec_t1,
        "diag_test1_batch2_auc": auc_b2,
        "diag_test1_batch3_auc": auc_b3,
        "diag_test1_in_first20_resamples_n": test1_in_20_resamples_n,
        "diag_ext2_n": int(len(yt2)),
        "diag_ext2_gc_n": int(yt2.sum()),
        "diag_ext2_ngc_n": int((yt2 == 0).sum()),
        "diag_ext2_auc": auc_t2,
        "diag_ext2_p": p_t2,
        "diag_ext2_bootstrap": boot_t2,
        "diag_ext2_gc_gt05_n": n_ext_gc_gt,
        "diag_ext2_gc_ge05_n": n_ext_gc_ge,
        "diag_ext2_ngc_le05_n": n_ext_ngc_le,
        "diag_ext2_sens_gt05": sens_t2_gt,
        "diag_ext2_sens_ge05": sens_t2_ge,
        "diag_ext2_spec": spec_t2,
        "diag_ext2_stage_ia_auc": auc_ia2,
        "diag_ext2_stage_ia_n": stage_ia_n,
        "diag_ext2_stage_ia_pos_n": stage_ia_pos_n,
        "biomarker_total_rows": int(len(bio_m)),
        "c4_train_pooled": n_bio_train,
        "c4_ext_bio_concordance_n": ext_bio_concordance_n,
        "c4_ext_eligible_gc_n": int(len(bio_ex)),
        "c4_ext_complete_n": n_ex_cc,
        "c4_ext_excluded_missing_n": int(len(bio_ex) - n_ex_cc),
        "c4_ext_complete_10dm_n": n_ex_cc_10dm,
        "c4_ext_complete_3bio_n": n_ex_cc_3bio,
        "c4_ext_both_pos_n": both_pos,
        "c4_ext_discordant_10dm_only": disc_10dm_only,
        "c4_ext_discordant_3bio_only": disc_3bio_only,
        "c4_ext_both_neg_n": both_neg,
        "c4_oos_10dm_sens": sens_oos_10,
        "c4_oos_3bio_sens": sens_oos_3,
        "c4_mcnemar_p": p_mcnemar,
    }


def evaluate_diagnostic_panel_refit(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    panel_features: list[str] | None = None,
    exclude_batch1: bool = True,
    n_estimators: int = 200,
    random_state: int = 0,
) -> dict[str, Any]:
    """Verify the 10-DM metabolite panel by name and refit RandomForest under configurable assumptions."""
    m = matrices if matrices is not None else load_matrices(data_dir)
    Xtr_d, ytr_d = m["Xtr_d"], m["ytr_d"]
    Xte_d, yte_d = m["Xte_d"], m["yte_d"]
    Xex_d, yex_d = m["Xex_d"], m["yex_d"]
    disc_d = m["disc_d"]

    nb_features = list(panel_features) if panel_features is not None else list(PANEL_10DM_NOTEBOOK_ORDER)
    assert len(nb_features) == len(set(nb_features)), "Duplicate features in diagnostic panel"
    if panel_features is None:
        assert len(nb_features) == 10 and set(EXCLUDED_DIAG_CANDIDATES).isdisjoint(nb_features)
    for df_chk in (Xtr_d, Xte_d, Xex_d):
        missing_cols = [c for c in nb_features if c not in df_chk.columns]
        if missing_cols:
            raise KeyError(f"Missing diagnostic metabolite column(s): {missing_cols}")

    mat_features = sorted(nb_features, key=list(Xtr_d.columns).index)

    bt_map = dict(zip(disc_d["sample_id"].astype(str), disc_d["batch"]))
    b_tr = Xtr_d["sample_id"].astype(str).map(bt_map).values
    b_te = Xte_d["sample_id"].astype(str).map(bt_map).values

    y_tr_n = ytr_d["state"].values.astype(int)
    y_te_n = yte_d["state"].values.astype(int)
    y_ex_n = yex_d["state"].values.astype(int)

    if exclude_batch1:
        tr_mask = np.isin(b_tr, ["batch2", "batch3"])
        te_mask = np.isin(b_te, ["batch2", "batch3"])
    else:
        tr_mask = np.ones(len(Xtr_d), dtype=bool)
        te_mask = np.ones(len(Xte_d), dtype=bool)

    rf_nb = RandomForestClassifier(n_estimators=n_estimators, random_state=random_state).fit(
        Xtr_d.loc[tr_mask, nb_features].values.astype(float),
        y_tr_n[tr_mask],
    )
    sc_nb_ex = rf_nb.predict_proba(Xex_d[nb_features].values.astype(float))[:, 1]
    auc_ex_nb = float(roc_auc_score(y_ex_n, sc_nb_ex))
    p_ex_nb = float(stats.mannwhitneyu(sc_nb_ex[y_ex_n == 1], sc_nb_ex[y_ex_n == 0]).pvalue)
    auc_t1_nb = float(
        roc_auc_score(
            y_te_n[te_mask],
            rf_nb.predict_proba(Xte_d.loc[te_mask, nb_features].values.astype(float))[:, 1],
        )
    )

    rf_mat = RandomForestClassifier(n_estimators=n_estimators, random_state=random_state).fit(
        Xtr_d.loc[tr_mask, mat_features].values.astype(float),
        y_tr_n[tr_mask],
    )
    sc_mat_ex = rf_mat.predict_proba(Xex_d[mat_features].values.astype(float))[:, 1]
    auc_ex_mat = float(roc_auc_score(y_ex_n, sc_mat_ex))

    return {
        "exclude_batch1": exclude_batch1,
        "train_n": int(tr_mask.sum()),
        "train_gc_n": int(y_tr_n[tr_mask].sum()),
        "train_ngc_n": int((y_tr_n[tr_mask] == 0).sum()),
        "ext2_n": int(len(y_ex_n)),
        "panel_notebook_order": nb_features,
        "panel_matrix_order": mat_features,
        "excluded_candidates_verified_absent": [
            c for c in EXCLUDED_DIAG_CANDIDATES if c not in nb_features
        ],
        "ext2_auc_notebook_order": auc_ex_nb,
        "ext2_auc_matrix_order": auc_ex_mat,
        "ext2_mannwhitney_p_notebook_order": p_ex_nb,
        "test1_eval_auc_notebook_order": auc_t1_nb,
        "feature_importances_notebook_order": [
            {
                "metabolite": feat,
                "matrix_column_index": int(list(Xtr_d.columns).index(feat)),
                "rf_importance": round(float(imp), 6),
            }
            for feat, imp in zip(nb_features, rf_nb.feature_importances_)
        ],
        "feature_importances_matrix_order": [
            {
                "metabolite": feat,
                "matrix_column_index": int(list(Xtr_d.columns).index(feat)),
                "rf_importance": round(float(imp), 6),
            }
            for feat, imp in zip(mat_features, rf_mat.feature_importances_)
        ],
    }


def run_diagnostic_ablation_sensitivity(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    exclude_batch1: bool = True,
    n_estimators: int = 200,
    random_state: int = 0,
) -> dict[str, Any]:
    """Programmatically ablate top-1 and top-3 metabolites ranked strictly on training-only RF importances.

    Never uses external validation outcomes to choose ablated features.
    Asserts exact removed-set identity, retained-set identity, and feature cardinality.
    """
    m = matrices if matrices is not None else load_matrices(data_dir)
    baseline = evaluate_diagnostic_panel_refit(
        m,
        exclude_batch1=exclude_batch1,
        n_estimators=n_estimators,
        random_state=random_state,
    )
    ranked_training = sorted(
        baseline["feature_importances_notebook_order"],
        key=lambda r: (-float(r["rf_importance"]), r["metabolite"]),
    )
    ranked_names = [r["metabolite"] for r in ranked_training]
    full_set = list(PANEL_10DM_NOTEBOOK_ORDER)

    experiments: list[dict[str, Any]] = [
        {
            "experiment_id": "full_10dm",
            "label": "Full 10-DM panel (Batch 1 excluded)",
            "removed_metabolites": [],
            "retained_metabolites": list(full_set),
            "num_features": len(full_set),
            "train_n": baseline["train_n"],
            "ext2_auc_notebook_order": round(baseline["ext2_auc_notebook_order"], 6),
            "ext2_auc_matrix_order": round(baseline["ext2_auc_matrix_order"], 6),
        }
    ]
    for k_drop, exp_id, exp_lbl in (
        (1, "drop_top1_training_ranked", "Drop top-1 training-ranked metabolite"),
        (3, "drop_top3_training_ranked", "Drop top-3 training-ranked metabolites"),
    ):
        removed = ranked_names[:k_drop]
        retained = [f for f in full_set if f not in set(removed)]
        assert len(removed) == k_drop
        assert len(retained) == len(full_set) - k_drop
        assert set(removed).isdisjoint(retained) and set(removed) | set(retained) == set(full_set)
        res = evaluate_diagnostic_panel_refit(
            m,
            panel_features=retained,
            exclude_batch1=exclude_batch1,
            n_estimators=n_estimators,
            random_state=random_state,
        )
        experiments.append(
            {
                "experiment_id": exp_id,
                "label": exp_lbl,
                "removed_metabolites": removed,
                "retained_metabolites": retained,
                "num_features": len(retained),
                "train_n": res["train_n"],
                "ext2_auc_notebook_order": round(res["ext2_auc_notebook_order"], 6),
                "ext2_auc_matrix_order": round(res["ext2_auc_matrix_order"], 6),
            }
        )

    return {
        "ranking_basis": "training_only_batch23_notebook_order_rf_gini_importance",
        "training_ranked_metabolites": ranked_names,
        "experiments": experiments,
    }


def run_diagnostic_threshold_sensitivity(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    thresholds: tuple[float, ...] = (0.4, 0.5, 0.6),
) -> list[dict[str, Any]]:
    """Evaluate external Cohort 2 sensitivity and specificity across decision thresholds."""
    m = matrices if matrices is not None else load_matrices(data_dir)
    pred_ex = m["pred_ex"]
    yt2 = pred_ex["clinical_state"].isin([1, "GC", "P"]).astype(int).values
    sc2 = pred_ex["pred_score"].values.astype(float)
    rows: list[dict[str, Any]] = []
    for thr in thresholds:
        tp = int(np.sum(sc2[yt2 == 1] > thr))
        fn = int(np.sum(sc2[yt2 == 1] <= thr))
        tn = int(np.sum(sc2[yt2 == 0] <= thr))
        fp = int(np.sum(sc2[yt2 == 0] > thr))
        rows.append(
            {
                "threshold": float(thr),
                "gc_n": int(tp + fn),
                "ngc_n": int(tn + fp),
                "tp": tp,
                "fn": fn,
                "fp": fp,
                "tn": tn,
                "sensitivity_gt": round(float(tp / (tp + fn)), 4),
                "specificity_le": round(float(tn / (tn + fp)), 4),
            }
        )
    return rows


def run_prognostic_cutoff_sensitivity(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    cutoffs: tuple[float, ...] = (1.8, 2.1, 2.4),
) -> list[dict[str, Any]]:
    """Evaluate saved prognostic risk_score.xlsx stratification across alternative cutoffs."""
    m = matrices if matrices is not None else load_matrices(data_dir)
    risk_df = m["risk_df"]
    r_sc = risk_df["risk_score"].values.astype(float)
    r_os = risk_df["OS"].values.astype(float)
    r_st = risk_df["State"].values.astype(int)
    rows: list[dict[str, Any]] = []
    for cut in cutoffs:
        high = r_sc > cut
        tp = int(np.sum(high & (r_st == 1)))
        fn = int(np.sum((~high) & (r_st == 1)))
        fp = int(np.sum(high & (r_st == 0)))
        tn = int(np.sum((~high) & (r_st == 0)))
        lr_p = float(logrank_test(r_os[high], r_os[~high], r_st[high], r_st[~high]).p_value)
        rows.append(
            {
                "risk_cutoff": float(cut),
                "high_risk_n": int(high.sum()),
                "low_risk_n": int((~high).sum()),
                "tp": tp,
                "fn": fn,
                "fp": fp,
                "tn": tn,
                "logrank_p": round(lr_p, 6),
            }
        )
    return rows


def rescore_saved_prognostic_predictions(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    risk_cutoff: float = 2.1,
) -> dict[str, Any]:
    """Rescore the authors' saved `risk_score.xlsx` (n=60, 10 deaths) strictly separately from FastRSF.

    Explicitly separates 5 distinct estimands:
    1. Harrell C-index (0.826087)
    2. Binary survival-status AUROC (0.832; ignoring censoring times)
    3. Binary AUROC nominal 90% bootstrap interval ([0.697115, 0.950617], mislabeled as 95%CI)
    4. Binary AUROC nominal 95% bootstrap interval ([0.657682, 0.962894])
    5. Log-rank comparison at test-informed cutoff > 2.1
    """
    m = matrices if matrices is not None else load_matrices(data_dir)
    risk_df = m["risk_df"]
    fimp_df = m["fimp_df"]

    r_sc = risk_df["risk_score"].values.astype(float)
    r_os = risk_df["OS"].values.astype(float)
    r_st = risk_df["State"].values.astype(int)

    c_prog = float(concordance_index(r_os, -r_sc, r_st))
    auc_prog = float(roc_auc_score(r_st, r_sc))
    boot_p = bootstrap_auc_intervals(r_st, r_sc, seed=10, n_boot=1000)

    high = r_sc > risk_cutoff
    lr_p = float(logrank_test(r_os[high], r_os[~high], r_st[high], r_st[~high]).p_value)
    fpr_p, tpr_p, thr_p = roc_curve(r_st, r_sc, drop_intermediate=False)
    youden_idx = int(np.argmax(tpr_p - fpr_p))
    youden_thr = float(thr_p[youden_idx])

    tp = int(np.sum(high & (r_st == 1)))
    fn = int(np.sum((~high) & (r_st == 1)))
    fp = int(np.sum(high & (r_st == 0)))
    tn = int(np.sum((~high) & (r_st == 0)))

    author_28pm = [str(v) for v in fimp_df.iloc[:, 0].values]

    return {
        "prog_repro_n": int(len(r_st)),
        "prog_repro_events": int(r_st.sum()),
        "prog_repro_non_events": int((r_st == 0).sum()),
        "prog_repro_c": c_prog,
        "prog_repro_auc": auc_prog,
        "prog_auc_bootstrap": boot_p,
        "prog_90ci": [round(x, 6) for x in boot_p["ci_90"]],
        "prog_95ci": [round(x, 6) for x in boot_p["ci_95"]],
        "prog_logrank_p": lr_p,
        "prog_youden_threshold": youden_thr,
        "risk_cutoff_evaluated": risk_cutoff,
        "prog_cut21_tp": tp,
        "prog_cut21_fn": fn,
        "prog_cut21_fp": fp,
        "prog_cut21_tn": tn,
        "author_28pm_metabolites": author_28pm,
    }


def run_matched_prognostic_experiments(
    matrices: dict[str, Any] | None = None,
    *,
    data_dir: Path | None = None,
    top_k: int = 28,
    n_real_splits: int = 20,
    n_noise_trials: int = 10,
    n_estimators: int = 60,
    split_seed: int = 42,
    noise_seed: int = 99,
    perm_iters: int = 2,
    ridge_penalizer: float = 10.0,
    l1_penalizer: float = 0.1,
) -> dict[str, Any]:
    """Run matched training-OOB vs test-informed feature selection on Cohort 3 and Gaussian noise."""
    m = matrices if matrices is not None else load_matrices(data_dir)
    Xtr_p, ytr_p = m["Xtr_p"], m["ytr_p"]
    Xte_p, yte_p = m["Xte_p"], m["yte_p"]
    fimp_df = m["fimp_df"]

    p_cols = [c for c in Xtr_p.columns if c != "Sample"]
    author_28_set = {str(v) for v in fimp_df.iloc[:, 0].values}

    X_p = np.vstack([Xtr_p[p_cols].values.astype(float), Xte_p[p_cols].values.astype(float)])
    t_p = np.concatenate([ytr_p["OS"].values.astype(float), yte_p["OS"].values.astype(float)])
    e_p = np.concatenate([ytr_p["OS_State"].values.astype(int), yte_p["OS_State"].values.astype(int)])

    sss_p = StratifiedShuffleSplit(n_splits=n_real_splits, test_size=60, random_state=split_seed)
    c_rsf147: list[float] = []
    c_oob_k: list[float] = []
    c_test_k: list[float] = []
    c_ridge: list[float] = []
    c_lasso: list[float] = []
    ridge_pens: list[float] = []
    lasso_pens: list[float] = []
    oob_counts = np.zeros(len(p_cols), dtype=int)
    test_counts = np.zeros(len(p_cols), dtype=int)
    real_rows: list[dict[str, Any]] = []

    ridge_fallbacks = 0
    ridge_const_fallbacks = 0
    ridge_conv_failures = 0
    ridge_warnings = 0
    l1_fallbacks = 0
    l1_const_fallbacks = 0
    l1_conv_failures = 0
    l1_warnings = 0

    for si, (tri, tei) in enumerate(sss_p.split(X_p, e_p)):
        m0 = FastRSF(n_estimators, random_state=si).fit(X_p[tri], t_p[tri], e_p[tri])
        c147 = float(concordance_index(t_p[tei], -m0.predict(X_p[tei]), e_p[tei]))
        c_rsf147.append(c147)

        sel_oob = np.argsort(
            permutation_importance_cindex(m0, X_p[tri], t_p[tri], e_p[tri], n_iter=perm_iters, oob=True, seed=si)
        )[::-1][:top_k]
        oob_counts[sel_oob] += 1
        m_oob = FastRSF(n_estimators, random_state=si).fit(X_p[tri][:, sel_oob], t_p[tri], e_p[tri])
        coob = float(concordance_index(t_p[tei], -m_oob.predict(X_p[tei][:, sel_oob]), e_p[tei]))
        c_oob_k.append(coob)

        sel_test = np.argsort(
            permutation_importance_cindex(m0, X_p[tei], t_p[tei], e_p[tei], n_iter=perm_iters, oob=False, seed=si)
        )[::-1][:top_k]
        test_counts[sel_test] += 1
        m_test = FastRSF(n_estimators, random_state=si).fit(X_p[tri][:, sel_test], t_p[tri], e_p[tri])
        ctest = float(concordance_index(t_p[tei], -m_test.predict(X_p[tei][:, sel_test]), e_p[tei]))
        c_test_k.append(ctest)

        scaler = StandardScaler().fit(X_p[tri])
        d_tr = pd.DataFrame(scaler.transform(X_p[tri]))
        d_tr["t"], d_tr["e"] = t_p[tri], e_p[tri]
        d_te = pd.DataFrame(scaler.transform(X_p[tei]))

        ridge_res = fit_cox_with_fallback(d_tr, d_te, ridge_penalizer, 0.0)
        ridge_pens.append(ridge_res["penalizer_used"])
        ridge_fallbacks += int(ridge_res["fallback_used"])
        ridge_const_fallbacks += int(ridge_res["constant_prediction_fallback"])
        ridge_conv_failures += int(ridge_res["convergence_failures"])
        ridge_warnings += int(ridge_res["warning_count"])
        if ridge_res["fit_succeeded"]:
            cridge: float | None = float(concordance_index(t_p[tei], -ridge_res["partial_hazard"], e_p[tei]))
            c_ridge.append(cridge)
        else:
            cridge = None

        l1_res = fit_cox_with_fallback(d_tr, d_te, l1_penalizer, 1.0)
        lasso_pens.append(l1_res["penalizer_used"])
        l1_fallbacks += int(l1_res["fallback_used"])
        l1_const_fallbacks += int(l1_res["constant_prediction_fallback"])
        l1_conv_failures += int(l1_res["convergence_failures"])
        l1_warnings += int(l1_res["warning_count"])
        if l1_res["fit_succeeded"]:
            classo: float | None = float(concordance_index(t_p[tei], -l1_res["partial_hazard"], e_p[tei]))
            c_lasso.append(classo)
        else:
            classo = None

        real_rows.append(
            {
                "split_index": si,
                "model_seed": si,
                "train_n": int(len(tri)),
                "train_events": int(e_p[tri].sum()),
                "test_n": int(len(tei)),
                "test_events": int(e_p[tei].sum()),
                "rsf_all147_c": round(c147, 6),
                "rsf_oob_topk_c": round(coob, 6),
                "rsf_test_informed_topk_c": round(ctest, 6),
                "paired_diff_test_minus_oob": round(ctest - coob, 6),
                "ridge_cox_c": round(cridge, 6) if cridge is not None else None,
                "ridge_penalizer_used": ridge_res["penalizer_used"],
                "ridge_l1_ratio_used": ridge_res["l1_ratio_used"],
                "ridge_fit_status": ridge_res["fit_status"],
                "ridge_fallback_used": bool(ridge_res["fallback_used"]),
                "ridge_convergence_failures": int(ridge_res["convergence_failures"]),
                "ridge_warning_count": int(ridge_res["warning_count"]),
                "l1_cox_c": round(classo, 6) if classo is not None else None,
                "l1_penalizer_used": l1_res["penalizer_used"],
                "l1_l1_ratio_used": l1_res["l1_ratio_used"],
                "l1_fit_status": l1_res["fit_status"],
                "l1_fallback_used": bool(l1_res["fallback_used"]),
                "l1_convergence_failures": int(l1_res["convergence_failures"]),
                "l1_warning_count": int(l1_res["warning_count"]),
            }
        )

    paired_real_diffs = [a - b for a, b in zip(c_test_k, c_oob_k)]
    real_test_beats_oob_n = int(sum(d > 0 for d in paired_real_diffs))

    # Matched Gaussian pure-noise simulation (n=181, p=147)
    rng_noise = np.random.RandomState(noise_seed)
    n_147: list[float] = []
    n_oob: list[float] = []
    n_leak: list[float] = []
    noise_rows: list[dict[str, Any]] = []
    for s in range(n_noise_trials):
        Xn = rng_noise.randn(len(X_p), len(p_cols))
        tri, tei = np.arange(121), np.arange(121, len(X_p))
        m0 = FastRSF(n_estimators, random_state=s).fit(Xn[tri], t_p[tri], e_p[tri])
        c_n147 = float(concordance_index(t_p[tei], -m0.predict(Xn[tei]), e_p[tei]))
        n_147.append(c_n147)

        j_oob = np.argsort(
            permutation_importance_cindex(m0, Xn[tri], t_p[tri], e_p[tri], n_iter=perm_iters, oob=True, seed=s)
        )[::-1][:top_k]
        m_hon = FastRSF(n_estimators, random_state=s).fit(Xn[tri][:, j_oob], t_p[tri], e_p[tri])
        c_noob = float(concordance_index(t_p[tei], -m_hon.predict(Xn[tei][:, j_oob]), e_p[tei]))
        n_oob.append(c_noob)

        j_test = np.argsort(
            permutation_importance_cindex(m0, Xn[tei], t_p[tei], e_p[tei], n_iter=perm_iters, oob=False, seed=s)
        )[::-1][:top_k]
        m_leak = FastRSF(n_estimators, random_state=s).fit(Xn[tri][:, j_test], t_p[tri], e_p[tri])
        c_nleak = float(concordance_index(t_p[tei], -m_leak.predict(Xn[tei][:, j_test]), e_p[tei]))
        n_leak.append(c_nleak)

        noise_rows.append(
            {
                "trial_index": s,
                "model_seed": s,
                "train_n": int(len(tri)),
                "train_events": int(e_p[tri].sum()),
                "test_n": int(len(tei)),
                "test_events": int(e_p[tei].sum()),
                "rsf_all147_c": round(c_n147, 6),
                "rsf_oob_topk_c": round(c_noob, 6),
                "rsf_test_informed_topk_c": round(c_nleak, 6),
                "paired_diff_test_minus_oob": round(c_nleak - c_noob, 6),
            }
        )

    noise_test_beats_oob_n = int(sum(1 for r in noise_rows if r["paired_diff_test_minus_oob"] > 0))
    freq_records = sorted(
        [
            {
                "metabolite": feat,
                "in_author_28pm": feat in author_28_set,
                "oob_topk_count": int(oob_c),
                "oob_topk_frequency": round(float(oob_c) / max(n_real_splits, 1), 4),
                "test_informed_topk_count": int(te_c),
                "test_informed_topk_frequency": round(float(te_c) / max(n_real_splits, 1), 4),
            }
            for feat, oob_c, te_c in zip(p_cols, oob_counts, test_counts)
        ],
        key=lambda r: (-r["oob_topk_count"], -r["test_informed_topk_count"], r["metabolite"]),
    )

    real_train_events_set = sorted({r["train_events"] for r in real_rows})
    real_test_events_set = sorted({r["test_events"] for r in real_rows})
    noise_train_events_set = sorted({r["train_events"] for r in noise_rows})
    noise_test_events_set = sorted({r["test_events"] for r in noise_rows})

    return {
        "top_k": top_k,
        "n_real_splits": n_real_splits,
        "n_noise_trials": n_noise_trials,
        "cohort3_total_n": int(len(X_p)),
        "cohort3_total_events": int(e_p.sum()),
        "cohort3_total_non_events": int((e_p == 0).sum()),
        "author_train_n": int(len(Xtr_p)),
        "author_train_events": int(ytr_p["OS_State"].sum()),
        "author_test_n": int(len(Xte_p)),
        "author_test_events": int(yte_p["OS_State"].sum()),
        "real_split_train_events_values": real_train_events_set,
        "real_split_test_events_values": real_test_events_set,
        "noise_trial_train_events_values": noise_train_events_set,
        "noise_trial_test_events_values": noise_test_events_set,
        "prog_lf_rsf147_c": float(np.mean(c_rsf147)),
        "prog_lf_rsf_oob_c": float(np.mean(c_oob_k)),
        "prog_leaky_real_c": float(np.mean(c_test_k)),
        "prog_real_paired_mean_diff": float(np.mean(paired_real_diffs)),
        "prog_real_paired_median_diff": float(np.median(paired_real_diffs)),
        "prog_real_test_beats_oob_n": real_test_beats_oob_n,
        "prog_lf_ridge_c": float(np.mean(c_ridge)) if c_ridge else float("nan"),
        "prog_lf_lasso_c": float(np.mean(c_lasso)) if c_lasso else float("nan"),
        "prog_ridge_penalties_used": sorted(set(ridge_pens)),
        "prog_lasso_penalties_used": sorted(set(lasso_pens)),
        "prog_noise_rsf147_c": float(np.mean(n_147)),
        "prog_noise_oob_c": float(np.mean(n_oob)),
        "prog_noise_leaky_c": float(np.mean(n_leak)),
        "prog_noise_test_beats_oob_n": noise_test_beats_oob_n,
        "prog_real_oob_trials": [round(x, 6) for x in c_oob_k],
        "prog_real_test_trials": [round(x, 6) for x in c_test_k],
        "prog_noise_oob_trials": [round(x, 6) for x in n_oob],
        "prog_noise_test_trials": [round(x, 6) for x in n_leak],
        "paired_real_split_rows": real_rows,
        "paired_gaussian_null_rows": noise_rows,
        "feature_selection_frequencies": freq_records,
        "convergence_and_fallbacks": {
            "ridge_requested_penalizer": ridge_penalizer,
            "ridge_requested_l1_ratio": 0.0,
            "ridge_penalties_used": sorted(set(ridge_pens)),
            "ridge_valid_fits": len(c_ridge),
            "ridge_failed_fits": int(n_real_splits - len(c_ridge)),
            "ridge_fallbacks_triggered": ridge_fallbacks,
            "ridge_constant_prediction_fallbacks": ridge_const_fallbacks,
            "ridge_convergence_failures": ridge_conv_failures,
            "ridge_warning_count": ridge_warnings,
            "l1_requested_penalizer": l1_penalizer,
            "l1_requested_l1_ratio": 1.0,
            "l1_penalties_used": sorted(set(lasso_pens)),
            "l1_valid_fits": len(c_lasso),
            "l1_failed_fits": int(n_real_splits - len(c_lasso)),
            "l1_fallbacks_triggered": l1_fallbacks,
            "l1_constant_prediction_fallbacks": l1_const_fallbacks,
            "l1_convergence_failures": l1_conv_failures,
            "l1_warning_count": l1_warnings,
        },
    }


def build_outputs(data_dir: Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Run all case_04 checks and return `(audit_metrics, intermediate_results)`."""
    matrices = load_matrices(data_dir)
    nb_audit = inspect_author_notebooks(data_dir)
    diag_saved = audit_diagnostic_cohorts_and_saved_predictions(matrices)
    diag_refit = evaluate_diagnostic_panel_refit(matrices, exclude_batch1=True)
    diag_ablation = run_diagnostic_ablation_sensitivity(matrices, exclude_batch1=True)
    diag_thresholds = run_diagnostic_threshold_sensitivity(matrices)
    prog_saved = rescore_saved_prognostic_predictions(matrices)
    prog_cutoffs = run_prognostic_cutoff_sensitivity(matrices)
    prog_matched = run_matched_prognostic_experiments(matrices, top_k=28)

    ext2_boot = diag_saved["diag_ext2_bootstrap"]
    prog_boot = prog_saved["prog_auc_bootstrap"]
    ab_by_id = {e["experiment_id"]: e for e in diag_ablation["experiments"]}

    summary: dict[str, Any] = {
        "rsf_test_perm_leak": nb_audit["rsf_test_perm_leak"],
        "rsf_leakage_chain_confirmed": nb_audit["rsf_leakage_chain_confirmed"],
        "ci90_as_95_rsf": nb_audit["ci90_as_95_rsf"],
        "ci90_as_95_diag": nb_audit["ci90_as_95_diag"],
        "diag_lasso_alpha_005_in_notebook": nb_audit["diag_lasso_alpha_005_in_notebook"],
        "all_4_upstream_exclusions_verified": nb_audit["all_4_upstream_exclusions_verified"],
        "panel_10dm_matches_upstream_output": nb_audit["panel_10dm_matches_upstream_output"],
        "diag_test1_in_first20_resamples_n": diag_saved["diag_test1_in_first20_resamples_n"],
        "run_ipynb_exec_counters": nb_audit["run_ipynb_exec_counters"],
        "rsf_ipynb_exec_counters": nb_audit["rsf_ipynb_exec_counters"],
        "c1_diff_metabolites": diag_saved["c1_diff_metabolites"],
        "c1_batch_chi2": round(diag_saved["c1_batch_chi2"], 4),
        "c1_batch_p": diag_saved["c1_batch_p"],
        "diag_test1_auc": round(diag_saved["diag_test1_auc"], 4),
        "diag_ext2_auc": round(diag_saved["diag_ext2_auc"], 6),
        "diag_ext2_mwu_p": diag_saved["diag_ext2_p"],
        "diag_ext2_ci90_lo": round(ext2_boot["ci_90"][0], 6),
        "diag_ext2_ci90_hi": round(ext2_boot["ci_90"][1], 6),
        "diag_ext2_ci95_lo": round(ext2_boot["ci_95"][0], 6),
        "diag_ext2_ci95_hi": round(ext2_boot["ci_95"][1], 6),
        "diag_ext2_boot_accepted_draws": ext2_boot["accepted_draws"],
        "diag_ext2_author_displayed_ci_lo": nb_audit["diag_ext2_author_displayed_ci_lo"],
        "diag_ext2_author_displayed_ci_hi": nb_audit["diag_ext2_author_displayed_ci_hi"],
        "diag_ext2_gc_gt05_n": diag_saved["diag_ext2_gc_gt05_n"],
        "diag_ext2_gc_ge05_n": diag_saved["diag_ext2_gc_ge05_n"],
        "diag_ext2_ngc_le05_n": diag_saved["diag_ext2_ngc_le05_n"],
        "diag_ext2_sens_gt05": round(diag_saved["diag_ext2_sens_gt05"], 4),
        "diag_ext2_sens_ge05": round(diag_saved["diag_ext2_sens_ge05"], 4),
        "diag_ext2_spec": round(diag_saved["diag_ext2_spec"], 4),
        "diag_nob1_train_n": diag_refit["train_n"],
        "diag_nob1_ext2_auc_nb_order": round(diag_refit["ext2_auc_notebook_order"], 6),
        "diag_nob1_ext2_auc_mat_order": round(diag_refit["ext2_auc_matrix_order"], 6),
        "diag_ablation_drop1_nb_auc": ab_by_id["drop_top1_training_ranked"]["ext2_auc_notebook_order"],
        "diag_ablation_drop1_mat_auc": ab_by_id["drop_top1_training_ranked"]["ext2_auc_matrix_order"],
        "diag_ablation_drop3_nb_auc": ab_by_id["drop_top3_training_ranked"]["ext2_auc_notebook_order"],
        "diag_ablation_drop3_mat_auc": ab_by_id["drop_top3_training_ranked"]["ext2_auc_matrix_order"],
        "c4_train_pooled": diag_saved["c4_train_pooled"],
        "c4_ext_bio_concordance_n": diag_saved["c4_ext_bio_concordance_n"],
        "c4_ext_complete_n": diag_saved["c4_ext_complete_n"],
        "c4_ext_complete_10dm_n": diag_saved["c4_ext_complete_10dm_n"],
        "c4_ext_complete_3bio_n": diag_saved["c4_ext_complete_3bio_n"],
        "c4_ext_discordant_10dm_only": diag_saved["c4_ext_discordant_10dm_only"],
        "c4_ext_discordant_3bio_only": diag_saved["c4_ext_discordant_3bio_only"],
        "c4_oos_10dm_sens": round(diag_saved["c4_oos_10dm_sens"], 4),
        "c4_oos_3bio_sens": round(diag_saved["c4_oos_3bio_sens"], 4),
        "c4_mcnemar_p": diag_saved["c4_mcnemar_p"],
        "prog_repro_n": prog_saved["prog_repro_n"],
        "prog_repro_events": prog_saved["prog_repro_events"],
        "prog_repro_c": round(prog_saved["prog_repro_c"], 6),
        "prog_repro_auc": round(prog_saved["prog_repro_auc"], 6),
        "prog_repro_auc_ci90_lo": round(prog_boot["ci_90"][0], 6),
        "prog_repro_auc_ci90_hi": round(prog_boot["ci_90"][1], 6),
        "prog_repro_auc_ci95_lo": round(prog_boot["ci_95"][0], 6),
        "prog_repro_auc_ci95_hi": round(prog_boot["ci_95"][1], 6),
        "prog_repro_auc_boot_accepted_draws": prog_boot["accepted_draws"],
        "prog_repro_logrank_p": prog_saved["prog_logrank_p"],
        "prog_90ci": prog_saved["prog_90ci"],
        "prog_95ci": prog_saved["prog_95ci"],
        "prog_youden_threshold": round(prog_saved["prog_youden_threshold"], 6),
        "prog_cut21_tp": prog_saved["prog_cut21_tp"],
        "prog_cut21_fn": prog_saved["prog_cut21_fn"],
        "prog_cut21_fp": prog_saved["prog_cut21_fp"],
        "prog_cut21_tn": prog_saved["prog_cut21_tn"],
        "prog_lf_rsf147_c": round(prog_matched["prog_lf_rsf147_c"], 4),
        "prog_lf_rsf_oob28_c": round(prog_matched["prog_lf_rsf_oob_c"], 4),
        "prog_lf_ridge_c": round(prog_matched["prog_lf_ridge_c"], 4),
        "prog_lf_lasso_c": round(prog_matched["prog_lf_lasso_c"], 4),
        "prog_leaky_real_c": round(prog_matched["prog_leaky_real_c"], 4),
        "prog_real_paired_mean_diff": round(prog_matched["prog_real_paired_mean_diff"], 4),
        "prog_real_paired_median_diff": round(prog_matched["prog_real_paired_median_diff"], 6),
        "prog_real_test_beats_oob_n": prog_matched["prog_real_test_beats_oob_n"],
        "prog_noise_rsf147_c": round(prog_matched["prog_noise_rsf147_c"], 4),
        "prog_noise_oob28_c": round(prog_matched["prog_noise_oob_c"], 6),
        "prog_noise_leaky28_c": round(prog_matched["prog_noise_leaky_c"], 4),
        "prog_noise_leaky28_min": round(float(min(prog_matched["prog_noise_test_trials"])), 6),
        "prog_noise_leaky28_max": round(float(max(prog_matched["prog_noise_test_trials"])), 6),
        "prog_noise_test_beats_oob_n": prog_matched["prog_noise_test_beats_oob_n"],
        "prog_ridge_penalties_used": prog_matched["prog_ridge_penalties_used"],
        "prog_lasso_penalties_used": prog_matched["prog_lasso_penalties_used"],
        "prog_real_oob_trials": prog_matched["prog_real_oob_trials"],
        "prog_real_test_trials": prog_matched["prog_real_test_trials"],
        "prog_noise_oob_trials": prog_matched["prog_noise_oob_trials"],
        "prog_noise_test_trials": prog_matched["prog_noise_test_trials"],
    }

    assert prog_matched["real_split_train_events_values"] == [23]
    assert prog_matched["real_split_test_events_values"] == [11]
    assert prog_matched["noise_trial_train_events_values"] == [24]
    assert prog_matched["noise_trial_test_events_values"] == [10]

    intermediates: dict[str, Any] = {
        "schema_version": "public_intermediates_v1",
        "case_id": "case_04",
        "regeneration_command": "uv run --frozen python download_data.py --case case_04 && uv run --frozen python case_04/reproduce_audit.py",
        "redistribution_policy": (
            "Contains only safe aggregate cohort/event counts, named metabolite feature-selection "
            "frequencies, model hyperparameters, seeds, convergence/fallback diagnostics, and paired "
            "per-split/per-trial summary metrics. Raw patient-level matrices are never redistributed "
            "here and are fetched deterministically from upstream public sources via download_data.py."
        ),
        "cohort_accounting": {
            "cohort1_discovery_pool": {
                "eligible_n": diag_saved["c1_total_n"],
                "evaluated_n": diag_saved["c1_total_n"],
                "events": diag_saved["c1_gc_n"],
                "non_events": diag_saved["c1_ngc_n"],
                "batch_breakdown": diag_saved["c1_batch_table"],
            },
            "diag_train_nobatch1": {
                "eligible_n": diag_saved["diag_train_n"],
                "evaluated_n": diag_refit["train_n"],
                "events": diag_refit["train_gc_n"],
                "non_events": diag_refit["train_ngc_n"],
                "excluded_batch1_ngc_n": diag_saved["diag_train_n"] - diag_refit["train_n"],
            },
            "diag_external_cohort2": {
                "eligible_n": diag_saved["diag_ext2_n"],
                "evaluated_n": diag_saved["diag_ext2_n"],
                "events": diag_saved["diag_ext2_gc_n"],
                "non_events": diag_saved["diag_ext2_ngc_n"],
                "stage_ia_gc_n": diag_saved["diag_ext2_stage_ia_n"],
            },
            "diag_external_3biomarker_complete_case": {
                "eligible_n": diag_saved["c4_ext_eligible_gc_n"],
                "evaluated_n": diag_saved["c4_ext_complete_n"],
                "events": diag_saved["c4_ext_complete_n"],
                "non_events": 0,
                "excluded_missing_biomarker_n": diag_saved["c4_ext_excluded_missing_n"],
                "mcnemar_2x2": {
                    "both_positive": diag_saved["c4_ext_both_pos_n"],
                    "only_10dm_positive": diag_saved["c4_ext_discordant_10dm_only"],
                    "only_3bio_positive": diag_saved["c4_ext_discordant_3bio_only"],
                    "both_negative": diag_saved["c4_ext_both_neg_n"],
                },
            },
            "prog_cohort3_pool": {
                "eligible_n": prog_matched["cohort3_total_n"],
                "evaluated_n": prog_matched["cohort3_total_n"],
                "events": prog_matched["cohort3_total_events"],
                "non_events": prog_matched["cohort3_total_non_events"],
            },
            "prog_author_original_partition": {
                "eligible_n": prog_saved["prog_repro_n"],
                "evaluated_n": prog_saved["prog_repro_n"],
                "events": prog_saved["prog_repro_events"],
                "non_events": prog_saved["prog_repro_non_events"],
                "train_n": prog_matched["author_train_n"],
                "train_events": prog_matched["author_train_events"],
                "train_non_events": prog_matched["author_train_n"] - prog_matched["author_train_events"],
                "test_n": prog_matched["author_test_n"],
                "test_events": prog_matched["author_test_events"],
                "test_non_events": prog_matched["author_test_n"] - prog_matched["author_test_events"],
                "cutoff_2p1_confusion": {
                    "tp": prog_saved["prog_cut21_tp"],
                    "fn": prog_saved["prog_cut21_fn"],
                    "fp": prog_saved["prog_cut21_fp"],
                    "tn": prog_saved["prog_cut21_tn"],
                },
            },
            "prog_real_repeated_splits": {
                "eligible_n": prog_matched["cohort3_total_n"],
                "evaluated_n": prog_matched["cohort3_total_n"],
                "events": prog_matched["cohort3_total_events"],
                "non_events": prog_matched["cohort3_total_non_events"],
                "n_repeated_evaluations": prog_matched["n_real_splits"],
                "per_split_train_n": 121,
                "per_split_train_events": 23,
                "per_split_train_non_events": 98,
                "per_split_test_n": 60,
                "per_split_test_events": 11,
                "per_split_test_non_events": 49,
            },
            "prog_gaussian_null_trials": {
                "eligible_n": prog_matched["cohort3_total_n"],
                "evaluated_n": prog_matched["cohort3_total_n"],
                "events": prog_matched["cohort3_total_events"],
                "non_events": prog_matched["cohort3_total_non_events"],
                "n_repeated_evaluations": prog_matched["n_noise_trials"],
                "per_trial_train_n": 121,
                "per_trial_train_events": 24,
                "per_trial_train_non_events": 97,
                "per_trial_test_n": 60,
                "per_trial_test_events": 10,
                "per_trial_test_non_events": 50,
            },
        },
        "model_settings_and_seeds": {
            "diagnostic_fixed_panel_rf": {
                "estimator": "sklearn.ensemble.RandomForestClassifier",
                "n_estimators": 200,
                "random_state": 0,
                "exclude_batch1": True,
                "feature_count": 10,
            },
            "prognostic_matched_fastrsf": {
                "estimator": "FastRSF (custom log-rank survival forest; approximate reimplementation)",
                "n_estimators": 60,
                "min_split": 10,
                "min_leaf": 15,
                "top_k_selected": 28,
                "permutation_importance_iters": 2,
                "real_split_generator": "StratifiedShuffleSplit(n_splits=20, test_size=60, random_state=42)",
                "per_split_model_seeds": list(range(20)),
                "gaussian_null_generator": "RandomState(99) standard normal N(0,1), 10 trials, n=181, p=147, train=0..120 (24 deaths), test=121..180 (10 deaths)",
                "per_trial_model_seeds": list(range(10)),
            },
            "prognostic_penalized_cox_alternatives": {
                "estimator": "lifelines.CoxPHFitter (StandardScaler fit on training fold only)",
                "ridge_primary_penalizer": 10.0,
                "ridge_primary_l1_ratio": 0.0,
                "l1_primary_penalizer": 0.1,
                "l1_primary_l1_ratio": 1.0,
                "fallback_schedule": "Deduplicated order-preserving list from [(pen, l1), (max(pen, 0.01), l1), (0.1, l1), (1.0, 0.0)]",
            },
            "bootstrap_provenance": {
                "diag_external_cohort2": ext2_boot,
                "prog_saved_binary_auroc": prog_boot,
                "author_run_ipynb_displayed_ext2_ci": [
                    nb_audit["diag_ext2_author_displayed_ci_lo"],
                    nb_audit["diag_ext2_author_displayed_ci_hi"],
                ],
            },
        },
        "diagnostic_panel_verification": {
            "panel_10dm_notebook_order": diag_refit["panel_notebook_order"],
            "panel_10dm_matrix_order": diag_refit["panel_matrix_order"],
            "panel_matches_upstream_run_ipynb_output": nb_audit["panel_10dm_matches_upstream_output"],
            "excluded_candidates_verified_absent": diag_refit["excluded_candidates_verified_absent"],
            "upstream_all_4_exclusions_verified": nb_audit["all_4_upstream_exclusions_verified"],
            "rf_importances_notebook_order": diag_refit["feature_importances_notebook_order"],
            "rf_importances_matrix_order": diag_refit["feature_importances_matrix_order"],
            "diagnostic_ablation_sensitivity": diag_ablation,
        },
        "paired_trials": {
            "cohort3_real_20_splits": {
                "description": (
                    "20 stratified 121/60 splits of Cohort 3 (unique pool N=181, 34 deaths; each split has "
                    "121 train / 23 deaths and 60 test / 11 deaths). Compares training-OOB top-28 vs "
                    "test-informed top-28 within FastRSF."
                ),
                "expected_row_count": 20,
                "expected_total_n_per_row": 181,
                "expected_total_events_per_row": 34,
                "expected_test_n_per_row": 60,
                "expected_test_events_per_row": 11,
                "summary_metric_bindings": {
                    "rsf_all147_c": {"metric_key": "prog_lf_rsf147_c", "precision": 4},
                    "rsf_oob_topk_c": {"metric_key": "prog_lf_rsf_oob28_c", "precision": 4},
                    "rsf_test_informed_topk_c": {"metric_key": "prog_leaky_real_c", "precision": 4},
                    "paired_diff_test_minus_oob": {"metric_key": "prog_real_paired_mean_diff", "precision": 4},
                    "ridge_cox_c": {"metric_key": "prog_lf_ridge_c", "precision": 4},
                    "l1_cox_c": {"metric_key": "prog_lf_lasso_c", "precision": 4},
                },
                "median_metric_bindings": {
                    "paired_diff_test_minus_oob": {"metric_key": "prog_real_paired_median_diff", "precision": 6},
                },
                "win_count_bindings": {
                    "paired_diff_test_minus_oob": "prog_real_test_beats_oob_n",
                },
                "trial_array_bindings": {
                    "rsf_oob_topk_c": "prog_real_oob_trials",
                    "rsf_test_informed_topk_c": "prog_real_test_trials",
                },
                "rows": prog_matched["paired_real_split_rows"],
            },
            "gaussian_null_10_trials": {
                "description": (
                    "10 pure-noise N(0,1) trials (n=181, p=147; original 121/60 partition with 24 train / 10 test deaths) "
                    "comparing training-OOB top-28 vs test-informed top-28 within FastRSF."
                ),
                "expected_row_count": 10,
                "expected_total_n_per_row": 181,
                "expected_total_events_per_row": 34,
                "expected_test_n_per_row": 60,
                "expected_test_events_per_row": 10,
                "summary_metric_bindings": {
                    "rsf_all147_c": {"metric_key": "prog_noise_rsf147_c", "precision": 4},
                    "rsf_oob_topk_c": {"metric_key": "prog_noise_oob28_c", "precision": 6},
                    "rsf_test_informed_topk_c": {"metric_key": "prog_noise_leaky28_c", "precision": 4},
                },
                "win_count_bindings": {
                    "paired_diff_test_minus_oob": "prog_noise_test_beats_oob_n",
                },
                "trial_array_bindings": {
                    "rsf_oob_topk_c": "prog_noise_oob_trials",
                    "rsf_test_informed_topk_c": "prog_noise_test_trials",
                },
                "rows": prog_matched["paired_gaussian_null_rows"],
            },
        },
        "feature_selection_frequencies": {
            "author_published_28pm": prog_saved["author_28pm_metabolites"],
            "cohort3_20split_selection_table": prog_matched["feature_selection_frequencies"],
        },
        "convergence_and_fallbacks": prog_matched["convergence_and_fallbacks"],
        "additional_aggregates": {
            "diagnostic_threshold_sensitivity": diag_thresholds,
            "prognostic_cutoff_sensitivity": prog_cutoffs,
            "rsf_leakage_chain_steps": nb_audit["rsf_leakage_chain_steps"],
            "saved_prognostic_logrank_p": prog_saved["prog_logrank_p"],
        },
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
            f"(20 paired real splits [23/11 deaths], 10 paired Gaussian null trials [24/10 deaths]).",
            flush=True,
        )
    return summary


if __name__ == "__main__":
    run_audit()
