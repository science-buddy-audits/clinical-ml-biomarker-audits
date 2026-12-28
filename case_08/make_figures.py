#!/usr/bin/env python3
"""Generate 3-layer 300-DPI figures for Case 08 (Phillips et al., Nature Communications 2021)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

CASE_DIR = Path(__file__).resolve().parent


def load_metrics() -> dict[str, Any]:
    return json.loads((CASE_DIR / "audit_metrics.json").read_text(encoding="utf-8"))


def _apply_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.6, 4.2), constrained_layout=True)
    labels = [
        "Vectra PD-1+ CD4+\n(Mean, N=14 pts)",
        "Vectra PD-1+ CD4+\n(Median, N=14 pts)",
        "CODEX All CD4+\n(Mean, N=12 pts)",
        "CODEX PD-1+ CD4+\n(Mean, N=10 pts)",
        "CODEX CD8+ Control\n(Mean, N=13 pts)",
    ]
    vals = [
        metrics["vectra_patient_auroc"],
        metrics["vectra_patient_median_auroc"],
        metrics["codex_all_cd4_patient_auroc"],
        metrics["codex_pd1_cd4_patient_auroc"],
        metrics["codex_cd8_patient_auroc"],
    ]
    pvals = [
        metrics["vectra_patient_mwu_p"],
        metrics["vectra_patient_median_mwu_p"],
        metrics["codex_all_cd4_patient_mwu_p"],
        metrics["codex_pd1_cd4_patient_mwu_p"],
        metrics["codex_cd8_patient_mwu_p"],
    ]
    colors = ["#0f766e", "#0d9488", "#2563eb", "#60a5fa", "#94a3b8"]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=colors, height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    for yi, v, pv in zip(y, vals, pvals):
        ax.text(
            v + 0.015,
            yi,
            f"AUROC {v:.3f} (MWU p={pv:.4f})",
            va="center",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0.0, 1.32)
    ax.set_xlabel("Patient-Level Pre-Treatment Discrimination AUROC (Non-Responder vs Responder)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.2)
    return fig


def plot_layer2_sensitivity_and_cutoff(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.9), constrained_layout=True)

    s_labels = [
        "Cell-Pooled Mean",
        "Patient Median",
        "Log-Mean",
        "Spot-Averaged",
        "RNA-seq Matched\n(62/67 spots)",
    ]
    s_vals = [
        metrics["vectra_patient_auroc"],
        metrics["vectra_patient_median_auroc"],
        metrics["vectra_patient_logmean_auroc"],
        metrics["vectra_spot_avg_auroc"],
        metrics["vectra_rnaseq_matched_auroc"],
    ]
    y1 = np.arange(len(s_labels))[::-1]
    ax1.barh(y1, s_vals, color=["#0f766e", "#0d9488", "#14b8a6", "#2563eb", "#64748b"], height=0.55)
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=0.9)
    for yi, v in zip(y1, s_vals):
        ax1.text(v + 0.015, yi, f"{v:.4f}", va="center", fontsize=8.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=8.2)
    ax1.set_xlim(0.45, 1.12)
    ax1.set_xlabel("Vectra Patient-Level AUROC (N=14)")
    ax1.set_title("A. Aggregation & Spot-Linkage Sensitivity", fontweight="bold", pad=8)

    c_labels = ["In-Sample Cutoff\n(0.7908)", "Strict LOO-CV\n(Youden Refit)"]
    c_vals = [
        metrics["vectra_insample_cutoff_acc"] * 100.0,
        metrics["vectra_loocv_cutoff_acc"] * 100.0,
    ]
    c_counts = [
        f"{metrics['vectra_insample_cutoff_correct']}/14",
        f"{metrics['vectra_loocv_cutoff_correct']}/14",
    ]
    x2 = np.arange(len(c_labels))
    bars = ax2.bar(x2, c_vals, color=["#2563eb", "#d97706"], width=0.48)
    ax2.axhline(50.0, color="#334155", linestyle="--", linewidth=0.9, label="Chance (50%)")
    for r, v, cnt in zip(bars, c_vals, c_counts):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v + 2.0,
            f"{v:.1f}% ({cnt})",
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
        )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=8.4)
    ax2.set_ylim(0, 112)
    ax2.set_ylabel("Patient Classification Accuracy (%)")
    ax2.set_title("B. In-Sample vs LOO-CV Cutoff Optimism", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=8.0)
    return fig


def plot_layer3_robustness_rates(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.6, 3.8), constrained_layout=True)
    labels = [
        "LOPO Patient-MWU\n(14/14 p < 0.05)",
        "LOPO Per-Cell LMM\n(14/14 p < 0.05)",
        "75% Cell Subsampling\n(Patient-MWU p < 0.05)",
        "50% Cell Subsampling\n(Patient-MWU p < 0.05)",
    ]
    vals = [
        metrics["vectra_lopo_mwu_sig_of_14"] / 14.0 * 100.0,
        metrics["vectra_lopo_lmm_sig_of_14"] / 14.0 * 100.0,
        metrics["vectra_subsample75_patient_sig_rate"] * 100.0,
        metrics["vectra_subsample50_patient_sig_rate"] * 100.0,
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#3b82f6"], height=0.52)
    for yi, v in zip(y, vals):
        ax.text(v + 1.5, yi, f"{v:.1f}%", va="center", fontsize=8.6, fontweight="bold",
                bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 114)
    ax.set_xlabel("% of Resampled / Leave-One-Patient-Out Iterations Remaining Significant (p < 0.05)")
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Pre-Treatment SpatialScore Strongly Stratifies Response in Both Vectra and CODEX CD4+ Cells",
        "caption": "Patient-level pre-treatment AUROC for Vectra PD-1+ CD4+ (mean 0.939, median 0.959), CODEX all-CD4+ (0.917), sparse CODEX PD-1+ CD4+ (0.833, n=10), and negative-control CODEX CD8+ (0.286, p=0.234).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_sensitivity_and_cutoff.png",
        "title": "Figure 2 · Estimator & Spot-Linkage Robustness vs. In-Sample Cutoff Optimism",
        "caption": "A: Vectra patient-level AUROC holds across mean (0.9388), median (0.9592), log-mean (0.9592), spot-averaged (0.9388), and RNA-seq-matched spots (0.8980). B: Refitting the Youden cutoff in strict LOO-CV lowers accuracy from 13/14 (92.9%) to 11/14 (78.6%).",
        "func": "plot_layer2_sensitivity_and_cutoff",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_robustness_rates.png",
        "title": "Figure 3 · Patient-Level Leave-One-Out and Cell-Subsampling Stability",
        "caption": "All 14/14 leave-one-patient-out splits remain p < 0.05 under both patient-level Mann-Whitney U (max p=0.0082) and patient-random-effect LMM, and 98% (50% cells) to 100% (75% cells) of 100 cell subsamples remain significant at the strict patient level.",
        "func": "plot_layer3_robustness_rates",
    },
]


def generate_all(out_dir: Path | None = None, dpi: int = 300) -> list[dict[str, Any]]:
    metrics = load_metrics()
    target = Path(out_dir) if out_dir is not None else CASE_DIR / "figures"
    target.mkdir(parents=True, exist_ok=True)
    manifest: list[dict[str, Any]] = []
    for entry in FIGURES:
        fn = globals()[entry["func"]]
        fig = fn(metrics)
        out_path = target / entry["filename"]
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight", pad_inches=0.12)
        plt.close(fig)
        manifest.append({
            "layer": entry["layer"],
            "filename": entry["filename"],
            "path": str(out_path.relative_to(CASE_DIR)) if out_path.is_relative_to(CASE_DIR) else str(out_path),
            "title": entry["title"],
            "caption": entry["caption"],
            "dpi": dpi,
        })
    (target / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


if __name__ == "__main__":
    out_env = os.environ.get("FIGURES_OUT_DIR")
    generate_all(Path(out_env) if out_env else None)
