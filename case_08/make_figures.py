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
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
    })


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.8), constrained_layout=True)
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
    hatches = ["", "...", "///", "\\\\", "xxx"]
    y = np.arange(len(labels))[::-1]
    bars0 = ax.barh(y, vals, color=colors, edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(bars0, hatches):
        if h:
            bar.set_hatch(h)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    for yi, v, pv in zip(y, vals, pvals):
        if v >= 0.65:
            ax.text(
                v - 0.018,
                yi,
                f"AUROC {v:.3f} (p={pv:.4f})",
                va="center",
                ha="right",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.1, alpha=0.92),
            )
        else:
            ax.text(
                v + 0.018,
                yi,
                f"AUROC {v:.3f} (p={pv:.4f})",
                va="center",
                ha="left",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.1, alpha=0.92),
            )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0.0, 1.00)
    ax.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Patient-Level Pre-Treatment Discrimination AUROC (Non-Responder vs Responder)")
    ax.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#cbd5e1",
        loc="lower right",
        bbox_to_anchor=(1.0, 1.01),
        fontsize=9.0,
    )
    return fig


def plot_layer2_sensitivity_and_cutoff(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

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
    s_colors = ["#0f766e", "#0d9488", "#14b8a6", "#2563eb", "#64748b"]
    y1 = np.arange(len(s_labels))[::-1]
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=0.9)
    ax1.hlines(y1, 0.50, s_vals, color="#cbd5e1", linewidth=2.0, zorder=2)
    for yi, v, col, mk in zip(y1, s_vals, s_colors, ["o", "s", "D", "^", "v"]):
        ax1.scatter([v], [yi], color=col, marker=mk, s=70, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax1.text(v - 0.022, yi, f"{v:.4f}", va="center", ha="right", fontsize=9.2, fontweight="bold",
                 color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=0.8, alpha=0.92))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=9.2)
    ax1.set_ylim(-0.6, 4.6)
    ax1.set_xlim(0.45, 1.00)
    ax1.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax1.set_xlabel("Vectra AUROC (Restricted axis: 0.45–1.00)")
    ax1.set_title("A. Aggregation & Linkage Sensitivity", fontweight="bold", pad=8)

    c_labels = ["Observed Pt-12\nMean (0.7908)", "LOO Midpoint\nBal.-Acc. Rule"]
    c_vals = [
        metrics["vectra_insample_cutoff_acc"] * 100.0,
        metrics["vectra_loocv_cutoff_acc"] * 100.0,
    ]
    c_counts = [
        f"{metrics['vectra_insample_cutoff_correct']}/14",
        f"{metrics['vectra_loocv_cutoff_correct']}/14",
    ]
    x2 = np.arange(len(c_labels))
    bars = ax2.bar(x2, c_vals, color=["#2563eb", "#d97706"], edgecolor="#1e293b", linewidth=0.6, width=0.48)
    for bar, h in zip(bars, ["", "///"]):
        if h:
            bar.set_hatch(h)
    ax2.axhline(50.0, color="#334155", linestyle="--", linewidth=0.9, label="Chance (50%)")
    for r, v, cnt in zip(bars, c_vals, c_counts):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v - 4.0,
            f"{v:.1f}% ({cnt})",
            ha="center",
            va="top",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92),
        )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=9.2)
    ax2.set_ylim(0, 100)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("Patient Classification Accuracy (%)")
    ax2.set_title("B. Two Threshold Procedures", fontweight="bold", pad=8)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower right", fontsize=9.0)
    return fig


def plot_layer3_robustness_rates(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)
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
    bars3 = ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#3b82f6"], edgecolor="#1e293b", linewidth=0.6, height=0.52)
    for bar, h in zip(bars3, ["", "...", "///", "\\\\"]):
        if h:
            bar.set_hatch(h)
    for yi, v in zip(y, vals):
        ax.text(
            v - 2.0,
            yi,
            f"{v:.1f}%",
            va="center",
            ha="right",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.1, alpha=0.92),
        )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("% of Resampled / Leave-One-Patient-Out Deletion Checks Remaining Significant (p < 0.05)")
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Pre-Treatment SpatialScore Patient-Level Discrimination Across Vectra and CODEX",
        "caption": "Patient-level pre-treatment AUROC for Vectra PD-1+ CD4+ (mean 0.939, median 0.959, N=14), CODEX all-CD4+ (0.917, N=12), sparse CODEX PD-1+ CD4+ (0.833, N=10), and comparison CODEX CD8+ (0.286, p=0.234, N=13; non-significant without direct contrast testing for specificity).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_sensitivity_and_cutoff.png",
        "title": "Figure 2 · Estimator & Spot-Linkage Sensitivity vs. Binary Threshold Procedures",
        "caption": "A: Vectra patient-level AUROC across mean (0.9388), median (0.9592), log-mean (0.9592), spot-averaged (0.9388), and RNA-seq-matched spots (0.8980). B: Applying Patient 12's observed mean (0.7908) classifies 13/14 (92.9%), whereas LOO training-midpoint balanced-accuracy selection classifies 11/14 (78.6%); because the rules differ, the 2-case gap cannot isolate optimism alone.",
        "func": "plot_layer2_sensitivity_and_cutoff",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_robustness_rates.png",
        "title": "Figure 3 · Patient-Level Deletion Checks and Cell-Subsampling Stability",
        "caption": "All 14/14 leave-one-patient-out deletion significance checks remain p < 0.05 under patient-level Mann-Whitney U (max p=0.0082) and random-intercept LMM, and 98% (50% cells) to 100% (75% cells) of 100 cell subsamples remain significant at the patient level (distinct from held-out classification).",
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
