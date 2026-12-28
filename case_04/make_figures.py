#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for case_04 (Chen et al., Nature Communications 2024)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

CASE_DIR = Path(__file__).resolve().parent
METRICS_PATH = CASE_DIR / "audit_metrics.json"
FIGURES_DIR = CASE_DIR / "figures"


def _apply_style() -> None:
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#cbd5e1",
            "axes.linewidth": 0.9,
            "axes.grid": True,
            "axes.axisbelow": True,
            "grid.color": "#e2e8f0",
            "grid.linestyle": "--",
            "grid.linewidth": 0.65,
            "axes.titlesize": 10.0,
            "axes.labelsize": 9.2,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Dot plot separating saved author predictions from matched FastRSF real & Gaussian contrasts."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.2, 3.5), constrained_layout=True)

    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    noise_oob = np.asarray(metrics["prog_noise_oob_trials"], dtype=float)
    noise_test = np.asarray(metrics["prog_noise_test_trials"], dtype=float)

    y = np.array([4.35, 3.0, 2.0, 1.0, 0.0])
    labels = [
        "Saved risk_score.xlsx (n=60, 10 deaths)\n[Rescored separately; test-selected 28-PM]",
        f"Matched FastRSF · Cohort 3 ({len(real_test)} Splits)\nTest-Informed Top-28 Selection",
        f"Matched FastRSF · Cohort 3 ({len(real_oob)} Splits)\nTraining-OOB Top-28 Selection",
        f"Matched FastRSF · Gaussian Noise ({len(noise_test)} Trials)\nTest-Informed Top-28 Selection",
        f"Matched FastRSF · Gaussian Noise ({len(noise_oob)} Trials)\nTraining-OOB Top-28 Selection",
    ]
    vals = [
        float(metrics["prog_repro_c"]),
        float(real_test.mean()),
        float(real_oob.mean()),
        float(noise_test.mean()),
        float(noise_oob.mean()),
    ]
    colors = ["#475569", "#d97706", "#0f766e", "#b91c1c", "#64748b"]
    markers = ["D", "^", "o", "^", "o"]

    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.1, zorder=1)
    for yi, v, col, mk in zip(y, vals, colors, markers):
        ax.plot([0.5, v], [yi, yi], color=col, linewidth=2.4, alpha=0.85, zorder=2)
        ax.scatter([v], [yi], color=col, marker=mk, s=78, zorder=4)
        offset = 0.018 if v >= 0.5 else -0.018
        ha = "left" if v >= 0.5 else "right"
        ax.text(
            v + offset,
            yi,
            f"C = {v:.3f}",
            va="center",
            ha=ha,
            fontweight="bold",
            fontsize=8.6,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2),
        )

    ax.axhline(3.68, color="#64748b", linestyle="--", linewidth=1.0)
    ax.text(
        0.96,
        3.76,
        "Saved Author Scores (above)  vs.  Matched FastRSF Contrasts (below)",
        ha="right",
        va="bottom",
        fontsize=7.7,
        color="#475569",
        style="italic",
    )
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.0)
    ax.set_ylim(-0.55, 4.95)
    ax.set_xlim(0.32, 0.98)
    ax.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_xlabel("Prognostic Survival Concordance Index (Dot Plot Anchored at 0.50 = Chance)")
    return fig


def table_layer1_summary(metrics: dict[str, Any]) -> pd.DataFrame:
    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    noise_oob = np.asarray(metrics["prog_noise_oob_trials"], dtype=float)
    noise_test = np.asarray(metrics["prog_noise_test_trials"], dtype=float)
    real_wins = int(np.sum(real_test > real_oob))
    noise_wins = int(np.sum(noise_test > noise_oob))
    return pd.DataFrame(
        [
            {
                "Group": "Saved Author Predictions (Rescored)",
                "Evaluation": "risk_score.xlsx (n=60, 10 deaths)",
                "Mean_C_Index": f"{metrics['prog_repro_c']:.4f}",
            },
            {
                "Group": f"Matched FastRSF (Real Cohort 3, {len(real_test)} Splits)",
                "Evaluation": f"Test-Informed vs Training-OOB Top-28 ({real_wins}/{len(real_test)} higher)",
                "Mean_C_Index": f"{real_test.mean():.4f} vs {real_oob.mean():.4f} (diff +{(real_test - real_oob).mean():.4f})",
            },
            {
                "Group": f"Matched FastRSF (Gaussian Noise, {len(noise_test)} Trials)",
                "Evaluation": f"Test-Informed vs Training-OOB Top-28 ({noise_wins}/{len(noise_test)} higher)",
                "Mean_C_Index": f"{noise_test.mean():.4f} vs {noise_oob.mean():.4f}",
            },
        ]
    )


def plot_layer2_dual_pillar_comparison(metrics: dict[str, Any]) -> plt.Figure:
    """Zero-based grouped diagnostic bars (AUROC vs Sensitivity separated) + prognostic dot plot."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 3.85), constrained_layout=True)

    # Panel A: Zero-based bars with explicit divider separating AUROC (left 3) from Sensitivity (right 2)
    d_labels = [
        "Ext2 Saved\n10-DM",
        "No-B1 RF\n(Nb Ord.)",
        "No-B1 RF\n(Mat Ord.)",
        "Ext2 CC\n10-DM",
        "Ext2 CC\n3-Bio",
    ]
    d_vals = [
        float(metrics["diag_ext2_auc"]),
        float(metrics["diag_nob1_ext2_auc_nb_order"]),
        float(metrics["diag_nob1_ext2_auc_mat_order"]),
        float(metrics["c4_oos_10dm_sens"]),
        float(metrics["c4_oos_3bio_sens"]),
    ]
    x1 = np.array([0.0, 1.0, 2.0, 3.35, 4.35])
    b1 = ax1.bar(x1, d_vals, color=["#0f766e", "#0d9488", "#14b8a6", "#2563eb", "#94a3b8"], width=0.62)
    ax1.axvline(2.68, color="#64748b", linestyle="--", linewidth=0.9)
    ax1.text(1.0, 1.03, "Discrimination (AUROC)", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#0f766e")
    ax1.text(3.85, 1.03, "Complete-Case Sensitivity", ha="center", va="bottom", fontsize=7.9, fontweight="bold", color="#1d4ed8")
    for r, v in zip(b1, d_vals):
        ax1.text(
            r.get_x() + r.get_width() / 2,
            v + 0.02,
            f"{v:.3f}",
            ha="center",
            va="bottom",
            fontsize=8.0,
            fontweight="bold",
        )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(d_labels, fontsize=7.6)
    ax1.set_ylim(0.0, 1.13)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("Metric Value (Zero-Based Scale)")
    ax1.set_title("A. Diagnostic Pillar (External Cohort 2)", fontweight="bold", pad=8)

    # Panel B: Prognostic Pillar dot plot anchored at 0.50 (saved score separated by dashed line)
    p_labels = [
        "Saved 28-PM\n(risk_score)",
        "FastRSF\nTest-Perm 28",
        "FastRSF\nOOB-28",
        "Alternative\nL1 Cox",
        "Alternative\nRSF-147",
        "Alternative\nRidge Cox",
    ]
    p_vals = [
        float(metrics["prog_repro_c"]),
        float(metrics["prog_leaky_real_c"]),
        float(metrics["prog_lf_rsf_oob28_c"]),
        float(metrics["prog_lf_lasso_c"]),
        float(metrics["prog_lf_rsf147_c"]),
        float(metrics["prog_lf_ridge_c"]),
    ]
    y2 = np.array([5.35, 4.0, 3.0, 2.0, 1.0, 0.0])
    p_cols = ["#475569", "#d97706", "#0f766e", "#2563eb", "#64748b", "#94a3b8"]
    p_mks = ["D", "^", "o", "s", "s", "s"]
    ax2.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, zorder=1)
    for yi, v, col, mk in zip(y2, p_vals, p_cols, p_mks):
        ax2.plot([0.5, v], [yi, yi], color=col, linewidth=2.2, alpha=0.85, zorder=2)
        ax2.scatter([v], [yi], color=col, marker=mk, s=64, zorder=4)
        ax2.text(
            v + 0.016,
            yi,
            f"{v:.3f}",
            va="center",
            fontsize=8.0,
            fontweight="bold",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )
    ax2.axhline(4.68, color="#64748b", linestyle="--", linewidth=0.9)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p_labels, fontsize=7.8)
    ax2.set_ylim(-0.55, 5.95)
    ax2.set_xlim(0.38, 0.96)
    ax2.set_xlabel("Cohort 3 Survival C-Index (0.50 = Chance)")
    ax2.set_title("B. Prognostic Pillar (Saved vs. Matched/Alt.)", fontweight="bold", pad=8)
    return fig


def plot_layer3_paired_trials(metrics: dict[str, Any]) -> plt.Figure:
    """Plot paired C-index shifts with dynamically derived win counts and external legends above axes."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.5, 4.05), constrained_layout=True)

    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    idx_real = np.arange(1, len(real_oob) + 1)
    real_wins = int(np.sum(real_test > real_oob))

    ax1.axhline(0.5, color="#64748b", linestyle=":", linewidth=0.9)
    for i, lo, hi in zip(idx_real, real_oob, real_test):
        col = "#d97706" if hi > lo else "#64748b"
        ax1.plot([i, i], [lo, hi], color=col, linewidth=1.35, alpha=0.8)
    ax1.scatter(idx_real, real_oob, color="#0f766e", s=28, zorder=3, label=f"Training-OOB 28 (mean {real_oob.mean():.3f})")
    ax1.scatter(idx_real, real_test, color="#d97706", marker="^", s=32, zorder=4, label=f"Test-Informed 28 (mean {real_test.mean():.3f})")
    ax1.set_xlim(0.3, len(real_oob) + 0.7)
    ax1.set_ylim(0.28, 0.90)
    ax1.set_xticks([1, 5, 10, 15, 20])
    ax1.set_xlabel("Stratified Split Index (1–20)")
    ax1.set_ylabel("Out-of-Sample Harrell C-Index")
    ax1.set_title(f"A. Real Cohort 3 Paired Splits ({real_wins}/{len(real_oob)} Higher)", fontweight="bold", pad=38)
    ax1.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=1,
        fontsize=7.5,
        frameon=False,
    )

    noise_oob = np.asarray(metrics["prog_noise_oob_trials"], dtype=float)
    noise_test = np.asarray(metrics["prog_noise_test_trials"], dtype=float)
    idx_noise = np.arange(1, len(noise_oob) + 1)
    noise_wins = int(np.sum(noise_test > noise_oob))

    ax2.axhline(0.5, color="#64748b", linestyle=":", linewidth=0.9)
    for i, lo, hi in zip(idx_noise, noise_oob, noise_test):
        col = "#b91c1c" if hi > lo else "#64748b"
        ax2.plot([i, i], [lo, hi], color=col, linewidth=1.5, alpha=0.8)
    ax2.scatter(idx_noise, noise_oob, color="#64748b", s=30, zorder=3, label=f"Training-OOB 28 (mean {noise_oob.mean():.3f})")
    ax2.scatter(idx_noise, noise_test, color="#b91c1c", marker="^", s=34, zorder=4, label=f"Test-Informed 28 (mean {noise_test.mean():.3f})")
    ax2.set_xlim(0.4, len(noise_oob) + 0.6)
    ax2.set_ylim(0.28, 0.90)
    ax2.set_xticks(range(1, len(noise_oob) + 1))
    ax2.set_xlabel("Gaussian Pure-Noise Trial Index (1–10)")
    ax2.set_ylabel("Out-of-Sample Harrell C-Index")
    ax2.set_title(f"B. Gaussian Null Paired Trials ({noise_wins}/{len(noise_oob)} Higher)", fontweight="bold", pad=38)
    ax2.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=1,
        fontsize=7.5,
        frameon=False,
    )
    return fig


def build_figure_specs(metrics: dict[str, Any]) -> list[dict[str, Any]]:
    """Build figure specs with captions derived dynamically from validated audit_metrics.json."""
    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    noise_oob = np.asarray(metrics["prog_noise_oob_trials"], dtype=float)
    noise_test = np.asarray(metrics["prog_noise_test_trials"], dtype=float)
    real_wins = int(np.sum(real_test > real_oob))
    noise_wins = int(np.sum(noise_test > noise_oob))
    real_diff = float(np.mean(real_test - real_oob))
    real_med = float(np.median(real_test - real_oob))
    noise_diff = float(np.mean(noise_test - noise_oob))
    return [
        {
            "layer": 1,
            "filename": "fig1_layer1_plain_english.png",
            "title": "Figure 1 · Plain-English Summary: Saved Author Predictions vs. Matched Feature-Selection Contrasts",
            "caption": (
                f"Top (above dashed divider): Rescored saved risk_score.xlsx predictions from the authors' test-selected "
                f"28-PM RSF (n={metrics['prog_repro_n']}, {metrics['prog_repro_events']} deaths; C={metrics['prog_repro_c']:.3f}). "
                f"Bottom: Matched custom FastRSF dot-plot comparisons anchored at 0.50 (fixed k=28), where test-informed "
                f"selection raises mean C-index over training-OOB selection by +{real_diff:.3f} on Cohort 3 "
                f"({real_test.mean():.3f} vs {real_oob.mean():.3f}; higher in {real_wins}/{len(real_oob)} splits) and by "
                f"+{noise_diff:.3f} on pure Gaussian noise ({noise_test.mean():.3f} vs {noise_oob.mean():.3f})."
            ),
            "func": "plot_layer1_plain_english",
            "table_func": "table_layer1_summary",
        },
        {
            "layer": 2,
            "filename": "fig2_layer2_dual_pillar_comparison.png",
            "title": "Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Models",
            "caption": (
                f"Left (zero-based scale, AUROC separated from sensitivity): External Cohort 2 saved 10-DM AUROC "
                f"({metrics['diag_ext2_auc']:.3f}), Batch-1-excluded fixed-panel refits ({metrics['diag_nob1_ext2_auc_nb_order']:.3f} "
                f"notebook order, {metrics['diag_nob1_ext2_auc_mat_order']:.3f} matrix order), and external complete-case "
                f"sensitivity ({metrics['c4_ext_complete_10dm_n']}/{metrics['c4_ext_complete_n']} = {metrics['c4_oos_10dm_sens']:.3f} vs "
                f"{metrics['c4_ext_complete_3bio_n']}/{metrics['c4_ext_complete_n']} = {metrics['c4_oos_3bio_sens']:.3f}, "
                f"exact McNemar p={metrics['c4_mcnemar_p']:.5f}). Right (dot plot anchored at 0.50): Saved 28-PM score "
                f"({metrics['prog_repro_c']:.3f}, above dashed divider) vs matched FastRSF and alternative leak-free models "
                f"({metrics['prog_lf_ridge_c']:.3f}–{metrics['prog_lf_lasso_c']:.3f})."
            ),
            "func": "plot_layer2_dual_pillar_comparison",
        },
        {
            "layer": 3,
            "filename": "fig3_layer3_paired_trials.png",
            "title": "Figure 3 · Paired Split-by-Split & Trial-by-Trial Concordance Recovery",
            "caption": (
                f"Left: Paired Cohort 3 stratified 121/60 splits ({len(real_oob)} splits; 23 train / 11 test deaths each; "
                f"training-OOB mean {real_oob.mean():.3f} vs test-informed mean {real_test.mean():.3f}, median paired gain "
                f"+{real_med:.3f}, higher in {real_wins}/{len(real_oob)} splits). Right: Paired pure-noise Gaussian N(0,1) "
                f"trials ({len(noise_oob)} trials; 24 train / 10 test deaths each; training-OOB mean {noise_oob.mean():.3f} "
                f"vs test-informed mean {noise_test.mean():.3f}, higher in {noise_wins}/{len(noise_oob)} trials). "
                f"Legends placed above plot areas to avoid occluding data markers."
            ),
            "func": "plot_layer3_paired_trials",
        },
    ]


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Saved Author Predictions vs. Matched Feature-Selection Contrasts",
        "func": "plot_layer1_plain_english",
        "table_func": "table_layer1_summary",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_dual_pillar_comparison.png",
        "title": "Figure 2 · Mixed-Evidence Breakdown: External Diagnostic Signal vs. Prognostic Models",
        "func": "plot_layer2_dual_pillar_comparison",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_paired_trials.png",
        "title": "Figure 3 · Paired Split-by-Split & Trial-by-Trial Concordance Recovery",
        "func": "plot_layer3_paired_trials",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    specs = build_figure_specs(metrics)
    for spec in specs:
        fig = globals()[spec["func"]](metrics)
        fig.savefig(FIGURES_DIR / spec["filename"], dpi=300, bbox_inches="tight")
        plt.close(fig)
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(specs, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
