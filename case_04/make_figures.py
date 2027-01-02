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
            "axes.titlesize": 10.2,
            "axes.labelsize": 9.4,
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
        }
    )


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Dot plot separating saved predictions, real stress tests, and simulated noise."""
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.2, 4.0), constrained_layout=True)

    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    noise_oob = np.asarray(metrics["prog_noise_oob_trials"], dtype=float)
    noise_test = np.asarray(metrics["prog_noise_test_trials"], dtype=float)

    y = np.array([4.6, 3.1, 2.1, 0.9, 0.0])
    labels = [
        "Saved author scores (n=60, 10 deaths)\nTest-selected 28-marker model",
        f"Real Cohort 3 ({len(real_test)} splits, 23/11 deaths)\nApprox. test-informed top-28",
        f"Real Cohort 3 ({len(real_oob)} splits, 23/11 deaths)\nApprox. training-only top-28",
        f"Simulated noise ({len(noise_test)} trials, 24/10 deaths)\nApprox. test-informed top-28",
        f"Simulated noise ({len(noise_oob)} trials, 24/10 deaths)\nApprox. training-only top-28",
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
        ax.scatter([v], [yi], color=col, marker=mk, edgecolor="#0f172a", linewidth=0.6, s=78, zorder=4)
        offset = 0.018 if v >= 0.5 else -0.018
        ha = "left" if v >= 0.5 else "right"
        ax.text(
            v + offset,
            yi,
            f"C = {v:.3f}",
            va="center",
            ha=ha,
            fontweight="bold",
            fontsize=9.2,
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.0),
        )

    ax.axhline(3.85, color="#64748b", linestyle="--", linewidth=1.0)
    ax.axhline(1.50, color="#94a3b8", linestyle="-.", linewidth=0.9)
    ax.text(0.985, 3.92, "Saved author predictions", ha="right", va="bottom", fontsize=9.2, color="#475569", style="italic")
    ax.text(0.985, 3.74, "Real Cohort 3 stress tests", ha="right", va="top", fontsize=9.2, color="#475569", style="italic")
    ax.text(0.985, 1.38, "Simulated random noise", ha="right", va="top", fontsize=9.2, color="#475569", style="italic")

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_ylim(-0.55, 5.15)
    ax.set_xlim(0.30, 1.00)
    ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Concordance Index (Restricted Axis: 0.30–1.00; Full Scale 0–1; 0.50 = Chance)")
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
                "Group": f"Approx. FastRSF (Real Cohort 3, {len(real_test)} Splits)",
                "Evaluation": f"Test-Informed vs Training-OOB Top-28 ({real_wins}/{len(real_test)} higher)",
                "Mean_C_Index": f"{real_test.mean():.4f} vs {real_oob.mean():.4f} (diff +{(real_test - real_oob).mean():.4f})",
            },
            {
                "Group": f"Approx. FastRSF (Gaussian Noise, {len(noise_test)} Trials)",
                "Evaluation": f"Test-Informed vs Training-OOB Top-28 ({noise_wins}/{len(noise_test)} higher)",
                "Mean_C_Index": f"{noise_test.mean():.4f} vs {noise_oob.mean():.4f}",
            },
        ]
    )


def plot_layer2_dual_pillar_comparison(metrics: dict[str, Any]) -> plt.Figure:
    """Zero-based grouped diagnostic bars (AUROC vs Sensitivity separated) + prognostic dot plot."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 4.1), constrained_layout=True)

    # Panel A: Zero-based bars with explicit divider separating AUROC (left 3) from Sensitivity (right 2)
    d_labels = [
        "Saved\n10-DM",
        "No-B1\n(Nb)",
        "No-B1\n(Mat)",
        "10-DM\n(n=59)",
        "3-Bio\n(n=59)",
    ]
    d_vals = [
        float(metrics["diag_ext2_auc"]),
        float(metrics["diag_nob1_ext2_auc_nb_order"]),
        float(metrics["diag_nob1_ext2_auc_mat_order"]),
        float(metrics["c4_oos_10dm_sens"]),
        float(metrics["c4_oos_3bio_sens"]),
    ]
    x1 = np.array([0.0, 1.0, 2.0, 3.35, 4.35])
    cols1 = ["#0f766e", "#0d9488", "#14b8a6", "#2563eb", "#94a3b8"]
    hatches1 = ["", "//", "..", "", "xx"]
    b1 = ax1.bar(x1, d_vals, color=cols1, edgecolor="#0f172a", linewidth=0.75, width=0.62)
    for bar, h in zip(b1, hatches1):
        if h:
            bar.set_hatch(h)
    ax1.axvline(2.68, color="#64748b", linestyle="--", linewidth=0.9)
    ax1.text(1.0, 1.02, "AUROC (n=95)", transform=ax1.get_xaxis_transform(), ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#0f766e", clip_on=False)
    ax1.text(3.85, 1.02, "Sensitivity", transform=ax1.get_xaxis_transform(), ha="center", va="bottom", fontsize=9.0, fontweight="bold", color="#1d4ed8", clip_on=False)
    for r, v in zip(b1, d_vals):
        if v > 0.82:
            ax1.text(
                r.get_x() + r.get_width() / 2,
                v - 0.04,
                f"{v:.3f}",
                ha="center",
                va="top",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
            )
        else:
            ax1.text(
                r.get_x() + r.get_width() / 2,
                v + 0.02,
                f"{v:.3f}",
                ha="center",
                va="bottom",
                fontsize=9.0,
                fontweight="bold",
                color="#0f172a",
            )
    ax1.set_xticks(x1)
    ax1.set_xticklabels(d_labels, fontsize=9.0)
    ax1.set_ylim(0.0, 1.00)
    ax1.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("Metric Value (0–1 Scale)")
    ax1.set_title("A. External Diagnosis (Cohort 2)", fontweight="bold", pad=20)

    # Panel B: Prognostic Pillar dot plot anchored at 0.50 (saved vs stress tests vs alternative refits)
    p_labels = [
        "Saved 28-PM\n(n=60)",
        "FastRSF\nTest-28",
        "FastRSF\nOOB-28",
        "L1 Cox\n(Refit)",
        "RSF-147\n(Refit)",
        "Ridge Cox\n(Refit)",
    ]
    p_vals = [
        float(metrics["prog_repro_c"]),
        float(metrics["prog_leaky_real_c"]),
        float(metrics["prog_lf_rsf_oob28_c"]),
        float(metrics["prog_lf_lasso_c"]),
        float(metrics["prog_lf_rsf147_c"]),
        float(metrics["prog_lf_ridge_c"]),
    ]
    y2 = np.array([5.5, 4.1, 3.1, 1.9, 0.95, 0.0])
    p_cols = ["#475569", "#d97706", "#0f766e", "#2563eb", "#64748b", "#94a3b8"]
    p_mks = ["D", "^", "o", "s", "s", "s"]
    ax2.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, zorder=1)
    for yi, v, col, mk in zip(y2, p_vals, p_cols, p_mks):
        ax2.plot([0.5, v], [yi, yi], color=col, linewidth=2.2, alpha=0.85, zorder=2)
        ax2.scatter([v], [yi], color=col, marker=mk, edgecolor="#0f172a", linewidth=0.5, s=64, zorder=4)
        ax2.text(
            v + 0.018,
            yi,
            f"{v:.3f}",
            va="center",
            fontsize=9.0,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
        )
    ax2.axhline(4.8, color="#64748b", linestyle="--", linewidth=0.9)
    ax2.axhline(2.5, color="#94a3b8", linestyle="-.", linewidth=0.85)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p_labels, fontsize=9.0)
    ax2.set_ylim(-0.55, 6.1)
    ax2.set_xlim(0.40, 1.00)
    ax2.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax2.set_xlabel("C-Index (Restricted: 0.4–1.0; Full 0–1)")
    ax2.set_title("B. Prognosis (Saved vs. Refit)", fontweight="bold", pad=20)
    return fig


def plot_layer3_paired_trials(metrics: dict[str, Any]) -> plt.Figure:
    """Plot paired C-index shifts with dynamically derived win counts and external legends above axes."""
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.4, 4.3), constrained_layout=True)

    real_oob = np.asarray(metrics["prog_real_oob_trials"], dtype=float)
    real_test = np.asarray(metrics["prog_real_test_trials"], dtype=float)
    idx_real = np.arange(1, len(real_oob) + 1)
    real_wins = int(np.sum(real_test > real_oob))

    ax1.axhline(0.5, color="#64748b", linestyle=":", linewidth=0.9)
    for i, lo, hi in zip(idx_real, real_oob, real_test):
        col = "#d97706" if hi > lo else "#64748b"
        ax1.plot([i, i], [lo, hi], color=col, linewidth=1.35, alpha=0.8)
    ax1.scatter(idx_real, real_oob, color="#0f766e", edgecolor="#0f172a", linewidth=0.4, s=34, zorder=3, label=f"Train-OOB 28 ({real_oob.mean():.3f})")
    ax1.scatter(idx_real, real_test, color="#d97706", marker="^", edgecolor="#0f172a", linewidth=0.4, s=38, zorder=4, label=f"Test-Inf. 28 ({real_test.mean():.3f})")
    ax1.set_xlim(0.3, len(real_oob) + 0.7)
    ax1.set_ylim(0.25, 0.95)
    ax1.set_yticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    ax1.set_xticks([1, 5, 10, 15, 20])
    ax1.set_xlabel("Split Index (1–20; 23/11 Deaths)")
    ax1.set_ylabel("C-Index (Restricted: 0.25–0.95; Full 0–1)")
    ax1.set_title(f"A. Real Cohort 3 ({real_wins}/{len(real_oob)} Higher)", fontweight="bold", pad=40)
    ax1.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=1,
        fontsize=9.0,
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
    ax2.scatter(idx_noise, noise_oob, color="#64748b", edgecolor="#0f172a", linewidth=0.4, s=36, zorder=3, label=f"Train-OOB 28 ({noise_oob.mean():.3f})")
    ax2.scatter(idx_noise, noise_test, color="#b91c1c", marker="^", edgecolor="#0f172a", linewidth=0.4, s=40, zorder=4, label=f"Test-Inf. 28 ({noise_test.mean():.3f})")
    ax2.set_xlim(0.4, len(noise_oob) + 0.6)
    ax2.set_ylim(0.25, 0.95)
    ax2.set_yticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    ax2.set_xticks(range(1, len(noise_oob) + 1))
    ax2.set_xlabel("Noise Trial Index (1–10; 24/10 Deaths)")
    ax2.set_ylabel("C-Index (Restricted: 0.25–0.95; Full 0–1)")
    ax2.set_title(f"B. Gaussian Noise ({noise_wins}/{len(noise_oob)} Higher)", fontweight="bold", pad=40)
    ax2.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=1,
        fontsize=9.0,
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
            "title": "Figure 1 · Saved Prognostic Scores vs. Approximate Stress Tests",
            "caption": (
                f"Top (above dashed divider): Rescored saved risk predictions from the authors' test-selected "
                f"28-marker survival model (n={metrics['prog_repro_n']}, {metrics['prog_repro_events']} deaths; C={metrics['prog_repro_c']:.3f}). "
                f"Middle & bottom (restricted axis 0.30–1.00; full concordance scale 0–1, 0.50 = chance): Approximate paired survival-forest "
                f"stress tests (differing in ranking sample size and prediction construction), where test-informed selection raises mean C-index "
                f"by +{real_diff:.3f} on 20 Cohort 3 splits ({real_test.mean():.3f} vs {real_oob.mean():.3f}; {real_wins}/{len(real_oob)} higher) "
                f"and by +{noise_diff:.3f} on 10 pure-noise trials ({noise_test.mean():.3f} vs {noise_oob.mean():.3f})."
            ),
            "func": "plot_layer1_plain_english",
            "table_func": "table_layer1_summary",
        },
        {
            "layer": 2,
            "filename": "fig2_layer2_dual_pillar_comparison.png",
            "title": "Figure 2 · External Diagnostic Results vs. Prognostic Models",
            "caption": (
                f"Left (0–1 scale, AUROC separated from sensitivity): External Cohort 2 saved 10-DM AUROC "
                f"({metrics['diag_ext2_auc']:.3f}, n=95), Batch-1-excluded fixed-panel refits ({metrics['diag_nob1_ext2_auc_nb_order']:.3f} "
                f"notebook order, {metrics['diag_nob1_ext2_auc_mat_order']:.3f} matrix order, without repeating feature selection), and complete-case "
                f"sensitivity ({metrics['c4_ext_complete_10dm_n']}/{metrics['c4_ext_complete_n']} = {metrics['c4_oos_10dm_sens']:.3f} vs "
                f"{metrics['c4_ext_complete_3bio_n']}/{metrics['c4_ext_complete_n']} = {metrics['c4_oos_3bio_sens']:.3f}, "
                f"exact McNemar p={metrics['c4_mcnemar_p']:.5f}). Right (restricted axis 0.40–1.00; full scale 0–1): Saved 28-PM score "
                f"({metrics['prog_repro_c']:.3f}) separated from approximate stress tests and alternative refits "
                f"({metrics['prog_lf_ridge_c']:.3f}–{metrics['prog_lf_lasso_c']:.3f})."
            ),
            "func": "plot_layer2_dual_pillar_comparison",
        },
        {
            "layer": 3,
            "filename": "fig3_layer3_paired_trials.png",
            "title": "Figure 3 · Split-by-Split and Trial-by-Trial Concordance Shifts",
            "caption": (
                f"Restricted y-axis 0.25–0.95 (full concordance scale 0–1; 0.50 = chance). Left: Paired Cohort 3 stratified 121/60 splits "
                f"({len(real_oob)} splits; 23 train / 11 test deaths each; training-OOB mean {real_oob.mean():.3f} vs test-informed mean "
                f"{real_test.mean():.3f}, median paired gain +{real_med:.3f}, higher in {real_wins}/{len(real_oob)} splits). Right: Paired pure-noise "
                f"Gaussian N(0,1) trials ({len(noise_oob)} trials; 24 train / 10 test deaths each; training-OOB mean {noise_oob.mean():.3f} "
                f"vs test-informed mean {noise_test.mean():.3f}, higher in {noise_wins}/{len(noise_oob)} trials)."
            ),
            "func": "plot_layer3_paired_trials",
        },
    ]


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Saved Prognostic Scores vs. Approximate Stress Tests",
        "func": "plot_layer1_plain_english",
        "table_func": "table_layer1_summary",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_dual_pillar_comparison.png",
        "title": "Figure 2 · External Diagnostic Results vs. Prognostic Models",
        "func": "plot_layer2_dual_pillar_comparison",
    },
    {
        "layer": 3,
        "filename": "fig3_layer3_paired_trials.png",
        "title": "Figure 3 · Split-by-Split and Trial-by-Trial Concordance Shifts",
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
