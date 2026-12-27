#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_04 (Chen et al., Nature Communications 2024)."""
from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np

CASE_DIR = Path(__file__).resolve().parent
METRICS_PATH = CASE_DIR / "audit_metrics.json"
FIGURES_DIR = CASE_DIR / "figures"


def _apply_style() -> None:
    plt.rcParams.update({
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
        "axes.titlesize": 10.5,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
    })


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(8.0, 3.3), constrained_layout=True)
    labels = [
        "Published 28-PM Prognostic\n(Leaked perm.fit(Xtest, ytest))",
        "Pure Random Gaussian Noise\n(Same leaky perm(Xtest) top-28)",
        "Leak-Free 28-PM (20 Splits)\n(Training-OOB top-28 RSF)",
        "Leak-Free 147-Metab. RSF\n(20 splits, no test snooping)",
        "Pure Random Gaussian Noise\n(Leak-free RSF-147 baseline)",
    ]
    vals = [
        metrics["prog_repro_c"],
        metrics["prog_noise_leaky28_c"],
        metrics["prog_lf_rsf_oob28_c"],
        metrics["prog_lf_rsf147_c"],
        metrics["prog_noise_rsf147_c"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#d97706", "#b91c1c", "#dc2626", "#94a3b8"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.015, yi, f"C = {v:.3f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(0.35, 0.96)
    ax.set_xticks([0.4, 0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_xlabel("Prognostic Survival Concordance Index (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_dual_pillar_comparison(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: Pillar 1 (10-DM Diagnostic) HOLDS
    d_labels = ["Cohort 2\n10-DM AUROC", "No-Batch1 RF\nCohort 2", "OOS 10-DM\nSensitivity", "OOS 3-Bio\nSensitivity"]
    d_vals = [
        metrics["diag_ext2_auc"],
        metrics["diag_nob1_ext2_auc"],
        metrics["c4_oos_10dm_sens"],
        metrics["c4_oos_3bio_sens"],
    ]
    x1 = np.arange(len(d_labels))
    b1 = ax1.bar(x1, d_vals, color=["#0f766e", "#0d9488", "#2563eb", "#94a3b8"], width=0.52)
    for r, v in zip(b1, d_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.018, f"{v:.3f}", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(d_labels, fontsize=8.0)
    ax1.set_ylim(0.30, 1.08)
    ax1.set_yticks([0.4, 0.6, 0.8, 1.0])
    ax1.set_ylabel("AUROC / Sensitivity")
    ax1.set_title("A. Pillar 1: 10-DM Diagnostic Holds", fontweight="bold", pad=8)

    # Panel B: Pillar 2 (28-PM Prognostic) COLLAPSES across all leak-free models
    p_labels = ["Repro Leaked\n28-PM", "Leaky Noise\nTop-28", "Leak-Free\nL1 Cox", "Leak-Free\nOOB-28 RSF", "Leak-Free\nRSF-147", "Leak-Free\nRidge Cox"]
    p_vals = [
        metrics["prog_repro_c"],
        metrics["prog_noise_leaky28_c"],
        metrics["prog_lf_lasso_c"],
        metrics["prog_lf_rsf_oob28_c"],
        metrics["prog_lf_rsf147_c"],
        metrics["prog_lf_ridge_c"],
    ]
    y2 = np.arange(len(p_labels))[::-1]
    ax2.barh(y2, p_vals, color=["#64748b", "#d97706", "#b91c1c", "#b91c1c", "#dc2626", "#991b1b"], height=0.58)
    ax2.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for y, v in zip(y2, p_vals):
        ax2.text(v + 0.014, y, f"{v:.3f}", va="center", fontsize=8.1, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p_labels, fontsize=7.9)
    ax2.set_xlim(0.35, 0.96)
    ax2.set_xlabel("Cohort 3 Survival C-Index (N=181)")
    ax2.set_title("B. Pillar 2: 28-PM Collapses Leak-Free", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Pure Gaussian Noise Beats Leak-Free 28-PM",
        "caption": "Running RSF_final.ipynb's perm.fit(Xtest, ytest) top-28 selection on pure Gaussian noise scores C=0.692, outperforming every leak-free 20-split survival model on real Cohort 3 data (OOB-28 RSF C=0.571; RSF-147 C=0.541).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_dual_pillar_comparison.png",
        "title": "Figure 2 · Dual-Pillar Verdict: 10-DM Diagnostic Holds While 28-PM Prognostic Collapses",
        "caption": "Left: Co-equal 10-DM diagnostic model holds cleanly on external Cohort 2 (AUROC 0.920; no-Batch1 RF 0.946; OOS sensitivity 86% vs 50%). Right: Co-equal 28-PM collapses from leaked 0.826 to 0.521–0.620 across all leak-free survival models.",
        "func": "plot_layer2_dual_pillar_comparison",
    },
]


def main() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    plt.switch_backend("Agg")
    metrics = load_metrics()
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    manifest = []
    for spec in FIGURES:
        fig = globals()[spec["func"]](metrics)
        fig.savefig(FIGURES_DIR / spec["filename"], dpi=300, bbox_inches="tight")
        plt.close(fig)
        manifest.append(spec)
    (FIGURES_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
