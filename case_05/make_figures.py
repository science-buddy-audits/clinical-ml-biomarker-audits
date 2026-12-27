#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_05 (Cheong et al., Nature Communications 2022)."""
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
    fig, ax = plt.subplots(figsize=(8.0, 3.2), constrained_layout=True)
    labels = [
        "Yonsei Group 4 vs. 1\n(Reproduced multivariable Cox)",
        "ACRG Single Gene ACTA2\n(HR per SD, drives cohort)",
        "Stratified Validation (N=955)\n(Risk score per unit, holds)",
        "ACRG Remaining 31 Genes\n(SVM31 joint w/ ACTA2, p=0.942)",
    ]
    vals = [
        metrics["table2_g4_hr"],
        metrics["acrg_acta2_hr_sd"],
        metrics["ext_rs_strat_hr"],
        metrics["acrg_joint_svm31_hr"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#d97706", "#2563eb", "#b91c1c"], height=0.56)
    ax.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (HR = 1.0)")
    for yi, v in zip(y, vals):
        ax.text(v + 0.04, yi, f"HR {v:.3f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0.5, 2.60)
    ax.set_xlabel("Overall Survival Hazard Ratio (HR = 1.0 = No Effect)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.2)
    return fig


def plot_layer2_msi_and_chemo(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    p_labels = ["Table 1 MSI\n(Exact vs 0.36)", "G3 5-FU+Pt\nFull (Adj.)", "G3 5-FU+Pt\nStage II–III", "G3 5-FU+Pt\nUnadjusted", "TCGA Repo\nWithin-Cohort"]
    p_vals = [
        metrics["table1_msi_p"],
        metrics["g3_fup_full_p"],
        metrics["g3_fup_s23_p"],
        metrics["g3_fup_unadj_p"],
        metrics["tcga_repo_p"],
    ]
    y1 = np.arange(len(p_labels))[::-1]
    ax1.barh(y1, p_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c", "#b91c1c"], height=0.56)
    ax1.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="p = 0.05")
    for y, v in zip(y1, p_vals):
        x_pos = 0.055 if (0.035 <= v < 0.05) else (v + 0.005)
        ax1.text(x_pos, y, f"p = {v:.4f}", va="center", fontsize=8.0, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.2), zorder=4)
    ax1.set_yticks(y1)
    ax1.set_yticklabels(p_labels, fontsize=8.1)
    ax1.set_xlim(0, 0.21)
    ax1.set_xlabel("Two-Sided p-Value")
    ax1.set_title("A. MSI Error & Chemo/TCGA Fragility", fontweight="bold", pad=8)
    ax1.legend(frameon=False, loc="lower right", fontsize=8.0)

    c_labels = ["Within-Yonsei\nMedian Max r", "Yonsei–Sohn\nMedian Max r", "MOESM8 vs Repo\nTCGA Score r"]
    c_vals = [
        metrics["within_yonsei_med_max_r"],
        metrics["yonsei_sohn_med_max_r"],
        metrics["moesm8_vs_repo_tcga_r"],
    ]
    x2 = np.arange(len(c_labels))
    b2 = ax2.bar(x2, c_vals, color=["#64748b", "#0f766e", "#b91c1c"], width=0.50)
    for r, v in zip(b2, c_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.02, f"r = {v:.3f}", ha="center", va="bottom",
                 fontsize=8.3, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=8.1)
    ax2.set_ylim(0, 0.90)
    ax2.set_ylabel("Pearson Correlation (r)")
    ax2.set_title("B. Barcode-Matched TCGA Divergence", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Prognostic Gradient Holds, Yet ACTA2 Alone Drives ACRG",
        "caption": "Stratified validation (N=955) and Yonsei Group 4 reproduce cleanly, but in ACRG single-gene ACTA2 drives survival (HR 1.517) while the remaining 31 genes collapse to HR=1.007 (p=0.942).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_msi_and_chemo.png",
        "title": "Figure 2 · MSI Misreporting, Group 3 Chemo Fragility & Barcode-Matched TCGA Divergence",
        "caption": "Left: Exact Table 1 MSI p=0.0014 contradicts printed P=0.36, while Group 3 5-FU+Pt fails unadjusted (p=0.142) and Stage II–III (p=0.087; 17/17 LOO NS). Right: Barcode-matched MOESM8 vs repo TCGA risk scores correlate at only r=0.232.",
        "func": "plot_layer2_msi_and_chemo",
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
