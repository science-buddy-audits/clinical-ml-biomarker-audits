#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_01 (Kong et al., Nature Communications 2022)."""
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
        "Paper Naive MC CV Wins\n(Uncorrected independent t-tests)",
        "Nadeau–Bengio Corrected\n(Overlap-adjusted nominal p<0.05)",
        "Nadeau–Bengio + BH-FDR\n(Multiple-testing adjusted q<0.05)",
    ]
    vals = [
        metrics["mc_naive_sig_better_of_72"] / 72.0 * 100.0,
        metrics["mc_nadeau_bengio_sig_better_of_72"] / 72.0 * 100.0,
        metrics["mc_nadeau_bengio_fdr_better_of_72"] / 72.0 * 100.0,
    ]
    counts = [
        f"{metrics['mc_naive_sig_better_of_72']}/72",
        f"{metrics['mc_nadeau_bengio_sig_better_of_72']}/72",
        f"{metrics['mc_nadeau_bengio_fdr_better_of_72']}/72",
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#d97706", "#b91c1c"], height=0.54)
    for yi, v, c in zip(y, vals, counts):
        ax.text(v + 1.5, yi, f"{v:.1f}% ({c})", va="center", fontweight="bold", fontsize=9.0, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlim(0, 96)
    ax.set_xlabel("% of 72 Benchmark Comparisons Where NetBio Significantly Beats Controls")
    return fig


def plot_layer2_kim_and_loocv_artifact(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 4.0), constrained_layout=True)

    k_labels = [
        "NetBio\n(Fixed C=0.1)",
        "T_exhaust_Pos\n(C=0.1, p=0.778)",
        "Size-Matched RandK\n(80 draws, p=0.012)",
        "All-Reactome\n(C=0.1, p=0.040)",
    ]
    k_vals = [
        metrics["kim_netbio_c01_auc"],
        metrics["kim_texhaust_c01_auc"],
        metrics["kim_size_matched_randk_mean_auc"],
        metrics["kim_all_reactome_c01_auc"],
    ]
    y1 = np.arange(len(k_labels))[::-1]
    ax1.barh(y1, k_vals, color=["#0f766e", "#2563eb", "#94a3b8", "#64748b"], height=0.54)
    ax1.axvline(0.5, color="#334155", linestyle=":", linewidth=0.9)
    tuned_auc = metrics["kim_netbio_infold_auc"]
    ax1.axvline(
        tuned_auc,
        color="#0f766e",
        linestyle="--",
        linewidth=1.1,
        alpha=0.85,
        label=f"Outer-fold tuned NetBio ({tuned_auc:.3f})",
    )
    for y, v in zip(y1, k_vals):
        ax1.text(v + 0.015, y, f"{v:.3f}", va="center", fontsize=8.3, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(k_labels, fontsize=8.1)
    ax1.set_xlim(0.45, 0.96)
    ax1.set_xlabel("Kim Gastric Cohort AUROC (N=45, Fixed C=0.1)")
    ax1.set_title("A. Kim Fixed-C (0.1) Comparative Benchmarks", fontweight="bold", pad=8)
    ax1.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower right", fontsize=7.6)

    a_labels = ["Kim PD-L1\n(Raw AUC)", "Kim PD-L1\n(1D LOOCV)", "Pure Noise\n(Min / 30 Trials)"]
    a_vals = [
        metrics["kim_pdl1_raw_auc"],
        metrics["kim_pdl1_loocv_auc"],
        metrics["noise_sim_liu_min_loocv_auc"],
    ]
    x2 = np.arange(len(a_labels))
    bars = ax2.bar(x2, a_vals, color=["#64748b", "#d97706", "#b91c1c"], width=0.52)
    ax2.axhline(0.5, color="#334155", linestyle="--", linewidth=0.9, label="Chance (0.50)")
    for r, v in zip(bars, a_vals):
        if 0.43 <= v <= 0.50:
            ax2.text(r.get_x() + r.get_width() / 2, v - 0.025, f"{v:.3f}", ha="center", va="top",
                     fontsize=8.3, fontweight="bold", color="white")
        else:
            ax2.text(r.get_x() + r.get_width() / 2, v + 0.02, f"{v:.3f}", ha="center", va="bottom",
                     fontsize=8.3, fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax2.set_xticks(x2)
    ax2.set_xticklabels(a_labels, fontsize=8.1)
    ax2.set_ylim(0, 0.62)
    ax2.set_ylabel("Classification AUROC")
    ax2.set_title("B. 1D Balanced-LOOCV Sign-Flip Artifact", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.0)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Overlap-Corrected CV Cuts NetBio Wins From 76% to 14%",
        "caption": "Correcting the overlapping 80/20 Monte Carlo CV t-tests via Nadeau–Bengio cuts NetBio wins from 55/72 (76.4%) to 21/72 (29.2%) nominally and 10/72 (13.9%) after BH-FDR.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_kim_and_loocv_artifact.png",
        "title": "Figure 2 · Kim Fixed-C (0.1) Comparisons vs. T_exhaust_Pos & 1D Balanced-LOOCV Sign-Flip Proof",
        "caption": "Left (fixed C=0.1): Kim PD1-NetBio (0.818) beats All-Reactome (0.720, boot p=0.040) and size-matched random pathways (0.721, empirical p=0.012 across 80 draws with add-one correction) but does not significantly beat T_exhaust_Pos (0.793, boot p=0.778); dashed line shows separately evaluated outer-fold-scaled tuned NetBio (0.806). Right: Balanced 1D LOOCV collapses uninformative PD-L1 (0.470 → 0.061) and pure noise (minimum 0.003 observed across 30 trials).",
        "func": "plot_layer2_kim_and_loocv_artifact",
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
