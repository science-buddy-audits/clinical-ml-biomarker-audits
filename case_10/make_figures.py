#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_10 (Li et al., Cell Reports Medicine 2023)."""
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
        "MDSC (Charoentong #3 / 28)",
        "Treg (Charoentong #5 / 28)",
        "Housekeeping Control\n(Joint fit: Out=0, In=2)",
        "Low-Marginal-|z| Control\n(30 of 500; Joint: Out=0, In=2)",
        "CD56dim NK (Charoentong #28 / 28)",
    ]
    vals = [
        metrics["charoentong_mdsc_diff"],
        metrics["charoentong_treg_diff"],
        metrics["hk_real_diff"],
        metrics["null30_diff"],
        metrics["charoentong_cd56dim_nk_diff"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#d97706", "#f59e0b", "#b91c1c", "#b91c1c", "#64748b"], height=0.56)
    ax.axvline(0, color="#334155", linewidth=1.0)
    for yi, v in zip(y, vals):
        ha = "left" if v >= 0 else "right"
        dx = 0.45 if v >= 0 else -0.45
        ax.text(v + dx, yi, f"{v:+.2f}", va="center", ha=ha, fontweight="bold", fontsize=8.6, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.2)
    ax.set_xlim(-15.5, 16.5)
    ax.set_xlabel("TimiGP Favorability Score (Positive = 'Favorable', Negative = 'Unfavorable')")
    return fig


def plot_layer2_robustness_and_norm(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    r_labels = ["Bindea Ref\nEdges (GM=T)", "TSS-Stratified\nTop-50 Pairs", "GMNorm=FALSE\nRef Overlap", "Pairwise X+Y\nAdverse Y Sig."]
    r_vals = [
        metrics["bindea_ref_edge_overlap"] / metrics["bindea_sig_edges"] * 100.0,
        metrics["tss_prop_p_lt_001"] * 100.0,
        metrics["gmnorm_false_ref54_overlap"] / metrics["bindea_sig_edges"] * 100.0,
        metrics["joint_cox_imm_prop"] * 100.0,
    ]
    x1 = np.arange(len(r_labels))
    b1 = ax1.bar(x1, r_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], width=0.52)
    for r, v in zip(b1, r_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 2.0, f"{v:.1f}%", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(r_labels, fontsize=7.9)
    ax1.set_ylim(0, 116)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Recovery / Stability (%)")
    ax1.set_title("A. Repro Holds; Norm & Joint Cox Drop", fontweight="bold", pad=8)

    c_labels = ["Univariate Gene\nCox z (|r|)", "Total-Imm Adj.\nCox z (|r|)", "Marker-Set Size\nvs In-Degree (r)", "GMNorm T vs F\nFavorability (r)"]
    c_vals = [
        abs(metrics["r_univariate_gene_z_diff"]),
        abs(metrics["r_total_imm_adj_z_diff"]),
        metrics["r_marker_count_indegree"],
        metrics["r_gmnorm_true_false_diff"],
    ]
    y2 = np.arange(len(c_labels))[::-1]
    ax2.barh(y2, c_vals, color=["#0f766e", "#2563eb", "#b91c1c", "#d97706"], height=0.56)
    for y, v in zip(y2, c_vals):
        ax2.text(v + 0.02, y, f"{v:.3f}", va="center", fontsize=8.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(c_labels, fontsize=8.1)
    ax2.set_xlim(0, 1.04)
    ax2.set_xlabel("Spearman Correlation Magnitude")
    ax2.set_title("B. Survival Tracking vs. Size Confounding", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Relative Rankings on Housekeeping, Low-|z| Controls & Charoentong",
        "caption": "In TCGA_SKCM06 (N=357), housekeeping and same-cohort low-marginal-association (30 minimal-|z| of 500) control sets receive unfavorable relative rankings in a joint 2-control fit (−3.57% each, Out=0, In=2; solo fits: −5.36% and −3.64%); Breslow (142 edges) and published Table S5 (141 edges) both show counterintuitive MDSC #3 and Treg #5 vs CD56dim NK #28 relative ranks.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_robustness_and_norm.png",
        "title": "Figure 2 · Exact Cox Repro vs. Normalization Sensitivity & Marker-Size Confounding",
        "caption": "Left: Primary Bindea2013 edges (54/54) and top-50 TSS stratification (100%) hold, while GMNorm=FALSE (51,420 eligible pairs) recovers 31.5% (17/54) and pairwise X+Y Cox retains adverse significant Y in 10.9% (5/46). Right: Total-immune-adjusted survival correlation (|r|=0.772) vs marker-set size confounding (r=0.585).",
        "func": "plot_layer2_robustness_and_norm",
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
