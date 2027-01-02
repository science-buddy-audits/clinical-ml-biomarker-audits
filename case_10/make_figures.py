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
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.5,
        "xtick.labelsize": 9.2,
        "ytick.labelsize": 9.2,
    })


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, ax = plt.subplots(figsize=(7.4, 3.6), constrained_layout=True)
    labels = [
        "Suppressive MDSC\n(28-cell refit #3 / 28)",
        "Suppressive Treg\n(28-cell refit #5 / 28)",
        "Housekeeping Control\n(Joint fit: 0 out, 2 in)",
        "Low-Association Control\n(30 of 500; Joint: 0 out, 2 in)",
        "Killer CD56dim NK\n(28-cell refit #28 / 28)",
    ]
    vals = [
        metrics["charoentong_mdsc_diff"],
        metrics["charoentong_treg_diff"],
        metrics["hk_real_diff"],
        metrics["null30_diff"],
        metrics["charoentong_cd56dim_nk_diff"],
    ]
    y = np.arange(len(labels))[::-1]
    bars0 = ax.barh(y, vals, color=["#d97706", "#f59e0b", "#b91c1c", "#b91c1c", "#64748b"], edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(bars0, ["", "", "///", "///", "..."]):
        if h:
            bar.set_hatch(h)
    ax.axvline(0, color="#334155", linewidth=1.0)
    for yi, v in zip(y, vals):
        ha = "left" if v >= 0 else "right"
        dx = 0.45 if v >= 0 else -0.45
        ax.text(v + dx, yi, f"{v:+.2f}%", va="center", ha=ha, fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(-17.5, 18.5)
    ax.set_xlabel("Relative Favorability Score (Positive = 'Favorable', Negative = 'Unfavorable')")
    return fig


def plot_layer2_robustness_and_norm(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    r_labels = ["Bindea\n(GM=T)", "TSS\nTop-50", "GMNorm\nFALSE", "Two-Score\nX+Y"]
    r_vals = [
        metrics["bindea_ref_edge_overlap"] / metrics["bindea_sig_edges"] * 100.0,
        metrics["tss_prop_p_lt_001"] * 100.0,
        metrics["gmnorm_false_ref54_overlap"] / metrics["bindea_sig_edges"] * 100.0,
        metrics["joint_cox_imm_prop"] * 100.0,
    ]
    x1 = np.arange(len(r_labels))
    b1 = ax1.bar(x1, r_vals, color=["#0f766e", "#0d9488", "#d97706", "#b91c1c"], edgecolor="#1e293b", linewidth=0.6, width=0.52)
    for bar, h in zip(b1, ["", "...", "///", "xxx"]):
        if h:
            bar.set_hatch(h)
    for r, v in zip(b1, r_vals):
        if v >= 85.0:
            ax1.text(
                r.get_x() + r.get_width() / 2,
                v - 4.0,
                f"{v:.1f}%",
                ha="center",
                va="top",
                fontsize=9.2,
                fontweight="bold",
                color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92),
            )
        else:
            ax1.text(r.get_x() + r.get_width() / 2, v + 2.0, f"{v:.1f}%", ha="center", va="bottom",
                     fontsize=9.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(r_labels, fontsize=9.2)
    ax1.set_ylim(0, 100)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Overlap / Retention (%)")
    ax1.set_title("A. Set Overlap vs. Sensitivity", fontweight="bold", pad=8)

    c_labels = ["Univariate Gene\nCox z (|r|, 22 cat)", "Total-Imm Adj.\nCox z (|r|, 22 cat)", "Marker-Set Size\nvs In-Degree (r)", "GMNorm T vs F\nFavorability (r)"]
    c_vals = [
        abs(metrics["r_univariate_gene_z_diff"]),
        abs(metrics["r_total_imm_adj_z_diff"]),
        metrics["r_marker_count_indegree"],
        metrics["r_gmnorm_true_false_diff"],
    ]
    y2 = np.arange(len(c_labels))[::-1]
    b2 = ax2.barh(y2, c_vals, color=["#0f766e", "#2563eb", "#b91c1c", "#d97706"], edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(b2, ["", "...", "///", "\\\\"]):
        if h:
            bar.set_hatch(h)
    for y, v in zip(y2, c_vals):
        if v > 0.72:
            ax2.text(v - 0.03, y, f"{v:.3f}", va="center", ha="right", fontsize=9.2, fontweight="bold",
                     color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92))
        else:
            ax2.text(v + 0.02, y, f"{v:.3f}", va="center", ha="left", fontsize=9.2, fontweight="bold",
                     color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(c_labels, fontsize=9.2)
    ax2.set_xlim(0.0, 1.00)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel("Spearman Correlation Magnitude")
    ax2.set_title("B. Survival vs. Size Confounding", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Relative Rankings for Control Gene Sets and Immune Cells",
        "caption": "In the staged TCGA melanoma cohort (N = 357, 144 deaths), housekeeping and same-cohort low-association (30 of 500 sampled) control gene sets receive unfavorable relative scores in a joint 2-control fit (−3.57% each, 0 outgoing, 2 incoming links; solo fits: −5.36% and −3.64%). Both our refitted 28-cell immune network (142 links, plotted) and the published network (141 links) rank immunosuppressive MDSC (#3) and Treg (#5) above cytotoxic CD56dim NK cells (#28).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_robustness_and_norm.png",
        "title": "Figure 2 · Breslow Set-Overlap Check vs. Median-Centering Sensitivity & Marker-Size Confounding",
        "caption": "Left: Independent Breslow set overlap matches 54/54 Bindea2013 links and 50/50 top-50 TSS-stratified pairs, while GMNorm=FALSE (51,420 eligible pairs) retains 17/54 (31.5%) reference links among 23 selected, and two-score X+Y Cox models show nominally significant positive target coefficients in 5/46 (10.9%) immune–immune links. Right: Across all 22 categories (21 immune + Tumor), total-immune-adjusted survival correlation (|r| = 0.772) vs. marker-set size correlation (r = +0.585).",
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
