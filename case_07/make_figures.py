#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_07 (Lehmann et al., Nature Communications 2021)."""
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
        "DepMap CRISPR 50-Perm Null\n(Expected false hits at p<0.05)",
        "DepMap CRISPR Observed\n(Unadjusted p<0.05; 0 FDR<0.10)",
        "DepMap RNAi Observed\n(Unadjusted p<0.05; 0 FDR<0.05)",
        "DepMap CRISPR + RNAi + PDTX\n(Hits surviving BH-FDR < 0.05)",
    ]
    vals = [
        metrics["depmap_crispr_perm50_mean"],
        metrics["depmap_crispr_raw"],
        metrics["depmap_rnai_raw"],
        metrics["depmap_rnai_fdr05"] + metrics["pdtx_fdr05"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#d97706", "#d97706", "#b91c1c"], height=0.56)
    for yi, v in zip(y, vals):
        ax.text(v + 60, yi, f"{int(round(v)):,}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(0, 4100)
    ax.set_xlabel("Number of Flagged Subtype-Vulnerability Hits Across Screens")
    return fig


def plot_layer2_cptac_and_prc2(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    # Panel A: CPTAC MHC-I unadjusted vs leukocyte-adjusted beta
    m_lbls = ["HLA-A\nUnadjusted", "HLA-A\nLeuk.-Adj\n(p=0.510)", "TAP1\nUnadjusted", "TAP1\nLeuk.-Adj\n(p=0.077)"]
    m_vals = [
        metrics["cptac_hlaa_unadj_beta"],
        metrics["cptac_hlaa_adj_beta"],
        metrics["cptac_tap1_unadj_beta"],
        metrics["cptac_tap1_adj_beta"],
    ]
    x1 = np.arange(len(m_lbls))
    b1 = ax1.bar(x1, m_vals, color=["#64748b", "#d97706", "#64748b", "#d97706"], width=0.52)
    ax1.axhline(0, color="#334155", linewidth=0.9)
    for r, v in zip(b1, m_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v - 0.06, f"{v:.2f}", ha="center", va="top",
                 fontsize=8.2, fontweight="bold", color="#7f1d1d")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(m_lbls, fontsize=7.9)
    ax1.set_ylim(-1.55, 0.15)
    ax1.set_ylabel("CPTAC Bulk RNA-seq β (M Subtype)")
    ax1.set_title("A. Leukocyte Adjustment Collapses MHC-I", fontweight="bold", pad=8)

    # Panel B: Cell-line PRC2-inhibitor DE upregulation holds cleanly
    lines = ["BT549", "CAL120", "CAL51"]
    up_pct = [metrics[f"prc2_de_up_pct_{k.lower()}"] * 100.0 for k in lines]
    x2 = np.arange(3)
    b2 = ax2.bar(x2, up_pct, color=["#0f766e", "#0d9488", "#2563eb"], width=0.50)
    for r, v in zip(b2, up_pct):
        ax2.text(r.get_x() + r.get_width() / 2, v + 1.2, f"{v:.1f}%", ha="center", va="bottom",
                 fontsize=8.4, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(lines, fontsize=8.6)
    ax2.set_ylim(0, 112)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("% of DE Genes Upregulated by PRC2i")
    ax2.set_title("B. Cell-Line PRC2 Induction Holds (9/9)", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: DepMap CRISPR Hits Fall Below Permutation Null (0 Pass FDR)",
        "caption": "Observed DepMap CRISPR subtype hits at unadjusted p<0.05 (2,245) are fewer than the 50-permutation random null (3,236), and 0 hits survive BH-FDR < 0.05 across CRISPR, RNAi, and PDTX screens.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_cptac_and_prc2.png",
        "title": "Figure 2 · CPTAC Leukocyte Confounding vs. Robust Cell-Line PRC2 Induction",
        "caption": "Left: Adjusting bulk CPTAC RNA-seq for leukocyte infiltration collapses HLA-A (p=0.510) and TAP1 (p=0.077). Right: Cell-intrinsic PRC2-inhibitor transcriptional derepression holds cleanly across all 3 TNBC lines (90%–97% upregulated; HLA-B +3.57 log2FC).",
        "func": "plot_layer2_cptac_and_prc2",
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
