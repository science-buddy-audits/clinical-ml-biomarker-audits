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
        "DepMap CRISPR 50-Shuffle Null\n(14 lines; mean hits at p<0.05)",
        "DepMap CRISPR Observed\n(14 lines; p<0.05; 0 FDR<0.10)",
        "DepMap RNAi Observed\n(32 lines; p<0.05; 0 FDR<0.05)",
        "CRISPR + RNAi + PDTX (9 models)\n(Combined BH-FDR < 0.05 hits)",
    ]
    # Note: depmap_crispr_fdr10 == 0 implies depmap_crispr_fdr05 == 0; include it explicitly in the combined sum.
    crispr_fdr05 = min(metrics["depmap_crispr_fdr10"], 0) if metrics["depmap_crispr_fdr10"] == 0 else metrics["depmap_crispr_fdr10"]
    vals = [
        metrics["depmap_crispr_perm50_mean"],
        metrics["depmap_crispr_raw"],
        metrics["depmap_rnai_raw"],
        crispr_fdr05 + metrics["depmap_rnai_fdr05"] + metrics["pdtx_fdr05"],
    ]
    y = np.arange(len(labels))[::-1]
    bars0 = ax.barh(y, vals, color=["#64748b", "#d97706", "#d97706", "#b91c1c"], edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(bars0, ["...", "///", "///", "xxx"]):
        bar.set_hatch(h)
    for yi, v in zip(y, vals):
        ax.text(v + 60, yi, f"{int(round(v)):,}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 4200)
    ax.set_xlabel("Number of Flagged Subtype-Vulnerability Hits Across Screens")
    return fig


def plot_layer2_cptac_and_prc2(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    # Panel A: CPTAC MHC-I unadjusted vs leukocyte-adjusted beta
    m_lbls = ["HLA-A\nUnadj.", "HLA-A\nLeuk-Adj\n(p=0.510)", "TAP1\nUnadj.", "TAP1\nLeuk-Adj\n(p=0.077)"]
    m_vals = [
        metrics["cptac_hlaa_unadj_beta"],
        metrics["cptac_hlaa_adj_beta"],
        metrics["cptac_tap1_unadj_beta"],
        metrics["cptac_tap1_adj_beta"],
    ]
    x1 = np.arange(len(m_lbls))
    b1 = ax1.bar(x1, m_vals, color=["#64748b", "#d97706", "#64748b", "#d97706"], edgecolor="#1e293b", linewidth=0.6, width=0.52)
    for bar, h in zip(b1, ["", "///", "", "///"]):
        if h:
            bar.set_hatch(h)
    ax1.axhline(0, color="#334155", linewidth=0.9)
    for r, v in zip(b1, m_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v - 0.06, f"{v:.2f}", ha="center", va="top",
                 fontsize=9.2, fontweight="bold", color="#7f1d1d")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(m_lbls, fontsize=9.2)
    ax1.set_ylim(-1.68, 0.15)
    ax1.set_ylabel("CPTAC Bulk RNA-seq β (M Subtype)")
    ax1.set_title("A. Leukocyte Proxy Attenuates MHC-I", fontweight="bold", pad=8)

    # Panel B: Cell-line PRC2-inhibitor selected DE upregulation (adj. p < 0.05, |logFC| > 1.5)
    lines = ["BT549\n(1,434/1,528)", "CAL120\n(1,070/1,188)", "CAL51\n(1,420/1,468)"]
    keys = ["bt549", "cal120", "cal51"]
    up_pct = [metrics[f"prc2_de_up_pct_{k}"] * 100.0 for k in keys]
    x2 = np.arange(3)
    b2 = ax2.bar(x2, up_pct, color=["#0f766e", "#0d9488", "#2563eb"], edgecolor="#1e293b", linewidth=0.6, width=0.50)
    for bar, h in zip(b2, ["", "...", "///"]):
        if h:
            bar.set_hatch(h)
    for r, v in zip(b2, up_pct):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v - 4.0,
            f"{v:.1f}%",
            ha="center",
            va="top",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92),
        )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(lines, fontsize=8.8)
    ax2.set_ylim(0, 100)
    ax2.set_yticks([0, 20, 40, 60, 80, 100])
    ax2.set_ylabel("% Up (adj. p<0.05, |logFC|>1.5)")
    ax2.set_title("B. Selected DE Genes Upregulated", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Subtype Vulnerability Screens: 0 Hits Pass BH-FDR < 0.05 (CRISPR Below 50-Shuffle Mean)",
        "caption": "Across 14 DepMap CRISPR lines, 2,245 nominal p<0.05 hits (within-subtype tests, union across 4 subtypes) fall below the 50-shuffle mean (3,235.7; only CRISPR was shuffled) with 0 hits at BH-FDR < 0.10. Across 32 RNAi lines (3,346 nominal; 3 at 10% FDR) and 9 PDTX models, combined BH-FDR < 0.05 hits equal 0 (explicitly summing CRISPR, RNAi, and PDTX). Zero 5% discoveries show lack of FDR-controlled support rather than proving noise dominance.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_cptac_and_prc2.png",
        "title": "Figure 2 · CPTAC Leukocyte-Proxy Attenuation vs. Cell-Line PRC2i Gene Upregulation",
        "caption": "Left: In 27 bulk CPTAC tumors, adding a 9-gene leukocyte proxy attenuates binary-M HLA-A (−0.6597 to −0.2181, p=0.5096) and TAP1 (−1.2381 to −0.6707, p=0.0765); attenuation and lost significance do not prove confounding. Right: Among cell-line DE genes selected at adj. p<0.05 and |logFC|>1.5, upregulated shares are BT549 1,434/1,528 (93.9%), CAL120 1,070/1,188 (90.1%), and CAL51 1,420/1,468 (96.7%); separately, 9/9 nominal HLA-B drug-by-line contrasts increase (mean log2FC +3.5703), though expression alone does not prove restored immunity.",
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
