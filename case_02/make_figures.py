#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_02 (Drexler et al., Nature Medicine 2024)."""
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
        "Binary High vs. Low Neural\nAge + Sex Adjusted (p=0.012)",
        "Binary High vs. Low Neural\nFull Meth-Subclass Adj. (p=0.090)",
        "Binary High vs. Low Neural\nUnadjusted Deceased (p=0.078)",
        "Continuous Neural Score\nPer 10%, Adjusted (p=0.998)",
    ]
    vals = [
        metrics["tcga_adj_age_sex_bin_hr"],
        metrics["tcga_adj_full_meth_bin_hr"],
        metrics["tcga_unadj_bin_hr"],
        metrics["tcga_cont10_adj_hr"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#d97706", "#d97706", "#b91c1c"], height=0.56)
    ax.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (HR = 1.0)")
    for yi, v in zip(y, vals):
        ax.text(v + 0.04, yi, f"HR {v:.2f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0.5, 2.25)
    ax.set_xlabel("TCGA-GBM Deceased-Only Proxy Hazard Ratio (N=84; 36 Alive Lack Follow-Up)")
    ax.legend(frameon=False, loc="lower right", fontsize=8.2)
    return fig


def plot_layer2_confounding_and_deconv(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    d_labels = ["Moss Pan-Tissue\nAtlas", "Brain / GBM-Aware\nReference"]
    d_vals = [metrics["nnls_moss_neuron"] * 100.0, metrics["nnls_withGBM_neuron"] * 100.0]
    x1 = np.arange(2)
    b1 = ax1.bar(x1, d_vals, color=["#64748b", "#b91c1c"], width=0.48)
    for r, v in zip(b1, d_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.8, f"{v:.1f}%", ha="center", va="bottom",
                 fontsize=8.6, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(d_labels, fontsize=8.5)
    ax1.set_ylim(0, 35)
    ax1.set_ylabel("Estimated Neuron Fraction (%)")
    ax1.set_title("A. 4.9× NNLS Reference Sensitivity", fontweight="bold", pad=8)

    p_labels = ["PIK3CA Mut.\n(TCGA BH q)", "TP53 Mut.\n(TCGA BH q)", "WGCNA MEblue\n(n=28 BH q)", "WGCNA MEbrown\n(n=28 BH q)"]
    p_vals = [
        metrics["tcga_pik3ca_q"],
        metrics["tcga_tp53_q"],
        metrics["wgcna_meblue_q"],
        metrics["wgcna_mebrown_q"],
    ]
    y2 = np.arange(len(p_labels))[::-1]
    ax2.barh(y2, p_vals, color=["#b91c1c", "#b91c1c", "#d97706", "#0f766e"], height=0.56)
    ax2.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="FDR = 0.05")
    for y, v in zip(y2, p_vals):
        ax2.text(v + 0.025, y, f"q = {v:.3f}", va="center", fontsize=8.3, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p_labels, fontsize=8.2)
    ax2.set_xlim(0, 1.05)
    ax2.set_xlabel("Benjamini–Hochberg FDR q-Value")
    ax2.set_title("B. Mutation & Proteomics Multiplicity", fontweight="bold", pad=8)
    ax2.legend(frameon=False, loc="lower right", fontsize=8.0)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: TCGA Survival Depends on Binary Dichotomization",
        "caption": "In the staged TCGA-GBM deceased-only proxy (N=84), binary age/sex-adjusted HR=1.80 (p=0.012) attenuates under full methylation adjustment (p=0.090) and vanishes entirely as a continuous score (HR=1.000, p=0.998).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_confounding_and_deconv.png",
        "title": "Figure 2 · 4.9× NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity",
        "caption": "Left: Single-sample GBM neuron deconvolution drops 4.9× (28.7% → 5.8%) under a GBM-aware reference. Right: 0/11 TCGA mutations pass FDR and WGCNA MEblue fails FDR (q=0.279) amid RTKI/II confounding (OR=42.0).",
        "func": "plot_layer2_confounding_and_deconv",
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
