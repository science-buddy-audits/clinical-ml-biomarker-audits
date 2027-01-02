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
    fig, ax = plt.subplots(figsize=(7.0, 3.6), constrained_layout=True)
    labels = [
        "Binary High vs. Low Neural\nAge + Sex Adj. (N=84, p=0.012)",
        "Binary High vs. Low Neural\nFull Meth+Year Adj. (N=76, p=0.090)",
        "Binary High vs. Low Neural\nUnadjusted Deceased (N=84, p=0.078)",
        "Continuous Neural Score\nPer +0.10, Adj. (N=84, p=0.998)",
    ]
    vals = [
        metrics["tcga_adj_age_sex_bin_hr"],
        metrics["tcga_adj_full_meth_bin_hr"],
        metrics["tcga_unadj_bin_hr"],
        metrics["tcga_cont10_adj_hr"],
    ]
    colors = ["#0f766e", "#d97706", "#d97706", "#b91c1c"]
    y = np.arange(len(labels))[::-1]
    ax.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (HR = 1.0)")
    ax.hlines(y, 1.0, vals, color="#cbd5e1", linewidth=2.2, zorder=2)
    for yi, v, col, mk in zip(y, vals, colors, ["o", "s", "D", "X"]):
        ax.scatter([v], [yi], color=col, marker=mk, s=78, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax.text(v + 0.05, yi, f"HR {v:.2f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_ylim(-0.6, 3.6)
    ax.set_xlim(0.70, 2.30)
    ax.set_xlabel("TCGA-GBM Deceased-Only Proxy Hazard Ratio (Restricted axis: 0.70–2.30; N=84 or N=76)")
    ax.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower right", fontsize=9.2)
    return fig


def plot_layer2_confounding_and_deconv(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    d_labels = ["Moss Pan-Tissue\nAtlas", "Brain / GBM-Aware\nReference"]
    d_vals = [metrics["nnls_moss_neuron"] * 100.0, metrics["nnls_withGBM_neuron"] * 100.0]
    x1 = np.arange(2)
    b1 = ax1.bar(x1, d_vals, color=["#64748b", "#b91c1c"], edgecolor="#1e293b", linewidth=0.6, width=0.48)
    for bar, h in zip(b1, ["...", "///"]):
        bar.set_hatch(h)
    for r, v in zip(b1, d_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 0.8, f"{v:.1f}%", ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(d_labels, fontsize=9.2)
    ax1.set_ylim(0, 36)
    ax1.set_ylabel("Estimated Neuron Fraction (%)")
    ax1.set_title("A. Single-Profile NNLS Sensitivity", fontweight="bold", pad=8)

    p_labels = ["PIK3CA Mut.\n(TCGA BH q)", "TP53 Mut.\n(TCGA BH q)", "WGCNA MEblue\n(n=27 BH q)", "WGCNA MEbrown\n(n=27 BH q)"]
    p_vals = [
        metrics["tcga_pik3ca_q"],
        metrics["tcga_tp53_q"],
        metrics["wgcna_meblue_q"],
        metrics["wgcna_mebrown_q"],
    ]
    y2 = np.arange(len(p_labels))[::-1]
    b2 = ax2.barh(y2, p_vals, color=["#b91c1c", "#b91c1c", "#d97706", "#0f766e"], edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(b2, ["///", "///", "...", ""]):
        if h:
            bar.set_hatch(h)
    ax2.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="FDR = 0.05")
    for y, v in zip(y2, p_vals):
        if v > 0.72:
            ax2.text(v - 0.03, y, f"q = {v:.3f}", va="center", ha="right", fontsize=9.2, fontweight="bold",
                     color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=1.2, alpha=0.92))
        else:
            ax2.text(v + 0.025, y, f"q = {v:.3f}", va="center", ha="left", fontsize=9.2, fontweight="bold",
                     color="#0f172a", bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(p_labels, fontsize=9.2)
    ax2.set_xlim(0.0, 1.00)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax2.set_xlabel("Benjamini–Hochberg FDR q-Value")
    ax2.set_title("B. Mutation & Proteomics Multiplicity", fontweight="bold", pad=8)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower right", fontsize=9.2)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Staged TCGA Survival Estimates by Model and Sample Size",
        "caption": "In the staged TCGA-GBM deceased-only proxy (84 observed deaths of 121 rows; 36 living lack follow-up and 1 lacks vital status/duration), binary age/sex-adjusted HR=1.8009 (N=84, p=0.0119) attenuates under full methylation+year adjustment as the sample drops to N=76 (HR=1.5334, p=0.0902), and the continuous linear score yields HR=1.0004 per +0.10 unit (N=84, approx. 95% CI 0.70–1.43, p=0.9982; no clear linear evidence, without ruling out an association).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_confounding_and_deconv.png",
        "title": "Figure 2 · Single-Profile NNLS Reference Sensitivity & Mutation/Proteomics Multiplicity",
        "caption": "Left: On 1 example GBM profile, neuron deconvolution drops 4.9× (28.66% → 5.84%) under a GBM-aware reference (single-profile sensitivity check). Right: 0/11 adjusted TCGA mutation tests detect differences, and across 19 WGCNA modules (n=27 saved tables; 28 metadata rows, 22 RTKI/II overlap OR=42.0), MEblue fails BH-FDR (q=0.27948) while MEbrown passes (q=0.04574).",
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
