#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_09 (Freeman et al., Cell Reports Medicine 2022)."""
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
        "MAP4K1 + TBX3 (In-Sample Refit)\nFigure4.Rmd refits on n=180 (p=0.012)",
        "Single-Gene MAP4K1 Alone\nNo TBX3 needed (DeLong p=0.489)",
        "MAP4K1 + TBX3 (Locked Weights)\n2-sided p=0.076; 1-sided p_adj=0.115",
        "Single-Gene TBX3 Alone\nNo response signal (p=0.839)",
    ]
    vals = [
        metrics["rna_sec_mt_refit_auc"],
        metrics["rna_sec_map4k1_only_resp_auc"],
        metrics["rna_sec_mt_locked_auc"],
        metrics["rna_sec_tbx3_only_resp_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#0f766e", "#d97706", "#b91c1c"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.008, yi, f"AUC {v:.3f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.3)
    ax.set_xlim(0.45, 0.70)
    ax.set_xlabel("Secondary Validation Cohort CPB Response AUROC (n=180; 0.50 = Chance)")
    return fig


def plot_layer2_dna_and_survival(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    d_labels = ["TMB+TCB\nPrimary (n=187)", "TMB+TCB\nNonzero TCR", "TMB+TCB\nDepth+Coh Adj", "TCGA Stg 3–4\n(n=191)", "TMB Alone\n(n=189)"]
    d_vals = [
        metrics["dna_tmb_tcb_n187_hr"],
        metrics["dna_nonzero_tcr_hr"],
        metrics["dna_tmb_tcb_depth_cohort_hr"],
        metrics["tcga_stg34_tmb_tcb_hr"],
        metrics["dna_tmb_n189_hr"],
    ]
    y1 = np.arange(len(d_labels))[::-1]
    ax1.barh(y1, d_vals, color=["#0f766e", "#0d9488", "#2563eb", "#0284c7", "#64748b"], height=0.56)
    ax1.axvline(1.0, color="#334155", linestyle="--", linewidth=0.9)
    for y, v in zip(y1, d_vals):
        ax1.text(v + 0.04, y, f"HR {v:.2f}", va="center", fontsize=8.1, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(d_labels, fontsize=8.0)
    ax1.set_xlim(0.8, 2.75)
    ax1.set_xlabel("Overall Survival Hazard Ratio (Holds)")
    ax1.set_title("A. DNA TMB+TCB Signal Holds Cleanly", fontweight="bold", pad=8)

    s_labels = ["MAP4K1+TBX3\nOS (Refit C)", "MAP4K1+TBX3\nOS (Locked C)", "MAP4K1+TBX3\nResp (Refit)", "MAP4K1+TBX3\nResp (Locked)"]
    s_vals = [
        metrics["rna_sec_mt_refit_c"],
        metrics["rna_sec_mt_locked_c"],
        metrics["rna_sec_mt_refit_auc"],
        metrics["rna_sec_mt_locked_auc"],
    ]
    x2 = np.arange(len(s_labels))
    b2 = ax2.bar(x2, s_vals, color=["#64748b", "#0f766e", "#64748b", "#b91c1c"], width=0.52)
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=0.9)
    for r, v in zip(b2, s_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.008, f"{v:.3f}", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(s_labels, fontsize=7.8)
    ax2.set_ylim(0.45, 0.70)
    ax2.set_ylabel("Secondary Cohort C-Index / AUROC")
    ax2.set_title("B. OS Holds Locked; Response Drops", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Locked Validation Response Drops Below Single-Gene MAP4K1",
        "caption": "Replacing Figure4.Rmd's in-sample refitting on n=180 with locked discovery weights drops MAP4K1+TBX3 response AUC from 0.609 to 0.577 (2-sided p=0.076; 1-sided Bonferroni p_adj=0.115), trailing single-gene MAP4K1 (0.605).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_dna_and_survival.png",
        "title": "Figure 2 · DNA TMB+TCB Replication & Secondary Cohort OS vs. Response Lock-In",
        "caption": "Left: DNA TMBhigh+TCBhigh survival holds across primary (HR 2.28), depth/cohort-adjusted (HR 2.21), and TCGA stage III–IV (HR 1.76). Right: Locked MAP4K1+TBX3 preserves OS (C=0.623) while response drops to 0.577.",
        "func": "plot_layer2_dna_and_survival",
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
