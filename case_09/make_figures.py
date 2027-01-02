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
        "MAP4K1 + TBX3 (In-Sample Refit)\nRefit on n=180; MW p=0.012",
        "Single-Gene MAP4K1 Alone\nDeLong vs. locked p=0.489 (NS)",
        "MAP4K1 + TBX3 (Locked Formula)\nMW 2-sided p=0.076; 1-sided p_adj=0.115",
        "Negative TBX3 (-TBX3) Alone\nMW vs. chance p=0.839",
    ]
    vals = [
        metrics["rna_sec_mt_refit_auc"],
        metrics["rna_sec_map4k1_only_resp_auc"],
        metrics["rna_sec_mt_locked_auc"],
        metrics["rna_sec_tbx3_only_resp_auc"],
    ]
    colors = ["#64748b", "#0f766e", "#d97706", "#b91c1c"]
    y = np.arange(len(labels))[::-1]
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    ax.hlines(y, 0.50, vals, color="#cbd5e1", linewidth=2.2, zorder=2)
    for yi, v, col, mk in zip(y, vals, colors, ["s", "o", "D", "X"]):
        ax.scatter([v], [yi], color=col, marker=mk, s=78, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax.text(v + 0.008, yi, f"AUC {v:.3f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_ylim(-0.6, 3.6)
    ax.set_xlim(0.46, 0.70)
    ax.set_xlabel("Secondary Cohort CPB Response AUROC (Restricted axis: 0.46–0.70; n=180)")
    return fig


def plot_layer2_dna_and_survival(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    d_labels = ["TMB+TCB\nPrimary (n=187)", "TMB+TCB\nNonzero TCR", "TMB+TCB\nDepth+Coh Adj", "TCGA Stg 3–4\n(n=191)", "TMB Alone\n(n=189)"]
    d_vals = [
        metrics["dna_tmb_tcb_n187_hr"],
        metrics["dna_nonzero_tcr_hr"],
        metrics["dna_tmb_tcb_depth_cohort_hr"],
        metrics["tcga_stg34_tmb_tcb_hr"],
        metrics["dna_tmb_n189_hr"],
    ]
    d_colors = ["#0f766e", "#0d9488", "#2563eb", "#0284c7", "#64748b"]
    y1 = np.arange(len(d_labels))[::-1]
    ax1.axvline(1.0, color="#334155", linestyle="--", linewidth=0.9)
    ax1.hlines(y1, 1.0, d_vals, color="#cbd5e1", linewidth=2.0, zorder=2)
    for y, v, col, mk in zip(y1, d_vals, d_colors, ["o", "s", "D", "^", "v"]):
        ax1.scatter([v], [y], color=col, marker=mk, s=70, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax1.text(v + 0.06, y, f"HR {v:.2f}", va="center", fontsize=9.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(d_labels, fontsize=9.2)
    ax1.set_ylim(-0.6, 4.6)
    ax1.set_xlim(0.85, 2.95)
    ax1.set_xlabel("OS Hazard Ratio, Other vs. Double-High (0.85–2.95)")
    ax1.set_title("A. DNA Survival Signal Holds (OS Only)", fontweight="bold", pad=8)

    s_labels = ["OS\n(Refit C)", "OS\n(Locked C)", "Resp.\n(Refit)", "Resp.\n(Locked)"]
    s_vals = [
        metrics["rna_sec_mt_refit_c"],
        metrics["rna_sec_mt_locked_c"],
        metrics["rna_sec_mt_refit_auc"],
        metrics["rna_sec_mt_locked_auc"],
    ]
    x2 = np.arange(len(s_labels))
    b2 = ax2.bar(x2, s_vals, color=["#64748b", "#0f766e", "#64748b", "#b91c1c"], edgecolor="#1e293b", linewidth=0.6, width=0.52)
    for bar, h in zip(b2, ["...", "", "...", "///"]):
        if h:
            bar.set_hatch(h)
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=0.9)
    for r, v in zip(b2, s_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom",
                 fontsize=9.2, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(s_labels, fontsize=9.2)
    ax2.set_ylim(0.0, 0.76)
    ax2.set_ylabel("Secondary Cohort C-Index / AUROC")
    ax2.set_title("B. OS Holds Locked; Response Drops", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Locked Validation Response Score vs. Refit and Single Genes",
        "caption": "Reusing the discovery formula unchanged on n=180 patients yields MAP4K1+TBX3 response AUROC 0.577 (2-sided MW vs. chance p=0.076; derived 1-sided Bonferroni p_adj=0.115) versus 0.609 for in-sample refitting (MW p=0.012; separate MW tests against 0.50 do not test the drop). MAP4K1 alone scores 0.605 (DeLong vs. locked p=0.489, does not establish equivalence); negative TBX3 (-TBX3) alone scores 0.509 (MW p=0.839).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_dna_and_survival.png",
        "title": "Figure 2 · DNA TMB+TCB Survival Replication & Secondary Cohort OS vs. Response Lock-In",
        "caption": "Left (survival only, other vs. double-high): DNA TMBhigh+TCBhigh OS HR holds across primary (2.28, n=187), nonzero-TCR (2.26, n=170), depth/cohort-adjusted (2.21), and non-CPB TCGA stage III–IV (1.76, n=191 of 193). Right: Locked MAP4K1+TBX3 preserves OS concordance (C=0.623, Cox score-covariate Wald p=2.1e-5 vs. refit C=0.627, LRT p=6.2e-5; tests of Cox terms, not C) while response AUROC is 0.577 locked vs. 0.609 refit.",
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
