#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_06 (Denkert et al., Cell Reports Medicine 2024)."""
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
        f"Placebo Arm Panel Median\n({metrics['g9_plac_hr_valid_n']:,} valid placebo genes)",
        "Durvalumab Proliferation Genes\n(Weaker than panel median!)",
        f"Durvalumab Arm Panel Median\n({metrics['g9_durva_hr_lt1_n']:,}/{metrics['g9_durva_hr_valid_n']:,} valid genes < 1)",
        "Highlighted CD274 (PD-L1)\n(Rank #19/2,543; BH q≥0.475)",
    ]
    vals = [
        metrics["g9_med_hr_plac"],
        metrics["g9_prolif_med_hr_durva"],
        metrics["g9_med_hr_durva"],
        metrics["cd274_hr_durva"],
    ]
    y = np.arange(len(labels))[::-1]
    bars0 = ax.barh(y, vals, color=["#64748b", "#d97706", "#2563eb", "#0f766e"], edgecolor="#1e293b", linewidth=0.6, height=0.56)
    for bar, h in zip(bars0, ["...", "///", "", ""]):
        if h:
            bar.set_hatch(h)
    ax.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (HR = 1.0)")
    for yi, v in zip(y, vals):
        ax.text(v + 0.03, yi, f"HR {v:.2f}", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_xlim(0, 1.38)
    ax.set_xlabel("GeparNuevo Distant Disease-Free Survival (DDFS) Hazard Ratio")
    ax.legend(frameon=False, loc="lower right", fontsize=9.2)
    return fig


def plot_layer2_fdr_and_cohorts(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    f_labels = [
        "Durva\np<0.05\n(2,543)",
        "Durva\nq<0.25\n(2,543)",
        "Arm×Gene\np<0.05\n(2,523)",
        "Arm×Gene\nq<0.25\n(2,523)",
    ]
    f_vals = [
        metrics["g9_ddfs_durva_n"],
        metrics["g9_ddfs_durva_q25_n"],
        metrics["g9_ddfs_int_p05_n"],
        metrics["g9_ddfs_int_q25_n"],
    ]
    x1 = np.arange(len(f_labels))
    b1 = ax1.bar(x1, f_vals, color=["#64748b", "#b91c1c", "#d97706", "#b91c1c"], edgecolor="#1e293b", linewidth=0.6, width=0.52)
    for bar, h in zip(b1, ["...", "xxx", "///", "xxx"]):
        bar.set_hatch(h)
    for r, v in zip(b1, f_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 4, f"{v}", ha="center", va="bottom", fontsize=9.2, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(f_labels, fontsize=9.0)
    ax1.set_ylim(0, 218)
    ax1.set_ylabel("Significant Genes")
    ax1.set_title("A. Zero Genes Pass DDFS BH-FDR", fontweight="bold", pad=8)

    s_labels = [
        "SCAN-B Immune\n(Non-IO OS HR)",
        "SCAN-B Prolif.\n(Non-IO OS HR)",
        "SCAN-B Stromal\n(Non-IO OS HR)",
        "Cohort×Stromal\n(Univ. Inter. OR)",
    ]
    s_vals = [
        metrics["scanb_imm_hr"],
        metrics["scanb_pro_hr"],
        metrics["scanb_str_hr"],
        metrics["pool_univ_io_str_or"],
    ]
    s_colors = ["#0f766e", "#64748b", "#64748b", "#d97706"]
    y2 = np.arange(len(s_labels))[::-1]
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (1.0)")
    ax2.hlines(y2, 1.0, s_vals, color="#cbd5e1", linewidth=2.0, zorder=2)
    for y, v, col, mk in zip(y2, s_vals, s_colors, ["o", "s", "D", "^"]):
        ax2.scatter([v], [y], color=col, marker=mk, s=72, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        if v < 0.85:
            ax2.text(v - 0.03, y, f"{v:.3f}", va="center", ha="right", fontsize=9.2, fontweight="bold",
                     bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
        else:
            ax2.text(v + 0.03, y, f"{v:.3f}", va="center", ha="left", fontsize=9.2, fontweight="bold",
                     bbox=dict(facecolor="white", edgecolor="none", pad=0.8))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(s_labels, fontsize=9.2)
    ax2.set_ylim(-0.6, 3.6)
    ax2.set_xlim(0.42, 1.28)
    ax2.set_xlabel("HR / Interaction OR (Axis: 0.42–1.28)")
    ax2.set_title("B. External Cohort & Interaction Checks", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect",
        "caption": "76.2% of valid durvalumab genes (1,932/2,535) have DDFS HR < 1.0 (panel median 0.71 vs. 1.13 across 2,537 valid placebo genes); proliferation genes (median 0.80) sit above the durvalumab panel median.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_fdr_and_cohorts.png",
        "title": "Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification",
        "caption": "Left: Durvalumab DDFS yields 181 nominal hits and 0/2,543 BH-FDR discoveries (q < 0.25, min q = 0.4745); approximate arm-by-gene interactions yield 180 nominal hits and 0/2,523 discoveries (min q = 0.2972). Right: Non-IO SCAN-B (91 events/326 patients) confirms immune OS (HR = 0.698, p = 3.8e-4) while proliferation and stromal scores are null; pooled univariate cohort-by-stromal interaction OR = 0.745 (p = 0.342) reflects cross-cohort differences rather than a common stromal OR or randomized treatment modification (multivariable interaction OR = 0.377, p = 0.0074).",
        "func": "plot_layer2_fdr_and_cohorts",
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
