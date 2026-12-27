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
        "Placebo Arm Panel Median\n(All 2,535 non-NA genes)",
        "Durvalumab Proliferation Genes\n(Weaker than panel median!)",
        "Durvalumab Arm Panel Median\n(76.2% of all genes HR < 1)",
        "Highlighted CD274 (PD-L1)\n(Rank #19/2,543; BH q≥0.475)",
    ]
    vals = [
        metrics["g9_med_hr_plac"],
        metrics["g9_prolif_med_hr_durva"],
        metrics["g9_med_hr_durva"],
        metrics["cd274_hr_durva"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#64748b", "#d97706", "#2563eb", "#0f766e"], height=0.56)
    ax.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Null (HR = 1.0)")
    for yi, v in zip(y, vals):
        ax.text(v + 0.03, yi, f"HR {v:.2f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0, 1.35)
    ax.set_xlabel("GeparNuevo Distant Disease-Free Survival (DDFS) Hazard Ratio")
    ax.legend(frameon=False, loc="lower right", fontsize=8.2)
    return fig


def plot_layer2_fdr_and_cohorts(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    f_labels = ["Durva DDFS\nNominal p<0.05", "Durva DDFS\nBH q<0.25", "Arm×Gene Int.\nNominal p<0.05", "Arm×Gene Int.\nBH q<0.25"]
    f_vals = [
        metrics["g9_ddfs_durva_n"],
        metrics["g9_ddfs_durva_q25_n"],
        metrics["g9_ddfs_int_p05_n"],
        metrics["g9_ddfs_int_q25_n"],
    ]
    x1 = np.arange(len(f_labels))
    b1 = ax1.bar(x1, f_vals, color=["#64748b", "#b91c1c", "#d97706", "#b91c1c"], width=0.52)
    for r, v in zip(b1, f_vals):
        ax1.text(r.get_x() + r.get_width() / 2, v + 4, f"{v}", ha="center", va="bottom", fontsize=8.4, fontweight="bold")
    ax1.set_xticks(x1)
    ax1.set_xticklabels(f_labels, fontsize=7.9)
    ax1.set_ylim(0, 215)
    ax1.set_ylabel("Significant Genes (of 2,543)")
    ax1.set_title("A. Zero Genes Pass DDFS BH-FDR", fontweight="bold", pad=8)

    s_labels = ["SCAN-B Immune\n(Non-IO OS HR)", "SCAN-B Prolif.\n(Non-IO OS HR)", "SCAN-B Stromal\n(Non-IO OS HR)", "Pooled IO Stromal\n(Univ. pCR OR)"]
    s_vals = [
        metrics["scanb_imm_hr"],
        metrics["scanb_pro_hr"],
        metrics["scanb_str_hr"],
        metrics["pool_univ_io_str_or"],
    ]
    y2 = np.arange(len(s_labels))[::-1]
    ax2.barh(y2, s_vals, color=["#0f766e", "#94a3b8", "#94a3b8", "#d97706"], height=0.56)
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0)
    for y, v in zip(y2, s_vals):
        if 0.88 <= v < 1.0:
            ax2.text(v - 0.02, y, f"{v:.3f}", va="center", ha="right", fontsize=8.2, fontweight="bold", color="white")
        else:
            ax2.text(v + 0.025, y, f"{v:.3f}", va="center", fontsize=8.2, fontweight="bold",
                     bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax2.set_yticks(y2)
    ax2.set_yticklabels(s_labels, fontsize=8.1)
    ax2.set_xlim(0.4, 1.22)
    ax2.set_xlabel("Hazard Ratio / Odds Ratio (1.0 = Null)")
    ax2.set_title("B. External Cohort & Stromal Checks", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect",
        "caption": "76.2% of all GeparNuevo genes (1,932/2,535) have DDFS HR < 1 in the durvalumab arm (panel median 0.71 vs 1.13 placebo); proliferation genes (median 0.80) actually sit above the panel median.",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_fdr_and_cohorts.png",
        "title": "Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification",
        "caption": "Left: 0/2,543 genes pass BH-FDR q<0.25 for durvalumab DDFS (min q=0.475) and 0/2,523 pass arm-by-gene interaction (min q=0.297). Right: Non-IO SCAN-B confirms immune OS (HR=0.698, p=3.8e-4) while proliferation/stromal are null and pooled univariate stromal pCR is NS (p=0.342).",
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
