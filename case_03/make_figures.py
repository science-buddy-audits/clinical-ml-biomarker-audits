#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_03 (Doebley et al., Nature Communications 2022)."""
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
        "DELFI Cancer Detection\nGC-corrected CV (1–2× ULP-WGS)",
        "MBC External Validation (No-Bujak)\nBalanced ER+/ER− cohort (n=22)",
        "MBC Discovery ER Subtyping\nLeak-free in-fold CV (n=139)",
        "LUCAS Cancer Detection\nIndependent validation cohort",
    ]
    vals = [
        metrics["c4_delfi_gc_cv_auc"],
        metrics["c3_val_nobuj_auc_n22"],
        metrics["c2_clean_cv_auc"],
        metrics["c4_lucas_val_auc"],
    ]
    y = np.arange(len(labels))[::-1]
    ax.barh(y, vals, color=["#0f766e", "#0d9488", "#2563eb", "#0284c7"], height=0.56)
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0)
    for yi, v in zip(y, vals):
        ax.text(v + 0.012, yi, f"AUROC {v:.3f}", va="center", fontweight="bold", fontsize=8.8, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.4)
    ax.set_xlim(0.45, 1.07)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Classification AUROC (0.50 = Coin Flip, 1.00 = Perfect)")
    return fig


def plot_layer2_stress_tests(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.4, 3.8), constrained_layout=True)

    s_labels = ["Global Scaling\nCV (Author)", "Clean In-Fold\nCV (Leak-Free)", "Patient-Grouped\nBootstrap", "Uncorrected\n(No GC Fix)"]
    s_vals = [
        metrics["c2_global_cv_auc"],
        metrics["c2_clean_cv_auc"],
        metrics["c2_boot_grp_auc"],
        metrics["c2_uncorr_cv_auc"],
    ]
    y1 = np.arange(len(s_labels))[::-1]
    ax1.barh(y1, s_vals, color=["#64748b", "#0f766e", "#0d9488", "#d97706"], height=0.56)
    for y, v in zip(y1, s_vals):
        ax1.text(v + 0.005, y, f"{v:.4f}", va="center", fontsize=8.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=8.2)
    ax1.set_xlim(0.80, 0.96)
    ax1.set_xlabel("MBC Discovery ER Subtyping AUROC")
    ax1.set_title("A. Leak-Free & Bootstrap Stress Tests", fontweight="bold", pad=8)

    c_labels = ["DELFI GC\n(Within)", "DELFI Uncorr.\n(No GC Fix)", "LUCAS Val.\n(Within)", "DELFI→LUCAS\n(Cross-Batch)"]
    c_vals = [
        metrics["c4_delfi_gc_cv_auc"],
        metrics["c4_delfi_uncorr_cv_auc"],
        metrics["c4_lucas_val_auc"],
        metrics["c4_delfi_to_lucas_auc"],
    ]
    x2 = np.arange(len(c_labels))
    bars = ax2.bar(x2, c_vals, color=["#0f766e", "#94a3b8", "#2563eb", "#d97706"], width=0.52)
    for r, v in zip(bars, c_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom",
                 fontsize=8.2, fontweight="bold")
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=8.0)
    ax2.set_ylim(0.50, 1.06)
    ax2.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax2.set_ylabel("Cancer Detection AUROC")
    ax2.set_title("B. GC Gain & Cross-Cohort Shift", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests",
        "caption": "Core Griffin claims replicate across leak-free MBC ER subtyping (0.901), balanced external validation without Bujak (0.917), DELFI GC-corrected detection (0.941), and LUCAS validation (0.856).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_stress_tests.png",
        "title": "Figure 2 · In-Fold Leakage Stability, GC Correction Gain & Cross-Cohort Batch Shift",
        "caption": "Left: Fixing global scaling and inner-CV bootstrap duplication changes MBC discovery AUC by <0.001 (0.9013). Right: GC correction boosts DELFI detection by +0.100 (0.841 → 0.941), while DELFI→LUCAS cross-cohort transfer drops to 0.693.",
        "func": "plot_layer2_stress_tests",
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
