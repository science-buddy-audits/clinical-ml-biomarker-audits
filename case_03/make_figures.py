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
        "DELFI Cancer Detection\nGC-corrected 5×5 CV (n=423)",
        "MBC External Validation (No-Bujak)\nBalanced ER+/ER− cohort (n=22)",
        "MBC Discovery ER Subtyping\nIn-fold scaled 10×5 CV (n=139)",
        "LUCAS Cancer Detection\nValidation refit (n=431; 46 cases)",
    ]
    vals = [
        metrics["c4_delfi_gc_cv_auc"],
        metrics["c3_val_nobuj_auc_n22"],
        metrics["c2_clean_cv_auc"],
        metrics["c4_lucas_val_auc"],
    ]
    colors = ["#0f766e", "#0d9488", "#2563eb", "#0284c7"]
    y = np.arange(len(labels))[::-1]
    ax.axvline(0.5, color="#334155", linestyle=":", linewidth=1.0, label="Chance (0.50)")
    ax.hlines(y, 0.50, vals, color="#cbd5e1", linewidth=2.2, zorder=2)
    for yi, v, col, mk in zip(y, vals, colors, ["o", "s", "D", "^"]):
        ax.scatter([v], [yi], color=col, marker=mk, s=78, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax.text(v - 0.025, yi, f"AUROC {v:.3f}", ha="right", va="center", fontweight="bold", fontsize=9.2, color="#0f172a",
                bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=9.2)
    ax.set_ylim(-0.6, 3.6)
    ax.set_xlim(0.45, 1.00)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Ranking Score / AUROC (Restricted axis: 0.45–1.00; 0.50 = Chance)")
    return fig


def plot_layer2_stress_tests(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.5, 3.9), constrained_layout=True)

    s_labels = ["Global Scaling\nCV (Author)", "In-Fold Scaled\nCV (10×5)", "Patient-Grouped\nBootstrap (40×)", "Uncorrected\n(No GC Fix)"]
    s_vals = [
        metrics["c2_global_cv_auc"],
        metrics["c2_clean_cv_auc"],
        metrics["c2_boot_grp_auc"],
        metrics["c2_uncorr_cv_auc"],
    ]
    s_colors = ["#64748b", "#0f766e", "#0d9488", "#d97706"]
    y1 = np.arange(len(s_labels))[::-1]
    ax1.hlines(y1, 0.80, s_vals, color="#cbd5e1", linewidth=2.0, zorder=2)
    for y, v, col, mk in zip(y1, s_vals, s_colors, ["s", "o", "D", "^"]):
        ax1.scatter([v], [y], color=col, marker=mk, s=72, edgecolor="#0f172a", linewidth=0.6, zorder=3)
        ax1.text(v + 0.006, y, f"{v:.4f}", va="center", fontsize=9.2, fontweight="bold",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0))
    ax1.set_yticks(y1)
    ax1.set_yticklabels(s_labels, fontsize=9.2)
    ax1.set_ylim(-0.6, 3.6)
    ax1.set_xlim(0.80, 0.985)
    ax1.set_xlabel("MBC ER Subtyping AUROC\n(Restricted axis: 0.80–0.985)")
    ax1.set_title("A. Scaling & Bootstrap Sensitivity", fontweight="bold", pad=8)

    c_labels = ["DELFI\nGC\n(n=423)", "DELFI\nUncorr.\n(n=423)", "LUCAS\nVal.\n(n=431)", "DELFI→\nLUCAS\n(n=287)"]
    c_vals = [
        metrics["c4_delfi_gc_cv_auc"],
        metrics["c4_delfi_uncorr_cv_auc"],
        metrics["c4_lucas_val_auc"],
        metrics["c4_delfi_to_lucas_auc"],
    ]
    x2 = np.arange(len(c_labels))
    bars = ax2.bar(x2, c_vals, color=["#0f766e", "#94a3b8", "#2563eb", "#d97706"], edgecolor="#1e293b", linewidth=0.6, width=0.52)
    for bar, h in zip(bars, ["", "...", "", "///"]):
        if h:
            bar.set_hatch(h)
    ax2.axhline(0.5, color="#334155", linestyle=":", linewidth=0.9, label="Chance (0.50)")
    for r, v in zip(bars, c_vals):
        ax2.text(r.get_x() + r.get_width() / 2, v - 0.08, f"{v:.3f}", ha="center", va="center",
                 fontsize=9.2, fontweight="bold", color="#0f172a",
                 bbox=dict(facecolor="white", edgecolor="none", pad=1.0, alpha=0.92))
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=8.8)
    ax2.set_ylim(0.0, 1.00)
    ax2.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
    ax2.set_ylabel("Cancer Detection AUROC (0–1)")
    ax2.set_title("B. GC Gain & Cross-Cohort Shift", fontweight="bold", pad=8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Plain-English Summary: Griffin Subtyping & Detection Hold Under Stress Tests",
        "caption": "Core Griffin ranking scores (0–1 scale; 0.50 = chance) replicate across in-fold scaled MBC discovery CV (0.901, n=139), balanced external validation without Bujak (0.917, n=22), DELFI GC-corrected 5×5 CV (0.941, n=423), and LUCAS validation refit (0.856, n=431 with 46 cases; saved S8 predictions = 0.8558).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_stress_tests.png",
        "title": "Figure 2 · Scaling & Bootstrap Sensitivity, GC Correction Gain & Cross-Cohort Shift",
        "caption": "Left: Moving feature scaling inside folds shifts MBC discovery CV by −0.0003 (0.9016 → 0.9013), and replacing duplicate-row inner CV with GroupKFold(5) across 40 patient bootstraps shifts mean OOB AUROC by −0.0015 (0.8849 → 0.8834). Right: GC correction boosts DELFI 5×5 CV by +0.100 (0.841 → 0.941, n=423), LUCAS→Validation refit reaches 0.856 (n=431, 46 cases), and DELFI→LUCAS transfer scores 0.693 (n=287).",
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
