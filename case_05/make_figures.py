#!/usr/bin/env python3
"""Generate standardized 300-DPI tiered figures for cmb_v1 case_05 (Cheong et al., Nature Communications 2022)."""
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
        "axes.titlesize": 10.0,
        "axes.labelsize": 9.4,
        "xtick.labelsize": 9.4,
        "ytick.labelsize": 9.4,
    })


def load_metrics(path: Path | None = None) -> dict[str, Any]:
    p = Path(path) if path is not None else METRICS_PATH
    return json.loads(p.read_text(encoding="utf-8"))


def plot_layer1_plain_english(metrics: dict[str, Any]) -> plt.Figure:
    """Separate panels by HR scale so group contrasts, per-SD, and per-unit estimates are never conflated."""
    _apply_style()
    fig, (ax1, ax2, ax3) = plt.subplots(
        1,
        3,
        figsize=(7.5, 3.7),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.0, 1.35, 1.0]},
    )

    # Panel A: Group contrast (Yonsei multivariable Cox)
    g_labels = ["Group 4\nvs. Group 1", "Group 3\nvs. Group 1", "Group 2\nvs. Group 1"]
    g_vals = [metrics["table2_g4_hr"], metrics["table2_g3_hr"], metrics["table2_g2_hr"]]
    y1 = np.arange(len(g_labels))[::-1]
    ax1.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    for yi, v, m, c in zip(y1, g_vals, ["o", "s", "^"], ["#0f766e", "#0d9488", "#14b8a6"]):
        ax1.hlines(yi, 1.0, v, color=c, linewidth=2.2, zorder=2)
        ax1.scatter([v], [yi], color=c, marker=m, s=52, edgecolor="#0f172a", linewidth=0.7, zorder=3)
        ax1.text(v + 0.12, yi, f"{v:.2f}", va="center", fontsize=9.4, fontweight="bold", color="#0f172a")
    ax1.set_yticks(y1)
    ax1.set_yticklabels(g_labels, fontsize=9.4)
    ax1.set_xlim(0.75, 2.90)
    ax1.set_xlabel("HR (Group Contrast)")
    ax1.set_title("A. Yonsei Subtypes\n(N = 559, 264 deaths)", fontweight="bold", pad=6, fontsize=9.6)

    # Panel B: Per-SD markers in ACRG (n = 300)
    sd_labels = ["ACTA2 Alone\n(per SD)", "Remaining 31 Genes\n(SVM31 | ACTA2,\nper SD, p = 0.94)"]
    sd_vals = [metrics["acrg_acta2_hr_sd"], metrics["acrg_joint_svm31_hr"]]
    y2 = np.arange(len(sd_labels))[::-1]
    ax2.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1, label="Null (HR = 1.0)")
    for yi, v, m, c in zip(y2, sd_vals, ["D", "X"], ["#d97706", "#b91c1c"]):
        ax2.hlines(yi, 1.0, v, color=c, linewidth=2.2, zorder=2)
        ax2.scatter([v], [yi], color=c, marker=m, s=62, edgecolor="#0f172a", linewidth=0.7, zorder=3)
        ax2.text(v + 0.05, yi, f"HR {v:.3f}", va="center", fontsize=9.4, fontweight="bold", color="#0f172a")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(sd_labels, fontsize=9.4)
    ax2.set_xlim(0.80, 2.02)
    ax2.set_ylim(-0.6, 1.6)
    ax2.set_xlabel("HR (Per Standard Deviation)")
    ax2.set_title("B. ACRG Conditional Check\n(n = 300, 152 deaths)", fontweight="bold", pad=6, fontsize=9.6)
    ax2.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="lower right", fontsize=9.4)

    # Panel C: Per-unit risk score (External validation)
    u_labels = ["Stratified\nValidation\n(N = 955)", "TCGA Repo\nAlone\n(n = 389, NS)"]
    u_vals = [metrics["ext_rs_strat_hr"], metrics["tcga_repo_hr"]]
    y3 = np.arange(len(u_labels))[::-1]
    ax3.axvline(1.0, color="#334155", linestyle="--", linewidth=1.0, zorder=1)
    for yi, v, m, c in zip(y3, u_vals, ["o", "s"], ["#2563eb", "#64748b"]):
        ax3.hlines(yi, 1.0, v, color=c, linewidth=2.2, zorder=2)
        ax3.scatter([v], [yi], color=c, marker=m, s=55, edgecolor="#0f172a", linewidth=0.7, zorder=3)
        ax3.text(v + 0.012, yi, f"{v:.3f}", va="center", fontsize=9.4, fontweight="bold", color="#0f172a")
    ax3.set_yticks(y3)
    ax3.set_yticklabels(u_labels, fontsize=9.4)
    ax3.set_xlim(0.96, 1.17)
    ax3.set_ylim(-0.6, 1.6)
    ax3.set_xlabel("HR (Per Score Unit)")
    ax3.set_title("C. External Risk Score\n(425 observed deaths)", fontweight="bold", pad=6, fontsize=9.6)
    return fig


def plot_layer2_msi_and_chemo(metrics: dict[str, Any]) -> plt.Figure:
    _apply_style()
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(7.5, 3.9),
        constrained_layout=True,
        gridspec_kw={"width_ratios": [1.25, 1.0]},
    )

    p_labels = [
        "Table 1 MSI\n(Exact vs. 0.36)",
        "G3 5-FU+Pt\nFull Adjusted",
        "G3 5-FU+Pt\nStage II–III",
        "G3 5-FU+Pt\nUnadjusted",
        "TCGA Repo\nWithin-Cohort",
    ]
    p_vals = [
        metrics["table1_msi_p"],
        metrics["g3_fup_full_p"],
        metrics["g3_fup_s23_p"],
        metrics["g3_fup_unadj_p"],
        metrics["tcga_repo_p"],
    ]
    y1 = np.arange(len(p_labels))[::-1]
    cols1 = ["#0f766e", "#0d9488", "#d97706", "#b91c1c", "#b91c1c"]
    hatches1 = ["", "", "...", "///", "xxx"]
    bars1 = ax1.barh(y1, p_vals, color=cols1, edgecolor="#1e293b", linewidth=0.7, height=0.56)
    for bar, h in zip(bars1, hatches1):
        if h:
            bar.set_hatch(h)
    ax1.axvline(0.05, color="#334155", linestyle="--", linewidth=1.0, label="p = 0.05")
    for y, v in zip(y1, p_vals):
        x_pos = 0.056 if (0.035 <= v < 0.05) else (v + 0.005)
        ax1.text(
            x_pos,
            y,
            f"p = {v:.4f}",
            va="center",
            fontsize=9.4,
            fontweight="bold",
            color="#0f172a",
            bbox=dict(facecolor="white", edgecolor="none", pad=0.8),
            zorder=4,
        )
    ax1.set_yticks(y1)
    ax1.set_yticklabels(p_labels, fontsize=9.4)
    ax1.set_xlim(0, 0.23)
    ax1.set_xlabel("Two-Sided p-Value")
    ax1.set_title("A. MSI Error & Chemo/TCGA Sensitivity", fontweight="bold", pad=8, fontsize=9.8)
    ax1.legend(frameon=True, facecolor="white", edgecolor="#cbd5e1", loc="upper right", fontsize=9.4)

    c_labels = ["Within-Yonsei\nMed. Max r", "Yonsei–Sohn\nMed. Max r", "MOESM8 vs.\nRepo TCGA r"]
    c_vals = [
        metrics["within_yonsei_med_max_r"],
        metrics["yonsei_sohn_med_max_r"],
        metrics["moesm8_vs_repo_tcga_r"],
    ]
    x2 = np.arange(len(c_labels))
    cols2 = ["#64748b", "#0f766e", "#b91c1c"]
    hatches2 = ["///", "", "xxx"]
    b2 = ax2.bar(x2, c_vals, color=cols2, edgecolor="#1e293b", linewidth=0.7, width=0.52)
    for bar, h in zip(b2, hatches2):
        if h:
            bar.set_hatch(h)
    for r, v in zip(b2, c_vals):
        ax2.text(
            r.get_x() + r.get_width() / 2,
            v + 0.025,
            f"r = {v:.3f}",
            ha="center",
            va="bottom",
            fontsize=9.4,
            fontweight="bold",
            color="#0f172a",
        )
    ax2.set_xticks(x2)
    ax2.set_xticklabels(c_labels, fontsize=9.4)
    ax2.set_ylim(0, 0.94)
    ax2.set_ylabel("Pearson Correlation (r)")
    ax2.set_title("B. Barcode-Matched TCGA Divergence", fontweight="bold", pad=8, fontsize=9.8)
    return fig


FIGURES = [
    {
        "layer": 1,
        "filename": "fig1_layer1_plain_english.png",
        "title": "Figure 1 · Survival Associations Separated by Scale: Group Contrasts, Per-SD ACRG Markers, and Per-Unit Validation",
        "caption": "Each panel uses its own hazard-ratio scale with dashed null HR = 1.0: (A) Yonsei molecular group contrasts (N = 559, 264 deaths); (B) ACRG per-SD markers (n = 300), where ACTA2 alone is HR 1.517 while the remaining 31 genes conditional on ACTA2 show HR 1.007 (p = 0.942); (C) External risk score per unit (stratified N = 955, 425 deaths vs. TCGA alone, p = 0.114).",
        "func": "plot_layer1_plain_english",
    },
    {
        "layer": 2,
        "filename": "fig2_layer2_msi_and_chemo.png",
        "title": "Figure 2 · MSI Misreporting, Group 3 Chemo Sensitivity & Barcode-Matched TCGA Divergence",
        "caption": "Left: Exact Table 1 MSI p = 0.0014 contradicts printed P = 0.36, while Group 3 5-FU+Pt loses significance unadjusted (p = 0.142) and in Stage II–III (p = 0.087; 17/17 LOO p ≥ 0.05). Right: Barcode-matched MOESM8 vs. repo TCGA risk scores correlate at only r = 0.232.",
        "func": "plot_layer2_msi_and_chemo",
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
