# Molecular adaptation to neoadjuvant immunotherapy in triple-negative breast cancer

**Independent Audit Brief · `CASE_06`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Denkert et al., Cell Reports Medicine (2024)
- **Published:** Cell Reports Medicine (2024)
- **DOI:** [10.1016/j.xcrm.2024.101825](https://doi.org/10.1016/j.xcrm.2024.101825)
- **Full Text:** [PMC11604547](https://pmc.ncbi.nlm.nih.gov/articles/PMC11604547/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_06_audit_brief.pdf](./case_06_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_06
uv run python case_06/reproduce_audit.py
uv run python case_06/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **Durvalumab DDFS FDR** | `0 / 2,543 (q<0.25)` | Min BH q = 0.475 (DDFS) & 0.297 (interaction); CD274 rank #19/2,543 |
| **Panel-Wide HR Shift** | `76.2% HR < 1` | 1,932/2,535 durva genes HR<1; Prolif median HR 0.80 > panel median 0.71 |
| **GeoMx Proxy Residual** | `Adj p = 0.407 (NS)` | Gene-level compartment-expression proxy residualization (Stromal Δ −0.017) |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Denkert et al.* (*Cell Reports Medicine*, 2024, `PMC11604547`, `tkarn/G9-HTG`), which analyzes transcriptomic adaptation to neoadjuvant durvalumab in the Phase II GeparNuevo TNBC trial. *Scope disclosure:* due to GBG legal restrictions, GeparNuevo patient-level records (n = 148) are unstaged and audited via the official 2,549-gene trial summary workbook, while `MEDI4736` (N = 55), `BrighTNess` (N = 482), and non-IO OS `SCAN-B` (N = 326) audit patient-level RNA-seq. We credit the authors' *Limitations* section for transparently noting exploratory unadjusted p-values and cross-trial caveats.
>
> - **Layer 1 (Plain English):** Credits reproducible immune-pathway associations and MEDI4736 quadrant pCR rates while documenting four statistical fragilities.
> - **Layer 2 (Methodological Walkthrough):** Exact DDFS FDR counts, panel-wide HR baseline comparison, GeoMx cellularity residualization, and non-IO `SCAN-B` checks.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_06/reproduce_audit.py` (`audit_metrics.json`) on `tkarn/G9-HTG`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Denkert et al. (2024) analyzed the Phase II GeparNuevo trial to identify immune, proliferation, and stromal gene signatures predicting response to neoadjuvant durvalumab immunotherapy in triple-negative breast cancer. Auditing the authors' public GitHub/Zenodo archive confirms the core immune-pathway and MEDI4736 quadrant pCR patterns while surfacing four statistical fragilities (see Figure 1). *(Scope disclosure: GBG legal restrictions keep GeparNuevo patient-level data n = 148 unstaged, so GeparNuevo is audited via the official 2,549-gene summary workbook while `MEDI4736` N = 55, `BrighTNess` N = 482, and `SCAN-B` N = 326 audit patient-level RNA-seq; the authors' Limitations section transparently notes exploratory unadjusted p-values.)*

Four verified findings separate exploratory/pathway signals from individual-gene qualifications:

1. **What genuinely holds (exploratory pathway & external signals):** Exact GeparNuevo gene-level counts (317 durvalumab pCR, 181 DDFS; 148 placebo pCR, 84 DDFS), the paper's GSEA pathway-level multiplicity control, `MEDI4736` quadrant pCR separation (**73.3%** ImmHi/StrLo vs. **13.3%** ImmLo/StrHi; ImmHi/ProHi **77.8%**), adjusted `MEDI4736` stromal pCR (**MV OR = 0.472, p = 0.0295**), and immune-pathway survival (`SCAN-B` immune HR = **0.70**, p = 3.8 × 10⁻⁴) reproduce cleanly.
2. **Individual-gene DDFS & summary-data interaction approximations fail BH-FDR:** Separating individual-gene claims from pathway-level GSEA, **0 of 2,543** genes survive BH-FDR q < 0.25 for durvalumab DDFS (min q = **0.475**), and summary-data Wald approximations for arm-by-gene interaction (2,523 valid genes) yield **0** genes at q < 0.25 (180 nominal p < 0.05, min q = **0.297**); highlighted `CD274` ranks #19 / 2,543 (p = 0.0091, approx. interaction p = 0.047).
3. **Panel-wide durvalumab HR shift vs. proliferation genes:** Using `.dropna()`, **76.2%** of genes (1,932 / 2,535) have HR < 1 in the durvalumab arm (panel median HR = **0.71** vs. **1.13** placebo). Proliferation genes have median HR = **0.80**—above the panel median of 0.71 (unadjusted competitive Mann–Whitney p = 0.023; note inter-gene correlation is not modeled in unadjusted competitive tests).
4. **Gene-level GeoMx compartment-expression proxy residualization & stromal sensitivity:** Regressing A→B log2 differences on the GeoMx PanCK−/PanCK+ compartment-expression proxy yields gene-level R² = **0.315** (p = 2.2 × 10⁻⁷⁹); after this gene-level proxy residualization (not patient-level cellularity adjustment, and subject to inter-gene correlation), the Stromal change attenuates to **p = 0.407**. In `MEDI4736`, univariate stromal pCR is non-significant (OR = 0.618, p = 0.103) whereas multivariable stromal OR is significant (**0.472, p = 0.0295**), and the pooled study-by-score interaction (`ioS`) is non-significant univariately (p = 0.342).

### Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect

![Figure 1 · Plain-English Summary: Panel-Wide Durvalumab HR Shift Drives Apparent Proliferation Effect](./figures/fig1_layer1_plain_english.png)

*76.2% of all GeparNuevo genes (1,932/2,535) have DDFS HR < 1 in the durvalumab arm (panel median 0.71 vs 1.13 placebo); proliferation genes (median 0.80) actually sit above the panel median.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because core immune-pathway associations and `MEDI4736` quadrant pCR rates reproduce cleanly (and the authors' *Limitations* section flags exploratory p-values), whereas individual-gene DDFS and interaction claims fail BH-FDR (0/2,543 at q < 0.25), proliferation HRs (0.80) sit above the panel-wide durvalumab median (0.71), and GeoMx stromal shifts vanish after cellularity residualization (p = 0.407).

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_06/reproduce_audit.py` (`audit_metrics.json`) on `tkarn/G9-HTG` (see Figure 2).

| Audit Check | Cohort / Scope | Audit Result | Control / Stress Test | Status |
| --- | --- | --- | --- | --- |
| **MEDI4736 & SCAN-B Immune** | MEDI4736 N=55; SCAN-B N=326 | ImmHi/StrLo **73.3%** vs **13.3%**; Imm AUC **0.736** | Non-IO `SCAN-B` Immune HR **0.698** (p=3.8×10⁻⁴) | Holds |
| **GeparNuevo DDFS Multiplicity** | 2,543 genes (summary table) | **0 / 2,543** pass BH q < 0.25 (min **0.4745**) | Arm×gene interaction (2,523 valid): **0** q<0.25 (min **0.2972**) | Fragile |
| **Panel-Wide Durva HR Shift** | 2,535 non-NA genes | **76.2%** (1,932/2,535) have HR < 1 | Prolif med HR **0.80** > panel med **0.71** (p=0.023) | Fragile |
| **GeoMx Compartment Proxy** | Gene-level PanCK−/PanCK+ proxy | Proxy R² = **0.315** (p=2.2×10⁻⁷⁹) | Proxy-residual Stromal Δ = **−0.017** (p=**0.407**) | Proxy-Sens. |
| **Stromal pCR & Study×Score** | MEDI4736 & pooled cohorts | MEDI univ OR **0.618** (p=0.103); **MV OR 0.472 (p=0.030)** | Pooled study×score univ OR **0.745** (p=0.342); MV p=0.007 | Sensitive |

### Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification

![Figure 2 · DDFS Multiplicity Collapse & Patient-Level External Cohort Verification](./figures/fig2_layer2_fdr_and_cohorts.png)

*Left: 0/2,543 genes pass BH-FDR q<0.25 for durvalumab DDFS (min q=0.475) and 0/2,523 pass arm-by-gene interaction (min q=0.297). Right: Non-IO SCAN-B confirms immune OS (HR=0.698, p=3.8e-4) while proliferation/stromal are null and pooled univariate stromal pCR is NS (p=0.342).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_06/reproduce_audit.py` (`audit_metrics.json`) using `tkarn/G9-HTG` in `data/case_06/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_06/reproduce_audit.py` → `audit_metrics.json`)
- **GeparNuevo Summary Workbook (2,549 genes):** Durvalumab pCR nominal hits = 317, DDFS nominal hits = 181 (`g9_ddfs_durva_q25_n = 0`, `min q = 0.4745`); arm×gene DDFS interaction (2,523 valid genes) nominal p < 0.05 = 180 (`g9_ddfs_int_q25_n = 0`, `min q = 0.2972`); `CD274` HR = 0.42 (p = 0.0091, interaction p = 0.0472, rank #19/2,543). Panel-wide HR medians: durvalumab = 0.71 (1,932/2,535 = 76.2% < 1 via `.dropna()`) vs. placebo = 1.13; Proliferation median HR = 0.80 (competitive p = 0.0228, diff p = 0.0025).
- **Patient-Level Cohorts & GeoMx:** `MEDI4736` (N = 55) ImmHi/StrLo pCR = 73.3% vs. ImmLo/StrHi = 13.3%, ImmHi/ProHi = 77.8%, Immune AUC = 0.736, Stromal inv-AUC = 0.615 (95% CI `[0.457, 0.783]`), Stromal univ OR = 0.618 (p = 0.103) vs. MV OR = 0.472 (p = 0.030). Pooled IO Stromal univ OR = 0.745 (p = 0.342) vs. MV OR = 0.377 (p = 0.0074). `SCAN-B` (N = 326) Immune HR = 0.698 (p = 0.00038), Prolif HR = 0.942 (p = 0.552), Stromal HR = 1.004 (p = 0.969). GeoMx abundance R² = 0.315 (p = 2.22 × 10⁻⁷⁹), adjusted Stromal Δ = −0.0168 (p = 0.4068).
