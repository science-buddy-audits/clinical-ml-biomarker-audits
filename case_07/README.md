# Multi-omics analysis identifies therapeutic vulnerabilities in triple-negative breast cancer subtypes

**Independent Audit Brief · `CASE_07`** — **Verdict: Fragile / Substantially Overstated**

- **Paper:** Lehmann et al., Nature Communications (2021)
- **Published:** Nature Communications (2021)
- **DOI:** [10.1038/s41467-021-26502-6](https://doi.org/10.1038/s41467-021-26502-6)
- **Full Text:** [PMC8560912](https://pmc.ncbi.nlm.nih.gov/articles/PMC8560912/)
- **Audit Date:** 2026-12-28
- **PDF Brief:** [case_07_audit_brief.pdf](./case_07_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_07
uv run python case_07/reproduce_audit.py
uv run python case_07/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **DepMap & PDTX FDR** | `0 / 0 Hits Pass` | CRISPR (N=14) 2,245 < 3,236 null (0 q<0.10); RNAi 3 q<0.10 (0 q<0.05); PDTX 0 |
| **CPTAC Leukocyte Adj.** | `HLA-A p = 0.510` | Binary & continuous M collapse HLA-A/B2M/TAP2/NLRC5 (p≥0.153); TAP1 p=0.077 |
| **Repo Code/Data Bugs** | `3 Verified Defects` | 356-row rbind Cox (BL2 p=0.110 vs 0.052), CAL51 BED ID mismatch, HLA-B==C |

> [!WARNING]
> **At a Glance — Three-Layer Reading Guide**
>
> This brief audits *Lehmann et al.* (*Nature Communications*, 2021, `PMC8560912`, `TransBioInfoLab/TNBC_analysis`), a widely cited (258 citations) multi-omic TNBC4 subtype vulnerability study. *Scope disclosure:* wet-lab assays, 4T1 mouse experiments (Fig. 6g–l), and controlled-access METABRIC/MET500/raw GDC HM450 & ATAC datasets are unstaged; all checks execute directly on the authors' staged GitHub/Zenodo multi-omic, CPTAC, DepMap, PDTX, and cell-line matrices.
>
> - **Layer 1 (Plain English):** Credits the robust mesenchymal immune-cold phenotype and cell-intrinsic PRC2-inhibitor `HLA-B` derepression while documenting four computational fragilities.
> - **Layer 2 (Methodological Walkthrough):** DepMap/PDTX permutation-null and FDR collapse, binary/continuous-M CPTAC leukocyte adjustment, and three verified repository code/data bugs.
> - **Layer 3 (Technical & Reproducibility Proof):** Exact output of `case_07/reproduce_audit.py` (`audit_metrics.json`) on `TransBioInfoLab/TNBC_analysis`.

## Layer 1 · Plain-English Summary (For Laypeople & Decision-Makers)

Lehmann et al. (2021) integrated genomics, proteomics, DepMap screens, and PRC2-inhibitor experiments across four triple-negative breast cancer (TNBC) subtypes to map subtype-specific therapeutic vulnerabilities. Auditing the authors' public GitHub/Zenodo archive confirms the core mesenchymal (M) immune-cold biology and cell-intrinsic PRC2 `HLA-B` derepression while exposing four major computational fragilities (see Figure 1). *(Scope disclosure: wet-lab assays, 4T1 mouse experiments Fig. 6g–l, and controlled-access METABRIC/MET500/raw GDC HM450 & ATAC data are unstaged.)*

Four findings separate robust biology from fragile computational claims:

1. **What genuinely holds:** Mesenchymal (M) TNBC tumors are unmistakably immune-cold (TIME ID+MR **90.7%** vs. 42.6%, p = 4.0 × 10⁻¹⁰; TCGA xCell r = **−0.638**, p = 2.6 × 10⁻²²), GISTIC2 `B2M` deletions are enriched (30.4%, p = 3.6 × 10⁻⁶), and pure TNBC cell lines show strong cell-intrinsic `HLA-B` derepression under EZH2/PRC2 inhibition (mean log2FC **+3.57**, **9/9** drug-by-line contrasts significant).
2. **DepMap (N = 14 CRISPR lines) and PDTX subtype-vulnerability screens fail multiple-testing control:** Across N = 14 TNBC cell lines, the paper's 2,245 DepMap CRISPR hits at unadjusted p < 0.05 fall below the 50-permutation null mean (**3,236** hits) and yield **0 hits at FDR < 0.10**; DepMap RNAi (3,346 nominal) yields **3 hits at FDR < 0.10** and **0 at FDR < 0.05**, and PDTX drug screens yield **0 hits at FDR < 0.05**.
3. **Bulk CPTAC MHC-I RNA-seq repression collapses after leukocyte adjustment:** Adjusting CPTAC bulk RNA-seq for leukocyte infiltration collapses binary-M `HLA-A` (β −0.66 → −0.22, p = **0.510**) and `TAP1` (p = **0.077**), and continuous-M centroid regressions similarly collapse `HLA-A`, `B2M`, `TAP2`, and `NLRC5` from p ≤ 0.0075 to **p ≥ 0.153**.
4. **Three verified repository code and artifact defects:** (a) The survival script `rbind`s the 178-patient cohort twice (356 rows, comparing each subtype against an overlapping aggregate reference: duplicated-model BL2 HR = 1.87, p = **0.110**, versus properly deduplicated one-vs-rest BL2 HR = 2.30, p = **0.052**—an artifact of cohort duplication rather than demonstrated significance inflation); (b) `CAL51` ChIP-seq DMSO and TAZ BED filenames exhibit a 100% identifier inconsistency; and (c) `NLRC5_HLA_heat.csv` duplicates `HLA-B` identically into `HLA-C` (correlation = **1.000**).

### Figure 1 · Plain-English Summary: DepMap CRISPR Hits Fall Below Permutation Null (0 Pass FDR)

![Figure 1 · Plain-English Summary: DepMap CRISPR Hits Fall Below Permutation Null (0 Pass FDR)](./figures/fig1_layer1_plain_english.png)

*Observed DepMap CRISPR subtype hits at unadjusted p<0.05 (2,245) are fewer than the 50-permutation random null (3,236), and 0 hits survive BH-FDR < 0.05 across CRISPR, RNAi, and PDTX screens.*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> The automated pipeline verdict is **Fragile** because core mesenchymal immune-cold phenotypes (p = 4.0 × 10⁻¹⁰), `B2M` deletions, and cell-intrinsic PRC2-inhibitor `HLA-B` induction (9/9 conditions) genuinely hold, while DepMap/PDTX subtype-vulnerability screens collapse to 0 FDR < 0.05 hits (below permutation null), bulk CPTAC MHC-I RNA-seq repression is confounded by leukocyte infiltration, and three repository code/data defects affect reported survival and ChIP/heatmap artifacts.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

All values below are reproduced offline by `case_07/reproduce_audit.py` (`audit_metrics.json`) on `TransBioInfoLab/TNBC_analysis` (see Figure 2).

| Audit Check | Dataset / Artifact | Audit Result | Control / Bug Detail | Status |
| --- | --- | --- | --- | --- |
| **M Immune-Cold & PRC2 HLA-B** | TIME, TCGA xCell, 3 TNBC lines | Cold **90.7%** (p=4×10⁻¹⁰); `HLA-B` **+3.57** (9/9) | Cell-intrinsic derepression holds cleanly | Holds |
| **DepMap CRISPR & RNAi Screens** | Subtype vulnerability (N=14 CRISPR) | CRISPR **2,245** raw → **0** FDR<0.10 | 50-perm null mean = **3,236**; RNAi **3** FDR<0.10 (**0** <0.05) | Null |
| **PDTX Drug Screens** | Subtype drug sensitivity | **0** hits at BH-FDR < 0.05 | Nominal p<0.05 counts do not survive FDR | Null |
| **CPTAC Bulk MHC-I RNA-seq** | Binary-M & continuous-M | `HLA-A` β **−0.66 → −0.22** (p=**0.510**) | `TAP1` p=**0.077**; cont-M `HLA-A/B2M/TAP2/NLRC5` p≥**0.153** | Confounded |
| **Repo Code & Artifact Defects** | Cox, ChIP BEDs, `NLRC5_HLA` | 356-row `rbind` BL2 **p=0.110** vs 1-vs-rest **p=0.052** | `CAL51` BED ID inconsistency (**1.0**); `HLA-B==HLA-C` (**1.0**) | Code Bugs |

### Figure 2 · CPTAC Leukocyte Confounding vs. Robust Cell-Line PRC2 Induction

![Figure 2 · CPTAC Leukocyte Confounding vs. Robust Cell-Line PRC2 Induction](./figures/fig2_layer2_cptac_and_prc2.png)

*Left: Adjusting bulk CPTAC RNA-seq for leukocyte infiltration collapses HLA-A (p=0.510) and TAP1 (p=0.077). Right: Cell-intrinsic PRC2-inhibitor transcriptional derepression holds cleanly across all 3 TNBC lines (90%–97% upregulated; HLA-B +3.57 log2FC).*

## Layer 3 · Technical & Reproducibility Proof (For Domain Specialists)

Every metric above is deterministically reproduced offline by `uv run python case_07/reproduce_audit.py` (`audit_metrics.json`) using `TransBioInfoLab/TNBC_analysis` in `data/case_07/` (SHA-256 checksums in `data_manifest.json`).

### 1. Executed Metrics (`case_07/reproduce_audit.py` → `audit_metrics.json`)
- **Verified Core Signals:** TIME M immune-cold proportion = 90.74% (p = 4.00 × 10⁻¹⁰); TCGA xCell r = −0.6381 (p = 2.57 × 10⁻²²); GISTIC2 B2M M proportion = 30.43% (p = 3.56 × 10⁻⁶); PRC2-inhibitor `HLA-B` mean log2FC = 3.5703 (`9/9` significant; DE upregulated %: BT549 93.9%, CAL120 90.1%, CAL51 96.7%; viability min at 20 μM: CPI 53.9%, MAK 55.5%, TAZ 65.3%).
- **Multiplicity & Leukocyte Confounding:** DepMap CRISPR raw p < 0.05 = 2,245 vs. 50-permutation null mean = 3,235.7 (`depmap_crispr_fdr10 = 0`); RNAi raw = 3,346 (`fdr05 = 0`, `fdr10 = 3`); PDTX `fdr05 = 0`. CPTAC bulk RNA-seq leukocyte-adjusted binary-M: `HLA-A` β = −0.6597 → −0.2181 (p = 0.5096), `TAP1` β = −1.2381 → −0.6707 (p = 0.0765); continuous-M centroid regressions collapse `HLA-A`, `B2M`, `TAP2`, and `NLRC5` from p ≤ 0.0075 to p ≥ 0.153.
- **Repository Bugs:** Duplicated 356-row aggregate-reference Cox (`cox_dup_bl2_hr = 1.866`, p = 0.1102) vs. properly deduplicated 178-row one-vs-rest Cox (`cox_prop_bl2_hr = 2.296, p = 0.0522`); `CAL51` BED identifier inconsistency (`cal51_chip_swap_d2t = 1.0`, `cal51_chip_swap_t2d = 1.0`); `heatmap_hlab_eq_hlac = 1.0`; `tmb_over10y_events = 0`.
