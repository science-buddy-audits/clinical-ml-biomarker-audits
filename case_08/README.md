# Abstention Dossier · `case_08` (Phillips et al., *Nature Communications* 2021)

**Paper:** Phillips et al., *Immune cell topography predicts response to PD-1 blockade in cutaneous T cell lymphoma*, *Nature Communications* (2021)  
**DOI:** [10.1038/s41467-021-26974-6](https://doi.org/10.1038/s41467-021-26974-6) · **Full Text:** [PMC8602403](https://pmc.ncbi.nlm.nih.gov/articles/PMC8602403/)  
**Blind Harness Verdict:** **`UNDERSPECIFIED_CANNOT_DECIDE`** *(Abstention — no substantive paper verdict issued)*

---

## 1. Why This Case Was Abstained
In accordance with our preregistered prospective audit protocol (`PREREGISTRATION.md`), a substantive verdict (`HOLDS`, `FRAGILE`, or `INVALIDATED`) is only issued when primary trial/cohort matrices sufficient to evaluate the paper's headline claims are publicly accessible and verified. For `case_08`, the blind harness detected that the staged public repository lacks patient-level clinical trial outcome labels and primary CITN-10 responder/non-responder tables, and therefore properly abstained rather than extrapolating from unlabelled demo data.

## 2. Staged Artifacts & Access Log
- **Author GitHub repository (`nolanlab/SpatialScore`, staged):** Contains R analysis scripts (`spatial_analytics.R`) and a small unlabelled demo/example dataset (`SpatialScore_test_data.csv`, 10 spots, plus derived cell-distance tables `dt.txt`, `dt_celldist_um.txt`, `dt_with_clusters.txt`, `dt_celldist_ratios_bySpot_meth1.txt`) that do **not** include the full CITN-10 clinical response labels or patient-level trial linkage required to reproduce the paper's responder vs. non-responder ROC/permutation claims.
- **Publisher / PMC Supplementary Files (`MOESM3–8_ESM.xlsx`):**
  - **NCBI BioC API (`PMC8602403`):** Returned full article text (`paper.md`) but omitted the primary Excel supplementary datasets (`MOESM3`–`MOESM8`).
  - **Direct HTTP fetch (`static-content.springer.com` / PMC):** Blocked by automated Springer WAF / PMC JavaScript anti-bot challenges (per policy, anti-bot gates are never bypassed).

## 3. Minimum Evidence Required for Reopening
This abstention can be reopened for full substantive adjudication if any of the following become available in an open, machine-accessible, SHA-256 verifiable archive:
1. Patient-level CITN-10 CTCL clinical trial metadata linking TMA spot/core IDs (`dt_celldist_ratios_bySpot_meth1.txt` or equivalent) to patient IDs and pembrolizumab response status (responder vs. non-responder), **or**
2. Unmodified public copies of the paper's Supplementary Data tables (`MOESM3`–`MOESM8`) deposited on Zenodo/Figshare/GitHub by the authors or publisher.
