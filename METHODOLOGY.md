# Audit Methodology, Decision Criteria & Governance (`clinical_ml_biomarkers_v1`)

This document specifies the public scientific methodology, study and claim selection rules, analytical taxonomy, verdict and abstention criteria, mixed-evidence combination rules, numerical tolerances, and amendment governance for the **`clinical-ml-biomarker-audits`** repository.

- **Original Pre-Execution Registration:** [`PREREGISTRATION.md`](./PREREGISTRATION.md) (internally locked pre-execution protocol with recorded curation cutoff `2026-12-27T09:00:00Z`, internal lock commit `02b7c3c` at `2026-12-27T09:58:44Z`, and pre-dossier snapshot `e52d5f1` at `2026-12-27T20:22:06Z`; because these historical commits reside in a private build repository, future clusters will use a publicly timestamped archival deposit).
- **Amendments & Retrospective Revisions Log:** [`REVISION_HISTORY.md`](./REVISION_HISTORY.md) (recorded separately from the original registration so original expectations, post-execution deviations, and Issue #32 amendments never blur).

---

## 1. Study Selection & Pre-Flight Exclusions

1. **Search Frame & Citation Ranking:** Candidate studies were queried from Europe PMC using the boolean clinical oncology ML biomarker query documented verbatim in [`PREREGISTRATION.md`](./PREREGISTRATION.md) (`OPEN_ACCESS:Y`, `FIRST_PDATE:[2021-01-01 TO 2025-12-31]`, requiring public code on GitHub and public data archive links on Zenodo or Figshare), ranked by citation count descending (`CITED desc`) at the `2026-12-27T09:00:00Z` cutoff. Because 2025 publications had fewer accumulated citations at the cutoff, all 10 top-ranked eligible studies that passed pre-flight checks were published between 2021 and 2024.
2. **Pre-Flight Screening Rules:**
   - Unretracted studies only, with zero prior analytical errata or published methodological critiques (`PMC8379179` was excluded pre-execution due to an existing 2022 *Matters Arising* critique, `PMID:35803904`), and zero overlap with `poore-2020-tcga-microbiome-audits` or `calibration-negative-controls`.
   - Public code and data artifacts verified reachable over standard HTTP/Git without bypassing anti-bot or WAF challenges, free of 133-byte Git LFS pointer stubs, and loadable in a standard CPU Python environment (excluding raw DICOM GPU imaging pipelines).
   - Every candidate excluded during pre-flight screening (`11` candidates) is logged with its PMCID, reason code, and specific technical finding in Section 5 of [`PREREGISTRATION.md`](./PREREGISTRATION.md).
3. **Scope Boundary on Staged Artifacts:** Pre-flight screening verified CPU loadability of *publicly staged artifacts*, not universal public availability of every controlled-access clinical cohort referenced in a paper (such as dbGaP/EGA BAMs or DTA-restricted trial covariates). Where a claim depends on unstaged controlled-access inputs, that limitation is disclosed explicitly in `evidence.json` (`unavailable_inputs_and_manual_review`) and reclassified as `INSUFFICIENT_EVIDENCE` (at the claim level) or `UNDERSPECIFIED_CANNOT_DECIDE` (at the study level) rather than extrapolated.

---

## 2. Claim Selection Criteria

For each study on the registered 10-paper slate, the audit selects **2 to 4 primary paper claims** (`claim_role: "primary_paper_claim"`) plus any **subordinate audit checks** (`claim_role: "subordinate_audit_check"`, linked via explicit `parent_claim_id`) meeting the following rules:

1. **Headline Centrality:** Claims stated in the Title, Abstract, primary Results headings, or primary clinical validation figures/tables (e.g., external diagnostic AUROC, prognostic survival C-index or hazard ratio, predictive treatment-by-biomarker interaction, or head-to-head comparison against conventional clinical biomarkers).
2. **Computational Auditability:** Wet-lab assays (e.g., western blots, immunohistochemistry staining protocols, cell-line viability plating) are outside computational audit scope. Only claims derived from quantitative matrices, saved prediction tables, or published analysis scripts/notebooks are evaluated.
3. **Retention of Counterevidence:** When a study contains multiple headline pillars or when sensitivity checks *support* the authors' conclusions (or temper an initial audit criticism), those supporting results are retained with equal prominence in `evidence.json` (`counterevidence_retained`), `intermediate_results.json`, `analysis.ipynb`, and the brief.

---

## 3. Analytical Taxonomy (Distinguishing Execution Modes)

Every claim, sensitivity challenge, and counterevidence check in `evidence.json` and `claims_metadata.json` carries both a machine-checked `analysis_type` and `execution_mode` so reviewers can immediately distinguish saved-score checks from model refits or approximations:

| `analysis_type` | `execution_mode` | Definition & Interpretation Boundary |
| --- | --- | --- |
| `saved_prediction_rescoring` | `saved_prediction_rescoring` | Recomputes metrics (AUROC, C-index, sensitivity/specificity, McNemar test, bootstrap CI) directly from author-deposited prediction or risk-score tables. Verifies arithmetic and threshold reporting, not upstream training pipeline hygiene. |
| `original_model_reexecution` | `original_model_refit` | Refits or re-executes the authors' exact model specification, feature set, and software family on staged training/validation matrices. |
| `approximate_reimplementation` | `approximation` | Reimplements the modeling workflow in an approximate estimator (e.g., custom Python `FastRSF` when `scikit-survival` is unstaged, or summary-statistic interaction reconstruction). Used **only** for matched internal comparisons within the same estimator, never for raw cross-implementation subtraction against saved author scores. |
| `alternative_specification` | `alternative_specification` | Evaluates substantive sensitivity to plausible methodological choices (e.g., excluding a 100%-control batch, complete-case external-only clinical comparator, covariate adjustment, or alternative penalized estimators). |
| `published_summary_recalculation` | `published_summary_recalculation` | Recomputes test statistics, contingency tables, or multiple-testing corrections directly from published supplementary summary tables. |
| `simulation` | `simulation` | Runs synthetic or pure-noise negative-control trials (e.g., matched Gaussian `N(0,1)` predictors) through the exact same pipeline to measure baseline optimism or false-positive inflation under a known null. |
| `static_code_inspection` | `manual_source_check` | Verifies verbatim author source code or Jupyter notebook cells/execution counters (e.g., `perm.fit(Xtest, ytest)` on held-out test labels, percentile index formulas, or hyperparameter mismatches vs. manuscript prose). |

---

## 4. Verdict, Abstention & Mixed-Evidence Combination Rules

### 4.1 Study-Level Verdicts & Abstentions
Because audited studies span heterogeneous clinical endpoints and modeling designs (survival Cox/RSF, binary diagnostic RF/LASSO, spatial point-process scores, multi-omic centroid classifiers), verdicts are **not** mechanical outputs of a single universal scalar cutoff. Instead, each dossier synthesizes claim-level evidence under four categories:

- **`HOLDS`** *(Substantially Reproducible — Qualified Where Noted)*: Primary empirical claims reproduce from staged public artifacts, and material sensitivity checks (e.g., threshold eligibility, batch/cohort transfer, or alternative specifications) preserve the headline directional conclusion within documented scope boundaries.
- **`FRAGILE`** *(Substantially Overstated or Specification-Dependent)*: Headline numerical outputs largely reproduce under the authors' exact script/table, **but** the substantive clinical or comparative claim loses statistical support or attenuates materially under basic methodological hygiene (e.g., removing cross-cohort normalization/feature leakage, accounting for correlated comparative pairs, adjusting for prespecified clinical stage/cellularity proxies, or correcting multiple-testing denominators).
- **`INVALIDATED`** *(Core Validation Claim Methodologically Invalid)*: A primary or co-equal headline validation claim is directly refuted by verified methodological invalidity (such as selecting model features directly on held-out test outcomes in the published validation code, confirmed by matched training-only vs. test-informed comparisons and pure-noise negative controls).
- **`UNDERSPECIFIED_CANNOT_DECIDE`** *(Abstention — No Substantive Paper Verdict Issued)*: Primary patient-level outcome labels or required supplementary trial tables are publicly inaccessible (e.g., omitted from public repositories and gated behind publisher anti-bot challenges). Each abstention is published with a standalone abstention record (`case_08/README.md`) documenting what was staged, why automated retrieval stopped, and the **minimum public evidence required to reopen** adjudication.

### 4.2 How Mixed Evidence Is Combined
When a study presents **two co-equal headline pillars** with divergent audit outcomes — specifically `case_04` (*Chen et al.*, 2024), where external `10-DM` diagnostic discrimination reproduces on Cohort 2 (`AUROC = 0.920`; fixed-panel Batch 2+3 refit `0.912–0.925`; complete-case external sensitivity advantage `52/59` vs. `34/59`, exact McNemar `p = 0.00028`) while the co-equal `28-PM` prognostic validation is invalidated by test-set feature selection in `RSF_final.ipynb` — our combination policy requires:

1. **Cluster Scorecard Classification:** Because a co-equal primary validation pillar (`28-PM` prognostic test validation) fails methodological validity, the study-level scorecard status remains `INVALIDATED` rather than `HOLDS`.
2. **Qualified Mixed-Evidence Badge (No Blanket Retraction Rhetoric):** The dossier badge and brief header are explicitly qualified (`Mixed Evidence — Prognostic Validation Invalidated`) instead of issuing a blanket retraction recommendation, and all diagnostic findings supporting the authors are preserved in Layer 1, Layer 2, Layer 3, `evidence.json`, and `analysis.ipynb`.
3. **Matched Within-Estimator Contrasts Only:** Whenever an approximate reimplementation (such as `FastRSF`) is used to quantify leakage optimism, optimism is measured **strictly within the matched estimator** (test-informed top-28 `0.6733` vs. training-OOB top-28 `0.5711` across 20 paired splits, and `0.6923` vs. `0.4867` on matched Gaussian noise), never by subtracting a custom estimator's mean from the authors' saved `scikit-survival` score (`0.8261`).

---

## 5. Data Access, Reproducibility, Tolerances & Privacy Boundaries

1. **Deterministic Data Access & Checksums:** No raw third-party clinical datasets are redistributed in Git. `download_data.py` fetches every public artifact directly from its upstream source URL or pinned Git commit and verifies every file's SHA-256 digest against `data_manifest.json`.
2. **Locked Environment & Dual Execution Paths:** `pyproject.toml` and `uv.lock` pin exact Python 3.11 package versions. Every dossier provides both:
   - `reproduce_audit.py` — non-interactive script writing `audit_metrics.json` and safe aggregate `intermediate_results.json`.
   - `analysis.ipynb` — executable walkthrough importing the **same** analysis functions from `reproduce_audit.py` to walk through input validation, cohort construction, published estimates, sensitivity challenges, and assumption changes, alongside `explore.ipynb` for rapid figure/metric inspection.
3. **Numerical Tolerances:**
   - **Reference environment (`uv sync --frozen`, macOS `arm64`, Python 3.11) or `--strict-tol`:** `verify_publication.py --with-data` enforces `locked_env_abs_tol` (`1e-6`).
   - **Other CPU / BLAS architectures (`x86_64`, Linux, etc.):** `verify_publication.py --with-data` enforces `cross_platform_abs_tol` (`1e-4`), while always requiring exact equality on integer cohort/event counts. The active tolerance mode is printed during verification.
   - **Narrative prose & KPI cards:** rounded to 3–4 decimal places (`1e-3` display tolerance), linked explicitly to full-precision keys in `audit_metrics.json` and `evidence.json`.
4. **What Stays Private vs. Public:** Public exports are generated strictly from explicit recursive allowlists of reviewed files and JSON fields, verified by `verify_publication.py` and GitHub Actions CI (`verify-publication.yml`). Public CI runs offline format, recursive allowlist, cross-artifact consistency, PDF/PNG hygiene, and isolated figure-regeneration comparison checks in the frozen `uv` environment; full raw-data re-execution (`verify_publication.py --case <id> --with-data`) runs locally or in dedicated data-provisioned integration jobs after `download_data.py`. Internal agent orchestration, prompts, repair loops, cloud worker infrastructure, unfiltered execution logs, local filesystem paths, credentials, and patient-level data remain private.
5. **Historical Records & Corrections Policy:**
   - For `clinical-ml-biomarkers-v1`, the original registration slate and rules were locked in private `science-buddy` commit `02b7c3c` (`2026-12-27T09:58:44Z`, recorded curation cutoff `2026-12-27T09:00:00Z`); all post-execution deviations and Rev. 2 / Issue #32 amendments are logged separately in [`REVISION_HISTORY.md`](./REVISION_HISTORY.md).
   - Authors, editors, and readers can submit corrections, newly released datasets, or alternative specifications via GitHub Issues or Pull Requests; verified updates are versioned transparently in Git history and `REVISION_HISTORY.md`.
