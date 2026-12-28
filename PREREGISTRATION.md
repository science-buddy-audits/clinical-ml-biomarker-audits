# Original Pre-Execution Registration Record (`clinical_ml_biomarkers_v1`)

This document preserves the **immutable pre-execution registration record** for the 10-study prospective clinical oncology ML biomarker sweep, separated from subsequent execution logs and post-review revisions (see [`REVISION_HISTORY.md`](./REVISION_HISTORY.md)).

## 1. Registration Provenance
- **Cluster ID:** `clinical_ml_biomarkers_v1`
- **Pre-Execution Freeze Cutoff (UTC):** `2026-12-27T09:00:00Z`
- **Pre-Execution Source Commit (`science-buddy`):** `e52d5f1` (prior to dossier generation; initial publication commit `6fa781b`, post-P0/P1 sync `84d237c`, post-independent-adversarial-review revision tracked separately in `REVISION_HISTORY.md`)
- **Database & Query String (Europe PMC):**
  ```text
  (JOURNAL:"Nature Medicine" OR JOURNAL:"Nature Communications" OR JOURNAL:"Nature Cancer" OR JOURNAL:"Genome Medicine" OR JOURNAL:"NPJ precision oncology" OR JOURNAL:"Cell Reports Medicine") AND ("cancer" OR "tumor" OR "tumour" OR "oncology" OR "carcinoma" OR "melanoma" OR "leukemia" OR "glioblastoma") AND ("machine learning" OR "random forest" OR "LASSO" OR "XGBoost" OR "logistic regression" OR "Cox") AND ("biomarker" OR "signature" OR "prognostic" OR "immunotherapy" OR "liquid biopsy" OR "cfDNA" OR "proteomic") AND ("github.com") AND ("zenodo.org" OR "figshare.com") AND OPEN_ACCESS:Y AND FIRST_PDATE:[2021-01-01 TO 2025-12-31]
  ```
- **Ranking Order:** `CITED desc` (citation-ranked at curation cutoff; because 2025 publications had fewer accumulated citations at the query cutoff, all 10 top-ranked eligible studies that passed pre-flight checks were published in **2021–2024**, which explains why the query window extends through `2025-12-31` while the selected slate spans `2021–2024`).

## 2. Pre-Flight Screening Criteria & Scope Boundaries
1. Unretracted open-access studies only, with zero prior analytical errata or published critiques (`PMC8379179` excluded due to prior 2022 *Matters Arising* `PMID:35803904`), and zero overlap with `poore_2020` or `negative_controls_v1`.
2. Public code and analysis artifacts accessible for CPU execution without GPU-only imaging dependencies (`.dcm`), `torch`/`shap`, or Git LFS pointer stubs.
3. **Important Scope Clarification (added in Rev. 2):** Pre-flight checks verified CPU loadability of *staged public artifacts*, **not** universal availability of all patient-level raw discovery/validation matrices referenced in each paper. Several studies rely on controlled-access or legally restricted primary cohorts (e.g., `case_02` GSE240704/full TCGA censoring, `case_03` dbGaP/EGA BAMs, `case_05` EGA ICI cohort, `case_06` GBG GeparNuevo patient-level data, `case_08` Springer-gated CTCL trial supplements). Each case dossier and `claims_metadata.json` explicitly tags every executed check by `analysis_type` (`saved_prediction_rescoring`, `published_summary_recalculation`, `original_model_reexecution`, `approximate_reimplementation`, `alternative_specification`, `simulation`, or `static_code_inspection`).
4. **Decision Rules Clarification (added in Rev. 2):** The automated pipeline applies standardized verification gates (`evidence.json` + narrative consistency checks), but individual paper-level `HOLDS` / `FRAGILE` / `INVALIDATED` labels are **not** derived from a single universal pre-specified numeric threshold across heterogeneous domains; they reflect claim-specific evidence synthesis documented per claim in each case's `claims_metadata.json`.

## 3. Pre-Flight Exclusion Log (Before Execution)
| PMCID | Exclusion Reason Code | Pre-Flight Finding |
| --- | --- | --- |
| `PMC7994645` | `dead_repo_404` | `CutillasLab/DRUML-publication-datasets` returned HTTP 404. |
| `PMC11922770` | `archive_size_exceeds_limit` | Zenodo `13236097` is 4.0 GB of raw PacBio/ONT nanopore tarballs. |
| `PMC10847113` | `missing_primary_matrices` | Zenodo `10481241` is a 0 MB code-only zip with no primary data. |
| `PMC10447467` | `gpu_imaging_and_dta_restricted` | Toy CT `.dcm` slices only; clinical cohorts DTA-restricted; requires TF 1.10 GPU. |
| `PMC10475049` | `non_cancer_missing_deps_and_cohorts` | Non-oncology (COVID/sepsis); requires `torch`/`shap`; raw PRIDE MS cohorts unstaged. |
| `PMC8397708` | `controlled_access_missing_data` | Nested zip contains HTML/Rmd only; MMRF CoMMpass (`phs000748`) controlled-access. |
| `PMC9758830` | `missing_survival_cohort_and_retired_icgc` | Missing `HCC_cohorts_survival.rds` (N=1,189); ICGC LIRI-JP portal retired. |
| `PMC10695830` | `missing_github_sample_matrices` | GitHub omits `data/granges/*.RDS` and `data/peaks/*.narrowPeak.bed`. |
| `PMC10902356` | `missing_primary_matrices_hardcoded_paths` | GitHub has 0 data files and hardcoded author paths; Zenodo record is a different dataset. |
| `PMC8379179` | `prior_published_critique` | Excluded to preserve prospective blindness (prior 2022 *Matters Arising* `PMID:35803904`). |
| `PMC11384724` | `git_lfs_pointers_only` | Primary data files in repository are 133-byte Git LFS pointer stubs. |
