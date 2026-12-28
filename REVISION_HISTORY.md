# Revision History, Post-Registration Deviations & Amendment Log (`clinical_ml_biomarkers_v1`)

Original pre-execution registration rules and the 10-study slate are preserved verbatim in [`PREREGISTRATION.md`](./PREREGISTRATION.md). This document separates **private local build history** (`science-buddy`) from **public repository releases** (`science-buddy-audits/clinical-ml-biomarker-audits`) and logs all post-execution deviations, Rev. 2 clarifications, and Issue #32 traceability amendments.

## 1. Publication History vs. Private Source Build History

### Public Repository Releases (`science-buddy-audits/clinical-ml-biomarker-audits`)
- **Rev. 1 (`6fa781b`, 2026-12-27):** Initial public release of 9 substantive dossiers (`1 HOLDS`, `7 FRAGILE`, `1 INVALIDATED`) and 1 abstained candidate (`case_08`).
- **Rev. 1.1 (`84d237c`, 2026-12-27):** Post-publish public hotfixes (`case_07` CPTAC bulk RNA-seq labeling + continuous-M OLS, `case_02`/`07`/`09` Python import API, `case_05` sorted `Combat_data_All` check, `case_06` `.dropna()` 1,932/2,535 count, `case_09` DeLong/AGER wording, chart label clearance, sorted `data_manifest.json`).
- **Rev. 2 + Traceable Publication Rollout (`issue-32-traceable-publication`, 2026-12-28):** Full 10-study traceable publication rollout (`evidence.json`, `claims_metadata.json` v2.0, `intermediate_results.json`, executed `analysis.ipynb`, standalone `verify_publication.py`), post-registration reopening and substantive adjudication of `case_08` (`HOLDS` qualified via official PMC Open Data `MOESM5`–`MOESM7`), `case_01` Figure 2 fixed-C alignment, and `case_10` relative-ranking reframing.

### Private Source Build Milestones (`science-buddy` — Not Publicly Linked)
- **`02b7c3c` (`2026-12-27T09:58:44Z`):** Locked original 10-study registration config (`cutoff_utc = 2026-12-27T09:00:00Z`).
- **`e52d5f1` (`2026-12-27T20:22:06Z`):** Pre-dossier snapshot retaining the locked registration config.
- **`80123dd` / `9d5c11d` / `8340baf` (`2026-12-27`):** Local dossier generation, P0/P1 hardening, and Rev. 2 post-adversarial-review updates.

## 2. Post-Registration Deviations & Clarifications (Added in Rev. 2 / Issue #32)
These clarifications were added **after** initial execution and are **not** claimed to have been preregistered:
1. **Deviation from Original Pre-Flight Rule 2 (Staged Artifacts vs. Universal Patient-Level Access):** The original registration (`02b7c3c`) stated that primary analysis matrices and clinical outcome labels were verified present and CPU-loadable across all 10 cases. Execution revealed that several studies depend partially on controlled-access or publisher-gated cohorts (`case_02` GSE240704/full TCGA censoring, `case_03` dbGaP/EGA BAMs, `case_05` EGA ICI cohort, `case_06` GBG GeparNuevo patient-level data, `case_08` Springer-gated CTCL trial supplements). Rather than extrapolating, `case_08` abstained (`UNDERSPECIFIED_CANNOT_DECIDE`) and every executed check across all dossiers was explicitly tagged by `analysis_type` and `execution_mode` (`saved_prediction_rescoring`, `original_model_refit`, `approximation`, `alternative_specification`, `published_summary_recalculation`, `simulation`, `manual_source_check`).
2. **Decision-Rules Clarification:** Paper-level `HOLDS` / `FRAGILE` / `INVALIDATED` labels across heterogeneous clinical domains are **not** derived from a single universal pre-specified numeric threshold; they reflect claim-specific evidence synthesis documented per claim in `claims_metadata.json` and `evidence.json`.
3. **Issue #32 Milestone 1 Pilot Amendments (`case_04`):**
   - Separated canonical primary paper claims (`C1`, `C2`, `C3`) from subordinate audit checks (`C3A`, `C3B`, `C3C` with `parent_claim_id = C3`) with 1-to-1 parity across `claims_metadata.json` and `evidence.json`.
   - Replaced manual CI constants with computed metric bindings, separating author `run.ipynb` displayed external CI `[0.868, 0.965]` from independently recomputed seed=10 nominal 90% `[0.872308, 0.964218]` and nominal 95% `[0.862466, 0.973214]`, and separating prognostic Harrell C (`0.826087`) from binary survival-status AUROC (`0.832`) and its intervals (`[0.697115, 0.950617]` / `[0.657682, 0.962894]`).
   - Separated Cohort 3 unique pool (`N=181, 34 deaths`), original author partition (`121/60, 24/10 deaths`), repeated real stratified splits (`20` splits, `121/60, 23/11 deaths` each), and Gaussian null trials (`10` trials, `121/60, 24/10 deaths` each).
   - Fixed diagnostic ablation in `analysis.ipynb` to derive removed metabolites programmatically from training-only RF importances (`Succinate_neg-079`, then top-3 `Succinate_neg-079`, `Uridine_neg-088`, `S-Adenosyl-methionine_pos-139`), documented all 4 upstream poor-peak-shape exclusions, and matched common seeds (`10` real splits, `5` Gaussian trials) across all `top_k` values in the interactive sweep.

## 3. Original vs. Revised Case Classifications

| Case | Rev. 1 Classification | Rev. 2 / Current Classification | Summary of Changes & Rationale |
| --- | --- | --- | --- |
| `case_01` | `FRAGILE` | `FRAGILE` *(comparative superiority)* | Clarified 72 comparative pairs (not 72 independent splits), paired-design assumptions, fixed-C vs. nested CV, simulation minima over 30 trials, and separated Kim PD-L1 from Liu PD1. |
| `case_02` | `FRAGILE` | `FRAGILE` *(published TCGA survival reclassified as insufficient evidence)* | Reclassified published TCGA survival validation as insufficient evidence without full censoring (`N=187` paper vs. `121` staged vs. `84` deceased vs. `76` complete-case + year covariate); added continuous HR CI (`0.700–1.431`) and quadratic IDH-WT (`p=0.0179`); labeled NNLS as single-profile sensitivity. |
| `case_03` | `HOLDS` | `HOLDS` *(qualified)* | Corrected `% of TFs improving`; added tumor fraction `≥ 0.05` eligibility & below-threshold `N=35 AUROC=0.3939`; tagged S14/S8 as saved-prediction rescoring; documented untested CRPC scope. |
| `case_04` | `INVALIDATED` *(Retraction badge)* | `INVALIDATED` — Badge: **`MIXED EVIDENCE — PROGNOSTIC VALIDATION INVALIDATED`** | Verified all 10 named 10-DM metabolites & all 4 upstream exclusions; fixed programmatic training-ranked ablation; bound computed CIs separately from author `[0.868, 0.965]`; separated prognostic Harrell C from binary AUROC; separated `23/11` real splits from `24/10` original/Gaussian partitions; bound `C3A` static leakage chain (`zero-based cells 5–10`) to `inspect_author_notebooks()`; removed retraction rhetoric. |
| `case_05` | `FRAGILE` | `FRAGILE` | Labeled Pearson χ² explicitly with `N=177/567` MSI-tested; elevated full adjusted Group 3 (`HR=0.2748, p=0.0433`) and treatment-specific interaction (`p=0.0140`) alongside omnibus `p=0.0684` and Stage II–III `p=0.0866`. |
| `case_06` | `FRAGILE` | `FRAGILE` *(exploratory findings hold; individual-gene claims qualified)* | Credited exploratory design and GSEA multiplicity correction; separated pathway vs. individual-gene claims; labeled reconstructed interactions as summary-data approximations. |
| `case_07` | `FRAGILE` | `FRAGILE` | Reported DepMap CRISPR `N=14` and permutation distribution; included RNAi `FDR<0.10 = 3`; distinguished aggregate-reference vs. one-vs-rest Cox (`p=0.1102` vs `p=0.0522`). |
| `case_08` | `UNDERSPECIFIED_CANNOT_DECIDE` | `HOLDS` *(qualified — reopened post-registration via PMC Open Data)* | Originally abstained in Rev. 1 when publisher supplements appeared automated-access restricted. Reopened after independent external review identified direct public HTTPS access to unmodified `MOESM3`–`MOESM8` via PMC Open Data (`PMC8602403.1`); full patient-level & LMM audit of `MOESM5`–`MOESM7` yields qualified `HOLDS` (Vectra AUROC `0.9388`, `p=0.0041`; median/log-mean `0.9592`; CODEX all-CD4+ `0.9167`; CD8+ control null `p=0.2343`; qualified by `N=14` serial-section TMA and LOO-CV cutoff `11/14`). |
| `case_09` | `FRAGILE` | `FRAGILE` | Cited `Figure4.Rmd` function definitions (L1208/1319) AND calls (L1418/1424); separated gene-pair association replication from locked prediction; removed "statistically inferior" wording for DeLong `p=0.489`. |
| `case_10` | `FRAGILE` | `FRAGILE` *(numerical repro HOLDS; biological-role & normalization-free interpretation FRAGILE)* | Exact numerical reproduction (`2,773/2,773` pairs, `54/54` edges) credited; replaced categorical "misclassified"/"inert" phrasing with precise relative-ranking and same-cohort low-`|z|` (30 of 500) framing, distinguished joint (`-3.57%`) vs solo (`-5.36%`/`-3.64%`) fits, presented `GMNorm=FALSE` as alternative-specification sensitivity, and retained `5/46` pairwise `X+Y` Cox and executable Table S5 (`141` edges) parser. |

---

## 3. Issue #32 Milestone 2 — Full 10-Study Traceable Cluster Rollout (2026-12-28)

Following independent adversarial clearance of Milestone 1 (`case_04` pilot, private `science-buddy` commit `ee38b5c`), Milestone 2 backfilled the remaining **8 substantive dossiers** (`case_01`, `case_02`, `case_03`, `case_05`, `case_06`, `case_07`, `case_09`, `case_10`) and the **`case_08` abstention record** to the same traceable publication standard:

- Modularized `reproduce_audit.py` across all 9 substantive dossiers so each `analysis.ipynb` imports the same analysis functions and regenerates allowlist-validated `audit_metrics.json` and `intermediate_results.json` (`public_intermediates_v1` with cohort accounting, model settings/seeds, and typed `sensitivity_checks`).
- Flattened `case_07/audit_metrics.json` (`prc2_de_up_pct_*`, `viab_min_20uM_pct_*`) so all 9 substantive `audit_metrics.json` files enforce flat reviewed `allowed_metric_keys` registries with zero nested dicts.
- Authored reviewed `public_evidence_spec.json` (`public_evidence_v1`) with 1-to-1 claim-ID parity against `claims_metadata.json` v2.0, real SHA-256 input manifest bindings, curated challenges/negative controls, retained counterevidence, and root-relative `reproduction_command`s.
- Added structured `case_08/abstention.json` (`public_abstention_v1`) alongside `case_08/README.md` under `ALLOWED_ABSTENTION_FILENAMES`, explicitly documenting staged artifacts, missing clinical outcome linkage, and reopening criteria.
- Extended `traceable_publication_contract` in `configs/clusters/clinical_ml_biomarkers_v1.json` to cover all 9 substantive cases independently of observed files.

