# Network-based machine learning approach to predict immunotherapy response in cancer patients

**Independent Audit Brief · `CASE_01`** — **Verdict: Fragile / Substantially Overstated**

*The gastric cancer model reproduces cleanly, but broad claims of beating standard biomarkers collapse under corrected testing.*

- **Paper:** Kong et al., Nature Communications (2022)
- **DOI:** [10.1038/s41467-022-31535-6](https://doi.org/10.1038/s41467-022-31535-6)
- **Full Text:** [PMC9240063](https://pmc.ncbi.nlm.nih.gov/articles/PMC9240063/)
- **Audit Date:** 2027-01-01
- **PDF Brief:** [case_01_audit_brief.pdf](./case_01_audit_brief.pdf)
- **Reproducibility Artifacts:** [`reproduce_audit.py`](./reproduce_audit.py) · [`audit_metrics.json`](./audit_metrics.json) · [`evidence.json`](./evidence.json) · [`intermediate_results.json`](./intermediate_results.json) · [`claims_metadata.json`](./claims_metadata.json) · [`make_figures.py`](./make_figures.py) · [`analysis.ipynb`](./analysis.ipynb) · [`explore.ipynb`](./explore.ipynb)

## Quickstart

```bash
uv sync --frozen
uv run python download_data.py --case case_01
uv run python case_01/reproduce_audit.py
uv run python case_01/make_figures.py
```

## Key Audit Metrics

| Metric | Result | Details |
| --- | --- | --- |
| **What held up** | `38/45 (84.4%)` | The rebuilt gastric cancer classifier reproduced cleanly (ranking score 0.81) and beat randomly chosen pathway groups. |
| **What shrank** | `55 → 21 → 10` | Across 72 saved comparisons, wins fell from 55 (76.4%) to 21 (29.2%) after overlap adjustment and 10 (13.9%) after multiple-testing control. |
| **Key head-to-head** | `No clear edge` | On the same 45 patients, the model showed no clear evidence of superiority or equivalence over an existing exhaustion marker. |

> [!WARNING]
> **What did we find?**
>
> The network-guided cancer model genuinely separated immunotherapy responders from non-responders in the 45-patient gastric cancer cohort (38 of 45 correct, ranking score 0.81) and outperformed randomly chosen groups of biological pathways. However, the headline claim that it consistently beats standard biomarkers weakens substantially once overlapping test splits and multiple comparisons are accounted for (55 → 21 → 10 of 72), and the testing method itself can produce below-chance scores for single-gene markers even on random inputs.
>
> **Choose how much detail you want**
>
> - [**Layer 0 — Plain-English Guide**](#layer-0--plain-english-guide-no-science-or-stats-background-needed) — Understand the study and our findings in everyday language.
> - [**Layer 1 — Executive Summary**](#layer-1--executive-summary-for-clinicians-editors--decision-makers) — Read the implications for clinicians, editors, and decision-makers.
> - [**Layer 2 — Methodological Walkthrough**](#layer-2--methodological-walkthrough-for-scientists-in-any-field) — Follow the scientific checks, overlap corrections, and simulations.
> - [**Layer 3 — Technical & Reproducibility Reference**](#layer-3--technical--reproducibility-reference-for-domain-specialists) — Examine the exact calculations, tables, and commands to reproduce the results.

## Layer 0 · Plain-English Guide (No Science or Stats Background Needed)

### What the study is trying to do

Immunotherapy drugs help a patient's own immune system attack cancer cells. They can produce dramatic, long-lasting responses, but only a minority of patients benefit, and the treatments carry real side effects and high costs.

Researchers wanted to build a better computer test to predict which patients will respond to immunotherapy before treatment starts. Instead of looking at just one or two genes, they mapped how proteins interact with each other inside cells, found biological pathways located close to the drug's target, and used those network-selected pathways to predict treatment response.

To judge what the study shows, it helps to separate **two distinct questions**:

1. **Does the network model work better than random guessing on its own?**
2. **Does it reliably beat simpler, already-published immune markers across multiple cancer cohorts?**

Our audit found that the first answer is yes in the one patient dataset with full gene measurements staged here, but the second claim—broad superiority over existing markers—is much weaker than reported.

### What was measured and how

The researchers started with tumor gene-activity measurements from cancer patients who later received immunotherapy. They grouped thousands of genes into biological pathways, then used a map of protein-to-protein connections to pick **292 pathways** sitting close to the immunotherapy drug target. A computer classifier then learned how those pathway scores differed between patients whose tumors shrank (responders) and those whose tumors did not (non-responders).

What was available for our independent audit:

- **One rebuilt classifier on 45 gastric cancer patients** (12 responders and 33 non-responders), starting from the authors' deposited tumor gene-activity tables, pathway scores, and network propagation results.
- **Four saved cross-validation summary tables** covering four cancer cohorts (two melanoma cohorts, one gastric cancer cohort, and one bladder cancer cohort) across **72 head-to-head comparisons** against 9 simpler baseline markers on two scoring measures. Full patient-level gene tables for the other three cohorts were not included in the staged public repository.

It is important to note the difference between a **prognostic** marker (which predicts who lives longer regardless of treatment) and a **treatment-predictive** marker (which identifies who specifically benefits from a given drug). Because all 45 gastric cancer patients received immunotherapy without an untreated control arm, this dataset measures response association among treated patients rather than proving a treatment-specific benefit.

### Key concepts and numbers, explained

A few everyday definitions make the audit findings easy to follow:

| Concept or Term | What It Means in Plain English |
| --- | --- |
| **Biological pathway** | A team of genes that work together to carry out a specific cellular job, such as activating immune cells or repairing cell damage. |
| **Protein interaction network** | A wiring diagram showing which proteins physically connect or signal to one another inside a cell. Pathways close to a drug target on this map are hypothesized to be more relevant. |
| **Ranking score (0 to 1)** | A measure of how often a test gives a higher score to a true responder than to a non-responder, ranging from 0.0 to 1.0. A score of 0.50 is no better than flipping a coin; 1.00 is perfect separation; scores below 0.50 are possible and mean the test ranks non-responders higher than responders. |
| **Repeated random splits** | Splitting the same group of patients into 80% training and 20% testing 100 times in a row. Because the 100 splits reuse the exact same patients over and over, they are not 100 independent experiments. |
| **Overlap correction** | A statistical adjustment that accounts for the fact that repeated splits share most of the same patients. Without it, tiny random differences look falsely certain. |
| **Multiple-testing adjustment** | When you run 72 comparisons at once, some will look positive purely by luck. Adjusting for the number of tests prevents false alarms. |
| **Leave-one-out sign-flip quirk** | When a balanced computer test uses only a single weak measurement and holds out one patient at a time, removing that patient nudges the remaining group average in the opposite direction—making pure random noise score far below chance. |
| **Prognostic vs. predictive** | A prognostic marker reflects overall outlook; a predictive marker tells doctors whether one specific drug works better than an alternative. Single-arm treated cohorts cannot cleanly separate the two. |

### What our audit found

We rebuilt the gastric cancer classifier from the deposited pathway scores and network propagation results, and audited the saved 4-cohort comparison tables. Four findings stand out:

1. **The gastric cancer model genuinely works and beats random pathway groups.** When we fitted data scaling inside each outer training split on the 45 gastric cancer patients (12 responders, 33 non-responders), the network model correctly classified **38 of 45 patients (84.4% accuracy)** and achieved a **0.806 ranking score** (compared with **0.821** when scaling used all 45 patients at once). Under a fixed model setting (0.818), it also outperformed both all pathways combined and **80 randomly chosen pathway groups** of the same size—confirming a real biological signal in this cohort.
2. **Most claimed wins over standard markers shrink once repeated splits and multiple tests are corrected.** In the saved 4-cohort tables covering 72 comparisons, naive independent tests credited the model with **55 of 72 wins (76.4%)**. Switching to paired overlap-adjusted tests (assuming matching iterations reflect the same patient splits) cut wins to **21 of 72 (29.2%)**, and adjusting for running 72 tests at once left **10 of 72 (13.9%)**. (A separate single-run leave-one-out summary table showed higher point estimates in 71 of 72 pairs without split-level uncertainty.)
3. **No clear advantage over an existing immune-exhaustion marker.** Under the same fixed model setting on the 45 gastric cancer patients, the 292-pathway network model scored **0.818** versus **0.793** for a simpler published immune-exhaustion signature (a **+0.025** gap easily consistent with chance)—providing no clear evidence of superiority or equivalence.
4. **The testing method can produce below-chance scores even with random inputs.** In the paper, single-gene markers such as PD-L1 scored far below 0.50. We showed that a class-balanced single-feature leave-one-out test shifts the remaining group average opposite each held-out patient: Kim PD-L1 dropped from a near-chance raw ranking score of **0.470** to **0.061**, and in a separate set of **30 synthetic pure-noise trials** (distinct from the 80 random pathway draws), the same testing setup reached a minimum ranking score of **0.003**. This shows the testing method can produce extreme below-chance scores even with random inputs.

> [!NOTE]
> **What should I take away?**
>
> In the 45-patient gastric cancer cohort, the rebuilt network classifier captured a real immunotherapy response signal (38/45 correct, outer-fold ranking score 0.806) and outperformed 80 randomly chosen pathway groups.
>
> However, across 72 saved 4-cohort comparisons, claimed wins dropped from **55/72 (76.4%)** to **21/72 (29.2%)** after overlap adjustment and **10/72 (13.9%)** after multiple-testing control, and the model showed no clear evidence of superiority or equivalence over an existing exhaustion signature on the same 45 patients.
>
> Our verdict is **Fragile**. The method is biologically interesting, but the public evidence does not establish consistent superiority over simpler biomarkers.

## Layer 1 · Executive Summary (For Clinicians, Editors & Decision-Makers)

This audit independently re-evaluates *Kong et al.* (*Nature Communications*, 2022; PMC9240063), which uses protein-interaction network propagation (NetBio) to select pathway features for predicting immune checkpoint inhibitor (ICI) response. *Scope disclosure:* primary mRNA expression, deposited pathway scores, and network propagation outputs are staged only for **one rebuilt cohort** (Kim et al. gastric cancer, 45 patients: 12 responders, 33 non-responders), whereas 4-cohort within-study checks audit **four saved cross-validation summary tables** (Gide, Liu, Kim, and IMvigor210); cross-study melanoma and TCGA cohorts were not staged in the public repository.

### 1. Clinical and scientific question
Clinically, the study asks whether selecting biological pathways proximal to immunotherapy targets in a protein–protein interaction network yields a superior predictor of ICI response compared with conventional single-gene markers (such as PD-1, PD-L1, and CTLA-4) and established tumor-microenvironment signatures. Evaluating this claim requires separating **(a) internal predictive validity** within a treated cohort from **(b) comparative superiority** over simpler existing baselines.

### 2. What held up
- **Clean reproduction of the rebuilt Kim gastric cancer classifier:** Rebuilding the 292-pathway classifier from deposited pathway scores and propagation outputs—with feature scaling fitted in each outer training fold before inner 5-fold tuning—reproduces strong response separation (**38/45 correct [84.4% accuracy]**, outer-fold **AUROC 0.806**, F1 **0.667**), close to the whole-cohort scaled benchmark (**AUROC 0.821**).
- **Genuine advantage over untargeted and random pathway groups:** Under a fixed regularization comparison on the Kim cohort (**AUROC 0.818**), NetBio outperforms both all Reactome pathways combined (**0.720**) and **80 size-matched random pathway draws** (mean **0.721**, empirical p = 0.012), supporting real biological enrichment in this cohort.

### 3. What weakens the headline claim
- **Overlap and multiple-testing corrections shrink claimed wins (see Figure 1):** Across 72 comparisons in the saved 4-cohort cross-validation tables, naive independent tests credit NetBio with **55/72 (76.4%)** wins. Switching to paired overlap-adjusted tests (assuming matching iterations reflect corresponding splits) reduces wins to **21/72 (29.2%)**, and multiple-testing adjustment leaves **10/72 (13.9%)**. (The separate single-run leave-one-out summary shows 71/72 point-estimate wins without split-level uncertainty.)
- **No clear evidence of superiority or equivalence over an existing exhaustion signature:** Under the same fixed-regularization comparison on the 45 Kim patients, NetBio (**AUROC 0.818**) exceeds the published T-cell exhaustion signature (**AUROC 0.793**) by **+0.025** (p = **0.778**)—providing no clear evidence of either superiority or equivalence.
- **Single-feature leave-one-out testing can produce below-chance scores even on random inputs:** Class-balanced single-feature leave-one-out cross-validation shifts training class means opposite the held-out patient. On Kim PD-L1, a near-chance raw ranking score (**0.470**) drops to **0.061** (31.1% accuracy); in the saved Liu PD-1 table, accuracy is **6.7%** with predicted probabilities tightly clustered near 0.50. Across **30 separate synthetic Gaussian-noise trials**, the same testing method reaches a minimum AUROC of **0.003** (3.4% accuracy), showing this testing setup can produce extreme below-chance scores even with random inputs.

### 4. Clinical and editorial implications
For clinicians, network-propagated pathway selection is a promising research strategy, but these results do **not** show that a 292-pathway model offers a reliable clinical advantage over compact existing immune signatures such as the T-cell exhaustion signature—nor does a single-arm treated cohort distinguish treatment-predictive benefit from general prognosis. For editors and reviewers, comparative ML biomarker claims built on repeated random splits require overlap-adjusted variance estimators and multiple-testing control, and single-feature leave-one-out baselines should be checked for class-balancing sign-flip behavior.

### 5. What evidence would resolve the uncertainty
Resolving the Fragile verdict requires: (1) releasing primary expression and clinical matrices for all four cohorts so rebuilt classifiers and paired comparisons against compact signatures can be verified beyond Kim (N = 45), (2) pre-registered external cohort testing with frozen pathway weights and overlap-corrected inference, and (3) randomized or two-arm comparative cohorts to separate treatment-predictive value from general prognosis.

### Figure 1 · Plain-English Summary: Overlap & Multiple-Testing Corrections Cut Wins 55 → 21 → 10 of 72

![Figure 1 · Plain-English Summary: Overlap & Multiple-Testing Corrections Cut Wins 55 → 21 → 10 of 72](./figures/fig1_layer1_plain_english.png)

*Across 72 saved 4-cohort comparisons (100 repeated 80/20 splits, assuming matching iterations represent corresponding splits), switching from naive independent tests to paired overlap-adjusted tests cuts NetBio wins from 55/72 (76.4%) to 21/72 (29.2%), and multiple-testing adjustment leaves 10/72 (13.9%).*

> [!NOTE]
> **Why the Verdict Is 'Fragile' — Not 'Invalidated'**
>
> We assign **Fragile** because the rebuilt Kim PD1-NetBio classifier reproduces cleanly (38/45 correct [84.4%], outer-fold AUROC 0.806; whole-cohort scaled 0.821) and fixed-regularization NetBio (0.818) beats 80 size-matched random pathway draws (empirical p = 0.012). However, saved 4-cohort wins drop from **55/72 (76.4%)** to **21/72 (29.2%)** paired overlap-adjusted and **10/72 (13.9%)** after multiple-testing control, fixed-C head-to-head testing shows no clear superiority or equivalence over T-cell exhaustion (0.818 vs. 0.793, p = 0.778), and the 1D balanced-LOOCV method can produce extreme below-chance scores even with random inputs.

## Layer 2 · Methodological Walkthrough (For Scientists in Any Field)

This walkthrough details the four independent verification checks reproduced offline by `case_01/reproduce_audit.py` (`audit_metrics.json`) against the public `SBIlab/NetBio` repository (primary Kim N = 45 matrices and saved 4-cohort cross-validation tables; see Figure 2).

### Table 2.1 · Summary of Core Audit Checks and Sensitivity Tests

| Check / Benchmark | Cohort / Scope | Audit Result | Control / Stress Test | Status |
| --- | --- | --- | --- | --- |
| **Kim PD1-NetBio Outer-Fold** | Kim gastric (N = 45, K = 292) | Tuned AUROC **0.8056** (Acc **84.4%**, p = 4.9 × 10⁻⁴) | Fixed C = 0.1 (**0.8182**) beats All-Reactome (p = 0.040) & RandK (p = 0.012) | Holds |
| **Monte Carlo CV (72 Pairs)** | 4-cohort saved 80/20 splits | Naive **55/72 (76.4%)** → NB **21/72 (29.2%)** | BH-FDR corrected: **10/72 (13.9%)** (0 worse) | Fragile |
| **NetBio vs. T_exhaust_Pos** | Kim gastric (N = 45, C = 0.1) | 0.8182 vs. 0.7929 (**Δ = +0.0253**) | Bootstrap p = **0.778**; McNemar p = **1.000** | NS |
| **1D Balanced-LOOCV Artifact** | Kim PD-L1 & pure noise | Raw PD-L1 **0.470** → LOOCV **0.061** | Pure Gaussian noise min over 30 trials = **0.003** | Artifact |

### 1. Kim Gastric Cancer Rebuilt Classifier and Scaling-Scope Check
- **Question answered:** Does the rebuilt Kim PD1-NetBio classifier retain strong performance when feature standardization is moved inside each outer leave-one-out training fold, and does network propagation actually beat random pathway subsets of identical size?
- **Data used:** Matched mRNA expression, deposited Reactome ssGSEA pathway scores, deposited `PD1.txt` network propagation scores, and binary immunotherapy response labels for **1 rebuilt cohort of 45 Kim gastric cancer patients** (12 responders, 33 non-responders). Starting from the deposited `PD1.txt` propagation scores and ssGSEA pathway table, selecting the top 200 expressed genes and running Holm–Šidák hypergeometric enrichment (`q <= 0.01`) yields **K = 292** PD1-NetBio Reactome pathways.
- **What changed and why it matters:** In the baseline whole-cohort scaling workflow, feature standardization is computed across all 45 patients before cross-validation (AUROC **0.820707**, accuracy **38/45 = 84.4%**). Moving `StandardScaler` inside each outer leave-one-out training fold prior to inner 5-fold `GridSearchCV` over `C` in 0.1..1.0 avoids outer test-sample scaling leakage and yields AUROC **0.805556**, accuracy **38/45 (84.4%)**, F1 **0.6667**, and Fisher exact p = **4.91 × 10⁻⁴** (note: scaling is fitted once per outer training fold before inner 5-fold tuning, with no separate scaling refit inside each inner fold). By contrast, univariate `SelectKBest` (K = 292) inside outer folds achieves only AUROC **0.7197**.
- **Size-matched random-pathway control (80 draws):** To test whether network selection beats arbitrary pathway sets of the same count and gene-set size distribution, we evaluated fixed-regularization (`C = 0.1`) class-balanced logistic regression with in-fold scaling across **80 quartile-size-matched random 292-pathway draws**. Fixed-C NetBio (AUROC **0.818182**) exceeds All-Reactome (**0.7197**, Δ = +0.0985, paired bootstrap p = **0.040**), non-NetBio pathways (Δ = +0.1212, bootstrap p = **0.031**), and the 80 size-matched random draws (mean AUROC **0.7213**, empirical add-one p = **0.0123**).
- **Scope boundary:** This confirms a genuine signal in the 1 rebuilt Kim cohort (N = 45), whereas primary expression matrices for Gide, Liu, and IMvigor210 were not staged in the public repository; those cohorts are audited through the 4 saved cross-validation summary tables.

### 2. Overlap-Corrected Inference on Saved 4-Cohort Monte Carlo CV Tables
- **Question answered:** How many of NetBio's 72 reported Monte Carlo cross-validation wins survive once the correlation among overlapping 80/20 training/test splits and multiplicity across 72 comparisons are corrected?
- **Functional explanation before notation:** When researchers draw 100 random 80/20 splits from the same cohort, any two splits share roughly 64% of their training patients. Treating those 100 accuracy or F1 values as 100 independent observations severely underestimates the standard error and inflates t-statistics. The Nadeau–Bengio corrected paired t-test inflates the variance of paired split differences by `1/n_rep + n_test/n_train` (here `1/100 + 0.25 = 0.26` instead of `1/100 = 0.01`), accounting for shared patients across splits.
- **What happened:** Across the 72 cohort × baseline × metric pairs in the saved 4-cohort tables (Gide, Liu, Kim, IMvigor210; 9 baselines; accuracy and F1), naive two-sample t-tests yield **55/72 (76.4%)** significant NetBio wins (2 significantly worse). Switching to the Nadeau–Bengio corrected paired t-test (matching by study, iteration, and metric) reduces wins to **21/72 (29.2%)** nominally (0 worse), and adding Benjamini–Hochberg FDR control across all 72 comparisons leaves **10/72 (13.9%)**. Separately, in the saved single-run LOOCV summary table, NetBio has numerically higher point estimates in **71/72** pairs, which carries no split-level uncertainty.
- **Qualification:** The Nadeau–Bengio paired difference assumes each recorded iteration index represents the same 80/20 patient partition across NetBio and comparator models.

### 3. Head-to-Head Comparison Against `T_exhaust_Pos` on Kim (N = 45)
- **Question answered:** Does the 292-pathway NetBio model provide a statistically meaningful gain over an existing compact T-cell exhaustion gene signature (`T_exhaust_Pos`) on the same patients?
- **What happened:** Running both models under identical in-fold scaling and fixed `C = 0.1` LOOCV on Kim (N = 45), NetBio achieves AUROC **0.818182** versus **0.792929** for `T_exhaust_Pos` (ΔAUROC = **+0.025253**). A 4,000-draw two-sided paired patient bootstrap yields p = **0.7775**, and an exact McNemar test on binary classifications yields p = **1.0000**. This provides no clear evidence of either superiority or equivalence between NetBio and `T_exhaust_Pos` in this 45-patient cohort.

### 4. Mechanical Demonstration of the 1D Balanced-LOOCV Sign-Flip Artifact (30 Synthetic Trials)
- **Question answered:** Why can single-gene baselines such as Kim PD-L1 or Liu PD-1 exhibit extreme below-chance LOOCV performance (accuracy 6.7%–31.1%, AUROC 0.061)?
- **Functional explanation:** Suppose a single feature has zero true correlation with the outcome, so responders and non-responders have nearly identical means. When you leave out one responder with an above-average feature value, the remaining responders in the training fold now have a slightly *lower* mean than non-responders, causing a class-balanced 1D logistic regression to fit a *negative* slope and predict the held-out responder as a non-responder—and vice versa for every patient. The result is systematic anti-prediction on pure noise.
- **Observed & simulated demonstration:** On Kim PD-L1 (`CD274`), raw unmodeled AUROC is **0.4697** (Pearson p = **0.3961**, consistent with chance), yet 1D balanced LOOCV drops to AUROC **0.0606** and accuracy **31.1%**. In the authors' saved Liu PD-1 LOOCV output (N = 119; 47 responders, 72 non-responders), accuracy is **6.7%** while predicted probabilities all sit inside **0.4744–0.5110** (SD = **0.0054**). In a separate simulation of **30 synthetic standard-normal noise trials** matched to Liu's sample size and class balance (distinct from the 80 Kim random-pathway draws), the same testing setup reaches a minimum LOOCV AUROC of **0.0031** and accuracy of **3.4%**. While a noise minimum cannot prove the sole explanation for any specific marker, it demonstrates that the testing method can produce this pattern even with random inputs.

### Figure 2 · Kim Fixed-C (0.1) Comparisons vs. T_exhaust_Pos & 1D Balanced-LOOCV Sign-Flip Artifact

![Figure 2 · Kim Fixed-C (0.1) Comparisons vs. T_exhaust_Pos & 1D Balanced-LOOCV Sign-Flip Artifact](./figures/fig2_layer2_kim_and_loocv_artifact.png)

*Left (fixed C=0.1, N=45): Kim PD1-NetBio (0.818) beats All-Reactome (0.720, boot p=0.040) and 80 size-matched random pathway draws (mean 0.721, empirical p=0.012 with add-one correction) but shows no clear superiority or equivalence versus T_exhaust_Pos (0.793, boot p=0.778); dashed line shows separately evaluated outer-fold-scaled tuned NetBio (0.806). Right: Balanced 1D LOOCV collapses uninformative PD-L1 (0.470 → 0.061) and demonstrates that pure Gaussian noise can reach 0.003 (minimum across 30 separate synthetic trials).*

## Layer 3 · Technical & Reproducibility Reference (For Domain Specialists)

All computed metrics below are deterministically reproduced offline by `uv run --frozen python case_01/reproduce_audit.py` against `data/case_01/` (`SBIlab/NetBio`; SHA-256 checksums pinned in `data_manifest.json`) and written to `audit_metrics.json` (37 metrics) and `intermediate_results.json`.

### 1. Input Artifacts & Provenance
- **Manuscript:** Kong et al., *Nature Communications* (2022), DOI `10.1038/s41467-022-31535-6`, PMCID `PMC9240063`.
- **Deposited repository:** https://github.com/SBIlab/NetBio
- **Staged primary inputs:** `Kim_et_al/clinical.txt`, `expression_mRNA.norm3.txt`, `ssgsea/Kim/msigdb_c2/ssgsea.txt`, `Marker_summary.txt`, `c2.all.v7.2.symbols.gmt`, and `PD1.txt`.
- **Staged saved CV tables:** `LOOCV_LogisticRegression_predictProba_False.txt`, `..._PredictedResponse.txt`, `monteCarlo_testsize_0.2_LogisticRegression.txt`, and `summary_results_LogisticRegression_test_size_0.2.txt`.

### 2. Model Specifications, Resampling & Seeds
- **Estimator:** `LogisticRegression(class_weight='balanced', max_iter=1000, solver='lbfgs')`.
- **Outer-fold tuned LOOCV (`_loocv_gcv`):** Leave-one-out outer loop over Kim N = 45; `StandardScaler` fitted on each outer training fold (for `scale_mode='infold'`) prior to inner 5-fold `GridSearchCV` over `C = 0.1, 0.2, ..., 1.0` scoring `roc_auc`.
- **Fixed-regularization paired benchmarks (`_loocv_fast`):** Leave-one-out loop with in-fold mean/SD standardization and fixed `C = 0.1` across PD1-NetBio (K = 292), All-Reactome, non-NetBio Reactome, `T_exhaust_Pos`, and 80 quartile-size-matched random 292-pathway subsets (`np.random.default_rng(2025)`).
- **Paired inference:** Two-sided paired bootstrap ΔAUROC (`B = 4000`, `seed = 7`) and exact binomial McNemar test on binary LOOCV predictions.
- **Nadeau–Bengio Monte Carlo CV correction:** For 100 repeated 80/20 splits (`n_test / n_train = 0.25`), `SE_NB = sqrt((1/100 + 0.25) * Var(diff, ddof=1))`, two-sided t-test with `df = 99`, followed by Benjamini–Hochberg FDR across all 72 pairs.
- **Null 1D LOOCV simulation:** 30 independent draws of `X ~ N(0, 1)` sized to Liu (N = 119; 47 positive, 72 negative) using the continued `default_rng(2025)` stream, evaluated under `_loocv_fast(C=0.1)`.

### 3. Reproducible Commands & Unstaged Scope
```bash
uv sync --frozen
uv run --frozen python download_data.py --case case_01
uv run --frozen python case_01/reproduce_audit.py
uv run --frozen python case_01/make_figures.py
```
- **Unstaged artifacts:** Primary patient-level expression and ssGSEA matrices for Gide, Liu, IMvigor210, and cross-study melanoma/TCGA cohorts are not bundled in the staged `SBIlab/NetBio` data pack.

### Table 3.1 · Cohort Accounting and Analytical Scope

| Cohort / Artifact | Unit & Count | Events / Split | Role in Audit |
| --- | --- | --- | --- |
| Kim et al. gastric cancer | 45 patients (292 NetBio pathways) | 12 responders, 33 non-responders | End-to-end LOOCV, in-fold scaling, RandK null, `T_exhaust_Pos` & PD-L1 checks |
| Saved 4-cohort Monte Carlo CV | 72 pairs (4 cohorts × 9 controls × 2 metrics) | 100 repeated 80/20 splits per pair | Naive vs. Nadeau–Bengio variance correction and BH-FDR control |
| Saved Liu PD-1 LOOCV output | 119 patients | 47 responders, 72 non-responders | Audit of saved accuracy (6.7%) and probability spread (0.474–0.511) |
| Liu-sized Gaussian null simulation | 30 trials × 119 synthetic observations | 47 positive, 72 negative | Mechanical demonstration of 1D balanced-LOOCV sign-flip collapse (not patients) |

### Table 3.2 · Kim Gastric Cancer Pipeline & Paired Control Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Kim PD1-NetBio whole-cohort scaling | `kim_netbio_whole_auc` / `kim_netbio_whole_acc` | 0.820707 / 0.844444 | Author-style global scaling prior to LOOCV (N = 45, K = 292) |
| Kim PD1-NetBio outer-fold scaling | `kim_netbio_infold_auc` / `kim_netbio_infold_acc` | 0.805556 / 0.844444 | Outer-fold `StandardScaler`; `kim_netbio_infold_f1` = 0.666667, Fisher p = 0.000491 |
| Univariate `SelectKBest` (K = 292) | `kim_selectkbest_infold_auc` | 0.719697 | In-fold ANOVA F-test pathway selection baseline |
| Fixed-C (0.1) NetBio vs. All-Reactome | `kim_netbio_c01_auc` / `kim_all_reactome_c01_auc` | 0.818182 / 0.719697 | `kim_dauc_vs_all_reactome` = +0.098485 (`kim_dauc_vs_all_boot_p` = 0.040000) |
| Fixed-C NetBio vs. non-NetBio | `kim_dauc_vs_non_netbio` / `kim_dauc_vs_non_boot_p` | +0.121212 / 0.031000 | Paired 4,000-draw bootstrap against complementary Reactome pathways |
| Size-matched random-K null (80 draws) | `kim_size_matched_randk_mean_auc` / `kim_size_matched_randk_p_emp` | 0.721307 / 0.012346 | Quartile-size-matched 292-pathway draws (add-one empirical p) |
| Fixed-C NetBio vs. `T_exhaust_Pos` | `kim_texhaust_c01_auc` / `kim_dauc_vs_texhaust` | 0.792929 / +0.025253 | `kim_dauc_vs_texhaust_boot_p` = 0.777500; `kim_mcnemar_p_vs_texhaust` = 1.000000 |

### Table 3.3 · Saved 4-Cohort CV Corrections & 1D LOOCV Artifact Metrics (`audit_metrics.json`)

| Analysis | Metric Key | Computed Value | Specification & Interpretation |
| --- | --- | --- | --- |
| Saved LOOCV point-estimate wins | `loocv_wins_of_72` | 71 / 72 | 4 cohorts × 9 controls × 2 metrics (accuracy, F1) |
| Monte Carlo 80/20 naive t-test wins | `mc_naive_sig_better_of_72` / `mc_naive_sig_worse_of_72` | 55 / 72 (2 worse) | Unpaired t-test ignoring 80/20 split overlap (76.4% wins) |
| Nadeau–Bengio corrected wins (nominal) | `mc_nadeau_bengio_sig_better_of_72` / `mc_nadeau_bengio_sig_worse_of_72` | 21 / 72 (0 worse) | Overlap-adjusted variance factor `1/100 + 0.25` (29.2% wins) |
| Nadeau–Bengio + BH-FDR wins | `mc_nadeau_bengio_fdr_better_of_72` | 10 / 72 | FDR < 0.05 across 72 comparisons (13.9% wins) |
| Kim PD-L1 (`CD274`) raw vs. 1D LOOCV | `kim_pdl1_raw_auc` → `kim_pdl1_loocv_auc` | 0.469697 → 0.060606 | `kim_pdl1_raw_pearson_p` = 0.396093; `kim_pdl1_loocv_acc` = 0.311111 |
| Saved Liu PD-1 LOOCV output | `liu_pd1_loocv_acc` / `liu_pd1_prob_std` | 0.067227 / 0.005440 | Probabilities clustered in [0.474429, 0.510972] (`liu_pd1_prob_min` / `liu_pd1_prob_max`) |
| 30-trial Gaussian null (Liu N = 119) | `noise_sim_liu_min_loocv_auc` / `noise_sim_liu_min_loocv_acc` | 0.003103 / 0.033613 | Minimum observed across 30 zero-signal 1D balanced-LOOCV trials |
