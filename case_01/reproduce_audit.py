#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_01.

Reads public datasets from DATA_DIR (default: data/case_01/) and writes
deterministic metrics to audit_metrics.json in this directory.
"""
from __future__ import annotations

import io as _io
import json as _json
import os as _os
import re as _re
import sys as _sys
from contextlib import redirect_stdout as _redirect_stdout
from pathlib import Path

DATA_DIR = Path(
    _os.environ.get(
        "DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "case_01"),
    )
)


def run_audit(data_dir: Path | None = None) -> dict:
    """Run the full offline audit and write audit_metrics.json."""
    _d = Path(data_dir) if data_dir is not None else globals()["DATA_DIR"]
    _os.environ["DATA_DIR"] = str(_d)
    _buf = _io.StringIO()
    class _Tee:
        def write(self, s):
            _buf.write(s)
            return _sys.__stdout__.write(s)
        def flush(self):
            _sys.__stdout__.flush()
    with _redirect_stdout(_Tee()):
        # --- Begin verified audit computation ---
        import os, json, warnings
        from pathlib import Path
        import numpy as np
        import pandas as pd
        from scipy import stats
        from sklearn.preprocessing import StandardScaler
        from sklearn.linear_model import LogisticRegression
        from sklearn.model_selection import LeaveOneOut, GridSearchCV
        from sklearn.feature_selection import SelectKBest, f_classif
        from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
        from statsmodels.stats.multitest import multipletests

        warnings.filterwarnings('ignore')
        DATA_DIR = Path(os.environ['DATA_DIR'])
        OUT_PATH = Path(__file__).resolve().parent / 'evidence.json'

        # 1. Author LOOCV Table Audit (71/72 Claim + Liu PD1 Compression)
        loocv = pd.read_csv(DATA_DIR / 'NetBio/result/1_within_study_prediction/LOOCV_LogisticRegression_predictProba_False.txt', sep='\t')
        pred_df = pd.read_csv(DATA_DIR / 'NetBio/result/1_within_study_prediction/LOOCV_LogisticRegression_predictProba_False_PredictedResponse.txt', sep='\t')
        ctrls = ['PD1', 'PD-L1', 'CTLA4', 'PD1_PD-L1_CTLA4', 'CD8T1', 'CAF1', 'T_exhaust_Pos', 'TAM_M2_M1_Pos', 'all-TME-Bio']
        win_acc, win_f1, non_wins = 0, 0, []
        for st in ['Gide', 'Liu', 'Kim', 'IMvigor210']:
            nb_r = loocv[(loocv['study'] == st) & (loocv['test_type'] == 'NetBio')].iloc[0]
            for ct in ctrls:
                ct_r = loocv[(loocv['study'] == st) & (loocv['test_type'] == ct)].iloc[0]
                if nb_r['accuracy'] > ct_r['accuracy']:
                    win_acc += 1
                else:
                    non_wins.append((st, 'acc', ct, float(nb_r['accuracy']), float(ct_r['accuracy'])))
                if nb_r['F1'] > ct_r['F1']:
                    win_f1 += 1
                else:
                    non_wins.append((st, 'F1', ct, float(nb_r['F1']), float(ct_r['F1'])))
        loocv_wins = win_acc + win_f1
        loocv_win_rate = loocv_wins / 72.0

        liu_pd1_row = loocv[(loocv['study'] == 'Liu') & (loocv['test_type'] == 'PD1')].iloc[0]
        liu_pd1_acc = float(liu_pd1_row['accuracy'])
        liu_pd1_n = int(liu_pd1_row['TP'] + liu_pd1_row['TN'] + liu_pd1_row['FP'] + liu_pd1_row['FN'])
        liu_pd1_fish_p = float(stats.fisher_exact([[liu_pd1_row['TP'], liu_pd1_row['FN']], [liu_pd1_row['FP'], liu_pd1_row['TN']]])[1])
        liu_pd1_probs = pred_df[(pred_df['study'] == 'Liu') & (pred_df['test_type'] == 'PD1')]['pred_proba'].values

        # 2. Monte-Carlo CV Audit (Naive vs Nadeau-Bengio & BH-FDR)
        mc_df = pd.read_csv(DATA_DIR / 'NetBio/result/1_within_study_prediction/monteCarlo_testsize_0.2_LogisticRegression.txt', sep='\t')
        mc_sum = pd.read_csv(DATA_DIR / 'NetBio/result/1_within_study_prediction/summary_results_LogisticRegression_test_size_0.2.txt', sep='\t')
        mc_rows = []
        for r in mc_sum.itertuples():
            a = mc_df[(mc_df['study'] == r.study) & (mc_df['test_type'] == 'NetBio')].sort_values('iternum')[r.metric].values
            b = mc_df[(mc_df['study'] == r.study) & (mc_df['test_type'] == r.control)].sort_values('iternum')[r.metric].values
            d = a - b
            p_naive = float(stats.ttest_ind(a, b)[1])
            se_nb = float(np.sqrt((1.0 / len(d) + 0.25) * np.var(d, ddof=1)))
            p_nb = float(2.0 * stats.t.sf(abs(np.mean(d) / se_nb), df=len(d) - 1)) if se_nb > 0 else 1.0
            mc_rows.append((r.study, r.metric, r.control, float(np.mean(d)), p_naive, p_nb))
        mc_audit = pd.DataFrame(mc_rows, columns=['study', 'metric', 'control', 'mean_diff', 'p_naive', 'p_nb'])
        _, mc_audit['fdr_nb'], _, _ = multipletests(mc_audit['p_nb'], method='fdr_bh')
        mc_naive_better = int(((mc_audit['p_naive'] < 0.05) & (mc_audit['mean_diff'] > 0)).sum())
        mc_naive_worse = int(((mc_audit['p_naive'] < 0.05) & (mc_audit['mean_diff'] < 0)).sum())
        mc_nb_better = int(((mc_audit['p_nb'] < 0.05) & (mc_audit['mean_diff'] > 0)).sum())
        mc_nb_worse = int(((mc_audit['p_nb'] < 0.05) & (mc_audit['mean_diff'] < 0)).sum())
        mc_nb_fdr_better = int(((mc_audit['fdr_nb'] < 0.05) & (mc_audit['mean_diff'] > 0)).sum())

        # 3. Kim_et_al End-to-End Pathway Selection & Matrices
        kim_clin = pd.read_csv(DATA_DIR / 'NetBio/data/ImmunoTherapy/Kim_et_al/clinical.txt', sep='\t')
        kim_exp = pd.read_csv(DATA_DIR / 'NetBio/data/ImmunoTherapy/Kim_et_al/expression_mRNA.norm3.txt', sep='\t')
        kim_ssgsea = pd.read_csv(DATA_DIR / 'NetBio/data/ImmunoTherapy/ssgsea/Kim/msigdb_c2/ssgsea.txt', sep='\t')
        markers = pd.read_csv(DATA_DIR / 'NetBio/data/Marker_summary.txt', sep='\t')
        reactome = {}
        with open(DATA_DIR / 'NetBio/data/c2.all.v7.2.symbols.gmt') as fh:
            for line in fh:
                parts = line.strip().split('\t')
                if parts[0].startswith('REACTOME_'):
                    reactome[parts[0]] = parts[2:]

        kim_genes = set(kim_exp[kim_exp.columns[0]].astype(str))
        bdf = pd.read_csv(DATA_DIR / 'NetBio/result/0_data_collection_and_preprocessing/PD1.txt', sep='\t').dropna(subset=['gene_id'])
        b_genes = []
        for g in bdf.sort_values('propagate_score', ascending=False)['gene_id'].astype(str):
            if g in kim_genes and g not in b_genes:
                b_genes.append(g)
                if len(b_genes) >= 200:
                    break
        b_set = set(b_genes)
        pw_list = list(reactome.keys())
        pvals = [stats.hypergeom.sf(len((set(reactome[pw]) & kim_genes) & b_set) - 1, len(kim_genes), len(set(reactome[pw]) & kim_genes), len(b_set)) for pw in pw_list]
        _, qvals, _, _ = multipletests(pvals, method='holm-sidak')
        kim_nb_pws = {pw for pw, q in zip(pw_list, qvals) if q <= 0.01}

        kim_samples = [s for s in kim_clin['ID'].astype(str) if s in kim_ssgsea.columns and s in kim_exp.columns]
        y_kim = kim_clin.set_index('ID').loc[kim_samples, 'response'].values.astype(int)
        exp_mat = kim_exp.set_index(kim_exp.columns[0])[kim_samples]
        r_df = kim_ssgsea[kim_ssgsea[kim_ssgsea.columns[0]].isin(reactome.keys())].set_index(kim_ssgsea.columns[0])[kim_samples]
        all_pw = r_df.index.tolist()
        X_all = r_df.T.values.astype(float)
        nb_idx = [i for i, pw in enumerate(all_pw) if pw in kim_nb_pws]
        non_idx = [i for i, pw in enumerate(all_pw) if pw not in kim_nb_pws]
        pw_sizes = np.array([len(set(reactome[pw]) & kim_genes) for pw in all_pw])

        # 4. LOOCV & Statistical Test Helpers
        def loocv_gcv(X, y, scale_mode='whole', select_k=None):
            X_use = StandardScaler().fit_transform(X) if scale_mode == 'whole' else X.copy()
            preds, probs = np.zeros(len(y), dtype=int), np.zeros(len(y), dtype=float)
            c_grid = np.round(np.arange(0.1, 1.01, 0.1), 2)
            for tr, te in LeaveOneOut().split(X_use):
                Xtr, Xte, ytr = X_use[tr], X_use[te], y[tr]
                if scale_mode == 'infold':
                    sc = StandardScaler()
                    Xtr, Xte = sc.fit_transform(Xtr), sc.transform(Xte)
                if select_k is not None and select_k < Xtr.shape[1]:
                    skb = SelectKBest(f_classif, k=select_k)
                    Xtr, Xte = skb.fit_transform(Xtr, ytr), skb.transform(Xte)
                lr = LogisticRegression(class_weight='balanced', max_iter=1000, solver='lbfgs')
                gcv = GridSearchCV(lr, {'C': c_grid}, scoring='roc_auc', cv=5).fit(Xtr, ytr)
                preds[te[0]] = gcv.best_estimator_.predict(Xte)[0]
                probs[te[0]] = gcv.best_estimator_.predict_proba(Xte)[0, 1]
            tp = int(np.sum((y == 1) & (preds == 1))); tn = int(np.sum((y == 0) & (preds == 0)))
            fp = int(np.sum((y == 0) & (preds == 1))); fn = int(np.sum((y == 1) & (preds == 0)))
            p_f = float(stats.fisher_exact([[tp, fn], [fp, tn]])[1])
            return dict(acc=float(accuracy_score(y, preds)), f1=float(f1_score(y, preds)), auc=float(roc_auc_score(y, probs)), p_fish=p_f, preds=preds, probs=probs)

        def loocv_fast(X, y, C=0.1):
            preds, probs = np.zeros(len(y), dtype=int), np.zeros(len(y), dtype=float)
            for i in range(len(y)):
                tr = np.arange(len(y)) != i
                Xtr, Xte = X[tr], X[i:i + 1]
                mu, sd = Xtr.mean(0), Xtr.std(0)
                sd[sd == 0] = 1.0
                m = LogisticRegression(C=C, class_weight='balanced', max_iter=500, solver='lbfgs').fit((Xtr - mu) / sd, y[tr])
                preds[i] = m.predict((Xte - mu) / sd)[0]
                probs[i] = m.predict_proba((Xte - mu) / sd)[0, 1]
            return preds, probs

        def paired_boot_dauc(y, p1, p2, B=4000, seed=7):
            rr = np.random.default_rng(seed)
            diffs = []
            for _ in range(B):
                idx = rr.integers(0, len(y), len(y))
                if len(np.unique(y[idx])) < 2:
                    continue
                diffs.append(roc_auc_score(y[idx], p1[idx]) - roc_auc_score(y[idx], p2[idx]))
            diffs = np.array(diffs)
            obs = float(roc_auc_score(y, p1) - roc_auc_score(y, p2))
            lo, hi = np.percentile(diffs, [2.5, 97.5])
            p2s = float(min(2.0 * min((diffs <= 0).mean(), (diffs >= 0).mean()), 1.0))
            return obs, float(lo), float(hi), p2s

        def mcnemar_p(y, pr1, pr2):
            b = int(np.sum((pr1 == y) & (pr2 != y)))
            c = int(np.sum((pr1 != y) & (pr2 == y)))
            return b, c, float(stats.binomtest(min(b, c), b + c, 0.5).pvalue) if (b + c) > 0 else 1.0

        # 5. Execute Kim Benchmarks, Size-Matched Random-K Null & 1D Sign-Flip Proof
        res_nb_whole = loocv_gcv(X_all[:, nb_idx], y_kim, scale_mode='whole')
        res_nb_infold = loocv_gcv(X_all[:, nb_idx], y_kim, scale_mode='infold')
        res_skb_infold = loocv_gcv(X_all, y_kim, scale_mode='infold', select_k=len(nb_idx))

        pr_nb, pb_nb = loocv_fast(X_all[:, nb_idx], y_kim)
        pr_all, pb_all = loocv_fast(X_all, y_kim)
        pr_non, pb_non = loocv_fast(X_all[:, non_idx], y_kim)
        tex_gl = [g for g in markers[markers['Name'] == 'T_exhaust_Pos']['Gene_list'].values[0].split(':') if g in exp_mat.index]
        pr_tex, pb_tex = loocv_fast(exp_mat.loc[tex_gl].T.values.astype(float), y_kim)

        auc_nb_c01 = float(roc_auc_score(y_kim, pb_nb))
        auc_all_c01 = float(roc_auc_score(y_kim, pb_all))
        auc_non_c01 = float(roc_auc_score(y_kim, pb_non))
        auc_tex_c01 = float(roc_auc_score(y_kim, pb_tex))
        dauc_all, lo_all, hi_all, p_boot_all = paired_boot_dauc(y_kim, pb_nb, pb_all)
        dauc_non, lo_non, hi_non, p_boot_non = paired_boot_dauc(y_kim, pb_nb, pb_non)
        dauc_tex, lo_tex, hi_tex, p_boot_tex = paired_boot_dauc(y_kim, pb_nb, pb_tex)
        _, _, p_mcn_all = mcnemar_p(y_kim, pr_nb, pr_all)
        _, _, p_mcn_tex = mcnemar_p(y_kim, pr_nb, pr_tex)

        rng = np.random.default_rng(2025)
        qs = np.quantile(pw_sizes, [0, 0.25, 0.5, 0.75, 1.0])
        nb_q_cnt = [int(np.sum((pw_sizes[nb_idx] >= qs[q]) & (pw_sizes[nb_idx] < qs[q + 1] + (1 if q == 3 else 0)))) for q in range(4)]
        q_pools = [np.where((pw_sizes >= qs[q]) & (pw_sizes < qs[q + 1] + (1 if q == 3 else 0)))[0] for q in range(4)]
        sm_aucs = []
        for _ in range(80):
            idx = np.concatenate([rng.choice(q_pools[q], size=nb_q_cnt[q], replace=False) for q in range(4)])
            _, pb_r = loocv_fast(X_all[:, idx], y_kim)
            sm_aucs.append(roc_auc_score(y_kim, pb_r))
        sm_auc_mean = float(np.mean(sm_aucs))
        sm_auc_p_emp = float((np.sum(np.array(sm_aucs) >= auc_nb_c01) + 1) / (len(sm_aucs) + 1))

        # Kim PD-L1 1D LOOCV Sign-Flip & Pure Noise Simulation (Liu N=119, R=47, NR=72)
        x_pdl1 = StandardScaler().fit_transform(exp_mat.loc['CD274'].values.reshape(-1, 1))
        pdl1_raw_auc = float(roc_auc_score(y_kim, x_pdl1[:, 0]))
        pdl1_r, pdl1_raw_p = [float(v) for v in stats.pearsonr(x_pdl1[:, 0], y_kim)]
        pr_pdl1, pb_pdl1 = loocv_fast(x_pdl1, y_kim)
        pdl1_loocv_acc = float(accuracy_score(y_kim, pr_pdl1))
        pdl1_loocv_auc = float(roc_auc_score(y_kim, pb_pdl1))

        y_liu_sim = np.array([1] * 47 + [0] * 72)
        sim_accs, sim_aucs = [], []
        for _ in range(30):
            xs = rng.normal(size=(119, 1))
            xs = (xs - xs.mean()) / xs.std()
            ps, pbs = loocv_fast(xs, y_liu_sim)
            sim_accs.append(accuracy_score(y_liu_sim, ps))
            sim_aucs.append(roc_auc_score(y_liu_sim, pbs))

        # 6. Print Human-Readable Side-by-Side Summary
        print('=== VERIFICATION SUMMARY: KONG ET AL. (NETBIO, NAT COMMUN 2022) ===', flush=True)
        print(f'Model A (Author LOOCV Table 71/72 Check)  : wins={loocv_wins}/72 ({loocv_win_rate:.4f}), acc={win_acc}/36, F1={win_f1}/36, non_wins={non_wins}', flush=True)
        print(f'Model B (MC CV Naive Unpaired t-test)     : sig_better={mc_naive_better}/72 ({mc_naive_better/72:.4f}), sig_worse={mc_naive_worse}/72', flush=True)
        print(f'Model C (MC CV Nadeau-Bengio Corrected)   : sig_better={mc_nb_better}/72 ({mc_nb_better/72:.4f}), BH_FDR_sig={mc_nb_fdr_better}/72 ({mc_nb_fdr_better/72:.4f}), sig_worse={mc_nb_worse}/72', flush=True)
        print(f'Model D (Kim NetBio GCV whole-scale, K={len(nb_idx)}): acc={res_nb_whole["acc"]:.4f}, F1={res_nb_whole["f1"]:.4f}, AUC={res_nb_whole["auc"]:.4f}, Fisher_p={res_nb_whole["p_fish"]:.2e}, N={len(y_kim)}', flush=True)
        print(f'Model E (Kim NetBio GCV in-fold scale)    : acc={res_nb_infold["acc"]:.4f}, F1={res_nb_infold["f1"]:.4f}, AUC={res_nb_infold["auc"]:.4f}, Fisher_p={res_nb_infold["p_fish"]:.2e}, N={len(y_kim)}', flush=True)
        print(f'Model F (Kim SelectKBest K=292 in-fold)   : acc={res_skb_infold["acc"]:.4f}, F1={res_skb_infold["f1"]:.4f}, AUC={res_skb_infold["auc"]:.4f}, Fisher_p={res_skb_infold["p_fish"]:.2e}, N={len(y_kim)}', flush=True)
        print(f'Model G (Kim NetBio vs All-Reactome C=0.1): NB_AUC={auc_nb_c01:.4f}, All_AUC={auc_all_c01:.4f}, dAUC={dauc_all:+.4f} [{lo_all:+.4f},{hi_all:+.4f}], boot_p={p_boot_all:.4f}, McNemar_p={p_mcn_all:.4f}', flush=True)
        print(f'Model H (Kim NetBio vs Non-NetBio C=0.1)  : NB_AUC={auc_nb_c01:.4f}, Non_AUC={auc_non_c01:.4f}, dAUC={dauc_non:+.4f} [{lo_non:+.4f},{hi_non:+.4f}], boot_p={p_boot_non:.4f}', flush=True)
        print(f'Model I (Kim Size-Matched RandK, 80 draws): mean_AUC={sm_auc_mean:.4f}, p_emp={sm_auc_p_emp:.4f}', flush=True)
        print(f'Model J (Kim NetBio vs T_exhaust_Pos)     : NB_AUC={auc_nb_c01:.4f}, Tex_AUC={auc_tex_c01:.4f}, dAUC={dauc_tex:+.4f} [{lo_tex:+.4f},{hi_tex:+.4f}], boot_p={p_boot_tex:.4f}, McNemar_p={p_mcn_tex:.4f}', flush=True)
        print(f'Model K (Kim PD-L1 1D LOOCV Sign-Flip)    : raw_AUC={pdl1_raw_auc:.4f} (r={pdl1_r:+.3f}, p={pdl1_raw_p:.3f}) -> LOOCV_acc={pdl1_loocv_acc:.4f}, LOOCV_AUC={pdl1_loocv_auc:.4f}', flush=True)
        print(f'Model L (Liu PD1 Author & Pure Noise Sim) : Liu_acc={liu_pd1_acc:.4f} (p={liu_pd1_fish_p:.2e}), prob_range=[{liu_pd1_probs.min():.4f},{liu_pd1_probs.max():.4f}], std={liu_pd1_probs.std():.4f}; Noise_min_acc={min(sim_accs):.4f}, min_AUC={min(sim_aucs):.4f}', flush=True)

        # 7. Emit Standardized EvidenceEnvelope v2.0 (evidence.json)
        def r6(x): return round(float(x), 6)
        ev_items = [
            dict(evidence_id='ev_loocv_wins', claim_id='claim_primary_overall', domain='ml', model_or_test_name='Author LOOCV win-rate audit across 4 cohorts x 9 controls x 2 metrics', metric_name='proportion', metric_value=r6(loocv_win_rate), p_value=None, n=72, estimand='Fraction of 72 LOOCV accuracy/F1 comparisons where NetBio strictly exceeds controls', evidence_origin='computed'),
            dict(evidence_id='ev_mc_naive_sig', claim_id='claim_primary_overall', domain='ml', model_or_test_name='Monte-Carlo CV naive unpaired t-test (100x 80/20 splits)', metric_name='proportion', metric_value=r6(mc_naive_better / 72.0), p_value=None, n=72, estimand='Fraction of 72 Monte-Carlo comparisons significantly better under naive unpaired t-test', evidence_origin='computed'),
            dict(evidence_id='ev_mc_nb_sig', claim_id='claim_primary_overall', domain='ml', model_or_test_name='Monte-Carlo CV Nadeau-Bengio corrected resampled t-test (n_test/n_train=0.25)', metric_name='proportion', metric_value=r6(mc_nb_better / 72.0), p_value=None, n=72, estimand='Fraction of 72 Monte-Carlo comparisons significantly better after Nadeau-Bengio variance correction (p<0.05)', evidence_origin='computed'),
            dict(evidence_id='ev_mc_nb_fdr', claim_id='claim_primary_overall', domain='ml', model_or_test_name='Monte-Carlo CV Nadeau-Bengio corrected t-test with BH-FDR<0.05', metric_name='proportion', metric_value=r6(mc_nb_fdr_better / 72.0), p_value=None, n=72, estimand='Fraction of 72 Monte-Carlo comparisons significantly better after Nadeau-Bengio + BH-FDR<0.05', evidence_origin='computed'),
            dict(evidence_id='ev_kim_nb_infold', claim_id='claim_secondary_kim_repro', domain='ml', model_or_test_name='Kim_et_al PD1-NetBio (K=292) LOOCV LogisticRegression with in-fold StandardScaler & 5-fold GCV', metric_name='auc', metric_value=r6(res_nb_infold['auc']), p_value=r6(res_nb_infold['p_fish']), n=len(y_kim), estimand='Leakage-free LOOCV ROC AUC of PD1-NetBio on Kim_et_al gastric cancer cohort', evidence_origin='computed'),
            dict(evidence_id='ev_kim_nb_c01', claim_id='claim_secondary_kim_repro', domain='ml', model_or_test_name='Kim_et_al PD1-NetBio (K=292, C=0.1, in-fold) vs All-Reactome & size-matched Random-K null', metric_name='auc', metric_value=r6(auc_nb_c01), p_value=r6(p_boot_all), n=len(y_kim), estimand='In-fold LOOCV ROC AUC of PD1-NetBio (C=0.1); paired bootstrap p vs All-Reactome', evidence_origin='computed'),
            dict(evidence_id='ev_kim_all_c01', claim_id='claim_secondary_kim_repro', domain='ml', model_or_test_name='Kim_et_al All-Reactome (K=1554, C=0.1, in-fold) LOOCV LogisticRegression', metric_name='auc', metric_value=r6(auc_all_c01), p_value=r6(p_boot_all), n=len(y_kim), estimand='In-fold LOOCV ROC AUC of All-Reactome baseline (C=0.1)', evidence_origin='computed'),
            dict(evidence_id='ev_kim_tex_c01', claim_id='claim_primary_overall', domain='ml', model_or_test_name='Kim_et_al T_exhaust_Pos (p=46, C=0.1, in-fold) paired comparison against PD1-NetBio', metric_name='auc', metric_value=r6(auc_tex_c01), p_value=r6(p_boot_tex), n=len(y_kim), estimand='In-fold LOOCV ROC AUC of T_exhaust_Pos control; paired bootstrap p vs PD1-NetBio', evidence_origin='computed'),
            dict(evidence_id='ev_kim_pdl1_loocv', claim_id='claim_secondary_inverse_target', domain='ml', model_or_test_name='Kim_et_al PD-L1 (CD274) 1D balanced LOOCV sign-flip artifact check', metric_name='auc', metric_value=r6(pdl1_loocv_auc), p_value=r6(pdl1_raw_p), n=len(y_kim), estimand='1D balanced LOOCV ROC AUC of null PD-L1 expression (raw AUC=0.470, Pearson p=0.396)', evidence_origin='computed'),
            dict(evidence_id='ev_liu_pd1_loocv', claim_id='claim_secondary_inverse_target', domain='ml', model_or_test_name='Liu_et_al PD1 author LOOCV accuracy & compressed probability audit', metric_name='accuracy', metric_value=r6(liu_pd1_acc), p_value=r6(liu_pd1_fish_p), n=liu_pd1_n, estimand='Author LOOCV accuracy of 1D PD1 model on Liu melanoma cohort (probs compressed in [0.474,0.511])', evidence_origin='computed'),
        ]
        ev_map = {e['evidence_id']: e['metric_value'] for e in ev_items}

        evidence = {
            'schema_version': '2.0',
            'case_id': 'case_01',
            'execution_status': 'ok',
            'claims': [
                dict(claim_id='claim_primary_overall', text='NetBio-based ML consistently and significantly outperforms conventional ICI biomarkers (drug targets and TME markers) across 4 cohorts in within-study LOOCV (71/72 comparisons) and Monte-Carlo CV (70/72 better or equal; 55/72 significantly better).', evidence_origin='reported', claim_importance='primary'),
                dict(claim_id='claim_secondary_kim_repro', text='In Kim et al. (N=45), PD1-seeded NetBio selects 292 Reactome pathways and achieves accurate LOOCV prediction superior to unguided/data-driven pathway baselines.', evidence_origin='reported', claim_importance='secondary'),
                dict(claim_id='claim_secondary_inverse_target', text='Single-gene drug target expression (PD1 in Liu et al., PD-L1 in Kim et al.) is inversely predictive of ICI response in LOOCV.', evidence_origin='reported', claim_importance='secondary'),
            ],
            'evidence_items': ev_items,
            'findings': [
                dict(finding_id='f_loocv_71_72', claim_id='claim_primary_overall', evidence_ids=['ev_loocv_wins'], referenced_field='metric_value', claimed_value=ev_map['ev_loocv_wins'], claimed_operator='=', relationship='supports_claim', materiality='material', scope='headline'),
                dict(finding_id='f_mc_nb_collapse', claim_id='claim_primary_overall', evidence_ids=['ev_mc_nb_sig'], referenced_field='metric_value', claimed_value=ev_map['ev_mc_nb_sig'], claimed_operator='=', relationship='weakens_claim', materiality='material', scope='headline'),
                dict(finding_id='f_mc_fdr_collapse', claim_id='claim_primary_overall', evidence_ids=['ev_mc_nb_fdr'], referenced_field='metric_value', claimed_value=ev_map['ev_mc_nb_fdr'], claimed_operator='=', relationship='weakens_claim', materiality='material', scope='sensitivity'),
                dict(finding_id='f_kim_vs_tex', claim_id='claim_primary_overall', evidence_ids=['ev_kim_tex_c01'], referenced_field='metric_value', claimed_value=ev_map['ev_kim_tex_c01'], claimed_operator='=', relationship='weakens_claim', materiality='material', scope='sensitivity'),
                dict(finding_id='f_kim_infold_repro', claim_id='claim_secondary_kim_repro', evidence_ids=['ev_kim_nb_infold'], referenced_field='metric_value', claimed_value=ev_map['ev_kim_nb_infold'], claimed_operator='=', relationship='supports_claim', materiality='material', scope='sensitivity'),
                dict(finding_id='f_kim_vs_all_reactome', claim_id='claim_secondary_kim_repro', evidence_ids=['ev_kim_nb_c01'], referenced_field='metric_value', claimed_value=ev_map['ev_kim_nb_c01'], claimed_operator='=', relationship='supports_claim', materiality='material', scope='sensitivity'),
                dict(finding_id='f_kim_pdl1_signflip', claim_id='claim_secondary_inverse_target', evidence_ids=['ev_kim_pdl1_loocv'], referenced_field='metric_value', claimed_value=ev_map['ev_kim_pdl1_loocv'], claimed_operator='=', relationship='refutes_claim', materiality='material', scope='auxiliary'),
                dict(finding_id='f_liu_pd1_artifact', claim_id='claim_secondary_inverse_target', evidence_ids=['ev_liu_pd1_loocv'], referenced_field='metric_value', claimed_value=ev_map['ev_liu_pd1_loocv'], claimed_operator='=', relationship='weakens_claim', materiality='material', scope='auxiliary'),
            ],
            'numeric_assertions': [
                dict(assertion_id='na_loocv_wins', metric_family='proportion', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_loocv_wins'], referenced_field='metric_value', evidence_id='ev_loocv_wins', source_reference='LOOCV_LogisticRegression_predictProba_False.txt', entity_label='NetBio LOOCV strict win rate (71/72)'),
                dict(assertion_id='na_mc_naive_sig', metric_family='proportion', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_mc_naive_sig'], referenced_field='metric_value', evidence_id='ev_mc_naive_sig', source_reference='monteCarlo_testsize_0.2_LogisticRegression.txt', entity_label='Monte-Carlo CV naive unpaired t-test significant win rate (55/72)'),
                dict(assertion_id='na_mc_nb_sig', metric_family='proportion', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_mc_nb_sig'], referenced_field='metric_value', evidence_id='ev_mc_nb_sig', source_reference='monteCarlo_testsize_0.2_LogisticRegression.txt', entity_label='Monte-Carlo CV Nadeau-Bengio corrected significant win rate (21/72)'),
                dict(assertion_id='na_mc_nb_fdr', metric_family='proportion', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_mc_nb_fdr'], referenced_field='metric_value', evidence_id='ev_mc_nb_fdr', source_reference='monteCarlo_testsize_0.2_LogisticRegression.txt', entity_label='Monte-Carlo CV Nadeau-Bengio + BH-FDR significant win rate (10/72)'),
                dict(assertion_id='na_kim_nb_infold', metric_family='auc', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_kim_nb_infold'], referenced_field='metric_value', evidence_id='ev_kim_nb_infold', source_reference='Kim_et_al expression/ssGSEA in-fold LOOCV GCV', entity_label='Kim_et_al PD1-NetBio leakage-free LOOCV AUC'),
                dict(assertion_id='na_kim_nb_c01', metric_family='auc', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_kim_nb_c01'], referenced_field='metric_value', evidence_id='ev_kim_nb_c01', source_reference='Kim_et_al PD1-NetBio in-fold LOOCV C=0.1', entity_label='Kim_et_al PD1-NetBio LOOCV AUC (C=0.1)'),
                dict(assertion_id='na_kim_all_c01', metric_family='auc', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_kim_all_c01'], referenced_field='metric_value', evidence_id='ev_kim_all_c01', source_reference='Kim_et_al All-Reactome in-fold LOOCV C=0.1', entity_label='Kim_et_al All-Reactome LOOCV AUC (C=0.1)'),
                dict(assertion_id='na_kim_tex_c01', metric_family='auc', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_kim_tex_c01'], referenced_field='metric_value', evidence_id='ev_kim_tex_c01', source_reference='Kim_et_al T_exhaust_Pos in-fold LOOCV C=0.1', entity_label='Kim_et_al T_exhaust_Pos LOOCV AUC (C=0.1)'),
                dict(assertion_id='na_kim_pdl1_loocv', metric_family='auc', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_kim_pdl1_loocv'], referenced_field='metric_value', evidence_id='ev_kim_pdl1_loocv', source_reference='Kim_et_al CD274 1D balanced LOOCV', entity_label='Kim_et_al PD-L1 1D LOOCV sign-flip AUC'),
                dict(assertion_id='na_liu_pd1_loocv', metric_family='accuracy', quantity_role='executed_empirical_result', origin='computed', value=ev_map['ev_liu_pd1_loocv'], referenced_field='metric_value', evidence_id='ev_liu_pd1_loocv', source_reference='LOOCV_LogisticRegression_predictProba_False.txt', entity_label='Liu_et_al PD1 author LOOCV accuracy'),
                dict(assertion_id='na_derived_dauc_all', metric_family='auc', quantity_role='derived_calculation', origin='derived', value=r6(ev_map['ev_kim_nb_c01'] - ev_map['ev_kim_all_c01']), referenced_field='metric_value', source_evidence_ids=['ev_kim_nb_c01', 'ev_kim_all_c01'], derivation_formula='difference', source_reference='Kim_et_al paired LOOCV comparison', entity_label='Kim_et_al dAUC (PD1-NetBio minus All-Reactome)'),
                dict(assertion_id='na_derived_dauc_tex', metric_family='auc', quantity_role='derived_calculation', origin='derived', value=r6(ev_map['ev_kim_nb_c01'] - ev_map['ev_kim_tex_c01']), referenced_field='metric_value', source_evidence_ids=['ev_kim_nb_c01', 'ev_kim_tex_c01'], derivation_formula='difference', source_reference='Kim_et_al paired LOOCV comparison', entity_label='Kim_et_al dAUC (PD1-NetBio minus T_exhaust_Pos)'),
                dict(assertion_id='na_derived_mc_drop', metric_family='proportion', quantity_role='derived_calculation', origin='derived', value=r6(ev_map['ev_mc_naive_sig'] - ev_map['ev_mc_nb_sig']), referenced_field='metric_value', source_evidence_ids=['ev_mc_naive_sig', 'ev_mc_nb_sig'], derivation_formula='difference', source_reference='Monte-Carlo CV Nadeau-Bengio audit', entity_label='Drop in Monte-Carlo CV significant win rate after Nadeau-Bengio correction'),
                dict(assertion_id='na_paper_loocv_71_72', metric_family='proportion', quantity_role='paper_reported_result', origin='reported', value=r6(71.0 / 72.0), referenced_field='metric_value', source_reference='Kong et al. 2022 Results Fig 2h-o', entity_label='Paper-reported LOOCV win rate (71/72)'),
            ],
        }
        OUT_PATH.write_text(json.dumps(evidence, indent=2))

        metrics = {
            'loocv_wins_of_72': loocv_wins,
            'mc_naive_sig_better_of_72': mc_naive_better,
            'mc_naive_sig_worse_of_72': mc_naive_worse,
            'mc_nadeau_bengio_sig_better_of_72': mc_nb_better,
            'mc_nadeau_bengio_fdr_better_of_72': mc_nb_fdr_better,
            'mc_nadeau_bengio_sig_worse_of_72': mc_nb_worse,
            'kim_n': int(len(y_kim)),
            'kim_netbio_n_pathways': int(len(nb_idx)),
            'kim_netbio_whole_acc': r6(res_nb_whole['acc']),
            'kim_netbio_whole_auc': r6(res_nb_whole['auc']),
            'kim_netbio_infold_acc': r6(res_nb_infold['acc']),
            'kim_netbio_infold_f1': r6(res_nb_infold['f1']),
            'kim_netbio_infold_auc': r6(res_nb_infold['auc']),
            'kim_netbio_infold_fisher_p': r6(res_nb_infold['p_fish']),
            'kim_selectkbest_infold_auc': r6(res_skb_infold['auc']),
            'kim_netbio_c01_auc': r6(auc_nb_c01),
            'kim_all_reactome_c01_auc': r6(auc_all_c01),
            'kim_dauc_vs_all_reactome': r6(dauc_all),
            'kim_dauc_vs_all_boot_p': r6(p_boot_all),
            'kim_dauc_vs_non_netbio': r6(dauc_non),
            'kim_dauc_vs_non_boot_p': r6(p_boot_non),
            'kim_size_matched_randk_mean_auc': r6(sm_auc_mean),
            'kim_size_matched_randk_p_emp': r6(sm_auc_p_emp),
            'kim_texhaust_c01_auc': r6(auc_tex_c01),
            'kim_dauc_vs_texhaust': r6(dauc_tex),
            'kim_dauc_vs_texhaust_boot_p': r6(p_boot_tex),
            'kim_mcnemar_p_vs_texhaust': r6(p_mcn_tex),
            'kim_pdl1_raw_auc': r6(pdl1_raw_auc),
            'kim_pdl1_raw_pearson_p': r6(pdl1_raw_p),
            'kim_pdl1_loocv_acc': r6(pdl1_loocv_acc),
            'kim_pdl1_loocv_auc': r6(pdl1_loocv_auc),
            'liu_pd1_loocv_acc': r6(liu_pd1_acc),
            'liu_pd1_prob_min': r6(liu_pd1_probs.min()),
            'liu_pd1_prob_max': r6(liu_pd1_probs.max()),
            'liu_pd1_prob_std': r6(liu_pd1_probs.std()),
            'noise_sim_liu_min_loocv_acc': r6(min(sim_accs)),
            'noise_sim_liu_min_loocv_auc': r6(min(sim_aucs)),
        }
        print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)
        # --- End verified audit computation ---
    _ev_tmp = Path(__file__).resolve().parent / "evidence.json"
    if _ev_tmp.exists():
        _ev_tmp.unlink()
    _pm = {}
    _m = _re.search(r"PROOF_METRICS_JSON:\s*(\{.*\})", _buf.getvalue())
    if _m:
        _pm = _json.loads(_m.group(1))
    else:
        _pm = dict(locals().get("proof_metrics") or locals().get("metrics") or {})
    for _drop_k in ("evidence_json", "evidence_json_written", "elapsed_s"):
        _pm.pop(_drop_k, None)
    (Path(__file__).resolve().parent / "audit_metrics.json").write_text(
        _json.dumps(_pm, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(f"Wrote audit_metrics.json ({len(_pm)} top-level keys)", flush=True)
    return _pm


if __name__ == "__main__":
    run_audit()
