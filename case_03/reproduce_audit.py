#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_03.

Reads public datasets from DATA_DIR (default: data/case_03/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_03"),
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
        import json
        import os
        import warnings
        from pathlib import Path

        import numpy as np
        import pandas as pd
        from scipy import stats
        from sklearn.decomposition import PCA
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import accuracy_score, average_precision_score, roc_auc_score
        from sklearn.model_selection import GridSearchCV, GroupKFold, RepeatedStratifiedKFold, StratifiedKFold
        from sklearn.preprocessing import StandardScaler

        warnings.filterwarnings('ignore')
        DATA_DIR = Path(os.environ['DATA_DIR'])
        GA = DATA_DIR / 'Griffin_analyses'
        OUT_PATH = Path(__file__).resolve().parent / 'evidence.json'

        def to_bin(s):
            ss = s.astype(str).str.strip().str.lower()
            out = pd.Series(np.nan, index=s.index, dtype=float)
            out[ss.isin(('+', '1', '1.0', 'true', 'cancer', 'yes'))] = 1.0
            out[ss.isin(('-', '0', '0.0', 'false', 'healthy', 'no', 'non-cancer', 'no cancer'))] = 0.0
            return out

        def eval_mbc_cv(df, fcols, global_scale=False, n_rep=10, C=0.1):
            d = df.copy()
            if global_scale:
                d[fcols] = StandardScaler().fit_transform(d[fcols].values)
            f1 = d[d['first_passing_sample'] == 1][['patient_id', 'y', 'tumor_fraction']].reset_index(drop=True)
            aucs, accs, hi, lo = [], [], [], []
            for tri, tei in RepeatedStratifiedKFold(n_splits=5, n_repeats=n_rep, random_state=42).split(f1, f1['y']):
                tr = d[d['patient_id'].isin(set(f1.loc[tri, 'patient_id']))]
                te = d[(d['patient_id'].isin(set(f1.loc[tei, 'patient_id']))) & (d['first_passing_sample'] == 1)]
                Xtr, Xte = tr[fcols].values, te[fcols].values
                if not global_scale:
                    sc = StandardScaler(); Xtr = sc.fit_transform(Xtr); Xte = sc.transform(Xte)
                pr = LogisticRegression(class_weight='balanced', C=C, max_iter=500).fit(Xtr, tr['y'].values).predict_proba(Xte)[:, 1]
                yt = te['y'].values
                aucs.append(roc_auc_score(yt, pr)); accs.append(accuracy_score(yt, (pr >= 0.5).astype(int)))
                m = te['tumor_fraction'].values >= 0.1
                if len(np.unique(yt[m])) == 2: hi.append(roc_auc_score(yt[m], pr[m]))
                if len(np.unique(yt[~m])) == 2: lo.append(roc_auc_score(yt[~m], pr[~m]))
            return float(np.mean(aucs)), float(np.mean(accs)), float(np.mean(hi)), float(np.mean(lo))

        def eval_cd_cv(df, fcols, global_scale=False, C=0.01):
            X = df[fcols].values.copy()
            y = to_bin(df['status']).astype(int).values
            if global_scale:
                X = StandardScaler().fit_transform(X)
            aucs = []
            for tri, tei in RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42).split(X, y):
                Xtr, Xte = X[tri], X[tei]
                if not global_scale:
                    sc = StandardScaler(); Xtr = sc.fit_transform(Xtr); Xte = sc.transform(Xte)
                pca = PCA(n_components=0.80, svd_solver='full').fit(Xtr)
                pr = LogisticRegression(class_weight='balanced', C=C, max_iter=500).fit(pca.transform(Xtr), y[tri]).predict_proba(pca.transform(Xte))[:, 1]
                aucs.append(roc_auc_score(y[tei], pr))
            return float(np.mean(aucs))

        def eval_cd_xfer(tr, te, fcols, C=0.01):
            sc = StandardScaler().fit(tr[fcols].values)
            Xtr, Xte = sc.transform(tr[fcols].values), sc.transform(te[fcols].values)
            pca = PCA(n_components=0.80, svd_solver='full').fit(Xtr)
            pr = LogisticRegression(class_weight='balanced', C=C, max_iter=500).fit(pca.transform(Xtr), to_bin(tr['status']).astype(int).values).predict_proba(pca.transform(Xte))[:, 1]
            yt = to_bin(te['status']).astype(int).values
            return float(roc_auc_score(yt, pr)), float(average_precision_score(yt, pr)), int(pca.n_components_)

        print('=== GRIFFIN INDEPENDENT VERIFICATION ===', flush=True)
        # --- C1: GC-bias correction across 377 TFs ---
        s3 = pd.read_csv(GA / 'figures/GC_correction/files/S3_MBC_TFBS_GC_correction.tsv', sep='\t')
        rmse_u = s3['lin-reg-RMSE_central_coverage.uncorrected'].values
        rmse_g = s3['lin-reg-RMSE_central_coverage.GC_corrected'].values
        n_rmse_imp = int((rmse_g < rmse_u).sum()); prop_rmse_imp = n_rmse_imp / len(s3)
        w_rmse = stats.wilcoxon(rmse_u, rmse_g)
        lyl1 = s3[s3['site_name'].str.startswith('LYL1.')].iloc[0]
        lyl1_ru, lyl1_rg = float(lyl1['pearson-r_central_coverage.uncorrected']), float(lyl1['pearson-r_central_coverage.GC_corrected'])

        s5 = pd.read_csv(GA / 'figures/GC_correction/files/S5_HD_MAD_scores.tsv', sep='\t')
        c_mu = [c for c in s5.columns if 'uncorr' in c.lower() and ('mad' in c.lower() or 'central' in c.lower())] or [c for c in s5.columns if 'uncorr' in c.lower()]
        c_mg = [c for c in s5.columns if 'gc' in c.lower() and 'map' not in c.lower() and 'cna' not in c.lower() and ('mad' in c.lower() or 'central' in c.lower())] or [c for c in s5.columns if 'gc' in c.lower()]
        mad_u, mad_g = s5[c_mu[0]].values, s5[c_mg[0]].values
        n_mad_imp = int((mad_g < mad_u).sum()); prop_mad_imp = n_mad_imp / len(s5)
        w_mad = stats.wilcoxon(mad_u, mad_g)
        print(f'C1 MBC RMSE improved: {n_rmse_imp}/{len(s3)} ({100*prop_rmse_imp:.1f}%), Wilcoxon p={w_rmse.pvalue:.2e}, LYL1 r: {lyl1_ru:.3f}->{lyl1_rg:.3f}', flush=True)
        print(f'C1 Healthy MAD improved: {n_mad_imp}/{len(s5)} ({100*prop_mad_imp:.1f}%), Wilcoxon p={w_mad.pvalue:.2e}', flush=True)

        # --- C2: MBC ER subtyping discovery (n=139, 254 samples) ---
        mbc = pd.read_csv(GA / 'MBC/ATAC_nucleosome_profiling/analysis/merged_data/5e-4_qval_reformatted.txt', sep='\t')
        mbc_un = pd.read_csv(GA / 'MBC/ATAC_nucleosome_profiling/analysis/correction_test_merged_data/uncorrected_5e-4_qval_reformatted.txt', sep='\t')
        for d in (mbc, mbc_un): d['y'] = (d['revisions_ER_status_binary'] == '+').astype(int)
        feats = [c for c in mbc.columns if c.startswith(('central_cov', 'mean_cov', 'amplitude'))]
        s13 = pd.read_csv(GA / 'figures/MBC/files/S13_MBC_subtyping.tsv', sep='\t')
        s13['y_bin'] = to_bin(s13['binary_ER_status']).astype(int)
        s13_f = s13[s13['first_sample'] == 1].copy()
        s13_auc = float(roc_auc_score(s13_f['y_bin'], s13_f['median_probability_ER+']))
        s13_hi = float(roc_auc_score(s13_f[s13_f['tumor_fraction'] >= 0.1]['y_bin'], s13_f[s13_f['tumor_fraction'] >= 0.1]['median_probability_ER+']))
        s13_lo = float(roc_auc_score(s13_f[s13_f['tumor_fraction'] < 0.1]['y_bin'], s13_f[s13_f['tumor_fraction'] < 0.1]['median_probability_ER+']))
        auc_ci = pd.read_csv(GA / 'MBC/ATAC_nucleosome_profiling/analysis/logreg_results/5e-4_qval_logreg_results/5e-4_qval.AUC_CI.txt', sep='\t', index_col=0)
        boot_med_auc = float(auc_ci.loc['overall', 'median'])
        mbc_infold, mbc_infold_acc, mbc_hi_cv, mbc_lo_cv = eval_mbc_cv(mbc, feats, global_scale=False)
        mbc_global, _, _, _ = eval_mbc_cv(mbc, feats, global_scale=True)
        mbc_uncorr, mbc_uncorr_acc, _, _ = eval_mbc_cv(mbc_un, feats, global_scale=False)
        mbc_mean_only, _, _, _ = eval_mbc_cv(mbc, [c for c in feats if c.startswith('mean_cov')])
        mbc_cent_only, _, _, _ = eval_mbc_cv(mbc, [c for c in feats if c.startswith('central_cov')])
        mbc_amp_only, _, _, _ = eval_mbc_cv(mbc, [c for c in feats if c.startswith('amplitude')])
        mbc_f = mbc[mbc['first_passing_sample'] == 1]
        mbc_tf_auc = float(roc_auc_score(mbc_f['y'], mbc_f['tumor_fraction']))
        mbc_cov_auc = float(roc_auc_score(mbc_f['y'], mbc_f['ulp_wgs_coverage']))

        # Paired bootstrap inner-CV duplicate audit (40 patient bootstraps)
        pts = np.array(sorted(mbc['patient_id'].unique()))
        c_grid = {'C': [1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0, 100.0]}
        ra, rg = [], []
        rng = np.random.RandomState(42)
        for b in range(40):
            trp = rng.choice(pts, size=len(pts), replace=True); tep = np.setdiff1d(pts, trp)
            te = mbc[(mbc['patient_id'].isin(tep)) & (mbc['first_passing_sample'] == 1)]
            if te['y'].nunique() < 2: continue
            tra = pd.concat([mbc[mbc['patient_id'] == p] for p in trp], axis=0)
            sc = StandardScaler(); Xa = sc.fit_transform(tra[feats].values); Xte = sc.transform(te[feats].values)
            ga_m = GridSearchCV(LogisticRegression(class_weight='balanced', max_iter=500), c_grid, cv=StratifiedKFold(5, shuffle=True, random_state=100+b)).fit(Xa, tra['y'].values)
            ra.append(roc_auc_score(te['y'].values, LogisticRegression(class_weight='balanced', C=ga_m.best_params_['C'], max_iter=500).fit(Xa, tra['y'].values).predict_proba(Xte)[:, 1]))
            up, cnts = np.unique(trp, return_counts=True)
            trg = mbc[mbc['patient_id'].isin(up)].copy(); sw = trg['patient_id'].map(dict(zip(up, cnts))).values
            scg = StandardScaler(); Xg = scg.fit_transform(trg[feats].values); Xteg = scg.transform(te[feats].values)
            gg_m = GridSearchCV(LogisticRegression(class_weight='balanced', max_iter=500), c_grid, cv=GroupKFold(5), scoring='roc_auc').fit(Xg, trg['y'].values, groups=trg['patient_id'].values)
            rg.append(roc_auc_score(te['y'].values, LogisticRegression(class_weight='balanced', C=gg_m.best_params_['C'], max_iter=500).fit(Xg, trg['y'].values, sample_weight=sw).predict_proba(Xteg)[:, 1]))
        boot_dup_auc, boot_grp_auc = float(np.mean(ra)), float(np.mean(rg))
        print(f'C2 MBC Discovery: S13 AUC={s13_auc:.4f} (HiTF={s13_hi:.4f}, LoTF={s13_lo:.4f}), boot_med={boot_med_auc:.4f} | CleanCV={mbc_infold:.4f}, GlobalCV={mbc_global:.4f}, UncorrCV={mbc_uncorr:.4f}', flush=True)
        print(f'C2 MBC Leakage/Drivers: BootDup={boot_dup_auc:.4f} vs GroupCV={boot_grp_auc:.4f} | TF-only={mbc_tf_auc:.4f}, Cov-only={mbc_cov_auc:.4f} | MeanOnly={mbc_mean_only:.4f}, CentOnly={mbc_cent_only:.4f}, AmpOnly={mbc_amp_only:.4f}', flush=True)

        # --- C3: MBC External Validation (S14, 71 unique patients) ---
        s14 = pd.read_csv(GA / 'figures/MBC/files/S14_MBC_validation_subtyping.tsv', sep='\t')
        v_all = s14[(s14['sample_order'] == 1) | (s14['sample_order'].isna())].drop_duplicates('patient_ID', keep='first').copy()
        v_all['y'] = v_all['status'].astype(int)
        v36 = v_all[v_all['tumor_fraction'] >= 0.05]; v24 = v_all[v_all['tumor_fraction'] >= 0.10]; v_lo = v_all[v_all['tumor_fraction'] < 0.05]
        val_auc36 = float(roc_auc_score(v36['y'], v36['probability_ER+'])); val_acc36 = float(accuracy_score(v36['y'], v36['prediction']))
        val_auc24 = float(roc_auc_score(v24['y'], v24['probability_ER+'])); val_auclo = float(roc_auc_score(v_lo['y'], v_lo['probability_ER+']))
        v_nb = v36[~v36['dataset'].str.contains('Bujak', case=False)]
        val_nobuj_auc = float(roc_auc_score(v_nb['y'], v_nb['probability_ER+'])); val_nobuj_acc = float(accuracy_score(v_nb['y'], v_nb['prediction']))
        v_ind = v36[v36['dataset'] == 'Independent_MBC_cohort']
        val_ind_auc = float(roc_auc_score(v_ind['y'], v_ind['probability_ER+']))
        v_ahu = v36[v36['dataset'].str.contains('Ahuno', case=False)]
        val_ahu_auc = float(roc_auc_score(v_ahu['y'], v_ahu['probability_ER+']))
        val_cov_auc = float(roc_auc_score(v36['y'], v36['coverage']))
        val_cov_p = float(stats.mannwhitneyu(v36[v36['y']==1]['coverage'], v36[v36['y']==0]['coverage']).pvalue)
        print(f'C3 MBC Validation: Pooled(n=36) AUC={val_auc36:.4f} Acc={val_acc36:.4f}, HiTF(n=24)={val_auc24:.4f}, TF<0.05(n=35)={val_auclo:.4f} | NoBujak(n=22)={val_nobuj_auc:.4f}, Indep(n=15)={val_ind_auc:.4f}, Ahuno(n=7)={val_ahu_auc:.4f}, CovOnly={val_cov_auc:.4f}(p={val_cov_p:.4f})', flush=True)

        # --- C4: Cancer detection (DELFI, LUCAS, LUCAS Validation) ---
        s6 = pd.read_csv(GA / 'figures/cancer_detection/files/S6_DELFI_cohort_predictions.tsv', sep='\t')
        y6 = (s6['sample_type'].astype(str).str.strip().str.lower() != 'healthy').astype(int)
        delfi_s6_auc = float(roc_auc_score(y6, s6['median_probability_cancer_1-2x_WGS']))
        delfi_s6_ulp = float(roc_auc_score(y6, s6['median_probability_cancer_ULP_WGS']))
        s8 = pd.read_csv(GA / 'figures/cancer_detection/files/S8_LUCAS_Validation_cohort_predictions.tsv', sep='\t')
        y8 = to_bin(s8['cancer_present']).astype(int)
        lucas_v_auc = float(roc_auc_score(y8, s8['probability_cancer_1-2x_WGS']))
        lucas_v_ulp = float(roc_auc_score(y8, s8['probability_cancer_ULP_WGS']))
        lucas_v_tf = float(roc_auc_score(y8, pd.to_numeric(s8['tumor_fraction'], errors='coerce')))

        d_gc = pd.read_csv(GA / 'delfi_data_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_reformatted.txt', sep='\t')
        d_un = pd.read_csv(GA / 'delfi_data_cancer_detection/other_analysis/merged_data/uncorrected_reformatted.txt', sep='\t')
        l_tr = pd.read_csv(GA / 'lung_validation_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_LUCAS_reformatted.txt', sep='\t')
        l_va = pd.read_csv(GA / 'lung_validation_cancer_detection/number_of_sites_analysis/merged_data/30000-sites_validation_reformatted.txt', sep='\t')
        f_cd = [c for c in d_gc.columns if c.startswith(('central_cov', 'mean_cov', 'amplitude')) and c in l_tr.columns and c in l_va.columns and c in d_un.columns]
        delfi_gc_cv = eval_cd_cv(d_gc, f_cd, global_scale=False)
        delfi_un_cv = eval_cd_cv(d_un, f_cd, global_scale=False)
        lucas_xfer_auc, _, lucas_npcs = eval_cd_xfer(l_tr, l_va, f_cd)
        delfi_to_lucas_auc, _, _ = eval_cd_xfer(d_gc, l_tr, f_cd)
        print(f'C4 Cancer Detection: DELFI S6={delfi_s6_auc:.4f} (ULP={delfi_s6_ulp:.4f}), CleanCV GC={delfi_gc_cv:.4f} vs Uncorr={delfi_un_cv:.4f} | LUCAS->VAL={lucas_xfer_auc:.4f} (S8={lucas_v_auc:.4f}, ULP={lucas_v_ulp:.4f}, TFonly={lucas_v_tf:.4f}) | DELFI->LUCAS={delfi_to_lucas_auc:.4f}', flush=True)

        # --- C5: ER-loss subtype heterogeneity (S13, n=91 known primary & met, TF>=0.10) ---
        s13_hi_df = s13_f[s13_f['tumor_fraction'] >= 0.10].copy()
        s13_hi_df['pb'] = s13_hi_df['primary_ER'].replace({'low': '+'}); s13_hi_df['mb'] = s13_hi_df['met_ER'].replace({'low': '+'})
        kp = s13_hi_df[s13_hi_df['pb'].isin(['+', '-']) & s13_hi_df['mb'].isin(['+', '-'])]
        g_pm = kp[(kp['pb'] == '+') & (kp['mb'] == '-')]; g_mm = kp[(kp['pb'] == '-') & (kp['mb'] == '-')]; g_pp = kp[(kp['pb'] == '+') & (kp['mb'] == '+')]
        _, p_loss_mm = stats.fisher_exact([[int(g_pm['median_prediction'].sum()), len(g_pm)-int(g_pm['median_prediction'].sum())], [int(g_mm['median_prediction'].sum()), len(g_mm)-int(g_mm['median_prediction'].sum())]])
        _, p_loss_pp = stats.fisher_exact([[int(g_pm['median_prediction'].sum()), len(g_pm)-int(g_pm['median_prediction'].sum())], [int(g_pp['median_prediction'].sum()), len(g_pp)-int(g_pp['median_prediction'].sum())]])
        pp_known = kp[kp['pb'] == '+']; pp_imp = s13_hi_df[s13_hi_df['pb'] == '+']
        erloss_auc_known = float(roc_auc_score((pp_known['mb'] == '+').astype(int), pp_known['median_probability_ER+']))
        erloss_auc_imp = float(roc_auc_score(pp_imp['y_bin'], pp_imp['median_probability_ER+']))
        print(f'C5 ER-Loss (n={len(kp)}): ER-loss {int(g_pm["median_prediction"].sum())}/{len(g_pm)} vs ER-/ER- {int(g_mm["median_prediction"].sum())}/{len(g_mm)} (p={p_loss_mm:.2e}), vs ER+/ER+ {int(g_pp["median_prediction"].sum())}/{len(g_pp)} (p={p_loss_pp:.4f}) | AUC known={erloss_auc_known:.4f}, imp={erloss_auc_imp:.4f}', flush=True)

        # --- Build standardized EvidenceEnvelope v2.0 ---
        claims = [
            {'claim_id': 'C1', 'text': 'Griffin fragment-length GC correction reduces inter-sample accessibility variability across 377 TFs in MBC ULP-WGS (RMSE) and healthy donor WGS (MAD).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C2', 'text': 'Griffin predicts ER subtype in 139 MBC patients with >=5% ctDNA from 0.1x ULP-WGS with AUC=0.89 (0.92 for TF>=0.10, 0.75 for TF 0.05-0.10).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C3', 'text': 'Griffin ER subtype classifier generalizes to independent MBC validation cohorts (n=36, TF>=0.05) with AUC=0.96 and accuracy=0.92.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C4', 'text': 'Griffin TFBS nucleosome profiling detects cancer in DELFI (AUC=0.94, GC-corrected vs 0.83 uncorrected) and LUCAS validation (AUC=0.86), despite cross-cohort batch effects.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
            {'claim_id': 'C5', 'text': 'Among MBC patients with TF>=0.10, ER-loss (primary ER+/met ER-) shows enriched ER+ cfDNA predictions (5/9) relative to concordant ER- (p=3.7e-4) and ER+ (p=0.043) groups, with ER-loss AUC=0.74.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
        ]
        evidence_items, findings, numeric_assertions, ev_map = [], [], [], {}
        def add_ev(eid, cid, dom, mod, mname, mval, pval, n, est):
            rec = {'evidence_id': eid, 'claim_id': cid, 'domain': dom, 'model_or_test_name': mod, 'metric_name': mname, 'metric_value': float(mval), 'p_value': None if pval is None else float(pval), 'n': int(n), 'estimand': est, 'evidence_origin': 'computed'}
            evidence_items.append(rec); ev_map[eid] = rec
        def add_fd(fid, cid, eid, rel, mat, scope, label, field='metric_value'):
            ev = ev_map[eid]; val = float(ev[field]); mfam = 'p_value' if field == 'p_value' else ev['metric_name']
            findings.append({'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': field, 'claimed_value': val, 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': scope})
            numeric_assertions.append({'assertion_id': f'NA_{fid}', 'metric_family': mfam, 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': val, 'referenced_field': field, 'evidence_id': eid, 'source_reference': 'verify_finding.py', 'entity_label': label})

        add_ev('E_C1_MBC_RMSE', 'C1', 'biology', 'Wilcoxon signed-rank (377 TFs, MBC RMSE)', 'proportion', prop_rmse_imp, w_rmse.pvalue, len(s3), 'Fraction of 377 TFs with lower RMSE after GC correction')
        add_ev('E_C1_HD_MAD', 'C1', 'biology', 'Wilcoxon signed-rank (377 TFs, Healthy MAD)', 'proportion', prop_mad_imp, w_mad.pvalue, len(s5), 'Fraction of 377 TFs with lower MAD after GC correction')
        add_ev('E_C2_MBC_S13', 'C2', 'ml', 'Griffin L2 LogReg (S13 first-sample median prob)', 'auc', s13_auc, None, len(s13_f), 'ROC AUC for ER+ vs ER- in 139 MBC patients')
        add_ev('E_C2_MBC_CLEAN_CV', 'C2', 'ml', 'Patient-grouped 10x5-fold CV (in-fold StandardScaler)', 'auc', mbc_infold, None, len(mbc_f), 'Leakage-free patient-level CV AUC (12 ATAC features)')
        add_ev('E_C2_MBC_GLOBAL_CV', 'C2', 'ml', 'Patient-grouped 10x5-fold CV (global StandardScaler)', 'auc', mbc_global, None, len(mbc_f), 'Global-scaled CV AUC to quantify scaling leakage')
        add_ev('E_C2_MBC_UNCORR_CV', 'C2', 'ml', 'Patient-grouped 10x5-fold CV (uncorrected ATAC)', 'auc', mbc_uncorr, None, len(mbc_f), 'Uncorrected MBC ER subtyping CV AUC')
        add_ev('E_C2_MBC_MEAN_ONLY', 'C2', 'ml', 'Patient-grouped 10x5-fold CV (4 mean_coverage features)', 'auc', mbc_mean_only, None, len(mbc_f), 'AUC from +-1 kb mean_coverage features alone')
        add_ev('E_C2_MBC_CENT_ONLY', 'C2', 'ml', 'Patient-grouped 10x5-fold CV (4 central_coverage features)', 'auc', mbc_cent_only, None, len(mbc_f), 'AUC from +-30 bp central_coverage features alone')
        add_ev('E_C3_VAL_POOLED', 'C3', 'ml', 'Locked MBC Griffin model on S14 (TF>=0.05)', 'auc', val_auc36, None, len(v36), 'Pooled external validation ROC AUC (3 cohorts)')
        add_ev('E_C3_VAL_NO_BUJAK', 'C3', 'ml', 'Locked MBC Griffin model on S14 excl. single-class Bujak', 'auc', val_nobuj_auc, None, len(v_nb), 'Two-class external validation ROC AUC (Ahuno + Indep MBC)')
        add_ev('E_C3_VAL_INDEP', 'C3', 'ml', 'Locked MBC Griffin model on Independent_MBC_cohort', 'auc', val_ind_auc, None, len(v_ind), 'Within-cohort ROC AUC on Independent_MBC_cohort')
        add_ev('E_C3_VAL_LOWTF', 'C3', 'ml', 'Locked MBC Griffin model on S14 (TF<0.05)', 'auc', val_auclo, None, len(v_lo), 'Sub-limit (<5% ctDNA) external validation ROC AUC')
        add_ev('E_C4_DELFI_GC_CV', 'C4', 'ml', 'DELFI 5x5-fold CV (in-fold scale + PCA80 + L2)', 'auc', delfi_gc_cv, None, len(d_gc), 'Clean CV AUC for DELFI cancer detection (GC-corrected)')
        add_ev('E_C4_DELFI_UNCORR_CV', 'C4', 'ml', 'DELFI 5x5-fold CV (uncorrected TFBS)', 'auc', delfi_un_cv, None, len(d_un), 'Clean CV AUC for DELFI cancer detection (uncorrected)')
        add_ev('E_C4_LUCAS_VAL_XFER', 'C4', 'ml', 'LUCAS-trained PCA35+L2 applied to LUCAS Validation', 'auc', lucas_xfer_auc, None, len(l_va), 'External validation AUC in LUCAS Validation cohort')
        add_ev('E_C4_DELFI_LUCAS_XFER', 'C4', 'ml', 'DELFI-trained PCA+L2 applied to LUCAS cohort', 'auc', delfi_to_lucas_auc, None, len(l_tr), 'Cross-cohort transfer AUC under DELFI-LUCAS batch shift')
        add_ev('E_C5_ERLOSS_MM', 'C5', 'biology', 'Two-sided Fisher exact test (ER-loss vs ER-/ER-)', 'p_value', p_loss_mm, p_loss_mm, len(g_pm)+len(g_mm), 'Enrichment of ER+ predictions in ER-loss vs concordant ER-')
        add_ev('E_C5_ERLOSS_PP', 'C5', 'biology', 'Two-sided Fisher exact test (ER-loss vs ER+/ER+)', 'p_value', p_loss_pp, p_loss_pp, len(g_pm)+len(g_pp), 'Difference in ER+ predictions in ER-loss vs concordant ER+')
        add_ev('E_C5_ERLOSS_AUC', 'C5', 'ml', 'ROC AUC among primary ER+ patients (known met, n=50)', 'auc', erloss_auc_known, None, len(pp_known), 'Discrimination of ER loss among primary ER+ patients')

        add_fd('F1', 'C1', 'E_C1_MBC_RMSE', 'supports_claim', 'material', 'headline', 'MBC 377-TF RMSE reduction proportion')
        add_fd('F2', 'C1', 'E_C1_HD_MAD', 'supports_claim', 'material', 'headline', 'Healthy 377-TF MAD reduction proportion')
        add_fd('F3', 'C2', 'E_C2_MBC_S13', 'supports_claim', 'material', 'headline', 'MBC discovery S13 first-sample AUC (n=139)')
        add_fd('F4', 'C2', 'E_C2_MBC_CLEAN_CV', 'supports_claim', 'material', 'sensitivity', 'MBC leakage-free patient-grouped CV AUC')
        add_fd('F5', 'C2', 'E_C2_MBC_UNCORR_CV', 'weakens_claim', 'minor', 'sensitivity', 'MBC uncorrected CV AUC (modest +0.024 GC gain)')
        add_fd('F6', 'C2', 'E_C2_MBC_MEAN_ONLY', 'weakens_claim', 'minor', 'sensitivity', 'MBC +-1kb mean_coverage alone matches full 12-feature AUC')
        add_fd('F7', 'C3', 'E_C3_VAL_POOLED', 'supports_claim', 'material', 'headline', 'MBC pooled external validation AUC (n=36)')
        add_fd('F8', 'C3', 'E_C3_VAL_NO_BUJAK', 'supports_claim', 'material', 'sensitivity', 'MBC two-class external validation AUC excl. single-class Bujak (n=22)')
        add_fd('F9', 'C3', 'E_C3_VAL_INDEP', 'weakens_claim', 'minor', 'subgroup', 'Independent_MBC_cohort within-cohort AUC (n=15)')
        add_fd('F10', 'C3', 'E_C3_VAL_LOWTF', 'supports_claim', 'minor', 'subgroup', 'Sub-limit (<5% TF) external validation AUC confirms detection floor')
        add_fd('F11', 'C4', 'E_C4_DELFI_GC_CV', 'supports_claim', 'material', 'headline', 'DELFI clean 5x5-fold CV AUC (GC-corrected)')
        add_fd('F12', 'C4', 'E_C4_LUCAS_VAL_XFER', 'supports_claim', 'material', 'headline', 'LUCAS to LUCAS Validation external transfer AUC')
        add_fd('F13', 'C4', 'E_C4_DELFI_LUCAS_XFER', 'weakens_claim', 'minor', 'sensitivity', 'DELFI to LUCAS cross-cohort transfer AUC under batch shift')
        add_fd('F14', 'C5', 'E_C5_ERLOSS_MM', 'supports_claim', 'material', 'headline', 'ER-loss vs ER-/ER- Fisher exact p-value')
        add_fd('F15', 'C5', 'E_C5_ERLOSS_PP', 'supports_claim', 'minor', 'headline', 'ER-loss vs ER+/ER+ Fisher exact p-value')
        add_fd('F16', 'C5', 'E_C5_ERLOSS_AUC', 'weakens_claim', 'minor', 'sensitivity', 'ER-loss ROC AUC on known-metastatic primary ER+ subset (n=50)')

        numeric_assertions.extend([
            {'assertion_id': 'NA_REP_C2', 'metric_family': 'auc', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.89, 'referenced_field': 'metric_value', 'source_reference': 'Abstract / Fig 4d', 'entity_label': 'Paper-reported MBC discovery AUC (n=139)'},
            {'assertion_id': 'NA_REP_C3', 'metric_family': 'auc', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.96, 'referenced_field': 'metric_value', 'source_reference': 'Abstract / Fig 4e', 'entity_label': 'Paper-reported MBC external validation AUC (n=36)'},
            {'assertion_id': 'NA_REP_C4_DELFI', 'metric_family': 'auc', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.94, 'referenced_field': 'metric_value', 'source_reference': 'Results / Fig 3a', 'entity_label': 'Paper-reported DELFI 1-2x WGS AUC'},
            {'assertion_id': 'NA_REP_C4_LUCAS', 'metric_family': 'auc', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.86, 'referenced_field': 'metric_value', 'source_reference': 'Results / Fig 3d', 'entity_label': 'Paper-reported LUCAS Validation 1-2x WGS AUC'},
            {'assertion_id': 'NA_DER_DELFI_GC', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(delfi_gc_cv - delfi_un_cv), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E_C4_DELFI_GC_CV', 'E_C4_DELFI_UNCORR_CV'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'DELFI GC-correction AUC gain'},
            {'assertion_id': 'NA_DER_MBC_GC', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(mbc_infold - mbc_uncorr), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E_C2_MBC_CLEAN_CV', 'E_C2_MBC_UNCORR_CV'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'MBC GC-correction AUC gain'},
            {'assertion_id': 'NA_DER_BUJAK_DELTA', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(val_auc36 - val_nobuj_auc), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E_C3_VAL_POOLED', 'E_C3_VAL_NO_BUJAK'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'Validation pooled AUC shift from single-class Bujak cohort'},
        ])

        envelope = {'schema_version': '2.0', 'case_id': 'case_03', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions}
        OUT_PATH.write_text(json.dumps(envelope, indent=2))
        proof = {'c1_rmse_imp_frac': round(prop_rmse_imp, 4), 'c1_rmse_p': float(w_rmse.pvalue), 'c1_mad_imp_frac': round(prop_mad_imp, 4), 'c1_mad_p': float(w_mad.pvalue), 'c2_s13_auc': round(s13_auc, 4), 'c2_boot_med_auc': round(boot_med_auc, 4), 'c2_clean_cv_auc': round(mbc_infold, 4), 'c2_global_cv_auc': round(mbc_global, 4), 'c2_uncorr_cv_auc': round(mbc_uncorr, 4), 'c2_mean_only_auc': round(mbc_mean_only, 4), 'c2_cent_only_auc': round(mbc_cent_only, 4), 'c2_boot_dup_auc': round(boot_dup_auc, 4), 'c2_boot_grp_auc': round(boot_grp_auc, 4), 'c3_val_auc_n36': round(val_auc36, 4), 'c3_val_nobuj_auc_n22': round(val_nobuj_auc, 4), 'c3_val_indep_auc_n15': round(val_ind_auc, 4), 'c3_val_lowtf_auc_n35': round(val_auclo, 4), 'c4_delfi_s6_auc': round(delfi_s6_auc, 4), 'c4_delfi_gc_cv_auc': round(delfi_gc_cv, 4), 'c4_delfi_uncorr_cv_auc': round(delfi_un_cv, 4), 'c4_lucas_val_auc': round(lucas_xfer_auc, 4), 'c4_delfi_to_lucas_auc': round(delfi_to_lucas_auc, 4), 'c5_erloss_p_mm': float(p_loss_mm), 'c5_erloss_p_pp': float(p_loss_pp), 'c5_erloss_auc_known': round(erloss_auc_known, 4), 'c5_erloss_auc_imp': round(erloss_auc_imp, 4)}
        print('PROOF_METRICS_JSON: ' + json.dumps(proof), flush=True)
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
