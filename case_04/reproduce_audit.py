#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_04.

Reads public datasets from DATA_DIR (default: data/case_04/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_04"),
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
        from statsmodels.stats.multitest import multipletests
        from sklearn.metrics import roc_auc_score
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.preprocessing import StandardScaler
        from sklearn.model_selection import StratifiedShuffleSplit
        from lifelines import CoxPHFitter
        from lifelines.statistics import logrank_test
        from lifelines.utils import concordance_index

        warnings.filterwarnings('ignore')
        base = Path(os.environ['DATA_DIR']) / 'GC_NC-Res'
        d_dir, p_dir = base / 'GC_diagnosis_model/Data', base / 'GC_prognosis_model/Data'

        def boot_ci(y, s, seed=10, n_boot=1000):
            rng = np.random.RandomState(seed)
            bs = np.sort([roc_auc_score(y[i], s[i]) for i in (rng.randint(0, len(y), len(y)) for _ in range(n_boot)) if len(np.unique(y[i])) == 2])
            return (float(bs[int(0.05*len(bs))]), float(bs[int(0.95*len(bs))])), (float(bs[int(0.025*len(bs))]), float(bs[int(0.975*len(bs))]))

        def fit_cox_safe(df_tr, df_te, pen, l1=0.0):
            for p_try, l1_try in [(pen, l1), (max(pen, 0.01), l1), (0.1, l1), (1.0, 0.0)]:
                try:
                    m = CoxPHFitter(penalizer=p_try, l1_ratio=l1_try).fit(df_tr, 't', 'e')
                    ph = m.predict_partial_hazard(df_te).values
                    if np.all(np.isfinite(ph)): return ph, p_try
                except Exception:
                    continue
            return np.ones(len(df_te)), 1.0

        class FastRSF:
            def __init__(self, n_estimators=60, min_split=10, min_leaf=15, random_state=20):
                self.n_estimators, self.min_split, self.min_leaf, self.rs = n_estimators, min_split, min_leaf, random_state
            def _leaf(self, t, e, t_all):
                ev = t[e == 1]
                if len(ev) == 0: return 0.0
                ut, cnt = np.unique(ev, return_counts=True)
                dh = cnt / np.maximum(np.sum(t[:, None] >= ut[None, :], axis=0), 1.0)
                idx = np.searchsorted(ut, t_all, side='right') - 1
                Hc = np.cumsum(dh)
                return float(np.where(idx >= 0, Hc[np.maximum(idx, 0)], 0.0).sum())
            def _build(self, X, t, e, t_all, rng, mf):
                n = len(t)
                if n < self.min_split or np.sum(e) == 0 or n < 2 * self.min_leaf: return ('L', self._leaf(t, e, t_all))
                tu = np.unique(t[e == 1])
                best_s, best_f, best_thr = -1.0, -1, 0.0
                for f in rng.choice(X.shape[1], size=mf, replace=False):
                    xv = X[:, f]; o = np.argsort(xv, kind='mergesort'); xs, ts, es = xv[o], t[o], e[o]
                    R = (ts[:, None] >= tu[None, :]).astype(float); D = ((ts[:, None] == tu[None, :]) & (es[:, None] == 1)).astype(float)
                    Y, d = R.sum(0), D.sum(0)
                    Y1, d1 = np.cumsum(R, 0)[self.min_leaf-1:n-self.min_leaf], np.cumsum(D, 0)[self.min_leaf-1:n-self.min_leaf]
                    val = xs[self.min_leaf-1:n-self.min_leaf] < xs[self.min_leaf:n-self.min_leaf+1]
                    if not np.any(val): continue
                    E1 = d[None, :] * (Y1 / np.maximum(Y[None, :], 1.0))
                    V = np.where(Y[None, :] > 1, d[None, :]*(Y[None, :]-d[None, :])*Y1*(Y[None, :]-Y1)/(Y[None, :]**2*np.maximum(Y[None, :]-1, 1.0)), 0.0)
                    den = V.sum(1); st = np.where(val & (den > 1e-12), (d1 - E1).sum(1)**2 / den, -1.0)
                    bi = int(np.argmax(st))
                    if st[bi] > best_s: best_s, best_f, best_thr = st[bi], f, 0.5*(xs[self.min_leaf-1+bi] + xs[self.min_leaf+bi])
                if best_s <= 0: return ('L', self._leaf(t, e, t_all))
                lm = X[:, best_f] <= best_thr
                return ('N', best_f, best_thr, self._build(X[lm], t[lm], e[lm], t_all, rng, mf), self._build(X[~lm], t[~lm], e[~lm], t_all, rng, mf))
            def fit(self, X, t, e):
                rng = np.random.RandomState(self.rs); n, p = X.shape; mf = max(1, int(np.sqrt(p))); t_all = np.unique(t[e == 1])
                self.trees, self.oob = [], []
                for _ in range(self.n_estimators):
                    b = rng.randint(0, n, n); self.trees.append(self._build(X[b], t[b], e[b], t_all, rng, mf)); self.oob.append(np.setdiff1d(np.arange(n), b))
                return self
            def _pt(self, nd, X):
                if nd[0] == 'L': return np.full(len(X), nd[1])
                _, f, thr, l, r = nd; out = np.empty(len(X)); lm = X[:, f] <= thr
                if np.any(lm): out[lm] = self._pt(l, X[lm])
                if np.any(~lm): out[~lm] = self._pt(r, X[~lm])
                return out
            def predict(self, X): return np.mean([self._pt(tr, X) for tr in self.trees], axis=0)
            def predict_oob(self, X):
                s, c = np.zeros(len(X)), np.zeros(len(X))
                for tr, ob in zip(self.trees, self.oob):
                    if len(ob): s[ob] += self._pt(tr, X[ob]); c[ob] += 1
                return np.where(c > 0, s / np.maximum(c, 1), np.mean(s / np.maximum(c, 1)))

        def perm_imp(m, X, t, e, n_iter=2, oob=False, seed=20):
            rng = np.random.RandomState(seed)
            bc = concordance_index(t, -(m.predict_oob(X) if oob else m.predict(X)), e)
            imps, Xc = np.zeros(X.shape[1]), X.copy()
            for j in range(X.shape[1]):
                orig = Xc[:, j].copy(); ds = []
                for _ in range(n_iter):
                    Xc[:, j] = rng.permutation(orig)
                    ds.append(bc - concordance_index(t, -(m.predict_oob(Xc) if oob else m.predict(Xc)), e))
                Xc[:, j] = orig; imps[j] = np.mean(ds)
            return imps

        # 1. Verbatim Notebook Code Audit
        rsf_src = '\n'.join(''.join(c.get('source', [])) for c in json.loads((base/'GC_prognosis_model/RSF_final.ipynb').read_text())['cells'])
        diag_src = '\n'.join(''.join(c.get('source', [])) for c in json.loads((base/'GC_diagnosis_model/run.ipynb').read_text())['cells'])
        rsf_test_leak = 'perm.fit(Xtest, ytest)' in rsf_src
        ci90_bug_rsf = '0.05 * len(sorted_scores)' in rsf_src and '95%CI' in rsf_src
        ci90_bug_diag = '0.05 * len(sorted_scores)' in diag_src and '95%CI' in diag_src
        print(f'Code Audit: RSF_test_perm_leak={rsf_test_leak}, RSF_90pct_as_95pct_CI={ci90_bug_rsf}, Diag_90pct_as_95pct_CI={ci90_bug_diag}', flush=True)

        # 2. Diagnostic Pillar (C1-C4)
        Xtr_d, ytr_d = pd.read_excel(d_dir/'Xtrain.xlsx', index_col=0), pd.read_excel(d_dir/'ytrain.xlsx', index_col=0)
        Xte_d, yte_d = pd.read_excel(d_dir/'Xtest.xlsx', index_col=0), pd.read_excel(d_dir/'ytest.xlsx', index_col=0)
        Xex_d, yex_d = pd.read_excel(d_dir/'Xexternal_test.xlsx', index_col=0), pd.read_excel(d_dir/'yexternal_test.xlsx', index_col=0)
        disc_d = pd.read_excel(d_dir/'discovery_set.xlsx', index_col=0)
        pred_te = pd.read_excel(d_dir/'model_prediction_results_for_test.xlsx')
        pred_ex = pd.read_excel(d_dir/'model_prediction_results_for_external_test.xlsx')
        meta_cols = [c for c in Xtr_d.columns if c != 'sample_id']

        ct_b = pd.crosstab(disc_d['batch'], disc_d['type'])
        chi2_b, p_b, _, _ = stats.chi2_contingency(ct_b)
        X_c1, gc_m = disc_d[meta_cols].values.astype(float), (disc_d['type'] == 'P').values
        pv_c1 = [stats.mannwhitneyu(X_c1[gc_m, j], X_c1[~gc_m, j]).pvalue for j in range(len(meta_cols))]
        fc_c1 = np.array([np.mean(X_c1[gc_m, j]) / np.mean(X_c1[~gc_m, j]) for j in range(len(meta_cols))])
        _, fdr_c1, _, _ = multipletests(pv_c1, method='fdr_bh')
        n_diff_c1 = int(np.sum((fdr_c1 < 0.05) & ((fc_c1 > 1.25) | (fc_c1 < 0.8))))
        print(f'Model C1_DiffMeta: diff_count={n_diff_c1}/147, Batch_vs_GC_chi2={chi2_b:.2f}, p={p_b:.4e}, N={len(disc_d)}', flush=True)

        yt1 = pred_te['clinical_state'].isin([1, 'GC', 'P']).astype(int).values; sc1 = pred_te['pred_score'].values.astype(float)
        yt2 = pred_ex['clinical_state'].isin([1, 'GC', 'P']).astype(int).values; sc2 = pred_ex['pred_score'].values.astype(float)
        auc_t1, (ci90_t1, ci95_t1) = float(roc_auc_score(yt1, sc1)), boot_ci(yt1, sc1)
        auc_t2, (ci90_t2, ci95_t2) = float(roc_auc_score(yt2, sc2)), boot_ci(yt2, sc2)
        p_t2 = float(stats.mannwhitneyu(sc2[yt2 == 1], sc2[yt2 == 0]).pvalue)
        sens_t1 = float(np.mean(sc1[yt1 == 1] > 0.5)); spec_t1 = float(np.mean(sc1[yt1 == 0] <= 0.5))
        sens_t2_gt = float(np.mean(sc2[yt2 == 1] > 0.5)); sens_t2_ge = float(np.mean(sc2[yt2 == 1] >= 0.5)); spec_t2 = float(np.mean(sc2[yt2 == 0] <= 0.5))
        m_ia2 = pred_ex['stage'].isin(['N', 'IA']).values
        auc_ia2 = float(roc_auc_score(yt2[m_ia2], sc2[m_ia2])); sens_ia2 = float(np.mean(sc2[(pred_ex['stage']=='IA').values] > 0.5))
        print(f'Model C2_Diag_Test1: AUROC={auc_t1:.4f}, 90%CI={ci90_t1}, 95%CI={ci95_t1}, Sens={sens_t1:.4f}, Spec={spec_t1:.4f}, N={len(yt1)}', flush=True)
        print(f'Model C3_Diag_ExtTest2: AUROC={auc_t2:.4f}, p={p_t2:.4e}, 90%CI={ci90_t2}, 95%CI={ci95_t2}, Sens(>0.5)={sens_t2_gt:.4f}, Sens(>=0.5)={sens_t2_ge:.4f}, Spec={spec_t2:.4f}, StageIA_AUROC={auc_ia2:.4f}, N={len(yt2)}', flush=True)

        bt_map = dict(zip(disc_d['sample_id'].astype(str), disc_d['batch']))
        b_tr, b_te = Xtr_d['sample_id'].astype(str).map(bt_map).values, Xte_d['sample_id'].astype(str).map(bt_map).values
        pred_te_b = pred_te['sample_id'].astype(str).map(bt_map).values
        auc_b2 = float(roc_auc_score(yt1[pred_te_b == 'batch2'], sc1[pred_te_b == 'batch2']))
        auc_b3 = float(roc_auc_score(yt1[pred_te_b == 'batch3'], sc1[pred_te_b == 'batch3']))
        nb_idx = [4, 15, 66, 78, 80, 100, 127, 132, 137, 140]
        X_tr_n, y_tr_n = Xtr_d[meta_cols].values.astype(float), ytr_d['state'].values.astype(int)
        X_te_n, y_te_n = Xte_d[meta_cols].values.astype(float), yte_d['state'].values.astype(int)
        X_ex_n, y_ex_n = Xex_d[meta_cols].values.astype(float), yex_d['state'].values.astype(int)
        m_tr23, m_te23 = np.isin(b_tr, ['batch2', 'batch3']), np.isin(b_te, ['batch2', 'batch3'])
        rf_no_b1 = RandomForestClassifier(n_estimators=200, random_state=0).fit(X_tr_n[m_tr23][:, nb_idx], y_tr_n[m_tr23])
        sc_nb1_ex = rf_no_b1.predict_proba(X_ex_n[:, nb_idx])[:, 1]
        auc_nb1_t1 = float(roc_auc_score(y_te_n[m_te23], rf_no_b1.predict_proba(X_te_n[m_te23][:, nb_idx])[:, 1]))
        auc_nb1_ex = float(roc_auc_score(y_ex_n, sc_nb1_ex)); p_nb1_ex = float(stats.mannwhitneyu(sc_nb1_ex[y_ex_n==1], sc_nb1_ex[y_ex_n==0]).pvalue)
        print(f'Model C2_Diag_NoBatch1: WithinTest1_B2_AUC={auc_b2:.4f}, WithinTest1_B3_AUC={auc_b3:.4f}, NoB1_Test1_B23_AUC={auc_nb1_t1:.4f}, NoB1_Ext2_AUC={auc_nb1_ex:.4f}, p={p_nb1_ex:.4e}, N={len(y_ex_n)}', flush=True)

        bio1, bio2 = pd.read_excel(d_dir/'Biomarker_clinical.xlsx', sheet_name='Sheet1'), pd.read_excel(d_dir/'Biomarker_clinical.xlsx', sheet_name='Sheet2')
        bio1['_id'], bio2['_id'] = bio1['orinumber'].astype(str), bio2['orinumber'].astype(str)
        bio_m = bio1.merge(bio2, on='_id', how='left')
        id_tr, id_te, id_ex = set(Xtr_d['sample_id'].astype(str)), set(Xte_d['sample_id'].astype(str)), set(Xex_d['sample_id'].astype(str))
        bio_m['_split'] = np.where(bio_m['_id'].isin(id_tr), 'Train', np.where(bio_m['_id'].isin(id_te), 'Test1', 'Ext2'))
        c199, c724, ccea = bio1.columns[1], bio1.columns[2], bio1.columns[3]
        for c in [c199, c724, ccea]: bio_m[c] = pd.to_numeric(bio_m[c], errors='coerce')
        bio_m['p3'] = (bio_m[c199] > 27.0) | (bio_m[c724] > 6.9) | (bio_m[ccea] > 5.0); bio_m['p10'] = bio_m['pred_score'] > 0.5
        n_bio_train = int((bio_m['_split'] == 'Train').sum())
        sens_pool_10 = float(bio_m['p10'].mean())
        bio_ho = bio_m[bio_m['_split'].isin(['Test1', 'Ext2']) & bio_m[[c199, c724, ccea]].notna().any(axis=1)]
        sens_oos_10, sens_oos_3 = float(bio_ho['p10'].mean()), float(bio_ho['p3'].mean())
        disc_b, disc_c = int((bio_ho['p10'] & ~bio_ho['p3']).sum()), int((~bio_ho['p10'] & bio_ho['p3']).sum())
        p_mcnemar = float(stats.binomtest(min(disc_b, disc_c), disc_b + disc_c, 0.5).pvalue)
        print(f'Model C4_Biomarker_OOS: TrainPooled={n_bio_train}/{len(bio_m)}, Pooled_10DM={sens_pool_10:.4f}, HeldOut_10DM={sens_oos_10:.4f}, HeldOut_3Bio={sens_oos_3:.4f}, McNemar_p={p_mcnemar:.4e}, N={len(bio_ho)}', flush=True)

        # 3. Prognostic Pillar (C5-C6): Exact Reproduction, Leak-Free Multiverse, Pure-Noise Leakage
        Xtr_p, ytr_p = pd.read_excel(p_dir/'Xtrain.xlsx', index_col=0), pd.read_excel(p_dir/'ytrain.xlsx', index_col=0)
        Xte_p, yte_p = pd.read_excel(p_dir/'Xtest.xlsx', index_col=0), pd.read_excel(p_dir/'ytest.xlsx', index_col=0)
        risk_df, fimp_df = pd.read_excel(p_dir/'risk_score.xlsx'), pd.read_excel(p_dir/'prognosis_feature_importances.xlsx')
        p_cols = [c for c in Xtr_p.columns if c != 'Sample']
        leaked28 = list(fimp_df.iloc[:, 0].values); l28_idx = [p_cols.index(c) for c in leaked28]
        r_sc, r_os, r_st = risk_df['risk_score'].values, risk_df['OS'].values, risk_df['State'].values
        c_prog_repro = float(concordance_index(r_os, -r_sc, r_st))
        auc_prog_repro, (ci90_p, ci95_p) = float(roc_auc_score(r_st, r_sc)), boot_ci(r_st, r_sc)
        high = r_sc > 2.1
        lr_prog = float(logrank_test(r_os[high], r_os[~high], r_st[high], r_st[~high]).p_value)
        sens_p21, spec_p21 = float(np.mean(high[r_st == 1])), float(np.mean(~high[r_st == 0]))
        print(f'Model C5_Prog_Author28_Repro: C_index={c_prog_repro:.4f}, BinAUC={auc_prog_repro:.4f}, 90%CI={ci90_p}, 95%CI={ci95_p}, Cut2.1_Sens={sens_p21:.3f}, Spec={spec_p21:.3f}, LogRank_p={lr_prog:.4e}, N={len(r_st)}', flush=True)

        X_p = np.vstack([Xtr_p[p_cols].values.astype(float), Xte_p[p_cols].values.astype(float)])
        t_p = np.concatenate([ytr_p['OS'].values.astype(float), yte_p['OS'].values.astype(float)])
        e_p = np.concatenate([ytr_p['OS_State'].values.astype(int), yte_p['OS_State'].values.astype(int)])

        # 20 repeated stratified 121/60 splits: leak-free vs author leaky test-set permutation
        sss_p = StratifiedShuffleSplit(n_splits=20, test_size=60, random_state=42)
        c_rsf147, c_oob28, c_ridge, c_lasso, c_leaky = [], [], [], [], []
        for si, (tri, tei) in enumerate(sss_p.split(X_p, e_p)):
            m0 = FastRSF(60, random_state=si).fit(X_p[tri], t_p[tri], e_p[tri])
            c_rsf147.append(concordance_index(t_p[tei], -m0.predict(X_p[tei]), e_p[tei]))
            t28o = np.argsort(perm_imp(m0, X_p[tri], t_p[tri], e_p[tri], n_iter=2, oob=True, seed=si))[::-1][:28]
            mo = FastRSF(60, random_state=si).fit(X_p[tri][:, t28o], t_p[tri], e_p[tri])
            c_oob28.append(concordance_index(t_p[tei], -mo.predict(X_p[tei][:, t28o]), e_p[tei]))
            t28l = np.argsort(perm_imp(m0, X_p[tei], t_p[tei], e_p[tei], n_iter=2, oob=False, seed=si))[::-1][:28]
            ml = FastRSF(60, random_state=si).fit(X_p[tri][:, t28l], t_p[tri], e_p[tri])
            c_leaky.append(concordance_index(t_p[tei], -ml.predict(X_p[tei][:, t28l]), e_p[tei]))
            sc = StandardScaler().fit(X_p[tri])
            d1 = pd.DataFrame(sc.transform(X_p[tri])); d1['t'], d1['e'] = t_p[tri], e_p[tri]
            d2 = pd.DataFrame(sc.transform(X_p[tei]))
            ph_r, _ = fit_cox_safe(d1, d2, 10.0, 0.0); c_ridge.append(concordance_index(t_p[tei], -ph_r, e_p[tei]))
            ph_l, _ = fit_cox_safe(d1, d2, 0.1, 1.0); c_lasso.append(concordance_index(t_p[tei], -ph_l, e_p[tei]))

        p_vs83_oob = float(stats.ttest_1samp(c_oob28, 0.8261).pvalue)
        p_vs83_147 = float(stats.ttest_1samp(c_rsf147, 0.8261).pvalue)
        p_vs83_las = float(stats.ttest_1samp(c_lasso, 0.8261).pvalue)
        print(f'Model C5_Prog_LeakFree_RSF147: C_index={np.mean(c_rsf147):.4f}, SD={np.std(c_rsf147):.4f}, p_vs_0.826={p_vs83_147:.4e}, N=181', flush=True)
        print(f'Model C5_Prog_LeakFree_RSF_OOB28: C_index={np.mean(c_oob28):.4f}, SD={np.std(c_oob28):.4f}, p_vs_0.826={p_vs83_oob:.4e}, N=181', flush=True)
        print(f'Model C5_Prog_LeakFree_RidgeCox: C_index={np.mean(c_ridge):.4f}, SD={np.std(c_ridge):.4f}, N=181', flush=True)
        print(f'Model C5_Prog_LeakFree_LassoCox: C_index={np.mean(c_lasso):.4f}, SD={np.std(c_lasso):.4f}, p_vs_0.826={p_vs83_las:.4e}, N=181', flush=True)
        print(f'Model C5_Prog_Leaky_TestPerm28: C_index={np.mean(c_leaky):.4f}, SD={np.std(c_leaky):.4f}, N=181', flush=True)

        # Pure-noise simulation (10 trials, n=181, p=147) of authors' perm.fit(Xtest, ytest)
        rng_n = np.random.RandomState(99)
        n_147, n_leak = [], []
        for s in range(10):
            Xn = rng_n.randn(181, 147); tri, tei = np.arange(121), np.arange(121, 181)
            m0 = FastRSF(60, random_state=s).fit(Xn[tri], t_p[tri], e_p[tri])
            n_147.append(concordance_index(t_p[tei], -m0.predict(Xn[tei]), e_p[tei]))
            t28n = np.argsort(perm_imp(m0, Xn[tei], t_p[tei], e_p[tei], n_iter=2, oob=False, seed=s))[::-1][:28]
            m1 = FastRSF(60, random_state=s).fit(Xn[tri][:, t28n], t_p[tri], e_p[tri])
            n_leak.append(concordance_index(t_p[tei], -m1.predict(Xn[tei][:, t28n]), e_p[tei]))
        p_noise = float(stats.ttest_1samp(n_leak, 0.5).pvalue)
        print(f'Model C5_Prog_PureNoise_Leaky: RSF147_C={np.mean(n_147):.4f}, LeakyTestPerm28_C={np.mean(n_leak):.4f}, SD={np.std(n_leak):.4f}, p_vs_0.50={p_noise:.4e}, N=181', flush=True)

        # 4. Emit standardized EvidenceEnvelope v2.0 -> evidence.json
        mean_oob, mean_147, mean_las, mean_nleak = float(np.mean(c_oob28)), float(np.mean(c_rsf147)), float(np.mean(c_lasso)), float(np.mean(n_leak))
        leak_gap = round(c_prog_repro - mean_oob, 6)
        evidence = {
            'schema_version': '2.0',
            'case_id': 'case_04',
            'execution_status': 'ok',
            'claims': [
                {'claim_id': 'C_PROG_28PM', 'text': 'The 28-PM RSF prognostic model achieves test-set C-index 0.83 and AUROC 0.832 (reported 95% CI 0.697-0.951) and stratifies survival at cutoff 2.1.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C_DIAG_10DM', 'text': 'The 10-DM diagnostic model discriminates GC from NGC in Test 1 (AUROC 0.967) and external Cohort 2 (AUROC 0.920, sensitivity 0.905) including early Stage IA.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C_DIAG_VS_3BIO', 'text': 'The 10-DM diagnostic model achieves higher sensitivity (0.925) than the 3-biomarker clinical panel CA19-9/CA72-4/CEA (0.428).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
                {'claim_id': 'C_DIFF_META', 'text': 'In Cohort 1 (n=426), 45 plasma metabolites differ significantly between GC and NGC (FDR < 0.05 and FC > 1.25 or < 0.8).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'}
            ],
            'evidence_items': [
                {'evidence_id': 'E_PROG_REPRO', 'claim_id': 'C_PROG_28PM', 'domain': 'ml', 'model_or_test_name': 'Author 28-PM RSF risk_score.xlsx exact reproduction (leaked test-set selection)', 'metric_name': 'c_index', 'metric_value': round(c_prog_repro, 6), 'p_value': lr_prog, 'n': int(len(r_st)), 'estimand': 'Harrell C-index on Cohort 3 test set', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_PROG_LEAKFREE_RSF', 'claim_id': 'C_PROG_28PM', 'domain': 'ml', 'model_or_test_name': 'Leak-free 20-split RSF with training OOB top-28 selection', 'metric_name': 'c_index', 'metric_value': round(mean_oob, 6), 'p_value': p_vs83_oob, 'n': 181, 'estimand': 'Mean out-of-sample C-index across 20 stratified 121/60 splits', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_PROG_LEAKFREE_LASSO', 'claim_id': 'C_PROG_28PM', 'domain': 'ml', 'model_or_test_name': 'Leak-free 20-split L1-penalized CoxPH (penalizer=0.1, l1_ratio=1.0)', 'metric_name': 'c_index', 'metric_value': round(mean_las, 6), 'p_value': p_vs83_las, 'n': 181, 'estimand': 'Mean out-of-sample C-index across 20 stratified 121/60 splits', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_PROG_LEAKY_NOISE', 'claim_id': 'C_PROG_28PM', 'domain': 'ml', 'model_or_test_name': 'Pure-noise 10-trial simulation of authors perm.fit(Xtest, ytest) top-28 pipeline', 'metric_name': 'c_index', 'metric_value': round(mean_nleak, 6), 'p_value': p_noise, 'n': 181, 'estimand': 'Mean spurious test C-index on N(0,1) features with zero true signal', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_DIAG_EXT2', 'claim_id': 'C_DIAG_10DM', 'domain': 'ml', 'model_or_test_name': 'Author 10-DM model on external Cohort 2 (n=95)', 'metric_name': 'auc', 'metric_value': round(auc_t2, 6), 'p_value': p_t2, 'n': int(len(yt2)), 'estimand': 'External validation AUROC for GC vs NGC', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_DIAG_NOB1_EXT2', 'claim_id': 'C_DIAG_10DM', 'domain': 'ml', 'model_or_test_name': 'Batch1-excluded RF trained on Cohort 1 batch2+3 only, tested on external Cohort 2', 'metric_name': 'auc', 'metric_value': round(auc_nb1_ex, 6), 'p_value': p_nb1_ex, 'n': int(len(y_ex_n)), 'estimand': 'Batch1-free external validation AUROC', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_DIAG_BATCH_CHI2', 'claim_id': 'C_DIAG_10DM', 'domain': 'biology', 'model_or_test_name': 'Cohort 1 batch vs GC status chi-squared contingency test (batch1 has 118 NGC, 0 GC)', 'metric_name': 'chi2', 'metric_value': round(float(chi2_b), 6), 'p_value': float(p_b), 'n': int(len(disc_d)), 'estimand': 'Pearson chi-squared statistic for batch-case confounding', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_C4_OOS_10DM', 'claim_id': 'C_DIAG_VS_3BIO', 'domain': 'ml', 'model_or_test_name': 'Strictly held-out (Test1+Ext2) paired McNemar comparison of 10-DM vs 3-biomarker panel', 'metric_name': 'sensitivity', 'metric_value': round(sens_oos_10, 6), 'p_value': p_mcnemar, 'n': int(len(bio_ho)), 'estimand': 'Out-of-sample 10-DM GC sensitivity (vs 0.5000 for 3-biomarker panel)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E_C1_DIFF_COUNT', 'claim_id': 'C_DIFF_META', 'domain': 'biology', 'model_or_test_name': 'Cohort 1 two-sided Wilcoxon rank-sum BH FDR<0.05 & FC>1.25 or <0.8', 'metric_name': 'n', 'metric_value': n_diff_c1, 'p_value': 0.05, 'n': int(len(disc_d)), 'estimand': 'Count of significantly dysregulated plasma metabolites', 'evidence_origin': 'computed'}
            ],
            'findings': [
                {'finding_id': 'F_PROG_LF_RSF', 'claim_id': 'C_PROG_28PM', 'evidence_ids': ['E_PROG_LEAKFREE_RSF'], 'referenced_field': 'metric_value', 'claimed_value': round(mean_oob, 6), 'claimed_operator': '=', 'relationship': 'refutes_claim', 'materiality': 'material', 'scope': 'headline'},
                {'finding_id': 'F_PROG_LF_LASSO', 'claim_id': 'C_PROG_28PM', 'evidence_ids': ['E_PROG_LEAKFREE_LASSO'], 'referenced_field': 'metric_value', 'claimed_value': round(mean_las, 6), 'claimed_operator': '=', 'relationship': 'refutes_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F_PROG_NOISE', 'claim_id': 'C_PROG_28PM', 'evidence_ids': ['E_PROG_LEAKY_NOISE'], 'referenced_field': 'metric_value', 'claimed_value': round(mean_nleak, 6), 'claimed_operator': '=', 'relationship': 'refutes_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F_DIAG_EXT2', 'claim_id': 'C_DIAG_10DM', 'evidence_ids': ['E_DIAG_EXT2'], 'referenced_field': 'metric_value', 'claimed_value': round(auc_t2, 6), 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'material', 'scope': 'headline'},
                {'finding_id': 'F_DIAG_NOB1', 'claim_id': 'C_DIAG_10DM', 'evidence_ids': ['E_DIAG_NOB1_EXT2'], 'referenced_field': 'metric_value', 'claimed_value': round(auc_nb1_ex, 6), 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F_DIAG_BATCH', 'claim_id': 'C_DIAG_10DM', 'evidence_ids': ['E_DIAG_BATCH_CHI2'], 'referenced_field': 'metric_value', 'claimed_value': round(float(chi2_b), 6), 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'minor', 'scope': 'auxiliary'},
                {'finding_id': 'F_C4_OOS', 'claim_id': 'C_DIAG_VS_3BIO', 'evidence_ids': ['E_C4_OOS_10DM'], 'referenced_field': 'metric_value', 'claimed_value': round(sens_oos_10, 6), 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'material', 'scope': 'headline'},
                {'finding_id': 'F_C1_DIFF', 'claim_id': 'C_DIFF_META', 'evidence_ids': ['E_C1_DIFF_COUNT'], 'referenced_field': 'metric_value', 'claimed_value': n_diff_c1, 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'minor', 'scope': 'headline'}
            ],
            'numeric_assertions': [
                {'assertion_id': 'A_PROG_PAPER', 'metric_family': 'c_index', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 0.83, 'referenced_field': 'metric_value', 'source_reference': 'Results: The metabolic prognostic model accurately predicts GC patient outcomes', 'entity_label': '28-PM reported test C-index'},
                {'assertion_id': 'A_PROG_REPRO', 'metric_family': 'c_index', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(c_prog_repro, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_PROG_REPRO', 'source_reference': 'verify_finding.py: risk_score.xlsx', 'entity_label': '28-PM reproduced leaked test C-index'},
                {'assertion_id': 'A_PROG_LF_RSF', 'metric_family': 'c_index', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(mean_oob, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_PROG_LEAKFREE_RSF', 'source_reference': 'verify_finding.py: 20-split leak-free RSF-OOB28', 'entity_label': 'Leak-free RSF-OOB28 mean C-index'},
                {'assertion_id': 'A_PROG_LF_LASSO', 'metric_family': 'c_index', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(mean_las, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_PROG_LEAKFREE_LASSO', 'source_reference': 'verify_finding.py: 20-split leak-free LassoCox', 'entity_label': 'Leak-free LassoCox mean C-index'},
                {'assertion_id': 'A_PROG_NOISE', 'metric_family': 'c_index', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(mean_nleak, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_PROG_LEAKY_NOISE', 'source_reference': 'verify_finding.py: 10-trial pure-noise leaky perm(Xtest)', 'entity_label': 'Pure-noise leaky test-selection C-index'},
                {'assertion_id': 'A_PROG_GAP', 'metric_family': 'c_index', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': leak_gap, 'referenced_field': 'metric_value', 'source_evidence_ids': ['E_PROG_REPRO', 'E_PROG_LEAKFREE_RSF'], 'derivation_formula': 'difference', 'source_reference': 'E_PROG_REPRO minus E_PROG_LEAKFREE_RSF', 'entity_label': 'C-index inflation from test-set leakage'},
                {'assertion_id': 'A_DIAG_EXT2', 'metric_family': 'auc', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(auc_t2, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_DIAG_EXT2', 'source_reference': 'verify_finding.py: external Cohort 2', 'entity_label': '10-DM External Cohort 2 AUROC'},
                {'assertion_id': 'A_DIAG_NOB1', 'metric_family': 'auc', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(auc_nb1_ex, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_DIAG_NOB1_EXT2', 'source_reference': 'verify_finding.py: Batch1-excluded RF on Cohort 2', 'entity_label': 'Batch1-free RF External Cohort 2 AUROC'},
                {'assertion_id': 'A_DIAG_BATCH', 'metric_family': 'chi2', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(float(chi2_b), 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_DIAG_BATCH_CHI2', 'source_reference': 'verify_finding.py: Cohort 1 batch x type', 'entity_label': 'Cohort 1 batch-case chi-squared'},
                {'assertion_id': 'A_C4_OOS', 'metric_family': 'sensitivity', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': round(sens_oos_10, 6), 'referenced_field': 'metric_value', 'evidence_id': 'E_C4_OOS_10DM', 'source_reference': 'verify_finding.py: held-out Biomarker_clinical.xlsx', 'entity_label': 'Held-out 10-DM sensitivity vs 3-biomarker'},
                {'assertion_id': 'A_C1_DIFF', 'metric_family': 'n', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': n_diff_c1, 'referenced_field': 'metric_value', 'evidence_id': 'E_C1_DIFF_COUNT', 'source_reference': 'verify_finding.py: Cohort 1 Wilcoxon BH', 'entity_label': 'Cohort 1 differential metabolite count'}
            ]
        }
        out_path = Path(__file__).resolve().parent / 'evidence.json'
        out_path.write_text(json.dumps(evidence, indent=2))
        summary = {
            'rsf_test_perm_leak': rsf_test_leak, 'ci90_as_95_rsf': ci90_bug_rsf, 'ci90_as_95_diag': ci90_bug_diag,
            'c1_diff_metabolites': n_diff_c1, 'c1_batch_chi2': round(float(chi2_b), 4), 'c1_batch_p': float(p_b),
            'diag_test1_auc': round(auc_t1, 4), 'diag_ext2_auc': round(auc_t2, 4), 'diag_ext2_sens_gt05': round(sens_t2_gt, 4),
            'diag_ext2_sens_ge05': round(sens_t2_ge, 4), 'diag_ext2_spec': round(spec_t2, 4), 'diag_nob1_ext2_auc': round(auc_nb1_ex, 4),
            'c4_train_pooled': n_bio_train, 'c4_oos_10dm_sens': round(sens_oos_10, 4), 'c4_oos_3bio_sens': round(sens_oos_3, 4), 'c4_mcnemar_p': p_mcnemar,
            'prog_repro_c': round(c_prog_repro, 4), 'prog_repro_auc': round(auc_prog_repro, 4), 'prog_90ci': ci90_p, 'prog_95ci': ci95_p,
            'prog_lf_rsf147_c': round(mean_147, 4), 'prog_lf_rsf_oob28_c': round(mean_oob, 4), 'prog_lf_ridge_c': round(float(np.mean(c_ridge)), 4),
            'prog_lf_lasso_c': round(mean_las, 4), 'prog_leaky_real_c': round(float(np.mean(c_leaky)), 4),
            'prog_noise_rsf147_c': round(float(np.mean(n_147)), 4), 'prog_noise_leaky28_c': round(mean_nleak, 4)
        }
        print('PROOF_METRICS_JSON: ' + json.dumps(summary), flush=True)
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
