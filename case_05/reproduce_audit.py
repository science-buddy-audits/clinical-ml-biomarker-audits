#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_05.

Reads public datasets from DATA_DIR (default: data/case_05/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_05"),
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
        import pyreadr
        from scipy.io import loadmat
        from scipy.stats import chi2_contingency, fisher_exact, chi2 as chi2_dist
        from sklearn.svm import SVC
        from lifelines import CoxPHFitter
        from lifelines.exceptions import ConvergenceError
        from lifelines.statistics import logrank_test
        from lifelines.utils import concordance_index

        warnings.filterwarnings('ignore')
        DATA_DIR = Path(os.environ['DATA_DIR'])
        REPO = DATA_DIR / 'Yonsei_gastric_cancer_32genes'
        SUPP = DATA_DIR / 'supplements' / 'PMC8828873'
        OUT_EVIDENCE = Path(__file__).resolve().parent / 'evidence.json'

        def fit_cox_safe(df, t_col='T', e_col='E', strata=None, init_pen=0.0):
            for pen in [init_pen, 0.01, 0.1]:
                try:
                    cph = CoxPHFitter(penalizer=pen)
                    cph.fit(df, duration_col=t_col, event_col=e_col, strata=strata)
                    if np.all(np.isfinite(cph.summary['coef'].values)):
                        return cph, pen
                except (ConvergenceError, ValueError, np.linalg.LinAlgError):
                    continue
            raise RuntimeError('CoxPHFitter failed at all penalizers')

        def build_cox_X(d_in, covs, ref_st=1):
            d = d_in[['surv_time_m', 'vital_sign_1_d'] + covs].dropna().copy()
            if 'Regimen' in covs:
                d = d[d['Regimen'] != 'NA'].copy()
            X = pd.DataFrame(index=d.index)
            X['T'] = d['surv_time_m'].astype(float)
            X['E'] = d['vital_sign_1_d'].astype(int)
            if 'Age' in covs:
                X['Age_gt60'] = (d['Age'].astype(str) == '60older').astype(int)
            if 'Stage' in covs:
                st = d['Stage'].astype(str).astype(int)
                for s in [1, 2, 3, 4]:
                    if s != ref_st and (st == s).any():
                        X[f'Stage_{s}'] = (st == s).astype(int)
            if 'LaurenType' in covs:
                for v in ['Intestinal', 'Mixed', 'Other']:
                    if (d['LaurenType'].astype(str) == v).any():
                        X[f'Lauren_{v}'] = (d['LaurenType'].astype(str) == v).astype(int)
            if 'Perineural_Invasion' in covs:
                X['PNI_Pos'] = (d['Perineural_Invasion'].astype(str) == 'Positive').astype(int)
            if 'group' in covs:
                for g in [2, 3, 4]:
                    X[f'Group_{g}'] = (d['group'] == g).astype(int)
            if 'Regimen' in covs:
                for rn in ['5-FU alone', '5-FU + platinum', '5-FU + others']:
                    if (d['Regimen'] == rn).any():
                        X[f'Reg_{rn}'] = (d['Regimen'] == rn).astype(int)
            return X, d

        # 1. YONSEI TABLE 1 MSI & TABLE 2 MULTIVARIABLE COX
        msi_tab = np.array([[10, 7, 2, 2], [25, 43, 15, 73]])
        msi_chi2, msi_p, _, _ = chi2_contingency(msi_tab)
        msi_g1_g4_or, msi_g1_g4_p = fisher_exact([[10, 2], [25, 73]])
        print(f'Table 1 MSI (n=177 tested / 567): chi2={msi_chi2:.4f}, p={msi_p:.6f} (printed P=0.36); G1 vs G4 Fisher OR={msi_g1_g4_or:.3f}, p={msi_g1_g4_p:.6f}', flush=True)

        df_y = list(pyreadr.read_r(str(REPO / 'data/data_Yonsei_5Fu_comparison.R')).values())[0].copy()
        df_y['group'] = df_y['group_inof'].astype(str).map({'black': 1, 'green': 2, 'blue': 3, 'red': 4})
        xctx, xrc = df_y['CTx'].values, df_y['Regimen.Code'].values
        reg = np.array(['NA'] * len(df_y), dtype=object)
        reg[xctx == 0] = 'None'
        reg[np.isin(xrc, [1, 3, 5])] = '5-FU alone'
        reg[np.isin(xrc, [2, 6])] = '5-FU + platinum'
        reg[np.isin(xrc, [7, 9])] = '5-FU + others'
        df_y['Regimen'] = reg

        Xt2, _ = build_cox_X(df_y, ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'group'], ref_st=1)
        ct2, pen_t2 = fit_cox_safe(Xt2)
        Xclin, _ = build_cox_X(df_y, ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion'], ref_st=1)
        cclin, _ = fit_cox_safe(Xclin)
        g2_hr, g2_p = float(ct2.summary.loc['Group_2', 'exp(coef)']), float(ct2.summary.loc['Group_2', 'p'])
        g3_hr, g3_p = float(ct2.summary.loc['Group_3', 'exp(coef)']), float(ct2.summary.loc['Group_3', 'p'])
        g4_hr, g4_p = float(ct2.summary.loc['Group_4', 'exp(coef)']), float(ct2.summary.loc['Group_4', 'p'])
        print(f'Table 2 Cox (n={len(Xt2)}, ev={int(Xt2["E"].sum())}, pen={pen_t2}): G2 HR={g2_hr:.3f} (p={g2_p:.4g}), G3 HR={g3_hr:.3f} (p={g3_p:.4g}), G4 HR={g4_hr:.3f} (p={g4_p:.4g}), C_clin={cclin.concordance_index_:.4f} -> C_full={ct2.concordance_index_:.4f}', flush=True)

        # 2. EXTERNAL SVM RISK SCORE, COHORT CONFOUNDING, REPRODUCIBILITY & ACTA2 DOMINANCE
        m_yon = loadmat(REPO / 'data/data_Yonsei.mat', squeeze_me=True, struct_as_record=False)['mc_data']
        m_acrg = loadmat(REPO / 'data/data_ACRG.mat', squeeze_me=True, struct_as_record=False)['mc_data']
        m_shon = loadmat(REPO / 'data/data_Shon_etal.mat', squeeze_me=True, struct_as_record=False)['mc_data']
        m_call = loadmat(REPO / 'data/Combat_data_All.mat', squeeze_me=True, struct_as_record=False)['mc_data']
        m_svm = loadmat(REPO / 'data/RiskPrediction/RiskscoreSVMPred_trn_Yonsei_tst_ALL_thres_25_75__predSVMres.mat', squeeze_me=True, struct_as_record=False)['mc_SVMreslt']
        df_rs = pd.read_csv(REPO / 'data/RiskPrediction/RiskScore_trn_Yonsei_tstALL_RiskScores.txt', sep='\t')

        shon_ids = set(str(x).strip() for x in m_shon.pID)
        def label_cohort(pid):
            s = str(pid).strip()
            if s.startswith('TCGA-'): return 'TCGA'
            if s in shon_ids or s.startswith(('KG', 'KS_', 'KU', 'Y')) or '_T' in s: return 'Sohn'
            return 'ACRG'
        df_rs['cohort'] = df_rs['pID'].apply(label_cohort)
        sub_rs = df_rs[['OS_m', 'OS_status', 'Risk_Score', 'cohort']].dropna().copy()
        sub_rs = sub_rs[sub_rs['OS_m'] > 0]

        c_pool, _ = fit_cox_safe(sub_rs[['OS_m', 'OS_status', 'Risk_Score']], 'OS_m', 'OS_status')
        c_strat, _ = fit_cox_safe(sub_rs, 'OS_m', 'OS_status', strata=['cohort'])
        rs_pool_hr, rs_pool_p = float(c_pool.summary.loc['Risk_Score', 'exp(coef)']), float(c_pool.summary.loc['Risk_Score', 'p'])
        rs_strat_hr, rs_strat_p = float(c_strat.summary.loc['Risk_Score', 'exp(coef)']), float(c_strat.summary.loc['Risk_Score', 'p'])
        print(f'External RS Pooled (n={len(sub_rs)}, ev={int(sub_rs["OS_status"].sum())}): HR/u={rs_pool_hr:.4f}, p={rs_pool_p:.3e}, C={c_pool.concordance_index_:.4f}', flush=True)
        print(f'External RS Cohort-Stratified: HR/u={rs_strat_hr:.4f}, p={rs_strat_p:.3e}, C={c_strat.concordance_index_:.4f}', flush=True)

        coh_res = {}
        for coh, gdf in sub_rs.groupby('cohort'):
            cg, _ = fit_cox_safe(gdf[['OS_m', 'OS_status', 'Risk_Score']], 'OS_m', 'OS_status')
            hr_u = float(cg.summary.loc['Risk_Score', 'exp(coef)'])
            p_u = float(cg.summary.loc['Risk_Score', 'p'])
            sd = float(gdf['Risk_Score'].std())
            ci = float(concordance_index(gdf['OS_m'], -gdf['Risk_Score'], gdf['OS_status']))
            coh_res[coh] = {'n': int(len(gdf)), 'ev': int(gdf['OS_status'].sum()), 'hr_u': hr_u, 'hr_sd': hr_u**sd, 'p': p_u, 'c': ci}
            print(f'  Repo {coh:4s} (n={len(gdf)}, ev={int(gdf["OS_status"].sum())}): HR/u={hr_u:.4f}, HR/SD={hr_u**sd:.3f}, p={p_u:.3e}, C={ci:.4f}', flush=True)

        # Parse BioC MOESM8 TCGA risk scores & check Combat_data_All reproducibility
        with open(SUPP / '9_41467_2022_28437_MOESM8_ESM.xlsx.bioc.json') as f:
            txt8 = json.load(f)[0]['documents'][0]['passages'][1]['text']
        rows8 = [[c.strip() for c in r.strip().split('\u2028') if c.strip()] for r in txt8.split('\u2029') if r.strip()][1:]
        dm8 = pd.DataFrame([r for r in rows8[1:] if len(r) == len(rows8[0])], columns=rows8[0])
        dm8['T'] = pd.to_numeric(dm8.iloc[:, 1], errors='coerce')
        dm8['E'] = pd.to_numeric(dm8.iloc[:, 2], errors='coerce')
        dm8['RS'] = pd.to_numeric(dm8.iloc[:, 3], errors='coerce')
        dm8 = dm8.dropna(subset=['T', 'E', 'RS']); dm8 = dm8[dm8['T'] > 0]
        c_m8, _ = fit_cox_safe(dm8[['T', 'E', 'RS']], 'T', 'E')
        m8_hr, m8_p = float(c_m8.summary.loc['RS', 'exp(coef)']), float(c_m8.summary.loc['RS', 'p'])
        m8_merge = dm8.merge(df_rs[df_rs['cohort'] == 'TCGA'], left_on=rows8[0][0], right_on='pID', how='inner')
        m8_repo_r = float(m8_merge['RS'].corr(m8_merge['Risk_Score']))
        mdl = m_svm.model
        SVs = mdl.SVs.toarray() if hasattr(mdl.SVs, 'toarray') else np.asarray(mdl.SVs)
        w_lib = mdl.sv_coef.reshape(-1) @ SVs
        b_lib = -float(mdl.rho)
        if int(mdl.Label[0]) == -1: w_lib, b_lib = -w_lib, -b_lib
        pred_call = m_call.Xtst @ w_lib + b_lib
        call_sorted_r = float(np.corrcoef(np.sort(pred_call), np.sort(m_svm.PredVal))[0, 1])
        call_sorted_max_diff = float(np.max(np.abs(np.sort(pred_call) - np.sort(m_svm.PredVal))))
        print(f'MOESM8 TCGA (n={len(dm8)}): HR/u={m8_hr:.4f}, p={m8_p:.4g}; corr(MOESM8, Repo)={m8_repo_r:.4f}; sorted LIBSVM(Combat_All) vs PredVal r={call_sorted_r:.6f} (max|diff|={call_sorted_max_diff:.2e})', flush=True)

        # Leakage-free Z-score SVM & ACTA2 single-gene dominance
        y_genes = [str(x).strip() for x in m_yon.gene]
        a_genes = [str(x).strip() for x in m_acrg.gene]
        s_genes = [str(x).strip() for x in m_shon.gene]
        ncoa_y, ncoa_a = y_genes.index('NCOA6IP'), a_genes.index('NCOA6IP')
        df_yg = pd.read_csv(REPO / 'data/ConsensusClustering/Yonsei_4_groupInfo.txt', sep='\t')
        yg_map = dict(zip(df_yg.iloc[:, 0].astype(str).str.strip(), df_yg.iloc[:, 1].astype(str).str.strip()))
        y_col = np.array([yg_map[str(p).strip()] for p in m_yon.pID])
        mask14 = np.isin(y_col, ['black', 'red'])
        y_bin = np.where(y_col[mask14] == 'red', 1, -1)
        zsc = lambda M: (M - M.mean(axis=0)) / M.std(axis=0, ddof=1)
        Xy_z = zsc(m_yon.X)
        Xa_z = zsc(m_acrg.X[:, [a_genes.index(g) for g in y_genes]])
        Xs_z = zsc(m_shon.X[:, [s_genes.index(g) for g in y_genes]])
        acta_i = y_genes.index('ACTA2')
        no_acta = [i for i in range(32) if i != acta_i]
        svm32 = SVC(kernel='linear', C=1.0).fit(Xy_z[mask14], y_bin)
        svm31 = SVC(kernel='linear', C=1.0).fit(Xy_z[mask14][:, no_acta], y_bin)

        z_res = {}
        for nm, Xz, sv in [('ACRG', Xa_z, m_acrg.surv), ('Sohn', Xs_z, m_shon.surv)]:
            v = (~np.isnan(sv[:, 0])) & (~np.isnan(sv[:, 1])) & (sv[:, 0] > 0)
            T, E = sv[v, 0], sv[v, 1]
            s32 = (lambda x: (x - x.mean()) / x.std())(svm32.decision_function(Xz[v]))
            s31 = (lambda x: (x - x.mean()) / x.std())(svm31.decision_function(Xz[v][:, no_acta]))
            sa = (lambda x: (x - x.mean()) / x.std())(Xz[v, acta_i])
            c32, _ = fit_cox_safe(pd.DataFrame({'T': T, 'E': E, 'S': s32}))
            ca, _ = fit_cox_safe(pd.DataFrame({'T': T, 'E': E, 'S': sa}))
            cj, _ = fit_cox_safe(pd.DataFrame({'T': T, 'E': E, 'ACTA2': sa, 'SVM31': s31}))
            z_res[nm] = {
                'n': int(v.sum()), 'svm32_hr': float(c32.summary.loc['S', 'exp(coef)']), 'svm32_p': float(c32.summary.loc['S', 'p']), 'svm32_c': float(concordance_index(T, -s32, E)),
                'acta_hr': float(ca.summary.loc['S', 'exp(coef)']), 'acta_p': float(ca.summary.loc['S', 'p']), 'acta_c': float(concordance_index(T, -sa, E)),
                'j_acta_hr': float(cj.summary.loc['ACTA2', 'exp(coef)']), 'j_acta_p': float(cj.summary.loc['ACTA2', 'p']),
                'j_svm31_hr': float(cj.summary.loc['SVM31', 'exp(coef)']), 'j_svm31_p': float(cj.summary.loc['SVM31', 'p'])
            }
            r = z_res[nm]
            print(f'LeakFree {nm}: SVM32 HR/SD={r["svm32_hr"]:.3f} (p={r["svm32_p"]:.2e}, C={r["svm32_c"]:.4f}) | ACTA2 HR/SD={r["acta_hr"]:.3f} (p={r["acta_p"]:.2e}, C={r["acta_c"]:.4f}) | Joint ACTA2 p={r["j_acta_p"]:.2e} vs SVM31 HR={r["j_svm31_hr"]:.3f} (p={r["j_svm31_p"]:.4g})', flush=True)

        # 3. YONSEI-SOHN NON-OVERLAP BENCHMARK
        Xy_gz = (Xy_z - Xy_z.mean(1, keepdims=True)) / Xy_z.std(1, keepdims=True)
        Xs_gz = (Xs_z - Xs_z.mean(1, keepdims=True)) / Xs_z.std(1, keepdims=True)
        c_ys = (Xy_gz @ Xs_gz.T) / 32.0
        c_yy = (Xy_gz @ Xy_gz.T) / 32.0; np.fill_diagonal(c_yy, -2.0)
        ys_med_max, yy_med_max = float(np.median(c_ys.max(0))), float(np.median(c_yy.max(0)))
        print(f'Yonsei-Sohn non-overlap: Yonsei-Sohn median max r={ys_med_max:.3f} (NCOA6IP idx Yonsei={ncoa_y}, ACRG={ncoa_a}) vs within-Yonsei distinct median max r={yy_med_max:.3f}', flush=True)

        # 4. ADJUVANT 5-FU + PLATINUM INTERACTION & SUBGROUP FRAGILITY
        Xa_no, _ = build_cox_X(df_y, ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'group', 'Regimen'], ref_st=1)
        Xa_fup = Xa_no.copy()
        for g in [2, 3, 4]: Xa_fup[f'G{g}_x_fup'] = Xa_fup[f'Group_{g}'] * Xa_fup['Reg_5-FU + platinum']
        Xa_all = Xa_no.copy()
        for g in [2, 3, 4]:
            for rn in ['Reg_5-FU alone', 'Reg_5-FU + platinum', 'Reg_5-FU + others']:
                Xa_all[f'G{g}_x_{rn}'] = Xa_all[f'Group_{g}'] * Xa_all[rn]
        c_ano, _ = fit_cox_safe(Xa_no)
        c_afup, _ = fit_cox_safe(Xa_fup)
        c_aall, _ = fit_cox_safe(Xa_all)
        lrt_fup = float(2 * (c_afup.log_likelihood_ - c_ano.log_likelihood_)); p_lrt_fup = float(chi2_dist.sf(lrt_fup, 3))
        lrt_all = float(2 * (c_aall.log_likelihood_ - c_ano.log_likelihood_)); p_lrt_all = float(chi2_dist.sf(lrt_all, 9))
        print(f'Pooled Adjuvant Interaction (n={len(Xa_no)}, ev={int(Xa_no["E"].sum())}): 5FU+Pt x Group df=3 LRT={lrt_fup:.3f} (p={p_lrt_fup:.4f}) | Omnibus 4-regimen df=9 LRT={lrt_all:.3f} (p={p_lrt_all:.4f})', flush=True)

        sub3 = df_y[df_y['group'] == 3].copy()
        X3_full, d3_full = build_cox_X(sub3, ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'Regimen'], ref_st=1)
        c3_full, pen3 = fit_cox_safe(X3_full)
        g3_fup_hr, g3_fup_p = float(c3_full.summary.loc['Reg_5-FU + platinum', 'exp(coef)']), float(c3_full.summary.loc['Reg_5-FU + platinum', 'p'])
        sp3 = d3_full[d3_full['Regimen'].isin(['None', '5-FU + platinum'])].copy()
        sp3['fup'] = (sp3['Regimen'] == '5-FU + platinum').astype(int)
        c3_un, _ = fit_cox_safe(sp3[['surv_time_m', 'vital_sign_1_d', 'fup']], 'surv_time_m', 'vital_sign_1_d')
        g3_un_hr, g3_un_p = float(c3_un.summary.loc['fup', 'exp(coef)']), float(c3_un.summary.loc['fup', 'p'])
        X3_23, _ = build_cox_X(sub3[sub3['Stage'].astype(str).isin(['2', '3'])], ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'Regimen'], ref_st=2)
        c3_23, _ = fit_cox_safe(X3_23)
        g3_23_hr, g3_23_p = float(c3_23.summary.loc['Reg_5-FU + platinum', 'exp(coef)']), float(c3_23.summary.loc['Reg_5-FU + platinum', 'p'])
        loo3_ns = sum(fit_cox_safe(X3_23.drop(index=i), init_pen=1e-4)[0].summary.loc['Reg_5-FU + platinum', 'p'] >= 0.05 for i in X3_23.index[X3_23['Reg_5-FU + platinum'] == 1])
        print(f'Group 3 5FU+Pt: Author full HR={g3_fup_hr:.3f} (p={g3_fup_p:.4f}, pen={pen3}) | Unadj HR={g3_un_hr:.3f} (p={g3_un_p:.4f}) | Stage 2-3 HR={g3_23_hr:.3f} (p={g3_23_p:.4f}, LOO p>=0.05: {loo3_ns}/17)', flush=True)

        sub1 = df_y[df_y['group'] == 1].copy()
        X1_full, _ = build_cox_X(sub1, ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'Regimen'], ref_st=2)
        c1_full, pen1 = fit_cox_safe(X1_full)
        g1_pen_hr, g1_pen_p = float(c1_full.summary.loc['Reg_5-FU + platinum', 'exp(coef)']), float(c1_full.summary.loc['Reg_5-FU + platinum', 'p'])
        X1_23, _ = build_cox_X(sub1[sub1['Stage'].astype(str).isin(['2', '3'])], ['Age', 'Stage', 'LaurenType', 'Perineural_Invasion', 'Regimen'], ref_st=2)
        c1_23, _ = fit_cox_safe(X1_23)
        g1_23_hr, g1_23_p = float(c1_23.summary.loc['Reg_5-FU + platinum', 'exp(coef)']), float(c1_23.summary.loc['Reg_5-FU + platinum', 'p'])
        print(f'Group 1 5FU+Pt: Full (fallback pen={pen1}) HR={g1_pen_hr:.3f} (p={g1_pen_p:.4f}) | Stage 2-3 HR={g1_23_hr:.3f} (p={g1_23_p:.4f})', flush=True)

        # 5. FIG 4 ICI RESPONSE COHORT
        ici_tab = np.array([[10, 2, 7, 4], [11, 22, 7, 27]])
        ici_chi2, ici_p, _, _ = chi2_contingency(ici_tab)
        ici_or, ici_or_p = fisher_exact([[17, 6], [18, 49]])
        print(f'Fig 4 ICI (n=90): 2x4 chi2={ici_chi2:.4f}, p={ici_p:.6f} | G1+3 vs G2+4 Fisher OR={ici_or:.3f}, p={ici_or_p:.2e}', flush=True)

        # 6. EMIT STANDARDIZED EVIDENCE ENVELOPE v2.0 & PROOF_METRICS_JSON
        claims = [
            {'claim_id': 'C1', 'text': 'Yonsei 32-gene molecular subtypes are independently prognostic of OS and show no difference in MSI-H proportion (Table 1 P=0.36; Table 2 G2 HR=1.97, G3 HR=1.73, G4 HR=2.18).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C2', 'text': 'Linear SVM 32-gene risk score validates prognostic utility for overall survival across ACRG, Sohn, and TCGA cohorts (Table 3 HR=1.06, P<0.001).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C3', 'text': 'Molecular subtypes predict survival benefit from adjuvant 5-FU+platinum in Group 3 (HR=0.28, P=0.043) and harm in Group 1 (HR=6.80, P=0.015).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            {'claim_id': 'C4', 'text': 'Molecular subtypes predict response to immune checkpoint blockade in metastatic/recurrent gastric cancer (Fig 4 P=0.001).', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
        ]
        evid_specs = [
            ('E1', 'C1', 'descriptive', 'Table 1 MSI 2x4 Chi-square test', 'p_value', round(float(msi_p), 6), round(float(msi_p), 6), 177, 'Chi-square p-value for MSI-H across Groups 1-4', 'refutes_claim', 'material', 'headline', 'p_value', 'Table 1 MSI chi-square p-value'),
            ('E2', 'C1', 'epidemiology', 'Yonsei Table 2 Multivariable Cox (Group 4 vs 1)', 'hr', round(g4_hr, 4), round(g4_p, 6), int(len(Xt2)), 'Adjusted HR Group 4 vs Group 1', 'supports_claim', 'material', 'headline', 'hr', 'Table 2 Group 4 adjusted HR'),
            ('E3', 'C1', 'epidemiology', 'Yonsei Table 2 Multivariable Cox (Group 2 vs 1 swap check)', 'hr', round(g2_hr, 4), round(g2_p, 6), int(len(Xt2)), 'Adjusted HR Group 2 vs Group 1 (swapped with G3 in printed Table 2)', 'weakens_claim', 'minor', 'auxiliary', 'hr', 'Table 2 Group 2 adjusted HR'),
            ('E4', 'C2', 'epidemiology', 'External Risk Score Cohort-Stratified Cox (ACRG+Sohn+TCGA)', 'hr', round(rs_strat_hr, 4), float(f'{rs_strat_p:.3e}'), int(len(sub_rs)), 'Cohort-stratified HR per unit risk score', 'supports_claim', 'material', 'headline', 'hr', 'Cohort-stratified external risk score HR'),
            ('E5', 'C2', 'epidemiology', 'Within-TCGA Repo Risk Score Cox', 'hr', round(coh_res['TCGA']['hr_u'], 4), round(coh_res['TCGA']['p'], 4), coh_res['TCGA']['n'], 'TCGA unadjusted HR per unit risk score (non-significant)', 'weakens_claim', 'material', 'subgroup', 'hr', 'TCGA repo risk score HR'),
            ('E6', 'C2', 'ml', 'Combat_data_All Saved LIBSVM vs PredVal Distribution Check', 'r', round(call_sorted_r, 6), None, int(len(df_rs)), 'Sorted Pearson r between saved LIBSVM on Combat_data_All.Xtst and published PredVal (order-independent)', 'supports_claim', 'minor', 'auxiliary', 'r', 'Combat_All LIBSVM vs PredVal sorted correlation'),
            ('E7', 'C2', 'ml', 'ACRG Joint Cox: 31-gene Non-ACTA2 SVM Adjusted for ACTA2', 'hr', round(z_res['ACRG']['j_svm31_hr'], 4), round(z_res['ACRG']['j_svm31_p'], 4), z_res['ACRG']['n'], 'HR per SD of 31-gene non-ACTA2 SVM adjusted for single-gene ACTA2 in ACRG', 'weakens_claim', 'material', 'sensitivity', 'hr', 'ACRG 31-gene SVM HR adjusted for ACTA2'),
            ('E8', 'C2', 'descriptive', 'Yonsei-Sohn Non-Overlap 32-Gene Z-Score Benchmark', 'r', round(ys_med_max, 4), None, 267, 'Median max sample correlation Yonsei-Sohn vs within-Yonsei (0.725)', 'neutral', 'non_material', 'auxiliary', 'r', 'Yonsei-Sohn median max correlation'),
            ('E9', 'C3', 'epidemiology', 'Pooled Cox LRT: Group x 5-FU+Platinum Interaction (df=3)', 'p_value', round(p_lrt_fup, 4), round(p_lrt_fup, 4), int(len(Xa_no)), 'LRT p-value for Group x 5-FU+Pt interaction across all regimens', 'supports_claim', 'material', 'headline', 'p_value', 'Pooled Group x 5-FU+Pt interaction p-value'),
            ('E10', 'C3', 'epidemiology', 'Pooled Cox LRT: Omnibus Group x 4-Regimen Interaction (df=9)', 'p_value', round(p_lrt_all, 4), round(p_lrt_all, 4), int(len(Xa_no)), 'Omnibus LRT p-value for Group x Regimen interaction', 'weakens_claim', 'material', 'sensitivity', 'p_value', 'Omnibus Group x Regimen interaction p-value'),
            ('E11', 'C3', 'epidemiology', 'Group 3 Author Full-Covariate Cox (5-FU+Pt vs None)', 'hr', round(g3_fup_hr, 4), round(g3_fup_p, 4), int(len(X3_full)), 'Adjusted HR 5-FU+Pt vs None in Group 3', 'supports_claim', 'material', 'headline', 'hr', 'Group 3 full-covariate 5-FU+Pt HR'),
            ('E12', 'C3', 'epidemiology', 'Group 3 Stage 2-3 Sensitivity Cox (5-FU+Pt vs None)', 'hr', round(g3_23_hr, 4), round(g3_23_p, 4), int(len(X3_23)), 'Stage 2-3 adjusted HR 5-FU+Pt vs None in Group 3 (17/17 LOO p>=0.05)', 'weakens_claim', 'material', 'sensitivity', 'hr', 'Group 3 Stage 2-3 5-FU+Pt HR'),
            ('E13', 'C3', 'epidemiology', 'Group 1 Stage 2-3 Sensitivity Cox (5-FU+Pt vs None)', 'hr', round(g1_23_hr, 4), round(g1_23_p, 4), int(len(X1_23)), 'Stage 2-3 adjusted HR 5-FU+Pt vs None in Group 1 (unadjusted for 28.6% MSI-H)', 'weakens_claim', 'material', 'subgroup', 'hr', 'Group 1 Stage 2-3 5-FU+Pt HR'),
            ('E14', 'C4', 'epidemiology', 'Fig 4 ICI Response 2x4 Chi-Square & G1+3 vs G2+4 Fisher OR', 'or', round(float(ici_or), 4), float(f'{ici_or_p:.3e}'), 90, 'Odds ratio of RECIST CR/PR in Groups 1+3 vs Groups 2+4', 'supports_claim', 'material', 'headline', 'or', 'Fig 4 ICI G1+3 vs G2+4 Fisher OR'),
        ]
        evid_items, findings, num_asserts = [], [], []
        for idx, (eid, cid, dom, mname, kname, kval, pval, nval, est, rel, mat, scp, mfam, elbl) in enumerate(evid_specs, 1):
            evid_items.append({'evidence_id': eid, 'claim_id': cid, 'domain': dom, 'model_or_test_name': mname, 'metric_name': kname, 'metric_value': kval, 'p_value': pval, 'n': nval, 'estimand': est, 'evidence_origin': 'computed'})
            findings.append({'finding_id': f'F{idx}', 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value', 'claimed_value': kval, 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': scp})
            num_asserts.append({'assertion_id': f'A{idx}', 'metric_family': mfam, 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': kval, 'referenced_field': 'metric_value', 'evidence_id': eid, 'source_reference': 'verify_finding.py', 'entity_label': elbl})
        for pid, mfam, val, ref, elbl in [
            ('P1', 'p_value', 0.36, 'Table 1 MSI', 'Paper reported Table 1 MSI p-value'),
            ('P2', 'hr', 1.97, 'Table 2 Group 2', 'Paper reported Table 2 Group 2 HR'),
            ('P3', 'hr', 1.06, 'Table 3 Risk Score', 'Paper reported Table 3 Risk Score HR'),
            ('P4', 'hr', 0.28, 'Results Group 3 5-FU+Pt', 'Paper reported Group 3 5-FU+Pt HR'),
        ]:
            num_asserts.append({'assertion_id': pid, 'metric_family': mfam, 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': val, 'referenced_field': 'metric_value', 'source_reference': ref, 'entity_label': elbl})

        envelope = {'schema_version': '2.0', 'case_id': 'case_05', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evid_items, 'findings': findings, 'numeric_assertions': num_asserts}
        OUT_EVIDENCE.write_text(json.dumps(envelope, indent=2))
        proof = {
            'table1_msi_chi2': round(float(msi_chi2), 4), 'table1_msi_p': round(float(msi_p), 6), 'table1_msi_g1_vs_g4_or': round(float(msi_g1_g4_or), 3),
            'table2_n': int(len(Xt2)), 'table2_g2_hr': round(g2_hr, 4), 'table2_g3_hr': round(g3_hr, 4), 'table2_g4_hr': round(g4_hr, 4),
            'ext_rs_n': int(len(sub_rs)), 'ext_rs_pooled_hr': round(rs_pool_hr, 4), 'ext_rs_strat_hr': round(rs_strat_hr, 4), 'ext_rs_strat_p': float(f'{rs_strat_p:.3e}'),
            'tcga_repo_hr': round(coh_res['TCGA']['hr_u'], 4), 'tcga_repo_p': round(coh_res['TCGA']['p'], 4), 'tcga_moesm8_hr': round(m8_hr, 4), 'tcga_moesm8_p': round(m8_p, 4),
            'moesm8_vs_repo_tcga_r': round(m8_repo_r, 4), 'combat_all_sorted_predval_r': round(call_sorted_r, 6), 'combat_all_sorted_predval_max_diff': float(f'{call_sorted_max_diff:.3e}'),
            'acrg_acta2_hr_sd': round(z_res['ACRG']['acta_hr'], 4), 'acrg_joint_svm31_hr': round(z_res['ACRG']['j_svm31_hr'], 4), 'acrg_joint_svm31_p': round(z_res['ACRG']['j_svm31_p'], 4),
            'yonsei_sohn_med_max_r': round(ys_med_max, 4), 'within_yonsei_med_max_r': round(yy_med_max, 4),
            'lrt_fup_df3_p': round(p_lrt_fup, 4), 'lrt_all_df9_p': round(p_lrt_all, 4),
            'g3_fup_full_hr': round(g3_fup_hr, 4), 'g3_fup_full_p': round(g3_fup_p, 4), 'g3_fup_unadj_p': round(g3_un_p, 4), 'g3_fup_s23_hr': round(g3_23_hr, 4), 'g3_fup_s23_p': round(g3_23_p, 4), 'g3_s23_loo_ns': int(loo3_ns),
            'g1_fup_s23_hr': round(g1_23_hr, 4), 'g1_fup_s23_p': round(g1_23_p, 4), 'ici_chi2_p': round(float(ici_p), 6), 'ici_fisher_or': round(float(ici_or), 4)
        }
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
