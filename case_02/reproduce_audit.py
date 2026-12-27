#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_02.

Reads public datasets from DATA_DIR (default: data/case_02/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_02"),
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
        import json, os, warnings
        from pathlib import Path
        import joblib
        import numpy as np
        import pandas as pd
        from lifelines import CoxPHFitter
        from lifelines.exceptions import ConvergenceError
        from lifelines.statistics import logrank_test, proportional_hazard_test
        from scipy import stats
        from scipy.optimize import nnls
        from statsmodels.stats.multitest import multipletests

        warnings.filterwarnings('ignore')


        def fit_cox(df, dur, ev):
            for pen in (0.0, 0.01, 0.1):
                try:
                    cph = CoxPHFitter(penalizer=pen).fit(df, duration_col=dur, event_col=ev)
                    if pen > 0:
                        print(f'  [Cox fallback penalizer={pen}]', flush=True)
                    return cph, pen
                except (ConvergenceError, ValueError, np.linalg.LinAlgError):
                    continue
            raise RuntimeError('CoxPHFitter failed at all penalizer levels')


        def main():
            data_dir = Path(os.environ['DATA_DIR'])
            repo = data_dir / 'epigenetic-neural-glioblastoma' / 'code'
            out_dir = Path(__file__).resolve().parent

            # 1. TCGA SURVIVAL & COVARIATE AUDIT
            allg = pd.read_csv(repo / 'TCGA' / 'Allgroups_noDupIDs.csv')
            allg['dtd'] = pd.to_numeric(allg['days to death'], errors='coerce')
            allg['vital'] = pd.to_numeric(allg['vital status (0=alive, 1=dead)'], errors='coerce')
            allg['age'] = pd.to_numeric(allg['age at index'], errors='coerce')
            allg['year'] = pd.to_numeric(allg['year of diagnosis'], errors='coerce')
            allg['male'] = (allg['gender'] == 'male').astype(float)
            allg['nb'] = allg['Neural subgroup (0=low, 1=high)'].astype(float)
            allg['ns'] = pd.to_numeric(allg['Neural signature score'], errors='coerce')
            allg['ns10'] = allg['ns'] * 10.0
            allg['meth_mes'] = (allg['paper_Supervised.DNA.Methylation.Cluster'] == 'Mesenchymal-like').astype(float)
            allg['meth_lgm6'] = (allg['paper_Supervised.DNA.Methylation.Cluster'] == 'LGm6-GBM').astype(float)

            n_tcga_all = int(len(allg))
            n_alive_nodtd = int(((allg['vital'] == 0) & allg['dtd'].isna()).sum())
            _, p_vital = stats.fisher_exact(pd.crosstab(allg['nb'], allg['vital']))
            dec = allg.dropna(subset=['dtd', 'vital']).query('dtd > 0').copy()
            wt = dec[dec['paper_IDH.status'] == 'WT'].copy()
            wt['ns10c'] = (wt['ns'] - wt['ns'].mean()) * 10.0
            wt['ns10c2'] = wt['ns10c'] ** 2

            med_lo = float(dec.loc[dec['nb'] == 0, 'dtd'].median() / 30.4375)
            med_hi = float(dec.loc[dec['nb'] == 1, 'dtd'].median() / 30.4375)
            lr_all = logrank_test(dec.loc[dec['nb'] == 0, 'dtd'], dec.loc[dec['nb'] == 1, 'dtd'])
            rho_sp, p_sp = stats.spearmanr(dec['ns'], dec['dtd'])

            cox_specs = [
                ('M1_TCGA_bin_unadj', dec, ['nb']),
                ('M2_TCGA_cont10_unadj', dec, ['ns10']),
                ('M3_TCGA_bin_age_sex', dec, ['nb', 'age', 'male']),
                ('M4_TCGA_cont10_age_sex', dec, ['ns10', 'age', 'male']),
                ('M5_TCGA_bin_IDHWT_age_sex', wt, ['nb', 'age', 'male']),
                ('M6_TCGA_bin_full_meth', dec[dec['paper_Supervised.DNA.Methylation.Cluster'].notna()], ['nb', 'age', 'male', 'year', 'meth_mes', 'meth_lgm6']),
                ('M7_TCGA_quad_IDHWT_age_sex', wt, ['ns10c', 'ns10c2', 'age', 'male']),
            ]
            cox_res = {}
            print('=== 1. TCGA-GBM EXTERNAL SURVIVAL COHORT (STAGED N=121, DECEASED N=84) ===', flush=True)
            print(f'Provenance: N={n_tcga_all} (alive w/o follow-up={n_alive_nodtd}, vital Fisher p={p_vital:.4f}); medOS low={med_lo:.2f}m vs high={med_hi:.2f}m, logrank p={lr_all.p_value:.5f}', flush=True)
            for lbl, src, cols in cox_specs:
                d = src[['dtd', 'vital'] + cols].dropna()
                cph, _ = fit_cox(d, 'dtd', 'vital')
                target = 'ns10c2' if lbl.startswith('M7') else cols[0]
                hr = float(np.exp(cph.params_[target]))
                lo_ci, hi_ci = [float(x) for x in np.exp(cph.confidence_intervals_.loc[target].values)]
                pval = float(cph.summary.loc[target, 'p'])
                cox_res[lbl] = {'hr': hr, 'ci_lo': lo_ci, 'ci_hi': hi_ci, 'p': pval, 'n': int(len(d)), 'var': target}
                print(f'Model {lbl}: var={target}, HR={hr:.3f} (95% CI {lo_ci:.3f}-{hi_ci:.3f}), p={pval:.5f}, N={len(d)}', flush=True)

            dm3 = dec[['dtd', 'vital', 'nb', 'age', 'male']].dropna()
            cm3, _ = fit_cox(dm3, 'dtd', 'vital')
            ph_min_p = float(proportional_hazard_test(cm3, dm3, time_transform='rank').summary['p'].min())
            cl_sub = dec[dec['paper_Transcriptome.Subtype'] == 'CL']
            lr_cl = logrank_test(cl_sub.loc[cl_sub['nb'] == 0, 'dtd'], cl_sub.loc[cl_sub['nb'] == 1, 'dtd'])
            nb_json = json.loads((repo / 'TCGA' / 'maf_groups_combine_and_associate_with_groups.ipynb').read_text())
            nb_src = '\n'.join(''.join(c['source']) for c in nb_json['cells'] if c['cell_type'] == 'code')
            nb_dead_only = ('vital status (0=alive, 1=dead)"]==1' in nb_src)
            nb_mean_as_med = ('.mean()' in nb_src and 'median survival' in nb_src.lower())
            print(f'Diagnostics: Spearman(score,dtd) rho={rho_sp:.4f} (p={p_sp:.4f}) | M3 min PH p={ph_min_p:.4f} | CL subgroup (n={len(cl_sub)}) logrank p={lr_cl.p_value:.5f}', flush=True)
            print(f'Author TCGA notebook checks: deceased_only_filter={nb_dead_only}, mean_labeled_median={nb_mean_as_med}', flush=True)

            # 2. TCGA SOMATIC MUTATIONS (CORRECTED PARSER: EXCLUDING No_mutation & Unavailable)
            print('\n=== 2. TCGA SOMATIC MUTATION ENRICHMENT (CORRECTED PARSER) ===', flush=True)
            maf = pd.read_csv(repo / 'TCGA' / 'maf_matched.csv')
            genes = ['PTEN', 'EGFR', 'RB1', 'TP53', 'NF1', 'PIK3R1', 'ATRX', 'PIK3CA', 'TERT', 'CIC', 'FUBP1']
            mut_rows = []
            for g in genes:
                s = maf[g].astype(str).str.strip()
                valid = ~s.isin(['Unavailable', 'nan', 'NaN', 'None', ''])
                sub_g = maf.loc[valid]
                mut = (s.loc[valid] != 'No_mutation').astype(int)
                grp = sub_g['Neural subgroup (0=low, 1=high)']
                a, b = int(((grp == 1) & (mut == 1)).sum()), int(((grp == 1) & (mut == 0)).sum())
                c, d_ = int(((grp == 0) & (mut == 1)).sum()), int(((grp == 0) & (mut == 0)).sum())
                odds, p = stats.fisher_exact([[a, b], [c, d_]])
                mut_rows.append({'gene': g, 'lo_mut': c, 'lo_n': c + d_, 'hi_mut': a, 'hi_n': a + b, 'or': float(odds), 'p': float(p)})
            qs = multipletests([r['p'] for r in mut_rows], method='fdr_bh')[1]
            mut_map = {}
            for r, q in zip(mut_rows, qs):
                r['q'] = float(q)
                mut_map[r['gene']] = r
            n_mut_sig = int(sum(r['q'] < 0.05 for r in mut_rows))
            for g in ['TP53', 'PIK3CA', 'ATRX']:
                r = mut_map[g]
                print(f'Mutation {g}: low={r["lo_mut"]}/{r["lo_n"]} ({100*r["lo_mut"]/r["lo_n"]:.1f}%) vs high={r["hi_mut"]}/{r["hi_n"]} ({100*r["hi_mut"]/r["hi_n"]:.1f}%), OR={r["or"]:.3f}, p={r["p"]:.4f}, BH_q={r["q"]:.4f}', flush=True)
            print(f'Total genes passing BH FDR<0.05: {n_mut_sig}/11 (min BH_q={min(qs):.4f})', flush=True)

            # 3. DMP-VS-MOSS OVERLAP, CLASSIFIER WEIGHTS & NNLS DECONVOLUTION
            print('\n=== 3. MOSS OVERLAP, LOGREG CLASSIFIER & NNLS DECONVOLUTION ===', flush=True)
            moss = pd.read_csv(repo / 'DNAm_deconv' / 'signatures' / 'moss.csv')
            diff_cpg = pd.read_csv(repo / 'neural_group_classification' / 'diff_CpG_all.csv')
            cpg_all = pd.read_csv(repo / 'neural_group_classification' / 'cpg_dmpfinder_all.csv')
            feats = pd.read_csv(repo / 'neural_group_classification' / 'features.csv')
            moss_set, diff_set, all_set = set(moss['CpGs']), set(diff_cpg['Unnamed: 0']), set(cpg_all['Unnamed: 0'])
            k_ov = len(diff_set & moss_set)
            k_moss_tested = len(moss_set & all_set)
            exp_ov = len(diff_set) * k_moss_tested / len(all_set)
            fold_ov = float(k_ov / exp_ov)
            p_hyp = float(stats.hypergeom.sf(k_ov - 1, len(all_set), k_moss_tested, len(diff_set)))
            clf = joblib.load(repo / 'neural_group_classification' / 'logregCV_allCpG.pkl')
            coefs = np.abs(clf.coef_.ravel())
            in_m = np.array([c in moss_set for c in feats['Unnamed: 0']])
            l1_moss_share = float(coefs[in_m].sum() / coefs.sum())
            p_coef_mwu = float(stats.mannwhitneyu(coefs[in_m], coefs[~in_m]).pvalue)

            betas = pd.read_csv(repo / 'example_neural_classification' / 'betas.csv').set_index('Unnamed: 0')
            betas = betas[~betas.index.duplicated(keep='first')]
            nnls_out = {}
            for sname, fn, idx in [('moss', 'moss.csv', 'CpGs'), ('sig_withGBM', 'signature_withGBM.csv', 'Unnamed: 0'), ('sig_withoutGBM', 'signature_withoutGBM.csv', 'Unnamed: 0')]:
                s = pd.read_csv(repo / 'DNAm_deconv' / 'signatures' / fn).set_index(idx)
                s = s[~s.index.duplicated(keep='first')]
                cm = betas.index.intersection(s.index)
                A = s.loc[cm].apply(pd.to_numeric, errors='coerce').values
                b = pd.to_numeric(betas.loc[cm].iloc[:, 0], errors='coerce').values
                mk = np.isfinite(b) & np.all(np.isfinite(A), axis=1)
                w, _ = nnls(A[mk], b[mk])
                w = w / w.sum()
                nnls_out[sname] = {'weights': pd.Series(w, index=s.columns).to_dict(), 'n_cpg': int(mk.sum())}
            moss_neur = float(nnls_out['moss']['weights']['Cortical_neurons'])
            gbm_neur = float(nnls_out['sig_withGBM']['weights']['Neuron'])
            nogbm_neur = float(nnls_out['sig_withoutGBM']['weights']['Neuron'])
            print(f'DMP-Moss overlap: {k_ov}/{len(diff_set)} ({100*k_ov/len(diff_set):.2f}%), fold={fold_ov:.2f}x, hypergeom p={p_hyp:.3e}', flush=True)
            print(f'logregCV L1 Moss weight share={100*l1_moss_share:.2f}% (mean |coef| MWU p={p_coef_mwu:.4f})', flush=True)
            print(f'Example GBM NNLS Neuron: Moss={moss_neur:.4f} vs sig_withGBM={gbm_neur:.4f} vs sig_withoutGBM={nogbm_neur:.4f}', flush=True)

            # 4. FFPE PROTEOMICS MISSINGNESS, SUBTYPE CONFOUNDING & WGCNA FDR
            print('\n=== 4. FFPE PROTEOMICS & WGCNA FDR AUDIT ===', flush=True)
            meta28 = pd.read_csv(repo / 'WGCNA_proteomics' / 'processed' / 'metadata.csv')
            meta28['sub_clean'] = meta28['Subtype'].replace({'MES?': 'MES'})
            p_batch = float(stats.chi2_contingency(pd.crosstab(meta28['batch'], meta28['Neuronal subclass (0=low, 1=high)']))[1])
            ct_sub = pd.crosstab(meta28['sub_clean'], meta28['Neuronal subclass (0=low, 1=high)'])
            p_sub = float(stats.chi2_contingency(ct_sub)[1])
            rtk_tbl = [[int(ct_sub.loc['RTKI', 1]), int(ct_sub.loc['RTKI', 0])], [int(ct_sub.loc['RTKII', 1]), int(ct_sub.loc['RTKII', 0])]]
            or_rtk, p_rtk = [float(x) for x in stats.fisher_exact(rtk_tbl)]
            sh1 = pd.read_excel(repo / 'WGCNA_proteomics' / 'data' / 'Mar23_AG_Rickleffs_GBM_Report.xlsx', sheet_name='1', header=1)
            mat1 = sh1[sh1.columns[4:]].apply(pd.to_numeric, errors='coerce')
            mat1_valid = mat1.loc[mat1.notna().any(axis=1), mat1.notna().any(axis=0)]
            miss_valid = float(mat1_valid.isna().mean().mean())
            mt_cor = pd.read_csv(repo / 'WGCNA_proteomics' / 'moduleTraitCor.csv', index_col=0)
            mt_p = pd.read_csv(repo / 'WGCNA_proteomics' / 'moduleTraitPvalue.csv', index_col=0)
            mt_q = pd.Series(multipletests(mt_p['high'], method='fdr_bh')[1], index=mt_p.index)
            r_mebrown, p_mebrown, q_mebrown = float(mt_cor.loc['MEbrown', 'high']), float(mt_p.loc['MEbrown', 'high']), float(mt_q.loc['MEbrown'])
            r_meblue, p_meblue, q_meblue = float(mt_cor.loc['MEblue', 'high']), float(mt_p.loc['MEblue', 'high']), float(mt_q.loc['MEblue'])
            print(f'Proteomics (n=28): missingness={100*miss_valid:.2f}% ({mat1_valid.shape[0]}x{mat1_valid.shape[1]}), batch chi2 p={p_batch:.4f}, Subtype chi2 p={p_sub:.5f}, RTKI-vs-RTKII OR={or_rtk:.2f} (p={p_rtk:.5f})', flush=True)
            print(f'WGCNA (19 modules, n=27): MEbrown r={r_mebrown:.3f} (p={p_mebrown:.5f}, BH_q={q_mebrown:.4f}) | MEblue(synaptic) r={r_meblue:.3f} (p={p_meblue:.5f}, BH_q={q_meblue:.4f})', flush=True)

            # 5. EMIT PROOF_METRICS_JSON AND EVIDENCE.JSON (EvidenceEnvelope v2.0)
            metrics = {
                'tcga_staged_n': n_tcga_all, 'tcga_deceased_n': int(len(dec)), 'tcga_alive_no_followup_n': n_alive_nodtd,
                'tcga_medOS_low_mo': round(med_lo, 3), 'tcga_medOS_high_mo': round(med_hi, 3), 'tcga_logrank_p': round(float(lr_all.p_value), 6),
                'tcga_unadj_bin_hr': round(cox_res['M1_TCGA_bin_unadj']['hr'], 4), 'tcga_unadj_bin_p': round(cox_res['M1_TCGA_bin_unadj']['p'], 6),
                'tcga_adj_age_sex_bin_hr': round(cox_res['M3_TCGA_bin_age_sex']['hr'], 4), 'tcga_adj_age_sex_bin_p': round(cox_res['M3_TCGA_bin_age_sex']['p'], 6),
                'tcga_adj_full_meth_bin_hr': round(cox_res['M6_TCGA_bin_full_meth']['hr'], 4), 'tcga_adj_full_meth_bin_p': round(cox_res['M6_TCGA_bin_full_meth']['p'], 6),
                'tcga_cont10_adj_hr': round(cox_res['M4_TCGA_cont10_age_sex']['hr'], 4), 'tcga_cont10_adj_p': round(cox_res['M4_TCGA_cont10_age_sex']['p'], 6),
                'tcga_quad_idhwt_hr': round(cox_res['M7_TCGA_quad_IDHWT_age_sex']['hr'], 4), 'tcga_quad_idhwt_p': round(cox_res['M7_TCGA_quad_IDHWT_age_sex']['p'], 6),
                'tcga_cl_logrank_p': round(float(lr_cl.p_value), 6), 'tcga_ph_min_p': round(ph_min_p, 4),
                'tcga_pik3ca_or': round(mut_map['PIK3CA']['or'], 4), 'tcga_pik3ca_p': round(mut_map['PIK3CA']['p'], 6), 'tcga_pik3ca_q': round(mut_map['PIK3CA']['q'], 6),
                'tcga_tp53_or': round(mut_map['TP53']['or'], 4), 'tcga_tp53_p': round(mut_map['TP53']['p'], 6), 'tcga_tp53_q': round(mut_map['TP53']['q'], 6),
                'dmp_moss_overlap_n': k_ov, 'dmp_moss_fold': round(fold_ov, 3), 'logreg_moss_l1_share': round(l1_moss_share, 4),
                'nnls_moss_neuron': round(moss_neur, 4), 'nnls_withGBM_neuron': round(gbm_neur, 4),
                'proteomics_missing_prop': round(miss_valid, 4), 'proteomics_rtk_or': round(or_rtk, 3), 'proteomics_rtk_p': round(p_rtk, 6),
                'wgcna_mebrown_r': round(r_mebrown, 4), 'wgcna_mebrown_q': round(q_mebrown, 5),
                'wgcna_meblue_r': round(r_meblue, 4), 'wgcna_meblue_p': round(p_meblue, 6), 'wgcna_meblue_q': round(q_meblue, 5),
            }
            print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)

            claims = [
                {'claim_id': 'C1', 'text': 'High-neural epigenetic signature (cutoff 0.41) predicts shorter overall survival in external TCGA-GBM validation (reported P < 0.01, medOS 12.0 vs 17.1 mo) and is an independent prognostic factor.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C2', 'text': 'High-neural glioblastomas have higher PIK3CA and TP53 somatic mutation frequencies, confirmed in paired TCGA epigenetic and sequencing data.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
                {'claim_id': 'C3', 'text': 'High-neural synaptic character is validated in the FFPE tumor proteome (n = 28), and RTK I and RTK II subclasses share comparable high-neural signatures.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
                {'claim_id': 'C4', 'text': 'Moss et al. bulk DNA methylation deconvolution identifies a malignant neural signature reproducible via 1,289 differentially methylated CpG sites.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
            ]
            evidence_items = [
                {'evidence_id': 'E1', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TCGA_deceased_unadj_binary_CoxPH', 'metric_name': 'hr', 'metric_value': cox_res['M1_TCGA_bin_unadj']['hr'], 'p_value': cox_res['M1_TCGA_bin_unadj']['p'], 'n': cox_res['M1_TCGA_bin_unadj']['n'], 'estimand': 'Unadjusted Cox HR (high vs low neural >=0.41, deceased-only TCGA)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E2', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TCGA_deceased_age_sex_adj_binary_CoxPH', 'metric_name': 'hr', 'metric_value': cox_res['M3_TCGA_bin_age_sex']['hr'], 'p_value': cox_res['M3_TCGA_bin_age_sex']['p'], 'n': cox_res['M3_TCGA_bin_age_sex']['n'], 'estimand': 'Age+sex-adjusted conditional Cox HR (high vs low neural >=0.41)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E3', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TCGA_deceased_full_meth_adj_binary_CoxPH', 'metric_name': 'hr', 'metric_value': cox_res['M6_TCGA_bin_full_meth']['hr'], 'p_value': cox_res['M6_TCGA_bin_full_meth']['p'], 'n': cox_res['M6_TCGA_bin_full_meth']['n'], 'estimand': 'Age+sex+year+methylation-cluster-adjusted Cox HR (high vs low neural)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E4', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TCGA_deceased_age_sex_adj_continuous_CoxPH', 'metric_name': 'hr', 'metric_value': cox_res['M4_TCGA_cont10_age_sex']['hr'], 'p_value': cox_res['M4_TCGA_cont10_age_sex']['p'], 'n': cox_res['M4_TCGA_cont10_age_sex']['n'], 'estimand': 'Age+sex-adjusted Cox HR per +0.10 continuous neural signature score', 'evidence_origin': 'computed'},
                {'evidence_id': 'E5', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TCGA_ClassicLike_Transcriptome_logrank', 'metric_name': 'p_value', 'metric_value': float(lr_cl.p_value), 'p_value': float(lr_cl.p_value), 'n': int(len(cl_sub)), 'estimand': 'Two-sided log-rank p-value within CL transcriptome subgroup', 'evidence_origin': 'computed'},
                {'evidence_id': 'E6', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'TCGA_MAF_PIK3CA_Fisher_exact', 'metric_name': 'or', 'metric_value': mut_map['PIK3CA']['or'], 'p_value': mut_map['PIK3CA']['p'], 'n': mut_map['PIK3CA']['lo_n'] + mut_map['PIK3CA']['hi_n'], 'estimand': 'Odds ratio of PIK3CA mutation in high vs low neural TCGA-GBM', 'evidence_origin': 'computed'},
                {'evidence_id': 'E7', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'TCGA_MAF_TP53_Fisher_exact', 'metric_name': 'or', 'metric_value': mut_map['TP53']['or'], 'p_value': mut_map['TP53']['p'], 'n': mut_map['TP53']['lo_n'] + mut_map['TP53']['hi_n'], 'estimand': 'Odds ratio of TP53 mutation in high vs low neural TCGA-GBM', 'evidence_origin': 'computed'},
                {'evidence_id': 'E8', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Proteomics_WGCNA_MEblue_BH_FDR', 'metric_name': 'p_value', 'metric_value': q_meblue, 'p_value': p_meblue, 'n': 27, 'estimand': 'BH FDR q-value across 19 WGCNA modules for synaptic MEblue-high correlation', 'evidence_origin': 'computed'},
                {'evidence_id': 'E9', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Proteomics_RTKI_vs_RTKII_Neural_Fisher', 'metric_name': 'or', 'metric_value': or_rtk, 'p_value': p_rtk, 'n': int(sum(sum(r) for r in rtk_tbl)), 'estimand': 'Odds ratio of high-neural classification in RTKI vs RTKII proteomics samples', 'evidence_origin': 'computed'},
                {'evidence_id': 'E10', 'claim_id': 'C4', 'domain': 'ml', 'model_or_test_name': 'LogRegCV_allCpG_Moss_L1_weight_share', 'metric_name': 'proportion', 'metric_value': l1_moss_share, 'p_value': p_coef_mwu, 'n': int(len(coefs)), 'estimand': 'Share of L1 classifier weight on 79 Moss-overlapping CpGs among 1,289 DMPs', 'evidence_origin': 'computed'},
                {'evidence_id': 'E11', 'claim_id': 'C4', 'domain': 'biology', 'model_or_test_name': 'Example_GBM_NNLS_signature_withGBM_Neuron', 'metric_name': 'proportion', 'metric_value': gbm_neur, 'p_value': None, 'n': nnls_out['sig_withGBM']['n_cpg'], 'estimand': 'NNLS Neuron fraction using brain-aware signature_withGBM vs Moss Cortical_neurons', 'evidence_origin': 'computed'},
            ]
            findings = [
                {'finding_id': 'F1', 'claim_id': 'C1', 'evidence_ids': ['E1'], 'referenced_field': 'p_value', 'claimed_value': cox_res['M1_TCGA_bin_unadj']['p'], 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'material', 'scope': 'headline'},
                {'finding_id': 'F2', 'claim_id': 'C1', 'evidence_ids': ['E2'], 'referenced_field': 'metric_value', 'claimed_value': cox_res['M3_TCGA_bin_age_sex']['hr'], 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F3', 'claim_id': 'C1', 'evidence_ids': ['E3'], 'referenced_field': 'p_value', 'claimed_value': cox_res['M6_TCGA_bin_full_meth']['p'], 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F4', 'claim_id': 'C1', 'evidence_ids': ['E4'], 'referenced_field': 'metric_value', 'claimed_value': cox_res['M4_TCGA_cont10_age_sex']['hr'], 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F5', 'claim_id': 'C1', 'evidence_ids': ['E5'], 'referenced_field': 'p_value', 'claimed_value': float(lr_cl.p_value), 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'minor', 'scope': 'subgroup'},
                {'finding_id': 'F6', 'claim_id': 'C2', 'evidence_ids': ['E6'], 'referenced_field': 'metric_value', 'claimed_value': mut_map['PIK3CA']['or'], 'claimed_operator': '=', 'relationship': 'refutes_claim', 'materiality': 'material', 'scope': 'headline'},
                {'finding_id': 'F7', 'claim_id': 'C2', 'evidence_ids': ['E7'], 'referenced_field': 'p_value', 'claimed_value': mut_map['TP53']['p'], 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'minor', 'scope': 'headline'},
                {'finding_id': 'F8', 'claim_id': 'C3', 'evidence_ids': ['E8'], 'referenced_field': 'metric_value', 'claimed_value': q_meblue, 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F9', 'claim_id': 'C3', 'evidence_ids': ['E9'], 'referenced_field': 'p_value', 'claimed_value': p_rtk, 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'material', 'scope': 'sensitivity'},
                {'finding_id': 'F10', 'claim_id': 'C4', 'evidence_ids': ['E10'], 'referenced_field': 'metric_value', 'claimed_value': l1_moss_share, 'claimed_operator': '=', 'relationship': 'supports_claim', 'materiality': 'minor', 'scope': 'auxiliary'},
                {'finding_id': 'F11', 'claim_id': 'C4', 'evidence_ids': ['E11'], 'referenced_field': 'metric_value', 'claimed_value': gbm_neur, 'claimed_operator': '=', 'relationship': 'weakens_claim', 'materiality': 'minor', 'scope': 'sensitivity'},
            ]
            ev_map = {e['evidence_id']: e for e in evidence_items}
            numeric_assertions = []
            for idx, f in enumerate(findings, 1):
                eid = f['evidence_ids'][0]
                item = ev_map[eid]
                rf = f['referenced_field']
                mf = 'p_value' if rf == 'p_value' else item['metric_name']
                numeric_assertions.append({
                    'assertion_id': f'A{idx}', 'metric_family': mf, 'quantity_role': 'executed_empirical_result',
                    'origin': 'computed', 'value': float(item[rf]), 'referenced_field': rf, 'evidence_id': eid,
                    'source_reference': f'verify_finding.py:{item["model_or_test_name"]}', 'entity_label': f'{f["finding_id"]}_{eid}_{rf}',
                })
            numeric_assertions.extend([
                {'assertion_id': 'A12', 'metric_family': 'hr', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': float(cox_res['M3_TCGA_bin_age_sex']['hr'] - cox_res['M1_TCGA_bin_unadj']['hr']), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E2', 'E1'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py:HR_adj_minus_unadj', 'entity_label': 'TCGA_binary_Cox_HR_shift_after_age_sex_adjustment'},
                {'assertion_id': 'A13', 'metric_family': 'n', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 187.0, 'referenced_field': 'n', 'source_reference': 'Results: Epigenetic neural signature predicts patients outcome (Fig. 1g)', 'entity_label': 'Paper_reported_TCGA_GBM_validation_N'},
                {'assertion_id': 'A14', 'metric_family': 'or', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 1.96, 'referenced_field': 'metric_value', 'source_reference': 'Results: Epigenetic neural signature predicts patients outcome (Fig. 1h)', 'entity_label': 'Paper_reported_clinical_cohort_OS_OR'},
            ])

            envelope = {
                'schema_version': '2.0', 'case_id': 'case_02', 'execution_status': 'ok',
                'claims': claims, 'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions,
            }
            (out_dir / 'evidence.json').write_text(json.dumps(envelope, indent=2))
            print(f'Wrote {out_dir / "evidence.json"} ({len(evidence_items)} evidence items, {len(findings)} findings, {len(numeric_assertions)} assertions)', flush=True)


        if __name__ == '__main__':
            main()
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
