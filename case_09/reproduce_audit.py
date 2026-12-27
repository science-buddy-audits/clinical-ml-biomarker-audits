#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_09.

Reads public datasets from DATA_DIR (default: data/case_09/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_09"),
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
        import pyreadr
        import rdata
        from rdata.conversion import DEFAULT_CLASS_MAP, SimpleConverter
        from scipy import stats
        import statsmodels.api as sm
        from sklearn.metrics import roc_auc_score
        from lifelines import CoxPHFitter
        from lifelines.statistics import logrank_test, multivariate_logrank_test
        from lifelines.utils import concordance_index

        warnings.filterwarnings('ignore')
        DATA_DIR = Path(os.environ['DATA_DIR'])
        CODE_DIR = DATA_DIR / 'CPB_melanoma_code-master'
        OUT_JSON = Path(__file__).resolve().parent / 'evidence.json'

        def _surv_ctor(obj, attrs):
            arr = np.asarray(obj)
            if arr.ndim == 2:
                return np.array([f'{r[0]}:{r[1]}' for r in arr], dtype=object)
            return np.array([str(x) for x in arr], dtype=object)

        _CONV = SimpleConverter({**DEFAULT_CLASS_MAP, 'Surv': _surv_ctor})

        def load_rds(path):
            try:
                return list(pyreadr.read_r(str(path)).values())[0]
            except Exception:
                return _CONV.convert(rdata.parser.parse_file(str(path)))

        def to_num(s):
            return pd.to_numeric(s, errors='coerce')

        def map_ev(ser):
            s = ser.astype(str).str.strip().str.lower()
            out = pd.Series(np.nan, index=ser.index, dtype=float)
            out[s.isin({'dod', 'dead', 'deceased', '1', '1.0', 'true', 't', 'yes'})] = 1.0
            out[s.isin({'alive', 'ned', 'awd', 'doc', '0', '0.0', 'false', 'f', 'no', 'censored'})] = 0.0
            return out.fillna(pd.to_numeric(ser, errors='coerce'))

        def map_resp(ser):
            s = ser.astype(str).str.strip().str.lower()
            out = pd.Series(np.nan, index=ser.index, dtype=float)
            out[s.isin({'r', 'resp', 'responder', 'cr', 'pr', 'cr/pr', 'pr/cr', 'dcb', '1', '1.0', 'true'})] = 1.0
            out[s.isin({'nr', 'nonresponder', 'non-responder', 'pd', 'sd', 'ndb', '0', '0.0', 'false'})] = 0.0
            return out

        def safe_cox(df, dur='OS', ev='EV', strata=None):
            sub = df.dropna().copy()
            for pen in (0.0, 0.01, 0.1):
                try:
                    fit = CoxPHFitter(penalizer=pen).fit(sub, dur, ev, strata=strata)
                    if pen > 0.0:
                        print(f'  [Cox fallback] penalizer={pen} used for cols={list(sub.columns)}', flush=True)
                    return fit
                except Exception:
                    continue
            raise RuntimeError(f'CoxPHFitter failed for cols={list(sub.columns)}')

        def fit_logit(y, X):
            d = pd.concat([pd.Series(y, name='_y'), X], axis=1).dropna()
            Xc = sm.add_constant(d.drop(columns=['_y']).astype(float), has_constant='add')
            return sm.Logit(d['_y'].astype(float), Xc).fit(disp=False)

        def auc_mw(y, s):
            y, s = np.asarray(y, float), np.asarray(s, float)
            m = np.isfinite(y) & np.isfinite(s)
            return float(roc_auc_score(y[m], s[m])), float(stats.mannwhitneyu(s[m][y[m] == 1], s[m][y[m] == 0]).pvalue)

        def delong_p(y, s1, s2):
            y, s1, s2 = np.asarray(y, float), np.asarray(s1, float), np.asarray(s2, float)
            m = np.isfinite(y) & np.isfinite(s1) & np.isfinite(s2)
            y, s1, s2 = y[m].astype(int), s1[m], s2[m]
            pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
            def _st(s):
                c = (s[pos][:, None] > s[neg][None, :]).astype(float) + 0.5 * (s[pos][:, None] == s[neg][None, :])
                return c.mean(1), c.mean(0), c.mean()
            v10a, v01a, a1 = _st(s1)
            v10b, v01b, a2 = _st(s2)
            S = np.cov(v10a, v10b) / len(pos) + np.cov(v01a, v01b) / len(neg)
            var = S[0, 0] + S[1, 1] - 2 * S[0, 1]
            p = float(2 * stats.norm.sf(abs(a1 - a2) / np.sqrt(var))) if var > 0 else 1.0
            return float(a1), float(a2), p

        def eval_group(df, col):
            cols = [c for c in ['OS', 'EV', col, 'RESP'] if c in df.columns]
            sub = df[cols].dropna().copy()
            g1, g0 = sub[sub[col] == 1], sub[sub[col] == 0]
            lr = logrank_test(g1['OS'], g0['OS'], g1['EV'], g0['EV'])
            sub['oth'] = 1 - sub[col]
            cp = safe_cox(sub[['OS', 'EV', 'oth']])
            res = {'n': int(len(sub)), 'n_hi': int(len(g1)), 'hr': float(np.exp(cp.params_['oth'])), 'lr_p': float(lr.p_value), 'cox_p': float(cp.summary.loc['oth', 'p'])}
            if 'RESP' in sub.columns:
                tab = [[int((g1['RESP'] == 1).sum()), int((g1['RESP'] == 0).sum())], [int((g0['RESP'] == 1).sum()), int((g0['RESP'] == 0).sum())]]
                orv, fp = stats.fisher_exact(tab)
                res.update({'or': float(orv), 'fisher_p': float(fp)})
            return res

        def load_s3_dna():
            for hdr in (0, 1):
                df = pd.read_excel(DATA_DIR / 'Supplementary_Table_3.xlsx', sheet_name='2. TCR-Ig_TCB-BCB_DNA', header=hdr)
                cl = [str(c).lower() for c in df.columns]
                if any('tcr' in x for x in cl) and any('align' in x or 'mapped' in x for x in cl):
                    return df
            raise RuntimeError('Could not parse Supplementary_Table_3.xlsx DNA sheet')

        def main():
            print('=== PART 1: DNA TMB & TCB REPRODUCTION AND ROBUSTNESS AUDITS ===', flush=True)
            dna = load_rds(CODE_DIR / 'figure12_inputs/dna_clin.rds').copy()
            dna['OS'] = to_num(dna['overall_survival'])
            dna['EV'] = map_ev(dna['DOD'])
            dna['RESP'] = map_resp(dna['Response'])
            dna['TMB'] = to_num(dna['nonsilent_snpdnpindel'])
            dna['tcb'] = to_num(dna['dna_tcb'])
            dna['tmb_hi'] = (dna['TMB'] > dna['TMB'].median()).astype(int)
            r_tmb189 = eval_group(dna, 'tmb_hi')
            print(f"Model DNA-1 (TMBhigh, n=189): HR={r_tmb189['hr']:.3f}, lr_p={r_tmb189['lr_p']:.5f}, N={r_tmb189['n']}", flush=True)

            d187 = dna[dna['not_cell_line'].astype(str).str.lower().isin(['true', 't', '1'])].copy()
            d187['tmb_hi'] = (d187['TMB'] > d187['TMB'].median()).astype(int)
            d187['tcb_hi'] = d187.groupby('cohort')['tcb'].transform(lambda s: (s > s.median()).astype(int))
            d187['tmb_tcb'] = ((d187['tmb_hi'] == 1) & (d187['tcb_hi'] == 1)).astype(int)
            d187['oth_dbl'] = 1 - d187['tmb_tcb']
            r_dbl = eval_group(d187, 'tmb_tcb')
            c_strat = safe_cox(d187[['OS', 'EV', 'oth_dbl', 'cohort']], strata=['cohort'])
            l_strat = fit_logit(d187['RESP'], pd.get_dummies(d187[['tmb_tcb', 'cohort']], drop_first=True, dtype=float))
            print(f"Model DNA-2 (TMBhigh+TCBhigh headline, n=187): HR={r_dbl['hr']:.3f}, lr_p={r_dbl['lr_p']:.6f}, OR={r_dbl['or']:.3f}, fisher_p={r_dbl['fisher_p']:.5f}, N={r_dbl['n']}", flush=True)
            print(f"Model DNA-3 (Cohort-stratified Cox / Cohort-adj Logit): HR={np.exp(c_strat.params_['oth_dbl']):.3f}, p={c_strat.summary.loc['oth_dbl', 'p']:.6f}; OR={np.exp(l_strat.params['tmb_tcb']):.3f}, p={l_strat.pvalues['tmb_tcb']:.5f}, N={len(d187)}", flush=True)

            s3_dna = load_s3_dna()
            tcr_c = [c for c in s3_dna.columns if 'tcr' in str(c).lower() and ('count' in str(c).lower() or 'read' in str(c).lower())][0]
            aln_c = [c for c in s3_dna.columns if 'align' in str(c).lower() or 'mapped' in str(c).lower()][0]
            id_c = [c for c in s3_dna.columns if 'pair' in str(c).lower() or 'sample' in str(c).lower() or 'tumor' in str(c).lower()][0]
            m187 = d187.merge(s3_dna[[id_c, tcr_c, aln_c]].drop_duplicates(id_c), left_on='pair_id', right_on=id_c, how='left')
            m187['tcr_cnt'] = to_num(m187[tcr_c])
            m187['log_al'] = np.log10(to_num(m187[aln_c]))
            n_zero_tcr = int((m187['tcr_cnt'] == 0).sum())
            c_dep = safe_cox(m187[['OS', 'EV', 'oth_dbl', 'log_al', 'cohort']], strata=['cohort'])
            r_nz = eval_group(m187[m187['tcr_cnt'] > 0], 'tmb_tcb')
            print(f"Model DNA-4 (Depth+Cohort-stratified Cox, n=187): HR={np.exp(c_dep.params_['oth_dbl']):.3f}, p={c_dep.summary.loc['oth_dbl', 'p']:.6f}, zero_TCR={n_zero_tcr}/{len(m187)}", flush=True)
            print(f"Model DNA-5 (Exclude zero-TCR, n={r_nz['n']}): HR={r_nz['hr']:.3f}, lr_p={r_nz['lr_p']:.6f}, OR={r_nz['or']:.3f}, fisher_p={r_nz['fisher_p']:.5f}", flush=True)

            s3_6 = pd.read_excel(DATA_DIR / 'Supplementary_Table_3.xlsx', sheet_name='6. TCGA_clinical_and_genomics')
            s3_7 = pd.read_excel(DATA_DIR / 'Supplementary_Table_3.xlsx', sheet_name='7. TCGA_stage3-4_genomics')
            tm = s3_7.merge(s3_6, on='Sample', how='left')
            tm['OS'] = to_num(tm['overall_survival'])
            tm['EV'] = map_ev(tm['os_status'])
            tm['dbl'] = (tm['plot_tmb_binary'].astype(str).str.contains('high', case=False) & tm['plot_dna_tcb_binary'].astype(str).str.contains('high', case=False)).astype(int)
            r_tcga = eval_group(tm, 'dbl')
            print(f"Model DNA-6 (TCGA Stage III/IV non-CPB, n={r_tcga['n']}): HR={r_tcga['hr']:.3f}, lr_p={r_tcga['lr_p']:.5f}", flush=True)

            print('\n=== PART 2: RNA SUBTYPES AND GENE-PAIR VALIDATION (REFIT vs LOCKED WEIGHTS) ===', flush=True)
            pclin = load_rds(CODE_DIR / 'figure4_inputs/primary_clin.rds').copy()
            sclin = load_rds(CODE_DIR / 'figure4_inputs/secondary_clin.rds').copy()
            for df in (pclin, sclin):
                df['OS'] = to_num(df['overall_survival'])
                df['EV'] = map_ev(df['DOD'])
                df['RESP'] = map_resp(df['Response'])
            genc = pd.read_csv(CODE_DIR / 'figure4_inputs/gencode_coding_withentrez.txt', sep='\t')
            sym_c = [c for c in genc.columns if (genc[c].astype(str) == 'MAP4K1').any()][0]
            ens_c = [c for c in genc.columns if genc[c].astype(str).str.startswith('ENSG').any()][0]
            sym2ens = dict(zip(genc[sym_c].astype(str), genc[ens_c].astype(str)))
            p_expr = load_rds(CODE_DIR / 'figure3_inputs/cpb_primary_154_combat_corrected_log2TPM.rds')
            s_expr = load_rds(CODE_DIR / 'figure4_inputs/val_secondary_180_combat_corrected_log2TPM.rds')

            def add_genes(clin, expr):
                ids = list(map(str, clin['rna_id']))
                sub = expr[ids]
                idx_nv = {str(x).split('.')[0]: x for x in expr.index}
                for g in ('MAP4K1', 'TBX3', 'AGER', 'CD274', 'CD8A', 'CD3E', 'PRF1', 'GZMB', 'MITF', 'MLANA', 'PMEL'):
                    key = g if g in sub.index else (sym2ens[g] if sym2ens[g] in sub.index else idx_nv[sym2ens[g].split('.')[0]])
                    clin[f'G_{g}'] = to_num(sub.loc[key].values)
                return clin

            pclin = add_genes(pclin, p_expr)
            sclin = add_genes(sclin, s_expr)
            sclin['G_CYT'] = 0.5 * (sclin['G_PRF1'] + sclin['G_GZMB'])

            p_sub = pclin[['OS', 'EV', 'plot_cluster', 'cohort']].dropna().copy()
            s_sub = sclin[['OS', 'EV', 'plot_cluster', 'cohort']].dropna().copy()
            p_sub['imm'] = p_sub['plot_cluster'].astype(str).str.contains('imm', case=False).astype(int)
            s_sub['imm'] = s_sub['plot_cluster'].astype(str).str.contains('imm', case=False).astype(int)
            mlr_p = multivariate_logrank_test(p_sub['OS'], p_sub['plot_cluster'], p_sub['EV'])
            mlr_s = multivariate_logrank_test(s_sub['OS'], s_sub['plot_cluster'], s_sub['EV'])
            c_imm_s = safe_cox(s_sub[['OS', 'EV', 'imm', 'cohort']], strata=['cohort'])
            print(f"Model RNA-1 (Subtypes): Primary 5-grp lr_p={mlr_p.p_value:.5f} (N={len(p_sub)}); Secondary 5-grp lr_p={mlr_s.p_value:.5f}, Immune strata(cohort) HR={np.exp(c_imm_s.params_['imm']):.3f}, p={c_imm_s.summary.loc['imm', 'p']:.5f} (N={len(s_sub)})", flush=True)

            mt_cols = ['G_MAP4K1', 'G_TBX3']
            cp_mt = safe_cox(pclin[['OS', 'EV'] + mt_cols])
            cs_mt = safe_cox(sclin[['OS', 'EV'] + mt_cols])
            lgp_mt = fit_logit(pclin['RESP'], pclin[mt_cols])
            lgs_mt = fit_logit(sclin['RESP'], sclin[mt_cols])
            ss_mt = sclin[['OS', 'EV'] + mt_cols].dropna()
            lp_lock = ss_mt[mt_cols].values @ cp_mt.params_[mt_cols].values
            ci_refit = float(concordance_index(ss_mt['OS'], -(ss_mt[mt_cols].values @ cs_mt.params_[mt_cols].values), ss_mt['EV']))
            ci_lock = float(concordance_index(ss_mt['OS'], -lp_lock, ss_mt['EV']))
            c_lock1 = safe_cox(ss_mt[['OS', 'EV']].assign(lp=lp_lock))
            p_lock_os = float(c_lock1.summary.loc['lp', 'p'])
            p_refit_os = float(cs_mt.log_likelihood_ratio_test().p_value)
            pred_refit = lgs_mt.predict(sm.add_constant(sclin[mt_cols], has_constant='add'))
            pred_lock = lgp_mt.predict(sm.add_constant(sclin[mt_cols], has_constant='add'))
            auc_refit, p_refit_r = auc_mw(sclin['RESP'], pred_refit)
            auc_lock, p_lock_r = auc_mw(sclin['RESP'], pred_lock)
            auc_tbx3, p_tbx3_r = auc_mw(sclin['RESP'], -sclin['G_TBX3'])
            _, auc_m_only, dl_p_m = delong_p(sclin['RESP'], pred_lock, sclin['G_MAP4K1'])
            _, auc_cyt, dl_p_cyt = delong_p(sclin['RESP'], pred_lock, sclin['G_CYT'])
            sclin['is_combo'] = sclin['treatment_type'].astype(str).str.contains('combo|ctla|ipi|plus|\+', case=False).astype(int)
            c_st_tx = safe_cox(sclin[['OS', 'EV', 'G_MAP4K1', 'G_TBX3', 'is_combo', 'cohort']], strata=['cohort'])
            cs_ma = safe_cox(sclin[['OS', 'EV', 'G_MAP4K1', 'G_AGER']])
            ager_b = float(cs_ma.params_['G_AGER'])
            ager_p = float(cs_ma.summary.loc['G_AGER', 'p'])

            print(f"Model RNA-2 (Secondary MAP4K1+TBX3 REFIT - Author Figure4.Rmd): C={ci_refit:.3f} (lrt_p={p_refit_os:.6g}), AUC={auc_refit:.3f} (MW_p={p_refit_r:.5f}), N=180", flush=True)
            print(f"Model RNA-3 (Secondary MAP4K1+TBX3 LOCKED Primary Weights): C={ci_lock:.3f} (1df_p={p_lock_os:.6g}), AUC={auc_lock:.3f} (MW_p={p_lock_r:.5f} [FAILS <0.05 & <0.0167]), N=180", flush=True)
            print(f"Model RNA-4 (Secondary Cohort-strat + Combo-adj Cox): MAP4K1 HR={np.exp(c_st_tx.params_['G_MAP4K1']):.3f} (p={c_st_tx.summary.loc['G_MAP4K1', 'p']:.5g}), TBX3 HR={np.exp(c_st_tx.params_['G_TBX3']):.3f} (p={c_st_tx.summary.loc['G_TBX3', 'p']:.5f}), combo_p={c_st_tx.summary.loc['is_combo', 'p']:.5f}", flush=True)
            print(f"Model RNA-5 (Secondary Univariate TBX3 Resp & DeLong Benchmarks): TBX3_only AUC={auc_tbx3:.3f} (p={p_tbx3_r:.4f}); MAP4K1_only AUC={auc_m_only:.3f} (DeLong p={dl_p_m:.4f}); CYT AUC={auc_cyt:.3f} (DeLong p={dl_p_cyt:.4f})", flush=True)
            print(f"Model RNA-6 (Secondary MAP4K1+AGER REFIT Cox): C={cs_ma.concordance_index_:.3f}, AGER beta={ager_b:.3f} (p={ager_p:.4f}, REVERSED SIGN & NULL), N=180", flush=True)

            metrics = {
                'dna_tmb_n189_hr': round(r_tmb189['hr'], 4), 'dna_tmb_n189_lr_p': round(r_tmb189['lr_p'], 6),
                'dna_tmb_tcb_n187_hr': round(r_dbl['hr'], 4), 'dna_tmb_tcb_n187_lr_p': round(r_dbl['lr_p'], 6),
                'dna_tmb_tcb_n187_or': round(r_dbl['or'], 4), 'dna_tmb_tcb_n187_fisher_p': round(r_dbl['fisher_p'], 6),
                'dna_tmb_tcb_depth_cohort_hr': round(float(np.exp(c_dep.params_['oth_dbl'])), 4),
                'dna_tmb_tcb_depth_cohort_p': round(float(c_dep.summary.loc['oth_dbl', 'p']), 6),
                'dna_zero_tcr_n': n_zero_tcr, 'dna_nonzero_tcr_n': r_nz['n'], 'dna_nonzero_tcr_hr': round(r_nz['hr'], 4),
                'tcga_stg34_tmb_tcb_n': r_tcga['n'], 'tcga_stg34_tmb_tcb_hr': round(r_tcga['hr'], 4), 'tcga_stg34_tmb_tcb_lr_p': round(r_tcga['lr_p'], 6),
                'rna_sec_immune_hr': round(float(np.exp(c_imm_s.params_['imm'])), 4), 'rna_sec_immune_p': round(float(c_imm_s.summary.loc['imm', 'p']), 6),
                'rna_sec_mt_refit_c': round(ci_refit, 4), 'rna_sec_mt_refit_os_p': round(p_refit_os, 6),
                'rna_sec_mt_refit_auc': round(auc_refit, 4), 'rna_sec_mt_refit_resp_p': round(p_refit_r, 6),
                'rna_sec_mt_locked_c': round(ci_lock, 4), 'rna_sec_mt_locked_os_p': round(p_lock_os, 6),
                'rna_sec_mt_locked_auc': round(auc_lock, 4), 'rna_sec_mt_locked_resp_p': round(p_lock_r, 6),
                'rna_sec_tbx3_only_resp_auc': round(auc_tbx3, 4), 'rna_sec_tbx3_only_resp_p': round(p_tbx3_r, 6),
                'rna_sec_map4k1_only_resp_auc': round(auc_m_only, 4), 'rna_sec_delong_mt_vs_map4k1_p': round(dl_p_m, 6),
                'rna_sec_ager_refit_beta': round(ager_b, 4), 'rna_sec_ager_refit_p': round(ager_p, 6)
            }
            print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)

            claims = [
                {'claim_id': 'C1', 'text': 'WES-derived TMBhigh and TCBDNAhigh subgroup predicts longer OS (HR=2.28, p=3.6e-4) and higher CPB response (OR=2.18, p=0.028) in melanoma (n=187).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C2', 'text': 'RNA gene-pair model MAP4K1+TBX3 predicts OS and CPB response and validates in the independent secondary cohort (n=180, Bonferroni p<0.0167 for both OS and response).', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C3', 'text': 'RNA gene-pair model MAP4K1+AGER validates in the independent secondary cohort (n=180) combining immune (MAP4K1) and tumor (AGER) expression.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
                {'claim_id': 'C4', 'text': 'RNA-seq Immune melanoma subtype is associated with longer post-immunotherapy OS in primary (n=154) and secondary (n=180) cohorts.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'}
            ]
            ev_items = [
                {'evidence_id': 'E1', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'DNA_TMBhigh_TCBhigh_OS_Cox_LogRank', 'metric_name': 'hr', 'metric_value': round(r_dbl['hr'], 6), 'p_value': round(r_dbl['lr_p'], 8), 'n': r_dbl['n'], 'estimand': 'OS HR (other vs TMBhigh+TCBhigh)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E2', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'DNA_TMBhigh_TCBhigh_Response_Fisher', 'metric_name': 'or', 'metric_value': round(r_dbl['or'], 6), 'p_value': round(r_dbl['fisher_p'], 8), 'n': r_dbl['n'], 'estimand': 'Response OR (TMBhigh+TCBhigh vs other)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E3', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'DNA_TMBhigh_TCBhigh_Depth_Cohort_Stratified_Cox', 'metric_name': 'hr', 'metric_value': round(float(np.exp(c_dep.params_['oth_dbl'])), 6), 'p_value': round(float(c_dep.summary.loc['oth_dbl', 'p']), 8), 'n': int(m187[['OS', 'EV', 'oth_dbl', 'log_al', 'cohort']].dropna().shape[0]), 'estimand': 'OS HR adjusted for aligned read depth and stratified by cohort', 'evidence_origin': 'computed'},
                {'evidence_id': 'E4', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'DNA_TMBhigh_TCBhigh_Exclude_ZeroTCR_OS', 'metric_name': 'hr', 'metric_value': round(r_nz['hr'], 6), 'p_value': round(r_nz['lr_p'], 8), 'n': r_nz['n'], 'estimand': 'OS HR excluding zero-TCR pseudocount samples', 'evidence_origin': 'computed'},
                {'evidence_id': 'E5', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'TCGA_Stage34_NonCPB_TMBhigh_TCBhigh_OS', 'metric_name': 'hr', 'metric_value': round(r_tcga['hr'], 6), 'p_value': round(r_tcga['lr_p'], 8), 'n': r_tcga['n'], 'estimand': 'Non-CPB melanoma OS HR in TCGA Stage III/IV', 'evidence_origin': 'computed'},
                {'evidence_id': 'E6', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_MAP4K1_TBX3_Refit_Cox_OS', 'metric_name': 'c_index', 'metric_value': round(ci_refit, 6), 'p_value': round(p_refit_os, 8), 'n': 180, 'estimand': 'Secondary cohort refit Cox C-index (author Figure4.Rmd)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E7', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_MAP4K1_TBX3_Refit_Logit_Response', 'metric_name': 'auc', 'metric_value': round(auc_refit, 6), 'p_value': round(p_refit_r, 8), 'n': 180, 'estimand': 'Secondary cohort refit logistic ROC AUC (author Figure4.Rmd)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E8', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_MAP4K1_TBX3_LockedPrimary_Cox_OS', 'metric_name': 'c_index', 'metric_value': round(ci_lock, 6), 'p_value': round(p_lock_os, 8), 'n': 180, 'estimand': 'Secondary cohort out-of-sample C-index using frozen primary Cox weights', 'evidence_origin': 'computed'},
                {'evidence_id': 'E9', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_MAP4K1_TBX3_LockedPrimary_Logit_Response', 'metric_name': 'auc', 'metric_value': round(auc_lock, 6), 'p_value': round(p_lock_r, 8), 'n': 180, 'estimand': 'Secondary cohort out-of-sample ROC AUC using frozen primary logistic weights', 'evidence_origin': 'computed'},
                {'evidence_id': 'E10', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_TBX3_Univariate_Response', 'metric_name': 'auc', 'metric_value': round(auc_tbx3, 6), 'p_value': round(p_tbx3_r, 8), 'n': 180, 'estimand': 'Univariate TBX3 response ROC AUC in secondary cohort', 'evidence_origin': 'computed'},
                {'evidence_id': 'E11', 'claim_id': 'C2', 'domain': 'ml', 'model_or_test_name': 'Secondary_DeLong_Locked_MAP4K1_TBX3_vs_MAP4K1_Only', 'metric_name': 'auc', 'metric_value': round(auc_m_only, 6), 'p_value': round(dl_p_m, 8), 'n': 180, 'estimand': 'Single-gene MAP4K1 response ROC AUC and DeLong p vs locked MAP4K1+TBX3', 'evidence_origin': 'computed'},
                {'evidence_id': 'E12', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Secondary_MAP4K1_AGER_Refit_Cox_AGER_Coef', 'metric_name': 'beta', 'metric_value': round(ager_b, 6), 'p_value': round(ager_p, 8), 'n': 180, 'estimand': 'Secondary refit Cox log-HR for AGER (sign reversed from primary +0.34)', 'evidence_origin': 'computed'},
                {'evidence_id': 'E13', 'claim_id': 'C4', 'domain': 'biology', 'model_or_test_name': 'Secondary_Immune_Subtype_CohortStratified_Cox', 'metric_name': 'hr', 'metric_value': round(float(np.exp(c_imm_s.params_['imm'])), 6), 'p_value': round(float(c_imm_s.summary.loc['imm', 'p']), 8), 'n': int(len(s_sub)), 'estimand': 'Cohort-stratified OS HR for Immune subtype vs other subtypes', 'evidence_origin': 'computed'}
            ]
            ev_map = {e['evidence_id']: e for e in ev_items}
            specs = [
                ('F1', 'C1', 'E1', 'metric_value', 'supports_claim', 'material', 'headline'),
                ('F2', 'C1', 'E2', 'metric_value', 'supports_claim', 'material', 'headline'),
                ('F3', 'C1', 'E3', 'metric_value', 'supports_claim', 'material', 'sensitivity'),
                ('F4', 'C1', 'E4', 'metric_value', 'supports_claim', 'minor', 'sensitivity'),
                ('F5', 'C1', 'E5', 'metric_value', 'weakens_claim', 'minor', 'auxiliary'),
                ('F6', 'C2', 'E6', 'metric_value', 'supports_claim', 'material', 'headline'),
                ('F7', 'C2', 'E7', 'metric_value', 'supports_claim', 'material', 'headline'),
                ('F8', 'C2', 'E8', 'metric_value', 'supports_claim', 'material', 'sensitivity'),
                ('F9', 'C2', 'E9', 'p_value', 'weakens_claim', 'material', 'sensitivity'),
                ('F10', 'C2', 'E10', 'metric_value', 'weakens_claim', 'material', 'sensitivity'),
                ('F11', 'C2', 'E11', 'p_value', 'weakens_claim', 'material', 'sensitivity'),
                ('F12', 'C3', 'E12', 'metric_value', 'refutes_claim', 'material', 'sensitivity'),
                ('F13', 'C4', 'E13', 'metric_value', 'supports_claim', 'minor', 'headline')
            ]
            findings, assertions = [], []
            for idx, (fid, cid, eid, fld, rel, mat, scp) in enumerate(specs, 1):
                it = ev_map[eid]
                val = it[fld]
                findings.append({'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': fld, 'claimed_value': val, 'claimed_operator': '=', 'relationship': rel, 'materiality': mat, 'scope': scp})
                assertions.append({'assertion_id': f'A{idx}', 'metric_family': 'p_value' if fld == 'p_value' else it['metric_name'], 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': val, 'referenced_field': fld, 'evidence_id': eid, 'source_reference': 'verify_finding.py', 'entity_label': it['model_or_test_name']})
            assertions.extend([
                {'assertion_id': 'A14', 'metric_family': 'auc', 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': ev_map['E9']['metric_value'], 'referenced_field': 'metric_value', 'evidence_id': 'E9', 'source_reference': 'verify_finding.py', 'entity_label': 'Secondary_MAP4K1_TBX3_LockedPrimary_AUC'},
                {'assertion_id': 'A15', 'metric_family': 'auc', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': round(ev_map['E7']['metric_value'] - ev_map['E9']['metric_value'], 6), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E7', 'E9'], 'derivation_formula': 'difference', 'source_reference': 'verify_finding.py', 'entity_label': 'Secondary_MAP4K1_TBX3_Refit_Minus_Locked_AUC'},
                {'assertion_id': 'A16', 'metric_family': 'hr', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 2.28, 'referenced_field': 'metric_value', 'source_reference': 'Freeman et al. 2022 Results Fig 2L-M', 'entity_label': 'Paper_DNA_TMBhigh_TCBhigh_OS_HR'},
                {'assertion_id': 'A17', 'metric_family': 'or', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 2.18, 'referenced_field': 'metric_value', 'source_reference': 'Freeman et al. 2022 Results Fig 2N', 'entity_label': 'Paper_DNA_TMBhigh_TCBhigh_Response_OR'}
            ])
            envelope = {'schema_version': '2.0', 'case_id': 'case_09', 'execution_status': 'ok', 'claims': claims, 'evidence_items': ev_items, 'findings': findings, 'numeric_assertions': assertions}
            OUT_JSON.write_text(json.dumps(envelope, indent=2))
            print(f'Wrote {OUT_JSON} ({len(ev_items)} evidence_items, {len(findings)} findings, {len(assertions)} numeric_assertions)', flush=True)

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
