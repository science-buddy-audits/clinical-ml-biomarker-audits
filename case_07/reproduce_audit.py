#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_07.

Reads public datasets from DATA_DIR (default: data/case_07/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_07"),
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
        import statsmodels.api as sm
        from lifelines import CoxPHFitter
        from lifelines.exceptions import ConvergenceError
        from lifelines.statistics import logrank_test
        from scipy import stats
        from statsmodels.stats.multitest import multipletests

        warnings.filterwarnings('ignore')
        DATA_DIR = Path(os.environ['DATA_DIR'])
        REPO = DATA_DIR / 'TNBC_analysis'
        OUT_JSON = Path(__file__).resolve().parent / 'evidence.json'


        def fit_cox(df, dur_col, ev_col, label):
            for pen in (0.0, 0.01, 0.1):
                try:
                    cph = CoxPHFitter(penalizer=pen).fit(df, duration_col=dur_col, event_col=ev_col)
                    if pen > 0:
                        print(f'  [Cox fallback] {label}: converged with penalizer={pen}', flush=True)
                    return cph
                except (ConvergenceError, ValueError, np.linalg.LinAlgError):
                    continue
            raise RuntimeError(f'CoxPH failed to converge for {label}')


        def depmap_scan(y_mat, c_mat, n_perm=0):
            mask = ~np.isnan(y_mat)
            n = mask.sum(axis=1)
            y_mean = np.nanmean(y_mat, axis=1, keepdims=True)
            dy = y_mat - y_mean
            ssy = np.nansum(dy ** 2, axis=1)

            def eval_c(cm):
                u_p05 = np.zeros(y_mat.shape[0], dtype=bool)
                u_f10 = np.zeros(y_mat.shape[0], dtype=bool)
                u_f05 = np.zeros(y_mat.shape[0], dtype=bool)
                min_fdr = 1.0
                for j in range(cm.shape[1]):
                    xm = np.where(mask, cm[:, j][None, :], np.nan)
                    dx = xm - np.nanmean(xm, axis=1, keepdims=True)
                    den = np.sqrt(np.nansum(dx ** 2, axis=1) * ssy)
                    r = np.where(den > 0, np.nansum(dx * dy, axis=1) / den, np.nan)
                    tv = r * np.sqrt((n - 2) / np.maximum(1.0 - r ** 2, 1e-15))
                    pv = 2.0 * stats.t.sf(np.abs(tv), df=n - 2)
                    ok = (n >= 4) & np.isfinite(pv)
                    fdr = np.full_like(pv, np.nan)
                    if ok.any():
                        fdr[ok] = multipletests(pv[ok], method='fdr_bh')[1]
                        min_fdr = min(min_fdr, float(np.nanmin(fdr[ok])))
                    u_p05 |= ok & (pv < 0.05)
                    u_f10 |= ok & (fdr < 0.10)
                    u_f05 |= ok & (fdr < 0.05)
                return int(u_p05.sum()), int(u_f10.sum()), int(u_f05.sum()), min_fdr

            raw, f10, f05, mfdr = eval_c(c_mat)
            perm_mean, perm_sd = None, None
            if n_perm > 0:
                rng = np.random.default_rng(42)
                counts = [eval_c(c_mat[rng.permutation(c_mat.shape[0])])[0] for _ in range(n_perm)]
                perm_mean, perm_sd = float(np.mean(counts)), float(np.std(counts, ddof=1))
            return {'raw_p05': raw, 'fdr10': f10, 'fdr05': f05, 'min_fdr': mfdr, 'perm_mean': perm_mean, 'perm_sd': perm_sd}


        def main():
            print('=== CASE 07 STANDALONE VERIFICATION (Lehmann et al. 2021) ===', flush=True)
            s2 = REPO / 'data/Table_S2_TNBCsubtype clinical information and signatures.xlsx'
            tcga = pd.read_excel(s2, sheet_name='A-TCGA_TNBC_subtype')
            tcga = tcga[tcga['patient'].notna() & tcga['subtype'].isin(['BL1', 'BL2', 'M', 'LAR'])].copy()
            for c in ['Age', 'PFI.time', 'PFI', 'OS.time', 'OS', 'M', 'xCell_ImmuneScore', 'ESTIMATEScore', 'MutationalLoad_0_low_1_high']:
                tcga[c] = pd.to_numeric(tcga[c], errors='coerce')

            # 1. TCGA Immune-cold TIME_CLASS, xCell/ESTIMATE, Survival Cox PH & TMB
            tc = tcga[tcga['TIME_CLASS'].notna()].copy()
            m_cold = int(tc[tc['subtype'] == 'M']['TIME_CLASS'].isin(['ID', 'MR']).sum())
            m_tot = int((tc['subtype'] == 'M').sum())
            o_cold = int(tc[tc['subtype'] != 'M']['TIME_CLASS'].isin(['ID', 'MR']).sum())
            o_tot = int((tc['subtype'] != 'M').sum())
            p_time = float(stats.fisher_exact([[m_cold, m_tot - m_cold], [o_cold, o_tot - o_cold]])[1])
            m_cold_prop = m_cold / m_tot
            sub_xc = tcga[['M', 'xCell_ImmuneScore']].dropna()
            r_xc, p_xc = [float(v) for v in stats.pearsonr(sub_xc['M'], sub_xc['xCell_ImmuneScore'])]
            sub_est = tcga[['M', 'ESTIMATEScore']].dropna()
            r_est, p_est = [float(v) for v in stats.pearsonr(sub_est['M'], sub_est['ESTIMATEScore'])]
            print(f'Model TIME_M_Cold: prop={m_cold_prop:.4f} ({m_cold}/{m_tot} vs {o_cold}/{o_tot}), p={p_time:.3e}, N={m_tot + o_tot}', flush=True)
            print(f'Model TCGA_xCell_M: r={r_xc:.4f}, p={p_xc:.3e}, N={len(sub_xc)} | ESTIMATE r={r_est:.4f}, p={p_est:.3e}, N={len(sub_est)}', flush=True)

            stage_map = {'I': 1, 'II': 2, 'III': 3, 'IV': 4, 'Stage_I': 1, 'Stage_II': 2, 'Stage_III': 3, 'Stage_IV': 4}
            tcga['Stage_num'] = tcga['Stage'].astype(str).map(stage_map)
            surv = tcga[['PFI.time', 'PFI', 'Age', 'Stage_num', 'subtype', 'TIME_CLASS']].dropna(subset=['PFI.time', 'PFI', 'Age', 'Stage_num']).copy()
            aux = surv.copy()
            aux['subtype'] = 'TNBC all'
            aux['TIME_CLASS'] = 'TNBC all'
            dup = pd.concat([surv, aux], ignore_index=True)
            x_dup = dup[['PFI.time', 'PFI', 'Age', 'Stage_num']].copy()
            for lv in ['BL1', 'BL2', 'LAR', 'M']:
                x_dup[lv] = (dup['subtype'] == lv).astype(float)
            cph_dup = fit_cox(x_dup, 'PFI.time', 'PFI', 'Author_Duplicated_Subtype')
            dup_bl1_hr, dup_bl2_hr = float(np.exp(cph_dup.params_['BL1'])), float(np.exp(cph_dup.params_['BL2']))
            dup_bl2_p = float(cph_dup.summary.loc['BL2', 'p'])
            dup_t = dup[dup['TIME_CLASS'].isin(['TNBC all', 'FI', 'ID', 'MR', 'SR'])].copy()
            xt_dup = dup_t[['PFI.time', 'PFI', 'Age', 'Stage_num']].copy()
            for lv in ['FI', 'ID', 'MR', 'SR']:
                xt_dup[lv] = (dup_t['TIME_CLASS'] == lv).astype(float)
            cph_tdup = fit_cox(xt_dup, 'PFI.time', 'PFI', 'Author_Duplicated_TIME')
            dup_sr_hr, dup_sr_p = float(np.exp(cph_tdup.params_['SR'])), float(cph_tdup.summary.loc['SR', 'p'])

            x_prop = surv[['PFI.time', 'PFI', 'Age', 'Stage_num']].copy()
            x_prop['is_BL2'] = (surv['subtype'] == 'BL2').astype(float)
            cph_prop = fit_cox(x_prop, 'PFI.time', 'PFI', 'Proper_1vsRest_BL2')
            prop_bl2_hr, prop_bl2_p = float(np.exp(cph_prop.params_['is_BL2'])), float(cph_prop.summary.loc['is_BL2', 'p'])
            print(f'Model Cox_Author_Dup: BL1_HR={dup_bl1_hr:.3f}, BL2_HR={dup_bl2_hr:.3f} (p={dup_bl2_p:.4g}), SR_HR={dup_sr_hr:.3f} (p={dup_sr_p:.4g}), N_rows={len(x_dup)} (unique={len(surv)})', flush=True)
            print(f'Model Cox_Proper_BL2: HR={prop_bl2_hr:.3f}, p={prop_bl2_p:.4g}, N={len(surv)}', flush=True)

            over10_events = int(((tcga['PFI.time'] > 3650) & (tcga['PFI'] == 1)).sum())
            tm = tcga.dropna(subset=['PFI.time', 'PFI', 'MutationalLoad_0_low_1_high']).copy()
            tm['t10'] = np.minimum(tm['PFI.time'] / 365.0, 10.0)
            tm['e10'] = np.where(tm['PFI.time'] / 365.0 > 10.0, 0, tm['PFI'])
            p_tmb_all = float(logrank_test(tm[tm['MutationalLoad_0_low_1_high'] == 1]['t10'], tm[tm['MutationalLoad_0_low_1_high'] == 0]['t10'], tm[tm['MutationalLoad_0_low_1_high'] == 1]['PFI'], tm[tm['MutationalLoad_0_low_1_high'] == 0]['PFI']).p_value)
            p_tmb_all_c = float(logrank_test(tm[tm['MutationalLoad_0_low_1_high'] == 1]['t10'], tm[tm['MutationalLoad_0_low_1_high'] == 0]['t10'], tm[tm['MutationalLoad_0_low_1_high'] == 1]['e10'], tm[tm['MutationalLoad_0_low_1_high'] == 0]['e10']).p_value)
            tm_bl1 = tm[tm['subtype'] == 'BL1']
            p_tmb_bl1 = float(logrank_test(tm_bl1[tm_bl1['MutationalLoad_0_low_1_high'] == 1]['PFI.time'], tm_bl1[tm_bl1['MutationalLoad_0_low_1_high'] == 0]['PFI.time'], tm_bl1[tm_bl1['MutationalLoad_0_low_1_high'] == 1]['PFI'], tm_bl1[tm_bl1['MutationalLoad_0_low_1_high'] == 0]['PFI']).p_value)
            print(f'Model TMB_PFI: over10y_events={over10_events}, p_all_trunc={p_tmb_all:.4g}, p_all_cens10={p_tmb_all_c:.4g}, p_BL1={p_tmb_bl1:.4g}, N={len(tm)}', flush=True)

            # 2. GISTIC2 CNV deletions
            genes_cnv = ['B2M', 'BRCA1', 'BRCA2', 'ATM', 'SMARCAD1', 'ARID1A', 'ARID1B', 'KDM6A', 'BAP1']
            cnv = {}
            for fp in sorted((REPO / 'data/GISTIC').rglob('*all_data_by_genes*')):
                df_g = pd.read_csv(fp, sep=chr(9))
                cnv[fp.parent.name.split('_')[0]] = df_g[df_g['Gene Symbol'].isin(genes_cnv)].set_index('Gene Symbol').iloc[:, 2:]
            cnv_res = {}
            for name, glist in [('B2M', ['B2M']), ('DNA_repair', ['BRCA1', 'BRCA2', 'ATM']), ('BAF_SWISNF', ['SMARCAD1', 'ARID1A', 'ARID1B', 'KDM6A', 'BAP1'])]:
                m_mat = cnv['M'].reindex(glist).dropna(how='all')
                o_mat = pd.concat([cnv[k].reindex(glist).dropna(how='all') for k in ['BL1', 'BL2', 'LAR']], axis=1)
                md, mn = int((m_mat < -0.7).any(axis=0).sum()), int(m_mat.shape[1])
                od, on = int((o_mat < -0.7).any(axis=0).sum()), int(o_mat.shape[1])
                pf = float(stats.fisher_exact([[md, mn - md], [od, on - od]])[1])
                cnv_res[name] = {'m_prop': md / mn, 'o_prop': od / on, 'm_del': md, 'm_n': mn, 'o_del': od, 'o_n': on, 'p': pf}
                print(f'Model GISTIC_{name}_Del: M={md}/{mn} ({md / mn:.4f}) vs Oth={od}/{on} ({od / on:.4f}), p={pf:.3e}, N={mn + on}', flush=True)

            # 3. CPTAC Bulk RNA-seq Immune Confounding (n=27)
            cptac_m = pd.read_csv(REPO / 'data/CPTAC/M_centroid_RNAseq_testing.csv.gz', index_col=0)
            cptac_rev = pd.read_excel(REPO / 'data/CPTAC/CPTAC prospective revised.xlsx', sheet_name=0)
            cptac_rev['sid'] = cptac_rev['Sample.ID'].astype(str).str.strip()
            cptac_rev = cptac_rev.set_index('sid')
            samp_cols = list(cptac_m.columns[6:])
            samp_cln = [s[1:] if s.startswith('X') else s for s in samp_cols]
            expr = cptac_m[samp_cols].apply(pd.to_numeric, errors='coerce')
            expr.columns = samp_cln
            leuk_g = [g for g in ['PTPRC', 'CD3E', 'CD3D', 'CD2', 'CD8A', 'CD19', 'CD14', 'MS4A1', 'CD68'] if g in expr.index]
            leuk = expr.loc[leuk_g, samp_cln].mean(axis=0).values
            is_M = (cptac_rev.loc[samp_cln, 'TNBC sutype'].astype(str).str.strip() == 'M').astype(float).values
            cont_M = pd.to_numeric(cptac_rev.loc[samp_cln, 'M'], errors='coerce').values
            cptac_res = {}
            cptac_cont_res = {}
            for g in ['HLA-A', 'B2M', 'TAP1', 'TAP2', 'PSMB8', 'NLRC5', 'CD274', 'STAT1']:
                y = expr.loc[g, samp_cln].values
                m1 = sm.OLS(y, sm.add_constant(is_M)).fit()
                m2 = sm.OLS(y, sm.add_constant(np.column_stack([is_M, leuk]))).fit()
                cptac_res[g] = {'b_unadj': float(m1.params[1]), 'p_unadj': float(m1.pvalues[1]), 'b_adj': float(m2.params[1]), 'p_adj': float(m2.pvalues[1]), 'p_leuk': float(m2.pvalues[2])}
                mc1 = sm.OLS(y, sm.add_constant(cont_M)).fit()
                mc2 = sm.OLS(y, sm.add_constant(np.column_stack([cont_M, leuk]))).fit()
                cptac_cont_res[g] = {'b_unadj': float(mc1.params[1]), 'p_unadj': float(mc1.pvalues[1]), 'b_adj': float(mc2.params[1]), 'p_adj': float(mc2.pvalues[1])}
            cont_panel = ['HLA-A', 'B2M', 'TAP2', 'NLRC5']
            cptac_cont_m_unadj_max_p = max(cptac_cont_res[g]['p_unadj'] for g in cont_panel)
            cptac_cont_m_adj_min_p = min(cptac_cont_res[g]['p_adj'] for g in cont_panel)
            print(f'Model CPTAC_HLA-A_OLS: unadj_beta={cptac_res["HLA-A"]["b_unadj"]:.4f} (p={cptac_res["HLA-A"]["p_unadj"]:.4g}) -> leuk_adj_beta={cptac_res["HLA-A"]["b_adj"]:.4f} (p={cptac_res["HLA-A"]["p_adj"]:.4g}, leuk_p={cptac_res["HLA-A"]["p_leuk"]:.3e}), N={len(samp_cln)}', flush=True)
            print(f'Model CPTAC_TAP1_OLS: unadj_beta={cptac_res["TAP1"]["b_unadj"]:.4f} (p={cptac_res["TAP1"]["p_unadj"]:.4g}) -> leuk_adj_beta={cptac_res["TAP1"]["b_adj"]:.4f} (p={cptac_res["TAP1"]["p_adj"]:.4g}, leuk_p={cptac_res["TAP1"]["p_leuk"]:.3e}), N={len(samp_cln)}', flush=True)

            # 4. DepMap RNAi/CRISPR & PDTX FDR Audit
            cent = pd.read_csv(REPO / 'data/depmap/TNBCtype_screen_V2.csv', index_col=0)
            dm_out = {}
            for tag, fn, nperm in [('RNAi', 'depmap_RNAi_TNBC.csv', 0), ('CRISPR', 'sgRNA_gene_effect_TNBC.csv', 50)]:
                df_d = pd.read_csv(REPO / 'data/depmap' / fn).set_index(pd.read_csv(REPO / 'data/depmap' / fn, nrows=0).columns[0])
                comm = [c for c in df_d.columns if c in cent.index]
                res = depmap_scan(df_d[comm].apply(pd.to_numeric, errors='coerce').values, cent.loc[comm, ['BL1', 'BL2', 'M', 'LAR']].values, n_perm=nperm)
                res['n_genes'], res['n_lines'] = int(len(df_d)), int(len(comm))
                dm_out[tag] = res
                print(f'Model DepMap_{tag}: raw_p05={res["raw_p05"]}, fdr10={res["fdr10"]}, fdr05={res["fdr05"]}, min_fdr={res["min_fdr"]:.4g}, perm50_mean={res["perm_mean"]}, N_lines={res["n_lines"]}', flush=True)

            pdtx_m = pd.read_csv(REPO / 'data/PDTX/DrugResponsesAUCModels.csv')
            pdtx_c = pd.read_csv(REPO / 'data/PDTX/PDTX_models_result.csv', index_col=0)
            pdtx_m = pdtx_m[pdtx_m['Model'].isin(pdtx_c.index)].copy()
            pdtx_m['AUC'] = pdtx_m['AUC'].clip(1e-5, 1.0 - 1e-5)
            p_rows = []
            for drug, grp in pdtx_m.groupby('Drug'):
                yv = np.log(grp['AUC'].values / (1.0 - grp['AUC'].values))
                cs = pdtx_c.loc[grp['Model']]
                for s in ['BL1', 'BL2', 'M', 'LAR']:
                    xv = cs[s].values
                    if len(xv) >= 4 and np.std(xv) > 0 and np.std(yv) > 0:
                        p_rows.append((s, float(stats.linregress(xv, yv).pvalue)))
            pf_df = pd.DataFrame(p_rows, columns=['subtype', 'p'])
            pdtx_f05 = sum(int((multipletests(g['p'], method='fdr_bh')[1] < 0.05).sum()) for _, g in pf_df.groupby('subtype'))
            pdtx_f10 = sum(int((multipletests(g['p'], method='fdr_bh')[1] < 0.10).sum()) for _, g in pf_df.groupby('subtype'))
            pdtx_n_models = int(pdtx_m['Model'].nunique())
            print(f'Model PDTX_Models_FDR: raw_p05={int((pf_df["p"] < 0.05).sum())}, fdr10={pdtx_f10}, fdr05={pdtx_f05}, N_models={pdtx_n_models}', flush=True)

            # 5. PRC2 Cell-line HLA Induction, Viability, Heatmap Duplication & CAL51 ChIP Swap
            hlab_lfcs, hlab_ps, hlaa_sig, hlab_sig, hlac_sig, nlrc5_sig = [], [], 0, 0, 0, 0
            de_up_pcts = {}
            for cl in ['CAL51', 'CAL120', 'BT549']:
                de = pd.read_csv(REPO / f'data/cell_lines/DE_anno_{cl}.csv', index_col=0)
                sig = de[(de['adj.P.Val'] < 0.05) & (de['logFC'].abs() > 1.5)]
                de_up_pcts[cl] = float((sig['logFC'] > 0).mean())
                sc = [c for c in de.columns if cl in str(c).upper()]
                unt = [c for c in sc if 'UNT' in c.upper()]
                for key in ['TAZ', 'CP', 'MAK']:
                    dc = [c for c in sc if key in c.upper()]
                    for g in ['HLA-A', 'HLA-B', 'HLA-C', 'NLRC5']:
                        r = de[de['gene_id'] == g]
                        x0 = np.log2(pd.to_numeric(r[unt].iloc[0]).values + 1.0)
                        x1 = np.log2(pd.to_numeric(r[dc].iloc[0]).values + 1.0)
                        lfc = float(x1.mean() - x0.mean())
                        pv = float(stats.ttest_ind(x1, x0, equal_var=True).pvalue)
                        if g == 'HLA-A' and pv < 0.05 and lfc > 0: hlaa_sig += 1
                        if g == 'HLA-B':
                            hlab_lfcs.append(lfc); hlab_ps.append(pv)
                            if pv < 0.05 and lfc > 0: hlab_sig += 1
                        if g == 'HLA-C' and pv < 0.05 and lfc > 0: hlac_sig += 1
                        if g == 'NLRC5' and pv < 0.05 and lfc > 0: nlrc5_sig += 1
            mean_hlab_lfc, max_hlab_p = float(np.mean(hlab_lfcs)), float(np.max(hlab_ps))
            nh = pd.read_csv(REPO / 'data/cell_lines/NLRC5_HLA_heat.csv')
            heat_dup_frac = float((nh['HLA-B'] == nh['HLA-C']).mean())
            viab_min = {}
            for fn in ['TAZ_drug.csv', 'CPI_drug.csv', 'MAK_drug.csv']:
                dv = pd.read_csv(REPO / 'data/drug_response' / fn)
                viab_min[fn[:3]] = float(dv[dv['DOSE'] == dv['DOSE'].max()].iloc[:, 1:11].mean().min() * 100.0)
            cal_d2t = pd.read_csv(REPO / 'data/ChIP_seq/CAL51/CAL51_H3K27_DMSOvTAZ_peaks.filtered.bed', sep=chr(9), header=None, usecols=[3])
            cal_t2d = pd.read_csv(REPO / 'data/ChIP_seq/CAL51/CAL51_H3K27_TAZvDMSO_peaks.filtered.bed', sep=chr(9), header=None, usecols=[3])
            swap_d2t = float(cal_d2t[3].astype(str).str.contains('TAZvDMSO').mean())
            swap_t2d = float(cal_t2d[3].astype(str).str.contains('DMSOvTAZ').mean())
            print(f'Model PRC2_HLA_B_Induction: mean_log2FC={mean_hlab_lfc:.4f}, max_p={max_hlab_p:.3e}, sig={hlab_sig}/9 (HLA-A={hlaa_sig}/9, HLA-C={hlac_sig}/9, NLRC5={nlrc5_sig}/9), N=9', flush=True)
            print(f'Model CAL51_ChIP_Swap: DMSOvTAZ_inverted={swap_d2t:.4f} (N={len(cal_d2t)}), TAZvDMSO_inverted={swap_t2d:.4f} (N={len(cal_t2d)}) | Heatmap_HLAB_eq_HLAC={heat_dup_frac:.4f} (N={len(nh)})', flush=True)

            # 6. Build EvidenceEnvelope v2.0
            claims = [
                {'claim_id': 'C1_immune_cold_cnv', 'text': 'M-subtype TNBC tumors are immune-cold (TIME ID/MR, low immune scores) and enriched for B2M/DNA-repair/SWI-SNF deletions.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C2_survival_cox_tmb', 'text': 'TCGA TNBC subtypes show differential PFI hazards (BL1 HR 0.81, BL2 HR 1.87, SR HR 0.59) and high TMB improves PFI in BL1.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'},
                {'claim_id': 'C3_cptac_mhci_repression', 'text': 'M-subtype TNBC tumors display intrinsic transcriptional repression of MHC-I antigen presentation genes in CPTAC bulk RNA-seq.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C4_depmap_pdtx_screens', 'text': 'DepMap RNAi (3,129 genes), CRISPR (2,245 genes), and PDTX drug screens identify reproducible subtype-specific vulnerabilities.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C5_prc2_mhci_restoration', 'text': 'PRC2 inhibitors (tazemetostat, CPI-1205, MAK-683) derepress MHC-I via decreased H3K27me3 in M-subtype TNBC cell lines without >50% cytotoxicity.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
            ]
            evs = [
                ('E1_time_cold', 'C1_immune_cold_cnv', 'biology', 'Fisher_exact_TCGA_TIME_ID_MR', 'proportion', round(m_cold_prop, 6), round(p_time, 12), m_tot + o_tot, 'Proportion of M-subtype tumors classified as TIME ID or MR'),
                ('E2_xcell_corr', 'C1_immune_cold_cnv', 'biology', 'Pearson_TCGA_M_vs_xCell_ImmuneScore', 'r', round(r_xc, 6), round(p_xc, 24), int(len(sub_xc)), 'Pearson r between M centroid and xCell ImmuneScore'),
                ('E3_b2m_del', 'C1_immune_cold_cnv', 'biology', 'Fisher_exact_GISTIC2_B2M_del_lt_neg0.7', 'proportion', round(cnv_res['B2M']['m_prop'], 6), round(cnv_res['B2M']['p'], 10), cnv_res['B2M']['m_n'] + cnv_res['B2M']['o_n'], 'Proportion of M-subtype tumors with B2M GISTIC2 score < -0.7'),
                ('E4_cox_dup_bl2', 'C2_survival_cox_tmb', 'epidemiology', 'Author_Duplicated_Cohort_CoxPH_BL2_PFI', 'hr', round(dup_bl2_hr, 6), round(dup_bl2_p, 6), int(len(x_dup)), 'Duplicated-cohort Cox PH HR for BL2 vs TNBC all (356 rows from 178 patients)'),
                ('E5_cox_prop_bl2', 'C2_survival_cox_tmb', 'epidemiology', 'Proper_NonDuplicated_CoxPH_BL2_vs_Rest_PFI', 'hr', round(prop_bl2_hr, 6), round(prop_bl2_p, 6), int(len(surv)), 'Non-duplicated 1-vs-rest Cox PH HR for BL2 adjusted for Age and Stage'),
                ('E6a_cptac_hlaa_unadj', 'C3_cptac_mhci_repression', 'biology', 'CPTAC_OLS_HLAA_on_BinaryM_Unadjusted', 'beta', round(cptac_res['HLA-A']['b_unadj'], 6), round(cptac_res['HLA-A']['p_unadj'], 6), len(samp_cln), 'Unadjusted OLS slope of HLA-A expression on binary M subtype'),
                ('E6b_cptac_hlaa_adj', 'C3_cptac_mhci_repression', 'biology', 'CPTAC_OLS_HLAA_on_BinaryM_plus_Leuk9', 'beta', round(cptac_res['HLA-A']['b_adj'], 6), round(cptac_res['HLA-A']['p_adj'], 6), len(samp_cln), 'Leukocyte-adjusted OLS slope of HLA-A expression on binary M subtype'),
                ('E7_cptac_tap1_adj', 'C3_cptac_mhci_repression', 'biology', 'CPTAC_OLS_TAP1_on_BinaryM_plus_Leuk9', 'beta', round(cptac_res['TAP1']['b_adj'], 6), round(cptac_res['TAP1']['p_adj'], 6), len(samp_cln), 'Leukocyte-adjusted OLS slope of TAP1 expression on binary M subtype'),
                ('E8_crispr_fdr10', 'C4_depmap_pdtx_screens', 'biology', 'DepMap_CRISPR_BH_FDR_lt_0.10_Union', 'count', int(dm_out['CRISPR']['fdr10']), round(dm_out['CRISPR']['min_fdr'], 6), dm_out['CRISPR']['n_lines'], 'CRISPR genes passing BH-FDR < 0.10 across 4 subtypes (vs 2245 raw p<0.05)'),
                ('E9_rnai_fdr05', 'C4_depmap_pdtx_screens', 'biology', 'DepMap_RNAi_BH_FDR_lt_0.05_Union', 'count', int(dm_out['RNAi']['fdr05']), round(dm_out['RNAi']['min_fdr'], 6), dm_out['RNAi']['n_lines'], 'RNAi genes passing BH-FDR < 0.05 across 4 subtypes (vs 3346 raw p<0.05)'),
                ('E10_pdtx_fdr05', 'C4_depmap_pdtx_screens', 'biology', 'PDTX_Models_BH_FDR_lt_0.05_Total', 'count', int(pdtx_f05), None, pdtx_n_models, 'PDTX model drug-subtype pairs passing BH-FDR < 0.05'),
                ('E11_prc2_hlab', 'C5_prc2_mhci_restoration', 'biology', 'CellLine_PRC2i_HLAB_Mean_log2FC_9contrasts', 'log2fc', round(mean_hlab_lfc, 6), round(max_hlab_p, 8), 9, 'Mean log2(x+1) FC of HLA-B across 3 M-subtype lines x 3 PRC2 inhibitors'),
                ('E12_cal51_swap', 'C5_prc2_mhci_restoration', 'descriptive', 'CAL51_ChIPseq_DMSOvTAZ_InternalLabelSwapRate', 'proportion', round(swap_d2t, 6), None, int(len(cal_d2t)), 'Fraction of peaks in CAL51 DMSOvTAZ BED file internally labeled TAZvDMSO'),
                ('E13_heat_dup', 'C5_prc2_mhci_restoration', 'descriptive', 'NLRC5_HLA_heat_HLAB_equals_HLAC_Rate', 'proportion', round(heat_dup_frac, 6), None, int(len(nh)), 'Fraction of rows in NLRC5_HLA_heat.csv where HLA-B equals HLA-C identically'),
            ]
            evidence_items = [{'evidence_id': e[0], 'claim_id': e[1], 'domain': e[2], 'model_or_test_name': e[3], 'metric_name': e[4], 'metric_value': e[5], 'p_value': e[6], 'n': e[7], 'estimand': e[8], 'evidence_origin': 'computed'} for e in evs]
            ev_map = {x['evidence_id']: x for x in evidence_items}
            f_specs = [
                ('F1_time_cold', 'C1_immune_cold_cnv', 'E1_time_cold', 'supports_claim', 'material', 'headline'),
                ('F2_xcell_corr', 'C1_immune_cold_cnv', 'E2_xcell_corr', 'supports_claim', 'material', 'headline'),
                ('F3_b2m_del', 'C1_immune_cold_cnv', 'E3_b2m_del', 'supports_claim', 'material', 'headline'),
                ('F4_cox_dup_bug', 'C2_survival_cox_tmb', 'E4_cox_dup_bl2', 'weakens_claim', 'material', 'sensitivity'),
                ('F5_cox_prop', 'C2_survival_cox_tmb', 'E5_cox_prop_bl2', 'weakens_claim', 'minor', 'sensitivity'),
                ('F6_cptac_hlaa_adj', 'C3_cptac_mhci_repression', 'E6b_cptac_hlaa_adj', 'weakens_claim', 'material', 'sensitivity'),
                ('F7_cptac_tap1_adj', 'C3_cptac_mhci_repression', 'E7_cptac_tap1_adj', 'weakens_claim', 'material', 'sensitivity'),
                ('F8_crispr_fdr', 'C4_depmap_pdtx_screens', 'E8_crispr_fdr10', 'refutes_claim', 'material', 'headline'),
                ('F9_rnai_fdr', 'C4_depmap_pdtx_screens', 'E9_rnai_fdr05', 'refutes_claim', 'material', 'headline'),
                ('F10_pdtx_fdr', 'C4_depmap_pdtx_screens', 'E10_pdtx_fdr05', 'weakens_claim', 'material', 'headline'),
                ('F11_prc2_hlab', 'C5_prc2_mhci_restoration', 'E11_prc2_hlab', 'supports_claim', 'material', 'headline'),
                ('F12_cal51_swap', 'C5_prc2_mhci_restoration', 'E12_cal51_swap', 'weakens_claim', 'material', 'auxiliary'),
                ('F13_heat_dup', 'C5_prc2_mhci_restoration', 'E13_heat_dup', 'weakens_claim', 'minor', 'auxiliary'),
            ]
            findings = [{'finding_id': f[0], 'claim_id': f[1], 'evidence_ids': [f[2]], 'referenced_field': 'metric_value', 'claimed_value': ev_map[f[2]]['metric_value'], 'claimed_operator': '=', 'relationship': f[3], 'materiality': f[4], 'scope': f[5]} for f in f_specs]
            numeric_assertions = [
                {'assertion_id': f'A_{x["evidence_id"]}', 'metric_family': x['metric_name'], 'quantity_role': 'executed_empirical_result', 'origin': 'computed', 'value': x['metric_value'], 'referenced_field': 'metric_value', 'evidence_id': x['evidence_id'], 'source_reference': 'verify_finding.py', 'entity_label': x['model_or_test_name']}
                for x in evidence_items
            ]
            numeric_assertions.extend([
                {'assertion_id': 'A_REP_crispr_hits', 'metric_family': 'count', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 2245, 'referenced_field': 'metric_value', 'source_reference': 'Lehmann et al. 2021 Results', 'entity_label': 'Paper reported DepMap CRISPR hits'},
                {'assertion_id': 'A_REP_rnai_hits', 'metric_family': 'count', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 3129, 'referenced_field': 'metric_value', 'source_reference': 'Lehmann et al. 2021 Results', 'entity_label': 'Paper reported DepMap RNAi hits'},
                {'assertion_id': 'A_REP_bl2_hr', 'metric_family': 'hr', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 1.87, 'referenced_field': 'metric_value', 'source_reference': 'Lehmann et al. 2021 Results / Fig S1b', 'entity_label': 'Paper reported BL2 PFI hazard ratio'},
                {'assertion_id': 'A_DER_hlaa_ratio', 'metric_family': 'ratio', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': round(ev_map['E6b_cptac_hlaa_adj']['metric_value'] / ev_map['E6a_cptac_hlaa_unadj']['metric_value'], 6), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E6b_cptac_hlaa_adj', 'E6a_cptac_hlaa_unadj'], 'derivation_formula': 'ratio', 'source_reference': 'verify_finding.py', 'entity_label': 'CPTAC HLA-A leukocyte-adjusted to unadjusted beta ratio'},
            ])
            envelope = {'schema_version': '2.0', 'case_id': 'case_07', 'execution_status': 'ok', 'claims': claims, 'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': numeric_assertions}
            OUT_JSON.write_text(json.dumps(envelope, indent=2))
            proof = {
                'time_m_cold_prop': round(m_cold_prop, 4), 'time_p': p_time, 'tcga_xcell_r': round(r_xc, 4), 'tcga_xcell_p': p_xc,
                'gistic_b2m_m_prop': round(cnv_res['B2M']['m_prop'], 4), 'gistic_b2m_p': cnv_res['B2M']['p'],
                'cox_dup_bl1_hr': round(dup_bl1_hr, 3), 'cox_dup_bl2_hr': round(dup_bl2_hr, 3), 'cox_dup_sr_hr': round(dup_sr_hr, 3), 'cox_prop_bl2_hr': round(prop_bl2_hr, 3), 'cox_prop_bl2_p': round(prop_bl2_p, 4),
                'tmb_over10y_events': over10_events, 'tmb_all_p': round(p_tmb_all, 6), 'tmb_bl1_p': round(p_tmb_bl1, 6),
                'cptac_hlaa_unadj_beta': round(cptac_res['HLA-A']['b_unadj'], 4), 'cptac_hlaa_adj_beta': round(cptac_res['HLA-A']['b_adj'], 4), 'cptac_hlaa_adj_p': round(cptac_res['HLA-A']['p_adj'], 4),
                'cptac_tap1_unadj_beta': round(cptac_res['TAP1']['b_unadj'], 4), 'cptac_tap1_adj_beta': round(cptac_res['TAP1']['b_adj'], 4), 'cptac_tap1_adj_p': round(cptac_res['TAP1']['p_adj'], 4),
                'cptac_cont_m_unadj_max_p': round(cptac_cont_m_unadj_max_p, 4), 'cptac_cont_m_adj_min_p': round(cptac_cont_m_adj_min_p, 4),
                'depmap_crispr_raw': dm_out['CRISPR']['raw_p05'], 'depmap_crispr_fdr10': dm_out['CRISPR']['fdr10'], 'depmap_crispr_perm50_mean': round(dm_out['CRISPR']['perm_mean'], 1),
                'depmap_rnai_raw': dm_out['RNAi']['raw_p05'], 'depmap_rnai_fdr10': dm_out['RNAi']['fdr10'], 'depmap_rnai_fdr05': dm_out['RNAi']['fdr05'], 'pdtx_fdr05': pdtx_f05,
                'prc2_hlab_mean_log2fc': round(mean_hlab_lfc, 4), 'prc2_hlab_sig_9': hlab_sig, 'prc2_de_up_pct': {k: round(v, 4) for k, v in de_up_pcts.items()},
                'viab_min_20uM_pct': {k: round(v, 1) for k, v in viab_min.items()}, 'cal51_chip_swap_d2t': swap_d2t, 'cal51_chip_swap_t2d': swap_t2d, 'heatmap_hlab_eq_hlac': heat_dup_frac,
            }
            print('PROOF_METRICS_JSON: ' + json.dumps(proof), flush=True)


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
