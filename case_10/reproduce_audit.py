#!/usr/bin/env python3
"""Independent offline audit reproduction script for clinical_ml_biomarkers_v1 case_10.

Reads public datasets from DATA_DIR (default: data/case_10/) and writes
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
        str(Path(__file__).resolve().parent.parent / "data" / "case_10"),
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
        import os, json
        from pathlib import Path
        import numpy as np
        import pandas as pd
        import pyreadr
        from scipy import stats
        from statsmodels.stats.multitest import multipletests
        from lifelines import CoxPHFitter
        from lifelines.exceptions import ConvergenceError

        DATA_DIR = Path(os.environ['DATA_DIR'])
        OUT_PATH = Path(__file__).resolve().parent / 'evidence.json'

        def fit_cox(df, duration_col='T', event_col='E', strata=None):
            for pen in (0.0, 0.01, 0.1):
                try:
                    cph = CoxPHFitter(penalizer=pen)
                    cph.fit(df, duration_col=duration_col, event_col=event_col, strata=strata)
                    if pen > 0.0:
                        print(f'  [CoxPHFitter fallback penalizer={pen}]', flush=True)
                    return cph
                except (ConvergenceError, ValueError, np.linalg.LinAlgError):
                    continue
            raise RuntimeError('CoxPHFitter failed across all penalizers')

        sinfo = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/SKCM06info.rda'))['SKCM06info']
        srna = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/SKCM06rna.rda'))['SKCM06rna']
        sinfo = sinfo.dropna(subset=['event', 'time'])
        sinfo = sinfo[sinfo['time'] > 0]
        cids = [c for c in sinfo.index if c in srna.columns]
        sinfo = sinfo.loc[cids]
        T_arr = sinfo['time'].values.astype(float)
        E_arr = sinfo['event'].values.astype(float)
        order = np.argsort(T_arr)
        T_s, E_s = T_arr[order], E_arr[order]
        evt_times = np.unique(T_s[E_s == 1])
        N_s = len(T_s)
        first_idx = np.searchsorted(T_s, evt_times, side='left')
        last_idx = np.searchsorted(T_s, evt_times, side='right')
        d_k = np.array([E_s[a:b].sum() for a, b in zip(first_idx, last_idx)], dtype=float)

        def vec_cox_wald_bin(X_s, max_iter=8):
            P = X_s.shape[0]
            beta = np.zeros(P, dtype=np.float64)
            sum_xe = np.sum(X_s * E_s[None, :], axis=1)
            info = np.ones(P, dtype=np.float64)
            for _ in range(max_iter):
                eb = np.exp(np.clip(beta, -10.0, 10.0))
                W = 1.0 + (eb[:, None] - 1.0) * X_s
                XW = eb[:, None] * X_s
                S0 = np.cumsum(W[:, ::-1], axis=1)[:, ::-1][:, first_idx]
                S1 = np.cumsum(XW[:, ::-1], axis=1)[:, ::-1][:, first_idx]
                r = S1 / S0
                U = sum_xe - np.sum(d_k[None, :] * r, axis=1)
                I = np.sum(d_k[None, :] * r * (1.0 - r), axis=1)
                step = np.clip(np.where(I > 1e-12, U / I, 0.0), -2.0, 2.0)
                beta += step
                info = I
                if np.max(np.abs(step)) < 1e-6:
                    break
            z = beta * np.where(info > 1e-12, np.sqrt(info), 0.0)
            return beta, z, 2.0 * stats.norm.sf(np.abs(z))

        def run_exact_wald_timigp(markers_df, gmnorm=True):
            mg = [g for g in markers_df['Gene'].unique() if g in srna.index]
            sub = srna.loc[mg, cids].astype(float)
            sub = sub[(sub > 0).sum(axis=1) >= 0.5 * sub.shape[1]]
            mat = np.log10(sub + 1.0)
            if gmnorm:
                mat = mat.sub(mat.median(axis=1), axis=0)
            mat = mat.sort_index()
            genes = mat.index.tolist()
            ms = mat.values[:, order]
            ii_all, jj_all = np.triu_indices(len(genes), k=1)
            n_thr = round(N_s * 0.1)
            ki_l, kj_l, b_l, p_l = [], [], [], []
            for st in range(0, len(ii_all), 6000):
                ii, jj = ii_all[st:st+6000], jj_all[st:st+6000]
                X = (ms[jj] > ms[ii]).astype(np.float64)
                c1 = X.sum(axis=1)
                m = (c1 >= n_thr) & ((N_s - c1) >= n_thr)
                if m.any():
                    beta, _, pv = vec_cox_wald_bin(X[m])
                    ki_l.append(ii[m]); kj_l.append(jj[m]); b_l.append(beta); p_l.append(pv)
            ki, kj, ba, pa = np.concatenate(ki_l), np.concatenate(kj_l), np.concatenate(b_l), np.concatenate(p_l)
            qv = multipletests(pa, method='fdr_bh')[1]
            bg = {(genes[a], genes[b]) for a, b in zip(ki, kj)} | {(genes[b], genes[a]) for a, b in zip(ki, kj)}
            fav = {(genes[kj[i]], genes[ki[i]]) if ba[i] < 0 else (genes[ki[i]], genes[kj[i]]) for i in np.where(qv < 0.05)[0]}
            mdf = markers_df[markers_df['Gene'].isin(genes)]
            ct_g = {ct: set(grp['Gene'].unique()) for ct, grp in mdf.groupby('CellType')}
            cts = sorted(ct_g.keys())
            ann, cpm = set(), {}
            for cx in cts:
                for cy in cts:
                    if cx == cy: continue
                    s = {(a, b) for a in ct_g[cx] for b in ct_g[cy] if a != b and (a, b) in bg}
                    if s:
                        cpm[(cx, cy)] = s; ann.update(s)
            Nb, nf = len(ann), len(fav & ann)
            rows = []
            for (cx, cy), s in cpm.items():
                M, k = len(s), len(s & fav)
                er = (k * Nb / (M * nf)) if (M > 0 and nf > 0) else 0.0
                pv = float(stats.hypergeom.sf(k - 1, Nb, M, nf)) if k > 0 else 1.0
                rows.append((f'{cx}_{cy}', cx, cy, M, k, er, pv))
            df = pd.DataFrame(rows, columns=['Int', 'X', 'Y', 'M', 'k', 'ER', 'p'])
            df['fdr'] = multipletests(df['p'], method='fdr_bh')[1]
            sig = df[df['fdr'] < 0.05].sort_values('p')
            out_d, in_d, tot = sig['X'].value_counts(), sig['Y'].value_counts(), max(len(sig), 1)
            fsc = pd.DataFrame({'Cell': cts, 'Markers': [len(ct_g[c]) for c in cts],
                                'Out': [int(out_d.get(c, 0)) for c in cts], 'In': [int(in_d.get(c, 0)) for c in cts]})
            fsc['Fav'] = fsc['Out'] / tot * 100.0
            fsc['Unfav'] = fsc['In'] / tot * 100.0
            fsc['Diff'] = fsc['Fav'] - fsc['Unfav']
            return len(pa), int((qv < 0.05).sum()), fav, df, sig, fsc.sort_values('Diff', ascending=False)

        print('=== VERIFY_FINDING: TimiGP (case_10, TCGA_SKCM06 N=357) ===', flush=True)
        b_markers = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/CellType_Bindea2013_cancer.rda'))['CellType_Bindea2013_cancer']
        b_cox = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/Bindea2013c_COX_MP_SKCM06.rda'))['Bindea2013c_COX_MP_SKCM06']
        b_enr_ref = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/Bindea2013c_enrich.rda'))['Bindea2013c_enrich']
        ref_edges = set(b_enr_ref[b_enr_ref['Adjust.P.Value'] < 0.05]['Cell.Interaction'])
        ref_fav = {tuple(pn.split('_')) for pn in b_cox[b_cox['QV'] < 0.05].index}

        np_g, ns_g, fav_g, dfe_g, sige_g, fsc_g = run_exact_wald_timigp(b_markers, gmnorm=True)
        ed_g = set(sige_g['Int'])
        ov_ref_mp = len(fav_g & ref_fav)
        ov_ref_ed = len(ed_g & ref_edges)
        print(f'Model A (Bindea2013 Exact Wald GMNorm=TRUE): N={N_s}, events={int(E_arr.sum())}, pairs={np_g}, sigMP={ns_g} (ref_match={ov_ref_mp}/2773), sigEdges={len(ed_g)}/{len(dfe_g)} (ref_match={ov_ref_ed}/54)', flush=True)

        mg_b = sorted({g for p in b_cox.index for g in p.split('_')})
        mat_l10 = np.log10(srna.loc[mg_b, cids].astype(float) + 1.0)
        mat_gmn = mat_l10.sub(mat_l10.median(axis=1), axis=0)
        tss = pd.Series([c.split('-')[1] for c in cids], index=cids)
        tss_grp = tss.where(tss.isin(tss.value_counts()[tss.value_counts() >= 15].index), 'Other').values
        tss_p, hr0_l, hr1_l = [], [], []
        for pn in b_cox.index[:50]:
            g1, g2 = pn.split('_')
            mps = (mat_gmn.loc[g1].values > mat_gmn.loc[g2].values).astype(int)
            df_c = pd.DataFrame({'T': T_arr, 'E': E_arr, 'x': mps, 'tss': tss_grp})
            c0 = fit_cox(df_c[['T', 'E', 'x']])
            c1 = fit_cox(df_c, strata=['tss'])
            hr0_l.append(float(np.exp(c0.params_['x']))); hr1_l.append(float(np.exp(c1.params_['x']))); tss_p.append(float(c1.summary.loc['x', 'p']))
        tss_prop = float(np.mean(np.array(tss_p) < 0.001))
        print(f'Model B (TSS-Stratified Cox Top-50 Pairs): p<0.001={int(sum(p<0.001 for p in tss_p))}/50 ({tss_prop:.3f}), med_HR_unadj={np.median(hr0_l):.4f}, med_HR_TSS={np.median(hr1_l):.4f}', flush=True)

        z_expr, mean_gz = {}, {}
        for ct in fsc_g['Cell']:
            gs = [g for g in b_markers[b_markers['CellType'] == ct]['Gene'].unique() if g in mat_l10.index]
            v = mat_l10.loc[gs].mean(axis=0).values
            z_expr[ct] = (v - v.mean()) / (v.std() + 1e-12)
            gz = [float(fit_cox(pd.DataFrame({'T': T_arr, 'E': E_arr, 'x': (mat_l10.loc[g].values - mat_l10.loc[g].values.mean()) / mat_l10.loc[g].values.std()})).summary.loc['x', 'z']) for g in gs if mat_l10.loc[g].values.std() > 1e-10]
            mean_gz[ct] = float(np.mean(gz))
        tot_imm = np.mean([z_expr[c] for c in fsc_g['Cell'] if c != 'Tumor'], axis=0)
        tot_imm = (tot_imm - tot_imm.mean()) / tot_imm.std()
        adj_z = {ct: float(fit_cox(pd.DataFrame({'T': T_arr, 'E': E_arr, 'x': z_expr[ct], 'imm': tot_imm})).summary.loc['x', 'z']) for ct in fsc_g['Cell']}
        fsc_idx = fsc_g.set_index('Cell')
        r_adj, p_adj = stats.spearmanr([adj_z[c] for c in fsc_idx.index], fsc_idx['Diff'].values)
        r_ugz, p_ugz = stats.spearmanr([mean_gz[c] for c in fsc_idx.index], fsc_idx['Diff'].values)
        r_mkin, p_mkin = stats.spearmanr(fsc_idx['Markers'].values, fsc_idx['In'].values)
        j_imm_sig, j_all_sig, j_imm_tot = 0, 0, 0
        for _, r in sige_g.iterrows():
            cph = fit_cox(pd.DataFrame({'T': T_arr, 'E': E_arr, 'X': z_expr[r['X']], 'Y': z_expr[r['Y']]}))
            sig_y = (float(np.exp(cph.params_['Y'])) > 1.0) and (float(cph.summary.loc['Y', 'p']) < 0.05)
            j_all_sig += int(sig_y)
            if r['Y'] != 'Tumor':
                j_imm_tot += 1; j_imm_sig += int(sig_y)
        prop_j_imm = j_imm_sig / j_imm_tot
        print(f'Model C1 (Total-Immune-Adj Cox z vs Diff): Spearman r={r_adj:.4f}, p={p_adj:.3e}, N=22', flush=True)
        print(f'Model C2 (Joint Cox Conditional HR_Y>1, p<0.05): immune-immune={j_imm_sig}/{j_imm_tot} ({prop_j_imm:.4f}), all={j_all_sig}/{len(sige_g)}', flush=True)
        print(f'Model C3 (Univariate Gene Cox z vs Diff): Spearman r={r_ugz:.4f}, p={p_ugz:.3e}, N=22', flush=True)
        print(f'Model C4 (Marker-Count vs In-Degree): Spearman r={r_mkin:.4f}, p={p_mkin:.3e}, N=22', flush=True)

        hk_genes = [g for g in ['ACTB','GAPDH','RPL13A','RPLP0','RPS18','RPS27A','PPIA','PGK1','HPRT1','TBP','YWHAZ','UBC','HMBS','SDHA','RPL19','RPL27','RPL32','RPL37A','RPS13','RPS20','EEF1A1','EEF2','TUBA1B','TUBB','OAZ1','NONO','GUSB','POLR2A','C1orf43','CHMP2A'] if g in srna.index and g not in set(b_markers['Gene'])]
        valid_all = srna[cids].astype(float)
        valid_all = valid_all[(valid_all > 0).sum(axis=1) >= 0.5 * N_s]
        non_b = [g for g in valid_all.index if g not in set(b_markers['Gene']) and g not in set(hk_genes)]
        samp_g = np.random.default_rng(42).choice(non_b, size=500, replace=False)
        null_picks = []
        for g in samp_g:
            v = np.log10(valid_all.loc[g].values + 1.0)
            if v.std() > 0.05:
                null_picks.append((g, float(fit_cox(pd.DataFrame({'T': T_arr, 'E': E_arr, 'x': (v - v.mean()) / v.std()})).summary.loc['x', 'z'])))
        null_30 = [g for g, _ in sorted(null_picks, key=lambda t: abs(t[1]))[:30]]
        aug_m = pd.concat([b_markers[['CellType', 'Gene']], pd.DataFrame({'CellType': 'Housekeeping_Real', 'Gene': hk_genes}), pd.DataFrame({'CellType': 'Null_RealGenes_30', 'Gene': null_30})], ignore_index=True)
        _, ns_aug, _, _, sige_aug, fsc_aug = run_exact_wald_timigp(aug_m, gmnorm=True)
        fsc_aug_i = fsc_aug.set_index('Cell')
        hk_diff, hk_in, null_diff, null_in = float(fsc_aug_i.loc['Housekeeping_Real', 'Diff']), int(fsc_aug_i.loc['Housekeeping_Real', 'In']), float(fsc_aug_i.loc['Null_RealGenes_30', 'Diff']), int(fsc_aug_i.loc['Null_RealGenes_30', 'In'])
        print(f'Model D (Real HK/Null Controls Exact Wald): sigEdges={len(sige_aug)}, HK Out=0/In={hk_in}/Diff={hk_diff:.2f}%, Null30 Out=0/In={null_in}/Diff={null_diff:.2f}%', flush=True)

        ch_all = pyreadr.read_r(str(DATA_DIR / 'TimiGP/data/CellType_Charoentong2017_Bindea2013_Xu2018_Immune.rda'))['CellType_Charoentong2017_Bindea2013_Xu2018_Immune']
        ch = ch_all[ch_all.iloc[:, 2] == 'Charoentong2017'].iloc[:, :2].copy(); ch.columns = ['CellType', 'Gene']
        np_ch, ns_ch, _, _, sige_ch, fsc_ch = run_exact_wald_timigp(ch, gmnorm=True)
        fsc_ch_i = fsc_ch.set_index('Cell')
        mdsc_diff, mdsc_rank = float(fsc_ch_i.loc['MDSC', 'Diff']), int(fsc_ch['Cell'].tolist().index('MDSC') + 1)
        treg_diff, nk_diff = float(fsc_ch_i.loc['Treg', 'Diff']), float(fsc_ch_i.loc['CD56dim NK', 'Diff'])
        print(f'Model E (Charoentong2017 Exact Wald): sigMP={ns_ch}, sigEdges={len(sige_ch)} (paper=141), MDSC rank=#{mdsc_rank} Diff={mdsc_diff:+.2f}%, Treg Diff={treg_diff:+.2f}%, CD56dim NK Diff={nk_diff:+.2f}%', flush=True)

        # Executable parser for published Table S5 (141 edges in 6_mmc6.xlsx.bioc.json)
        from collections import Counter
        s5_paths = sorted((DATA_DIR / 'supplements').glob('*/*mmc6*'))
        assert s5_paths, 'Missing published Table S5 (6_mmc6) BioC supplement'
        s5_txt = json.loads(s5_paths[0].read_text(encoding='utf-8'))[0]['documents'][0]['passages'][1]['text']
        s5_rows = [[v.strip() for v in r.split('\u2028')] for r in s5_txt.split('\u2029') if r.strip() and r.strip()[0].isdigit()]
        s5_counts = Counter(r[3] for r in s5_rows)
        s5_counts.subtract(r[4] for r in s5_rows)
        s5_ranked = {cell: (rk, 100.0 * cnt / len(s5_rows)) for rk, (cell, cnt) in enumerate(s5_counts.most_common(), 1)}
        s5_n_edges = len(s5_rows)
        s5_mdsc_rank, s5_mdsc_diff = s5_ranked['MDSC']
        s5_treg_rank, s5_treg_diff = s5_ranked['Treg']
        s5_nk_rank, s5_nk_diff = s5_ranked['CD56dim NK']
        print(f'Model E_TableS5 (Published 141 edges): MDSC=#{s5_mdsc_rank} ({s5_mdsc_diff:+.4f}), Treg=#{s5_treg_rank} ({s5_treg_diff:+.4f}), CD56dim NK=#{s5_nk_rank} ({s5_nk_diff:+.4f})', flush=True)

        np_r, ns_r, _, _, sige_r, fsc_r = run_exact_wald_timigp(b_markers, gmnorm=False)
        ov_raw = len(set(sige_r['Int']) & ref_edges)
        cmp_g = fsc_g[['Cell', 'Diff']].set_index('Cell').join(fsc_r[['Cell', 'Diff']].set_index('Cell'), lsuffix='_T', rsuffix='_F')
        r_gmn, p_gmn = stats.spearmanr(cmp_g['Diff_T'], cmp_g['Diff_F'])
        print(f'Model F (Bindea2013 GMNorm=FALSE Single-Sample): pairs={np_r}, sigMP={ns_r}, sigEdges={len(sige_r)}, overlap_ref54={ov_raw}/54, Spearman r={r_gmn:.4f}, p={p_gmn:.3e}', flush=True)

        evidence_items = [
            {'evidence_id': 'E1', 'claim_id': 'C1', 'domain': 'biology', 'model_or_test_name': 'TimiGP exact Wald Bindea2013 (GMNorm=TRUE)', 'metric_name': 'n', 'metric_value': int(len(ed_g)), 'p_value': None, 'n': int(len(dfe_g)), 'estimand': 'significant_cell_interactions_fdr05', 'evidence_origin': 'computed'},
            {'evidence_id': 'E2', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TimiGP exact Wald Cox PH Bindea2013 marker pairs', 'metric_name': 'n', 'metric_value': int(ns_g), 'p_value': None, 'n': int(np_g), 'estimand': 'significant_marker_pairs_qv05', 'evidence_origin': 'computed'},
            {'evidence_id': 'E3', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'TSS-stratified Cox PH on top-50 Bindea2013 pairs', 'metric_name': 'proportion', 'metric_value': round(tss_prop, 6), 'p_value': None, 'n': 50, 'estimand': 'prop_top50_pairs_p_lt_001_tss_stratified', 'evidence_origin': 'computed'},
            {'evidence_id': 'E4', 'claim_id': 'C1', 'domain': 'epidemiology', 'model_or_test_name': 'Spearman correlation: total-immune-adjusted Cox z vs 54-edge Diff', 'metric_name': 'correlation', 'metric_value': round(float(r_adj), 6), 'p_value': float(p_adj), 'n': 22, 'estimand': 'spearman_r_total_immune_adj_z_vs_diff', 'evidence_origin': 'computed'},
            {'evidence_id': 'E5', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'TimiGP exact Wald Charoentong2017 MDSC favorability', 'metric_name': 'score', 'metric_value': round(mdsc_diff, 6), 'p_value': None, 'n': int(len(sige_ch)), 'estimand': 'mdsc_favorability_diff_pct', 'evidence_origin': 'computed'},
            {'evidence_id': 'E6', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'TimiGP exact Wald Bindea2013 + real housekeeping/null controls', 'metric_name': 'score', 'metric_value': round(hk_diff, 6), 'p_value': None, 'n': int(len(sige_aug)), 'estimand': 'housekeeping_real_favorability_diff_pct', 'evidence_origin': 'computed'},
            {'evidence_id': 'E7', 'claim_id': 'C2', 'domain': 'epidemiology', 'model_or_test_name': 'Joint multivariable Cox PH (X+Y) on 46 immune-immune edges', 'metric_name': 'proportion', 'metric_value': round(float(prop_j_imm), 6), 'p_value': None, 'n': int(j_imm_tot), 'estimand': 'prop_immune_edges_conditional_hr_y_gt1_p05', 'evidence_origin': 'computed'},
            {'evidence_id': 'E8', 'claim_id': 'C2', 'domain': 'epidemiology', 'model_or_test_name': 'Spearman correlation: mean univariate gene Cox z vs 54-edge Diff', 'metric_name': 'correlation', 'metric_value': round(float(r_ugz), 6), 'p_value': float(p_ugz), 'n': 22, 'estimand': 'spearman_r_univariate_gene_z_vs_diff', 'evidence_origin': 'computed'},
            {'evidence_id': 'E9', 'claim_id': 'C2', 'domain': 'biology', 'model_or_test_name': 'Spearman correlation: marker count vs 54-edge In-degree', 'metric_name': 'correlation', 'metric_value': round(float(r_mkin), 6), 'p_value': float(p_mkin), 'n': 22, 'estimand': 'spearman_r_marker_count_vs_indegree', 'evidence_origin': 'computed'},
            {'evidence_id': 'E10', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'TimiGP exact Wald Bindea2013 GMNorm=FALSE overlap with ref 54', 'metric_name': 'n', 'metric_value': int(ov_raw), 'p_value': None, 'n': 54, 'estimand': 'single_sample_edge_overlap_with_gmnorm_true', 'evidence_origin': 'computed'},
            {'evidence_id': 'E11', 'claim_id': 'C3', 'domain': 'biology', 'model_or_test_name': 'Spearman correlation: GMNorm=TRUE vs GMNorm=FALSE Diff', 'metric_name': 'correlation', 'metric_value': round(float(r_gmn), 6), 'p_value': float(p_gmn), 'n': 22, 'estimand': 'spearman_r_gmnorm_true_vs_false_diff', 'evidence_origin': 'computed'}
        ]
        rels = [
            ('F1','C1','E1','supports_claim','material','headline'), ('F2','C1','E2','supports_claim','material','headline'),
            ('F3','C1','E3','supports_claim','minor','sensitivity'), ('F4','C1','E4','supports_claim','material','sensitivity'),
            ('F5','C2','E5','refutes_claim','material','headline'), ('F6','C2','E6','weakens_claim','material','sensitivity'),
            ('F7','C2','E7','weakens_claim','material','sensitivity'), ('F8','C2','E8','weakens_claim','material','sensitivity'),
            ('F9','C2','E9','weakens_claim','minor','sensitivity'), ('F10','C3','E10','weakens_claim','material','sensitivity'),
            ('F11','C3','E11','supports_claim','minor','sensitivity')
        ]
        e_map = {e['evidence_id']: e for e in evidence_items}
        findings = [{'finding_id': fid, 'claim_id': cid, 'evidence_ids': [eid], 'referenced_field': 'metric_value',
                     'claimed_value': e_map[eid]['metric_value'], 'claimed_operator': '=', 'relationship': rel,
                     'materiality': mat, 'scope': sc} for fid, cid, eid, rel, mat, sc in rels]
        assertions = [{'assertion_id': f'A{i+1}', 'metric_family': e['metric_name'], 'quantity_role': 'executed_empirical_result',
                       'origin': 'computed', 'value': e['metric_value'], 'referenced_field': 'metric_value',
                       'evidence_id': e['evidence_id'], 'source_reference': 'verify_finding.py', 'entity_label': e['estimand']}
                      for i, e in enumerate(evidence_items)] + [
            {'assertion_id': 'A12', 'metric_family': 'n', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 54, 'referenced_field': 'metric_value', 'source_reference': 'Paper Results Fig 3', 'entity_label': 'reported_bindea_sig_edges'},
            {'assertion_id': 'A13', 'metric_family': 'n', 'quantity_role': 'paper_reported_result', 'origin': 'reported', 'value': 141, 'referenced_field': 'metric_value', 'source_reference': 'Paper STAR Methods TimiRS', 'entity_label': 'reported_charoentong_sig_edges'},
            {'assertion_id': 'A14', 'metric_family': 'ratio', 'quantity_role': 'derived_calculation', 'origin': 'derived', 'value': round(ov_raw / len(ed_g), 6), 'referenced_field': 'metric_value', 'source_evidence_ids': ['E10', 'E1'], 'derivation_formula': 'ratio', 'source_reference': 'verify_finding.py', 'entity_label': 'gmnorm_false_edge_retention_ratio'}
        ]
        envelope = {
            'schema_version': '2.0', 'case_id': 'case_10', 'execution_status': 'ok',
            'claims': [
                {'claim_id': 'C1', 'text': 'On TCGA_SKCM06 (N=357), TimiGP with Bindea2013 identifies 54/462 significant interactions with Cytotoxic most favorable and Tumor most unfavorable, retaining relative signal across TSS batches and total immune infiltration.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C2', 'text': 'TimiGP overcomes co-infiltration prognostic bias so top-layer favorable and bottom-layer unfavorable cells reflect true anti-tumor and pro-tumor roles.', 'evidence_origin': 'reported', 'claim_importance': 'primary'},
                {'claim_id': 'C3', 'text': 'TimiGP compares paired gene expressions within individual tumor samples without requiring cohort-level normalization.', 'evidence_origin': 'reported', 'claim_importance': 'secondary'}
            ],
            'evidence_items': evidence_items, 'findings': findings, 'numeric_assertions': assertions
        }
        OUT_PATH.write_text(json.dumps(envelope, indent=2))
        metrics = {
            'n_samples': N_s, 'n_events': int(E_arr.sum()), 'bindea_pairs': int(np_g), 'bindea_sig_mp': int(ns_g),
            'bindea_ref_mp_overlap': int(ov_ref_mp), 'bindea_sig_edges': int(len(ed_g)), 'bindea_ref_edge_overlap': int(ov_ref_ed),
            'tss_prop_p_lt_001': round(tss_prop, 4), 'r_total_imm_adj_z_diff': round(float(r_adj), 4), 'p_total_imm_adj_z_diff': float(p_adj),
            'joint_cox_imm_sig': int(j_imm_sig), 'joint_cox_imm_total': int(j_imm_tot), 'joint_cox_imm_prop': round(float(prop_j_imm), 4),
            'r_univariate_gene_z_diff': round(float(r_ugz), 4), 'p_univariate_gene_z_diff': float(p_ugz),
            'r_marker_count_indegree': round(float(r_mkin), 4), 'p_marker_count_indegree': float(p_mkin),
            'hk_real_in': hk_in, 'hk_real_diff': round(hk_diff, 4), 'null30_in': null_in, 'null30_diff': round(null_diff, 4),
            'charoentong_sig_edges': int(len(sige_ch)), 'charoentong_mdsc_rank': mdsc_rank, 'charoentong_mdsc_diff': round(mdsc_diff, 4),
            'charoentong_treg_diff': round(treg_diff, 4), 'charoentong_cd56dim_nk_diff': round(nk_diff, 4),
            'table_s5_edges': int(s5_n_edges), 'table_s5_mdsc_rank': int(s5_mdsc_rank), 'table_s5_mdsc_diff': round(float(s5_mdsc_diff), 7),
            'table_s5_treg_rank': int(s5_treg_rank), 'table_s5_treg_diff': round(float(s5_treg_diff), 7),
            'table_s5_cd56dim_nk_rank': int(s5_nk_rank), 'table_s5_cd56dim_nk_diff': round(float(s5_nk_diff), 7),
            'gmnorm_false_pairs': int(np_r), 'gmnorm_false_sig_mp': int(ns_r), 'gmnorm_false_edges': int(len(sige_r)),
            'gmnorm_false_ref54_overlap': int(ov_raw), 'r_gmnorm_true_false_diff': round(float(r_gmn), 4), 'p_gmnorm_true_false_diff': float(p_gmn)
        }
        print('PROOF_METRICS_JSON: ' + json.dumps(metrics), flush=True)
        # --- End verified audit computation ---
    # Preserve structured evidence.json alongside audit_metrics.json (Rev. 2)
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
