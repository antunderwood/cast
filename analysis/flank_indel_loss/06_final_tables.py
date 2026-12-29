"""Final tables. Usage: 06_final_tables.py WORK_DIR > final_tables.md
WORK_DIR holds out/ (MUMmer truth, 03/04 outputs) and out_mm2/ (minimap2 truth, 05).
Strata use the FILTERED truth d (SPEC 4 applied to the truth, 04_per_snp.py), the clonal distance that a call uses."""
import sys, glob, json
import numpy as np, pandas as pd
work = sys.argv[1]
rng = np.random.default_rng(20261229)
NAMES = {'cj300': 'C. jejuni (cj300)', 'ec150': 'E. coli (ec150)', 'ec144': 'E. coli (ec144)'}

def load(truth):
    d = work + ('/out' if truth == 'mummer' else '/out_mm2')
    s = pd.read_csv(f'{d}/snps.tsv.gz', sep='\t'); tf = pd.read_csv(f'{d}/truth_filtered.tsv', sep='\t')
    if truth == 'mummer':
        g = pd.read_csv(f'{work}/pairs_geometry.tsv', sep='\t')[['pair', 'set', 'a', 'b', 'stratum', 'T_snps', 'T_cons', 'T_cons_in_indel', 'T_lost_indel_only', 'T_lost_snp_only', 'T_lost_both', 'T_lost_edge_only', 'T_indel_events', 'n_exact', 'd_exact', 'd_br', 'df_ex', 'df_br', 'T_ins_events', 'T_del_events']]
    else:
        rows = []
        for f in glob.glob(f'{d}/*.json'):
            r = json.load(open(f)); k = r['key']
            rows.append(dict(pair=k, set=k.split('__')[0], T_snps=r['snps'], T_cons=r['cons'], T_cons_in_indel=r['cons_in_indel'], T_lost_indel_only=r['lost_indel_only'],
                             T_lost_snp_only=r['lost_snp_only'], T_lost_both=r['lost_both'], T_lost_edge_only=r['lost_edge_only'], T_indel_events=r['indel_events']))
        g = pd.DataFrame(rows)
    m = g.merge(tf, on='pair')
    u = s[~s.masked].copy()
    u['cls'] = np.select([u.edge & ~u.near_indel & ~u.near_snp, u.near_indel & ~u.near_snp, u.near_snp & ~u.near_indel, u.near_indel & u.near_snp],
                         ['edge', 'indel', 'snp', 'both'], 'visible')
    c = u.groupby(['pair', 'cls']).size().unstack(fill_value=0)
    for k in ['visible', 'indel', 'snp', 'both', 'edge']:
        if k not in c: c[k] = 0
    m = m.merge(c, left_on='pair', right_index=True, how='left').fillna({k: 0 for k in ['visible', 'indel', 'snp', 'both', 'edge']})
    m['sn_ind_any'] = m['indel'] + m['both']      # surviving SNPs with an indel in the flank
    return m

def tbin(x):
    return '0-5' if x <= 5 else '6-25' if x <= 25 else '26-100' if x <= 100 else '101+'
ORDER = ['0-5', '6-25', '26-100', '101+']

def E_ci(g, B=2000):
    s, S, c, C = g['sn_ind_any'].values, g['truth_df'].values, g['T_cons_in_indel'].values, g['T_cons'].values
    def e(ix):
        if S[ix].sum() == 0 or c[ix].sum() == 0: return np.nan
        return (s[ix].sum() / S[ix].sum()) / (c[ix].sum() / C[ix].sum())
    pt = e(np.arange(len(g)))
    bs = [e(rng.integers(0, len(g), len(g))) for _ in range(B)]
    lo, hi = (np.nanpercentile(bs, [2.5, 97.5]) if not np.all(np.isnan(bs)) else (np.nan, np.nan))
    return pt, lo, hi
f2 = lambda x: 'NA' if x != x else f'{x:.1f}'
P = print
for truth in ['mummer', 'mm2']:
    m = load(truth)
    m['tbin'] = m['truth_df'].map(tbin)
    P(f'\n# Truth: {"MUMmer nucmer --maxmatch + delta-filter -1 + show-snps -C" if truth=="mummer" else "minimap2 -x asm5 --cs, primary alignments"}\n')
    if truth == 'mm2':
        P('Pairs with repo d at most 100 only.\n')
    for s in ['cj300', 'ec150', 'ec144']:
        g0 = m[m['set'] == s]
        P(f'\n## {NAMES[s]}: {len(g0)} pairs\n')
        P('Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.\n')
        P('| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |')
        P('|---|---:|---:|---:|---:|---:|---:|')
        for tb in ORDER + ['all']:
            g = g0 if tb == 'all' else g0[g0['tbin'] == tb]
            if len(g) == 0: continue
            q = lambda c: f'{np.median(g[c]):.0f} [{np.percentile(g[c],25):.0f}-{np.percentile(g[c],75):.0f}]'
            pct = 100 * np.median(g['T_lost_indel_only'] / g['T_cons'])
            P(f'| {tb} | {len(g)} | {q("T_indel_events")} | {q("T_lost_indel_only")} | {pct:.4f} | {q("T_lost_snp_only")} | {q("T_lost_edge_only")} |')
        P('\nFate of the truth SNPs that survive the recombination filter (pooled over pairs):\n')
        P('| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |')
        P('|---|---:|---:|---:|---:|---:|---:|---:|')
        for tb in ORDER + ['all']:
            g = g0 if tb == 'all' else g0[g0['tbin'] == tb]
            T = int(g['truth_df'].sum())
            if T == 0: continue
            pc = lambda c: f'{int(g[c].sum())} ({100*g[c].sum()/T:.1f}%)'
            e = E_ci(g)
            P(f'| {tb} | {T} | {pc("visible")} | {pc("indel")} | {pc("snp")} | {pc("both")} | {pc("edge")} | {f2(e[0])} [{f2(e[1])}, {f2(e[2])}] |')
    # ruling attribution (counterfactual, from geometry of surviving truth SNPs)
    P('\n## Rulings: pairs whose call is changed by the lost SNPs (geometry of the surviving truth SNPs)\n')
    P('"visible" = surviving SNPs that exact CAST can see. A pair is called in when its count is at most t. "indel" restores only the SNPs with an indel in the flank (no SNP in the flank); "SNP" restores only SNPs with another SNP in the flank; "all lost" restores every lost SNP.\n')
    P('| set | t | pairs with visible <= t | still in with all lost SNPs restored | would flip, indel class alone | would flip, SNP class alone | would flip, only with all classes | truth d (filtered) <= t |')
    P('|---|---:|---:|---:|---:|---:|---:|---:|')
    for s in ['cj300', 'ec150', 'ec144']:
        g = m[m['set'] == s]
        for t in (2, 5):
            inn = g['visible'] <= t
            allr = g['visible'] + g['indel'] + g['snp'] + g['both'] + g['edge']
            fi = inn & (g['visible'] + g['indel'] > t)
            fs = inn & (g['visible'] + g['snp'] > t)
            fall = inn & (allr > t) & ~fi & ~fs
            P(f'| {NAMES[s]} | {t} | {int(inn.sum())} | {int((inn & (allr <= t)).sum())} | {int(fi.sum())} | {int(fs.sum())} | {int(fall.sum())} | {int((g["truth_df"] <= t).sum())} |')
