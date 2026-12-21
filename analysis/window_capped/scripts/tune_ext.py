import sys; sys.path.insert(0,'/home/user/work/wcs/scripts')
from wcs import *
sets = ['cj300', 'ec150', 'ec144', 'ecB']; MARG = [4, 8, 12, 16]
TB = {s: tables(f'{W0}/pkl_ext_{s}.pkl') for s in sets}
base = {s: evaluate(TB[s], ('raw', 256), 8) for s in sets}
rows = []
for cfg in CONFIGS:
    if cfg[0] == 'raw': continue
    for m in MARG:
        rs = {s: evaluate(TB[s], cfg, m) for s in sets}
        rec = lambda t: [rs[s][f'recall_t{t}'][0] / max(rs[s][f'recall_t{t}'][1], 1) for s in sets]
        ratio = float(np.mean([max(rs[s]['cand']['median'], 1) / max(base[s]['cand']['median'], 1) for s in sets]))
        pooled = sum(rs[s]['recall_t10'][0] for s in sets) / sum(rs[s]['recall_t10'][1] for s in sets)
        rows.append(dict(cfg=list(cfg), m=m, rec10=rec(10), rec5=rec(5), ratio=ratio, pooled10=pooled, mean_cand=[rs[s]['cand']['mean'] for s in sets], med_cand=[rs[s]['cand']['median'] for s in sets], p99=[rs[s]['cand']['p99'] for s in sets]))
json.dump(rows, open(f'{W0}/tune_results_ext.json', 'w'), indent=1)
adm = [r for r in rows if min(r['rec10']) >= 0.99 and min(r['rec5']) >= 0.99]
print('configs x margins', len(rows), 'admissible', len(adm))
print('shortlist2 frozen:', [r for r in rows if r['cfg'][0] == 'm3_500' and r['m'] == 12][0])
for B in (256, 512, 1024):
    a = [r for r in adm if r['cfg'][-1] == B and r['cfg'][0] in ('UC', 'HY')]
    a.sort(key=lambda r: (round(r['ratio'], 1), r['cfg'][2], r['cfg'][1], r['m']))
    print('B', B, 'admissible UC/HY', len(a))
    for r in a[:5]: print('  ', r['cfg'], r['m'], [round(x, 3) for x in r['rec10']], [round(x, 3) for x in r['rec5']], 'ratio', round(r['ratio'], 2), 'pooled', round(r['pooled10'], 4), r['med_cand'], [round(x, 1) for x in r['mean_cand']])
best = max([r for r in rows if r['cfg'][0] in ('UC', 'HY')], key=lambda r: r['pooled10'] - 0.0 * r['ratio'])
print('best pooled recall any', best['cfg'], best['m'], best['pooled10'])
