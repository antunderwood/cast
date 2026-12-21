import sys; sys.path.insert(0, '/home/user/work/wcs/scripts')
from wcs import *
from scipy.stats import beta
import pandas as pd
cp = lambda k, n: float(beta.ppf(0.025, k, n - k + 1)) if (n and k) else 0.0
out = {}
FROZEN = {'S0 raw m8': (('raw', 256), 8), 'shortlist2 M3_500 m12': (('m3_500', 256), 12), '(i) UC W2000 C1 m12': (('UC', 2000, 1, 256), 12), '(ii) UC W8000 C1 m8': (('UC', 8000, 1, 256), 8),
          '(ii) B512 m8': (('UC', 8000, 1, 512), 8), '(ii) B1024 m8': (('UC', 8000, 1, 1024), 8), '(ii) B256 m12': (('UC', 8000, 1, 256), 12), '(ii) B256 m16': (('UC', 8000, 1, 256), 16)}
for S in sys.argv[1:]:
    names = open(f'lists/{S}.txt').read().split(); K = pd.read_csv(f'matrix_{S}.tsv', sep='\t', index_col=0); assert K.index.tolist() == names
    build(S, names, K.values.astype(np.int64), f'{W0}/pkl_{S}.pkl'); T = tables(f'{W0}/pkl_{S}.pkl'); out[S] = {'N': T['N'], 'founders': T['nf'], 'true_pairs': {t: int((T['td'] <= t).sum()) for t in (2, 5, 10)}}
    ballsz = float(T['B'].sum(1).mean()) + 1; out[S]['mean_ball_plus_primary'] = ballsz
    for name, (cfg, m) in FROZEN.items():
        r = evaluate(T, cfg, m); r['ci_t10_lo'] = cp(*r['recall_t10']); r['ci_t5_lo'] = cp(*r['recall_t5']); okk = T['sd'][cfg] <= 10 + m; sel = (T['d'] > 2) & (T['d'] <= 10); r['recall_d3_10'] = [int((okk & sel).sum()), int(sel.sum())]; r['ci_d3_10_lo'] = cp(*r['recall_d3_10']); r['bytes_per_genome'] = cfg[-1] // 8 * ballsz; out[S][name] = r
        ok = T['sd'][cfg] <= 10 + m; miss = np.flatnonzero((T['d'] <= 10) & ~ok)
        r['misses'] = [[int(T['a'][i]), int(T['b'][i]), int(T['d'][i]), int(T['sd'][cfg][i])] for i in miss][:40]
    print(S, json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != 'misses'}) for k, v in out[S].items()}, indent=0)[:6000], flush=True)
json.dump(out, open(f'{W0}/blind_results_{"_".join(sys.argv[1:])}.json', 'w'), indent=1)
