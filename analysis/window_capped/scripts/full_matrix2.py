import sys, subprocess, io, numpy as np, pandas as pd, time, itertools
from multiprocessing import Pool
S, BS, NP = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); names = open(f'lists/{S}.txt').read().split(); N = len(names)
ONLY = int(sys.argv[4]) if len(sys.argv) > 4 else None
blocks = [list(range(i, min(i + BS, N))) for i in range(0, N, BS)]
if len(blocks[-1]) == 1:
    last = blocks.pop(); blocks[-1] = blocks[-1] + last  # a lone last profile joins the previous block
def run(bb):
    bi, bj = bb; idx = blocks[bi] if bi == bj else blocks[bi] + blocks[bj]
    r = subprocess.run(['/home/user/cast/target/release/cast', 'dist'] + [f'prof/{S}/{names[i]}.castp' for i in idx], capture_output=True, text=True, check=True)
    t = pd.read_csv(io.StringIO(r.stdout), sep='\t'); res = []; k = 0
    for x in range(len(idx)):
        for y in range(x + 1, len(idx)):
            res.append((idx[x], idx[y], int(t.d_filtered.iat[k]), int(t.n_filtered.iat[k]))); k += 1
    return res
if __name__ == '__main__':
    t0 = time.time()
    import os
    if ONLY is not None: D = pd.read_csv(f'matrix_{S}.tsv', sep='\t', index_col=0).values.astype(np.int64); NN = pd.read_csv(f'matrix_n_{S}.tsv', sep='\t', index_col=0).values.astype(np.int64)
    else: D = np.zeros((N, N), np.int64); NN = np.zeros((N, N), np.int64)
    with Pool(NP) as p:
        for n, res in enumerate(p.imap_unordered(run, [bb for bb in itertools.combinations_with_replacement(range(len(blocks)), 2) if ONLY is None or ONLY in bb])):
            for i, j, d, nn in res: D[i, j] = D[j, i] = d; NN[i, j] = NN[j, i] = nn
            print(n, round(time.time() - t0), flush=True)
    pd.DataFrame(D, index=names, columns=names).to_csv(f'matrix_{S}.tsv', sep='\t'); pd.DataFrame(NN, index=names, columns=names).to_csv(f'matrix_n_{S}.tsv', sep='\t')
    iu = np.triu_indices(N, 1); v = D[iu]
    print(S, N, 'pairs', len(v), 'd<=10', int((v <= 10).sum()), 'd<=5', int((v <= 5).sum()), 'd<=2', int((v <= 2).sum()), 'secs', round(time.time() - t0))
