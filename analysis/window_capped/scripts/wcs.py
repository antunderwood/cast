"""Window-capped signatures (PREREG3.md). Derived sets of genome g against founder F, signatures for every frozen config, recall and candidate tables."""
import sys, os, pickle, math, json, numpy as np, pandas as pd
sys.path.insert(0, '/home/user/work/wcs/bundle_part/labels/py'); sys.path.insert(0, '/home/user/work/wcs/bundle_part/shortlist2/py')
from lab import Cover
from multiprocessing import Pool
U = np.uint64; W0 = '/home/user/work/wcs'
PC16 = np.array([bin(x).count('1') for x in range(65536)], np.uint8)

def load(path):
    b = open(path, 'rb').read(); vl = b[8]; off = 8 + 1 + vl + 2
    S = int.from_bytes(b[off:off + 8], 'little'); off += 8
    x = np.frombuffer(b, dtype='<u8', count=S, offset=off); off += 8 * S + 16
    pos = np.frombuffer(b, dtype='<u4', count=2 * S, offset=off).reshape(S, 2)
    return x, pos
def mix(x):
    x = (x + U(0x9E3779B97F4A7C15)); x = (x ^ (x >> U(30))) * U(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> U(27))) * U(0x94D049BB133111EB); return x ^ (x >> U(31))
def fold(bits_idx, nb):
    v = np.zeros(nb, np.uint8)
    if len(bits_idx): np.add.at(v, bits_idx, 1)
    return np.packbits(v & 1).view('<u8')
def mark(x, contig, T, W):
    n = len(x); cs = np.concatenate([[0], np.cumsum(x)]); idx = np.flatnonzero(x)
    if len(idx) == 0: return np.zeros(n, bool)
    cstart = np.searchsorted(contig, contig, 'left'); cend = np.searchsorted(contig, contig, 'right')
    diff = np.zeros(n + 1, np.int64)
    e = np.minimum(idx + W, cend[idx]); okf = (cs[e] - cs[idx]) >= T
    np.add.at(diff, idx[okf], 1); np.add.at(diff, e[okf], -1)
    s = np.maximum(idx - W + 1, cstart[idx]); okb = (cs[idx + 1] - cs[s]) >= T
    np.add.at(diff, s[okb], 1); np.add.at(diff, idx[okb] + 1, -1)
    return np.cumsum(diff[:-1]) > 0
# configs: ('raw',B) ; ('m3_500',) shortlist2 frozen ; ('UC',W,C,B) ; ('HY',W,C,B)
WS = (500, 1000, 2000); CS_UC = (1, 2, 3); CS_HY = (2, 3); BS = (256, 512, 1024)
CONFIGS = [('raw', 256), ('m3_500', 256)] + [('UC', w, c, b) for w in WS for c in CS_UC for b in BS] + [('HY', w, c, b) for w in WS for c in CS_HY for b in BS]
WS_EXT = (4000, 8000, 16000)
if os.environ.get('WCS_MODE') == 'ext':  # post hoc extension (PREREG3 addendum A): wider windows, C = 1; plus the prereg best for blind sets
    CONFIGS = [('raw', 256), ('m3_500', 256)] + [('UC', w, 1, b) for w in (500, 1000, 2000) for b in BS] + [('UC', w, 1, b) for w in WS_EXT for b in BS] + [('UC', 2000, 2, 256)]
    WS = (500, 1000, 2000) + WS_EXT
def sigs_of(der, posF, gorder_mask_keep):
    out = {}
    h = mix(der)
    out[('raw', 256)] = fold((h & U(255)).astype(np.int64), 256)
    out[('m3_500', 256)] = fold((h[gorder_mask_keep] & U(255)).astype(np.int64), 256)
    cF = posF[:, 0].astype(np.uint64); oF = posF[:, 1].astype(np.uint64)
    for w in WS:
        key = (cF << U(32)) | (oF // U(w))
        uk, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
        for C in set(CS_UC) | set(CS_HY):
            for B in BS:
                m = B - 1
                bits = []
                for k in range(C):
                    sel = cnt > k
                    bits.append((mix(uk[sel] * U(0x2545F4914F6CDD1D) + U(k + 1)) & U(m)).astype(np.int64))
                wb = np.concatenate(bits) if bits else np.zeros(0, np.int64)
                if ('UC', w, C, B) in CONFIGS_SET: out[('UC', w, C, B)] = fold(wb, B)
                if ('HY', w, C, B) in CONFIGS_SET:
                    sparse = cnt[inv] <= C
                    sb = (h[sparse] & U(m)).astype(np.int64)
                    dense = cnt > C; bits2 = [(mix(uk[cnt > k] * U(0x2545F4914F6CDD1D) + U(k + 1)) & U(m)).astype(np.int64) for k in range(C)]
                    # dense windows: C bits; sparse windows: site bits
                    db = np.concatenate([(mix(uk[dense] * U(0x2545F4914F6CDD1D) + U(k + 1)) & U(m)).astype(np.int64) for k in range(C)])
                    out[('HY', w, C, B)] = fold(np.concatenate([sb, db]), B)
    return out
CONFIGS_SET = set(CONFIGS)

def derived(args):
    g, f, pg, pf = args
    xg, posg = load(pg); xf, posf = load(pf)
    _, ia, ib = np.intersect1d(xg >> U(2), xf >> U(2), assume_unique=True, return_indices=True)
    n = len(ia); mm = xg[ia] != xf[ib]; d = int(mm.sum()); der = xg[ia][mm]
    og = np.lexsort((posg[ia, 1], posg[ia, 0])); xo = mm[og].astype(np.int64); cg = posg[ia, 0][og]
    inv = np.empty(n, np.int64); inv[og] = np.arange(n); keep = ~mark(xo, cg, 3, 500)[inv][mm]
    return g, f, d, sigs_of(der, posf[ib][mm], keep)

def build(S, names, D, outpkl, NP=4):
    C = Cover(D, 0.5, 1, levels=[250]); Bm = C.ball_mask()[0]; P = C.P[0]; N = len(names)
    jobs = []
    for g in range(N):
        need = set(np.flatnonzero(Bm[g]).tolist()) | {int(P[g])}
        for f in need:
            if f != g: jobs.append((g, f, f'{W0}/prof/{S}/{names[g]}.castp', f'{W0}/prof/{S}/{names[f]}.castp'))
    print(S, 'N', N, 'founders', len(C.founders[0]), 'jobs', len(jobs), flush=True)
    with Pool(NP) as pool: res = pool.map(derived, jobs, chunksize=4)
    pickle.dump(dict(names=names, D=D, P=P, B=Bm, F=C.founders[0], out={(g, f): (d, s) for g, f, d, s in res}), open(outpkl, 'wb'))

def tables(pkl):
    Z = pickle.load(open(pkl, 'rb')); D, P, B, out = Z['D'], Z['P'], Z['B'], Z['out']; N = len(D)
    a, b = np.triu_indices(N, 1); ln = B[b, P[a]]; a, b = a[ln], b[ln]; f = P[a]
    sd = {}
    for cfg in CONFIGS:
        nw = cfg[-1] // 64; zero = np.zeros(nw, np.uint64)
        A = np.stack([zero if ai == F else out[(ai, F)][1][cfg] for ai, F in zip(a, f)]); Bq = np.stack([zero if bi == F else out[(bi, F)][1][cfg] for bi, F in zip(b, f)])
        x = np.bitwise_xor(A, Bq).view(np.uint16); sd[cfg] = PC16[x].sum(1).astype(np.int32)
    iu = np.triu_indices(N, 1)
    return dict(N=N, D=D, a=a, b=b, d=D[a, b], sd=sd, td=D[iu], B=B, P=P, nf=len(Z['F']))
TT = (2, 5, 10, 25, 50)
def evaluate(T, cfg, m):
    r = {}; N = T['N']
    for t in TT:
        ok = T['sd'][cfg] <= t + m; r[f'recall_t{t}'] = [int((ok & (T['d'] <= t)).sum()), int((T['td'] <= t).sum())]
        if t == 10:
            cnt = np.bincount(T['b'][ok], minlength=N)[1:]; r['cand'] = dict(median=float(np.median(cnt)), p99=float(np.percentile(cnt, 99)), mean=float(cnt.mean()), max=int(cnt.max()))
    return r
