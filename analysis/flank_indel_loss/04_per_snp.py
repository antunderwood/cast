"""Per truth SNP: flank geometry and whether SPEC 4 would mask it, then pair-level filtered truth.

Usage: 04_per_snp.py OUT_DIR   (reads OUT_DIR/*.json and OUT_DIR/truth/*; writes OUT_DIR/snps.tsv.gz, OUT_DIR/truth_filtered.tsv)
The filter is SPEC 4 (record 0008, F1) applied to the truth: items are the aligned conserved positions of A
plus the truth SNPs, in A's contig order; w = 1000 items, alpha = 0.001; windows start or end at a difference
and stop at the contig end. Items stand in for shared sites (about 93% of aligned positions are shared sites).
"""
import glob, gzip, json, math, os, sys, importlib.util
import numpy as np, pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('rp', f'{here}/02_run_pairs.py')
rp = importlib.util.module_from_spec(spec); spec.loader.exec_module(rp)
F, W, ALPHA = rp.F, 1000, 1e-3

def threshold(d, n):
    if d == 0: return 3
    lam = d / n * W; m = max(1, n // W); lim = ALPHA / m
    term = math.exp(-lam); cdf = 0.0; thr = 0
    while True:
        cdf += term
        if 1.0 - cdf < lim or thr >= W: break
        thr += 1; term *= lam / thr
    return max(thr + 1, 3)

def process(key, out):
    subs, events = rp.parse_snps(gzip.open(f'{out}/truth/{key}.snps.gz', 'rt').read())
    blocks = rp.parse_coords(gzip.open(f'{out}/truth/{key}.coords.gz', 'rt').read())
    return process_data(subs, events, blocks)

def process_data(subs, events, blocks):
    contigs = {}
    for tag, s, e, L in blocks:
        contigs.setdefault(tag, [L, []])[1].append((s, e))
    off = F + 1
    recs, n_items = [], 0
    per_contig = {}
    for tag, (L, bl) in contigs.items():
        al = np.zeros(L + 1, np.int32)
        for s, e in bl: al[s] += 1; al[e] -= 1
        aligned = np.cumsum(al)[:L] > 0
        snp_p = np.array(sorted({p for t, p, _ in subs if t == tag}), int)
        snp_p = snp_p[(snp_p >= 0) & (snp_p < L)]
        dele = np.zeros(L, bool)
        dI = np.zeros(L + 2 * F + 4, np.int32); dS = np.zeros_like(dI)
        for t, kind, lo, hi, n, _ in events:
            if t != tag: continue
            if kind == 'ins': a, b = lo + 1 - F, lo + F
            else:
                last = lo + n - 1; a, b = lo - F, last + F
                dele[max(lo, 0):min(last + 1, L)] = True
            dI[max(a, -off) + off] += 1; dI[min(b, L + F) + 1 + off] -= 1
        for p in snp_p:
            dS[p - F + off] += 1; dS[p + F + 1 + off] -= 1; dS[p + off] -= 1; dS[p + 1 + off] += 1
        I = np.cumsum(dI)[off:off + L] > 0
        S = np.cumsum(dS)[off:off + L] > 0
        edge = np.zeros(L, bool)
        for s, e in bl: edge[s:min(s + F, e)] = True; edge[max(e - F, s):e] = True
        item = aligned & ~dele
        idx = np.cumsum(item) - 1             # item index of each position
        n_items += int(item.sum())
        for p in snp_p:
            recs.append([tag, int(p), int(idx[p]), bool(I[p]), bool(S[p]), bool(edge[p])])
    d = len(recs)
    thr = threshold(d, max(n_items, 1)) if d >= 3 else None
    df = pd.DataFrame(recs, columns=['tag', 'pos', 'item', 'near_indel', 'near_snp', 'edge'])
    df['masked'] = False
    if thr is not None:
        for tag, g in df.groupby('tag'):
            x = np.sort(g['item'].values)
            cov = np.zeros(len(x), bool)
            for j in range(len(x)):
                f_hi = np.searchsorted(x, x[j] + W)            # forward window [x_j, x_j+W)
                if f_hi - j >= thr: cov[j:f_hi] = True
                b_lo = np.searchsorted(x, x[j] - W + 1)        # backward window [x_j-W+1, x_j]
                if j + 1 - b_lo >= thr: cov[b_lo:j + 1] = True
            m = dict(zip(x, cov))
            df.loc[g.index, 'masked'] = g['item'].map(m).values
    return df, d, int(df['masked'].sum()), n_items, thr

if __name__ == '__main__':
    out = sys.argv[1]
    allsnp, rows = [], []
    for f in sorted(glob.glob(f'{out}/*.json')):
        key = os.path.basename(f)[:-5]
        df, d, nm, n_items, thr = process(key, out)
        df.insert(0, 'pair', key)
        allsnp.append(df)
        rows.append(dict(pair=key, truth_d=d, truth_masked=nm, truth_df=d - nm, n_items=n_items, thr=thr))
    pd.concat(allsnp).to_csv(f'{out}/snps.tsv.gz', sep='\t', index=False)
    pd.DataFrame(rows).to_csv(f'{out}/truth_filtered.tsv', sep='\t', index=False)
    print(len(rows), 'pairs')
