"""Per pair: cast dist, cast bracket, MUMmer 1-to-1 truth, and the geometry of every truth variant.

Usage: 02_run_pairs.py PAIRS.tsv... -- SCRATCH OUT_DIR CAST_BIN [THREADS]
SCRATCH holds p/<acc>.castp and fa/<acc>.fa. OUT_DIR gets <set>__<a>__<b>.json per pair
(resumable) and truth/<set>__<a>__<b>.snps.gz and .coords.gz.
Assembly A is the MUMmer reference. W = 15 = F, the flank length of SPEC 3.
"""
import csv, gzip, json, os, subprocess, sys, tempfile
import numpy as np
from concurrent.futures import ProcessPoolExecutor

F = 15

def sh(cmd, **kw):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True, **kw).stdout

def parse_snps(text):
    """show-snps -rlTHC rows -> (subs, indel_events); positions 0-based in A.
    sub = (tag, pos); indel = (tag, kind, lo, hi) with A bases touched (see geometry())."""
    subs, rows = [], []
    for line in text.splitlines():
        f = line.split('\t')
        if len(f) < 12:
            continue
        p1, s1, s2, p2, tag = int(f[0]), f[1], f[2], int(f[3]), f[10]
        if s1 != '.' and s2 != '.':
            subs.append((tag, p1 - 1, f[6]))
        else:
            rows.append((tag, 'ins' if s1 == '.' else 'del', p1, p2, f[6]))
    ev, prev = [], None
    for tag, kind, p1, p2, lenr in rows:
        if prev and prev[0] == tag and kind == prev[1] and (
                (kind == 'ins' and p1 == prev[2] and abs(p2 - prev[3]) == 1) or
                (kind == 'del' and p1 == prev[2] + 1 and p2 == prev[3])):
            prev = (tag, kind, p1, p2, lenr)
            ev[-1][3] = p1 - 1 if kind == 'del' else ev[-1][3]
            ev[-1][4] += 1
            continue
        # ins: p = A base before the insertion (0-based p1-1); del: first deleted A base
        lo = p1 - 1
        ev.append([tag, kind, lo, lo if kind == 'del' else lo, 1, lenr])
        prev = (tag, kind, p1, p2, lenr)
    out = []
    for tag, kind, lo, hi, n, lenr in ev:
        out.append((tag, kind, lo, hi, n, lenr))
    return subs, out

def parse_coords(text):
    blocks = []
    for line in text.splitlines():
        f = line.split('\t')
        if len(f) < 11:
            continue
        s1, e1 = int(f[0]), int(f[1])
        blocks.append((f[9], min(s1, e1) - 1, max(s1, e1), int(f[7])))  # tag, start0, end0excl, lenR
    return blocks

def geometry(subs, events, blocks):
    """Classify positions of A by what lies within F bases. Returns a dict of counts."""
    contigs = {}
    for tag, s, e, L in blocks:
        contigs.setdefault(tag, [L, []])[1].append((s, e))
    res = dict(cons=0, clean=0, lost_indel_only=0, lost_snp_only=0, lost_both=0, lost_edge_only=0,
               snp_total=0, snp_visible=0, snp_near_indel_only=0, snp_near_snp_only=0, snp_near_both=0,
               snp_edge_only=0, snp_near_indel_any=0, snp_near_snp_any=0,
               ins_events=0, del_events=0, ins_bases=0, del_bases=0,
               cons_in_indel=0, snps_in_indel=0)
    for tag, (L, bl) in contigs.items():
        al = np.zeros(L + 1, np.int32)
        for s, e in bl:
            al[s] += 1; al[e] -= 1
        aligned = np.cumsum(al)[:L] > 0
        snp = np.zeros(L, bool)
        snp_p = np.array([p for t, p, _ in subs if t == tag], int)
        snp_p = snp_p[(snp_p >= 0) & (snp_p < L)]
        snp[snp_p] = True
        dele = np.zeros(L, bool)
        dI = np.zeros(L + 2 * F + 4, np.int32)   # difference array, shifted by F+1
        dS = np.zeros(L + 2 * F + 4, np.int32)
        off = F + 1
        for t, kind, lo, hi, n, _ in events:
            if t != tag:
                continue
            if kind == 'ins':
                a, b = lo + 1 - F, lo + F          # x in [p-14, p+15]
                res['ins_events'] += 1; res['ins_bases'] += n
            else:
                last = lo + n - 1                    # deleted bases lo..lo+n-1
                a, b = lo - F, last + F
                dele[max(lo, 0):min(last + 1, L)] = True
                res['del_events'] += 1; res['del_bases'] += n
            dI[max(a, -off) + off] += 1; dI[min(b, L + F) + 1 + off] -= 1
        for p in snp_p:
            # a SNP affects x in [p-F, p+F] other than p itself
            dS[p - F + off] += 1; dS[p + F + 1 + off] -= 1
            dS[p + off] -= 1; dS[p + 1 + off] += 1
        I = np.cumsum(dI)[off:off + L] > 0
        S = np.cumsum(dS)[off:off + L] > 0
        # edge: within F of a block end (window leaves the alignment)
        edge = np.zeros(L, bool)
        for s, e in bl:
            edge[s:min(s + F, e)] = True; edge[max(e - F, s):e] = True
        cons = aligned & ~snp & ~dele
        res['cons'] += int(cons.sum())
        res['lost_indel_only'] += int((cons & I & ~S).sum())
        res['lost_snp_only'] += int((cons & S & ~I).sum())
        res['lost_both'] += int((cons & S & I).sum())
        res['lost_edge_only'] += int((cons & edge & ~I & ~S).sum())
        res['clean'] += int((cons & ~I & ~S & ~edge).sum())
        res['cons_in_indel'] += int((cons & I).sum())
        sv = snp  # SNP positions
        res['snp_total'] += int(sv.sum())
        res['snps_in_indel'] += int((sv & I).sum())
        res['snp_near_indel_any'] += int((sv & I).sum())
        res['snp_near_snp_any'] += int((sv & S).sum())
        res['snp_near_indel_only'] += int((sv & I & ~S).sum())
        res['snp_near_snp_only'] += int((sv & S & ~I).sum())
        res['snp_near_both'] += int((sv & S & I).sum())
        res['snp_edge_only'] += int((sv & edge & ~I & ~S).sum())
        res['snp_visible'] += int((sv & ~I & ~S & ~edge).sum())
    return res

def one(args):
    st, a, b, repo_d, stratum, scratch, out, cast = args
    key = f'{st}__{a}__{b}'
    js = f'{out}/{key}.json'
    if os.path.exists(js):
        return key
    pa, pb = f'{scratch}/p/{a}.castp', f'{scratch}/p/{b}.castp'
    fa, fb = f'{scratch}/fa/{a}.fa', f'{scratch}/fa/{b}.fa'
    r = dict(set=st, a=a, b=b, repo_d=repo_d, stratum=stratum)
    br = sh(f'{cast} bracket {pa} {fa} {pb} {fb}').strip().splitlines()
    r['bracket'] = dict(zip(br[0].split('\t'), br[1].split('\t')))
    ds = sh(f'{cast} dist {pa} {pb}').strip().splitlines()
    r['dist'] = dict(zip(ds[0].split('\t'), ds[1].split('\t')))
    with tempfile.TemporaryDirectory(dir=scratch) as td:
        pre = f'{td}/x'
        sh(f'nucmer --maxmatch -p {pre} {fa} {fb} 2>/dev/null && delta-filter -1 {pre}.delta > {pre}.1delta')
        snps = sh(f'show-snps -rlTHC {pre}.1delta 2>/dev/null')
        coords = sh(f'show-coords -rlTH {pre}.1delta 2>/dev/null')
    os.makedirs(f'{out}/truth', exist_ok=True)
    gzip.open(f'{out}/truth/{key}.snps.gz', 'wt').write(snps)
    gzip.open(f'{out}/truth/{key}.coords.gz', 'wt').write(coords)
    subs, events = parse_snps(snps)
    blocks = parse_coords(coords)
    r['truth'] = dict(snps=len(subs), indel_events=len(events), aligned_ref=int(sum(e - s for _, s, e, _ in blocks)),
                      **geometry(subs, events, blocks))
    json.dump(r, open(js + '.tmp', 'w'))
    os.replace(js + '.tmp', js)
    return key

if __name__ == '__main__':
    i = sys.argv.index('--')
    pairfiles, (scratch, out, cast) = sys.argv[1:i], sys.argv[i + 1:i + 4]
    threads = int(sys.argv[i + 4]) if len(sys.argv) > i + 4 else 4
    os.makedirs(out, exist_ok=True)
    jobs = []
    for pf in pairfiles:
        for row in csv.DictReader(open(pf), delimiter='\t'):
            jobs.append((row['set'], row['a'], row['b'], row['repo_d'], row['stratum'], scratch, out, cast))
    print(len(jobs), 'pairs', flush=True)
    done = 0
    with ProcessPoolExecutor(threads) as ex:
        for k in ex.map(one, jobs):
            done += 1
            if done % 25 == 0:
                print(done, k, flush=True)
