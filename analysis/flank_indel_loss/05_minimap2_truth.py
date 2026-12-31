"""Second truth: minimap2 -x asm5 --cs (A is the target). Same geometry and filter as 04.

Usage: 05_minimap2_truth.py PAIRS_JSON_DIR SCRATCH OUT2 [THREADS]
Takes the pairs that have a json in PAIRS_JSON_DIR with repo_d <= 100. Primary alignments only
(tp:A:P). Variants seen twice in overlapping alignments are counted once.
Writes OUT2/<key>.json (geometry, as 02) and OUT2/snps.tsv.gz plus OUT2/truth_filtered.tsv.
"""
import glob, json, os, re, subprocess, sys, importlib.util
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
here = os.path.dirname(os.path.abspath(__file__))
def load(name, f):
    sp = importlib.util.spec_from_file_location(name, f'{here}/{f}'); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
rp = load('rp', '02_run_pairs.py'); ps = load('ps', '04_per_snp.py')
CS = re.compile(r'(:[0-9]+|\*[a-z][a-z]|[=\+\-][A-Za-z]+)')

def variants(paf):
    subs, events, blocks, seen = [], [], [], set()
    for line in paf.splitlines():
        f = line.split('\t')
        if len(f) < 12 or 'tp:A:P' not in line: continue
        tag, L, ts, te = f[5], int(f[6]), int(f[7]), int(f[8])
        cs = next((x[5:] for x in f[12:] if x.startswith('cs:Z:')), None)
        if cs is None: continue
        blocks.append((tag, ts, te, L))
        pos = ts
        for tok in CS.findall(cs):
            if tok[0] == ':': pos += int(tok[1:])
            elif tok[0] == '*':
                if (tag, pos) not in seen: seen.add((tag, pos)); subs.append((tag, pos, str(L)))
                pos += 1
            elif tok[0] == '+':      # bases in the query only: insertion after target base pos-1
                k = (tag, 'i', pos - 1)
                if k not in seen: seen.add(k); events.append((tag, 'ins', pos - 1, pos - 1, len(tok) - 1, str(L)))
            elif tok[0] == '-':      # target bases missing in the query
                n = len(tok) - 1; k = (tag, 'd', pos)
                if k not in seen: seen.add(k); events.append((tag, 'del', pos, pos, n, str(L)))
                pos += n
            elif tok[0] == '=':
                pos += len(tok) - 1
    return subs, events, blocks

def one(a):
    key, fa, fb, out = a
    paf = subprocess.run(f'minimap2 -x asm5 --cs -t1 {fa} {fb} 2>/dev/null', shell=True, capture_output=True, text=True).stdout
    subs, events, blocks = variants(paf)
    g = rp.geometry(subs, events, blocks)
    df, d, nm, n_items, thr = ps.process_data(subs, events, blocks)
    df.insert(0, 'pair', key)
    json.dump(dict(key=key, snps=len(subs), indel_events=len(events), aligned_ref=int(sum(e - s for _, s, e, _ in blocks)), **g,
                   truth_masked=nm, n_items=n_items), open(f'{out}/{key}.json', 'w'))
    return df, dict(pair=key, truth_d=d, truth_masked=nm, truth_df=d - nm, n_items=n_items, thr=thr)

if __name__ == '__main__':
    jd, scratch, out = sys.argv[1:4]; th = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    os.makedirs(out, exist_ok=True)
    jobs = []
    for f in sorted(glob.glob(f'{jd}/*.json')):
        r = json.load(open(f))
        if float(r['repo_d']) <= 100:
            jobs.append((os.path.basename(f)[:-5], f"{scratch}/fa/{r['a']}.fa", f"{scratch}/fa/{r['b']}.fa", out))
    print(len(jobs), 'pairs', flush=True)
    dfs, rows = [], []
    with ProcessPoolExecutor(th) as ex:
        for i, (df, row) in enumerate(ex.map(one, jobs)):
            dfs.append(df); rows.append(row)
            if (i + 1) % 25 == 0: print(i + 1, flush=True)
    pd.concat(dfs).to_csv(f'{out}/snps.tsv.gz', sep='\t', index=False)
    pd.DataFrame(rows).to_csv(f'{out}/truth_filtered.tsv', sep='\t', index=False)
