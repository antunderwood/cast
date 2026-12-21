import pandas as pd, subprocess, sys, os, io
sp = sys.argv[1]; skip = int(sys.argv[2]) if len(sys.argv) > 2 else 0; S = sp + ('Blind2' if skip else 'Blind')
a = pd.read_csv(f'meta/blind_{sp}_candidates.tsv', sep='\t'); a = a[a.keep]
cl = list(a.groupby('cluster')['rank'].first().sort_values().index)[skip:]
tot = 0; ngen = 0; chosen = []; log = []
for bi in range(0, len(cl), 5):
    blk = cl[bi:bi + 5]; accs = sorted(a[a.cluster.isin(blk)].acc)
    open(f"lists/tmp_blk_{sp}.txt", 'w').write('\n'.join(accs) + '\n')
    subprocess.run(['python3', 'scripts/fetch_profile.py', S, f'lists/tmp_blk_{sp}.txt'], check=True)
    for c in blk:
        m = sorted(a[a.cluster == c].acc)
        r = subprocess.run(['/home/user/cast/target/release/cast', 'dist'] + [f'prof/{S}/{x}.castp' for x in m], capture_output=True, text=True, check=True)
        t = pd.read_csv(io.StringIO(r.stdout), sep='\t'); n10 = int((t.d_filtered <= 10).sum())
        tot += n10; ngen += len(m); chosen.append(c); log.append((c, len(m), n10, tot, ngen)); print(log[-1], flush=True)
    if tot >= 300 or ngen >= 800: break
a[a.cluster.isin(chosen)].to_csv(f'meta/blind_{S}_pool.tsv', sep='\t', index=False)
open(f'lists/{S}.txt', 'w').write('\n'.join(sorted(a[a.cluster.isin(chosen)].acc)) + '\n')
print('STOP', len(chosen), 'clusters', ngen, 'genomes', tot, 'within-cluster pairs d<=10')
