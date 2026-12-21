import sys, csv, numpy as np
RES = sys.argv[1] if len(sys.argv) > 1 else 'res'
sys.path.insert(0,'/home/user/cast/analysis/per_isolate_masking')
import pim
z=np.load(f'{RES}/uk251.npz'); names=[str(x) for x in z['names']]; ix={n:i for i,n in enumerate(names)}
rows=[r for r in csv.reader(open('/mnt/project-files/research/phe-replay/uk/ncbi_dist.tsv'),delimiter='\t')][1:]
rows=[r for r in rows if r[1] in ix and r[2] in ix]
M=np.full((len(names),len(names)),np.nan)
P={}
def prof(n):
    if n not in P:
        if len(P)>40: P.clear()
        P[n]=pim.read_castp(f'{RES}/uk251.tmp/{n}.castp')
    return P[n]
for r in rows:
    p=pim.pair_filter(prof(r[1]),prof(r[2])); M[ix[r[1]],ix[r[2]]]=M[ix[r[2]],ix[r[1]]]=p['df']
np.save(f'{RES}/uk251_pairwise.npy',M)
