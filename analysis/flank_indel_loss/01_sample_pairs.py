"""Stratified sample of genome pairs per set. Usage: 01_sample_pairs.py MATRIX_DIR OUT_DIR
Strata use the repo filtered d (review bundle *_matrix.tsv). Seed 20261229."""
import csv, sys, random, os
import numpy as np
mdir, out = sys.argv[1], sys.argv[2]
BINS = [(0,2,50),(3,5,50),(6,10,50),(11,25,40),(26,100,40),(101,1000,20)]
rng = random.Random(20261229)
os.makedirs(out, exist_ok=True)
allacc = set()
for s in ['cj300','ec150','ec144']:
    r = list(csv.reader(open(f'{mdir}/{s}_matrix.tsv'), delimiter='\t'))
    names = r[0][1:]
    D = np.array([[float(x) if x else np.nan for x in row[1:]] for row in r[1:]])
    iu = np.triu_indices(len(D), 1)
    rows = []
    for lo, hi, k in BINS:
        idx = [i for i in range(len(iu[0])) if lo <= D[iu[0][i], iu[1][i]] <= hi]
        for i in rng.sample(idx, min(k, len(idx))):
            a, b = names[iu[0][i]], names[iu[1][i]]
            rows.append((s, a, b, D[iu[0][i], iu[1][i]], f'{lo}-{hi}'))
            allacc |= {a, b}
    with open(f'{out}/pairs_{s}.tsv', 'w') as f:
        f.write('set\ta\tb\trepo_d\tstratum\n')
        for r_ in rows: f.write('\t'.join(map(str, r_)) + '\n')
    print(s, len(rows))
open(f'{out}/genomes.tsv', 'w').write('accession\n' + '\n'.join(sorted(allacc)) + '\n')
print('genomes', len(allacc))
