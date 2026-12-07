"""Show the sites where two isolates differ in one core.full.aln, with local context.

Usage: python -I 08_inspect_pair.py ALN ISOLATE_A ISOLATE_B
Prints each differing site with the reference and both alleles, the count of
non-reference calls of A within 100 bp, and the no-call counts of A and B within 100 bp.
"""
import sys, numpy as np
from pathlib import Path
import importlib.util
s=importlib.util.spec_from_file_location('m', Path(__file__).resolve().parent / '06_analyse_set.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
fa=m.read_fasta(Path(sys.argv[1]))
ref=m.as_array(fa['Reference']); a=m.as_array(fa[sys.argv[2]]); b=m.as_array(fa[sys.argv[3]])
ok=np.isin(a,m.ACGT)&np.isin(b,m.ACGT); diff=np.where(ok&(a!=b))[0]
print(len(diff)); 
refsnp_a=np.isin(a,m.ACGT)&(a!=ref)
for p in diff:
    w=slice(max(0,p-100),p+100)
    print(p, chr(ref[p]),chr(a[p]),chr(b[p]), 'refSNPs±100 in a:',int(refsnp_a[w].sum()), 'nocall±100 a/b:', int((~np.isin(a[w],m.ACGT)).sum()), int((~np.isin(b[w],m.ACGT)).sum()))
near=sum(int((~np.isin(a[max(0,p-100):p+100],m.ACGT)).sum()+(~np.isin(b[max(0,p-100):p+100],m.ACGT)).sum()>0) for p in diff)
print('sites with a no-call within 100 bp:', near, 'of', len(diff))
nc=(~np.isin(a,m.ACGT))|(~np.isin(b,m.ACGT))
win=np.convolve(nc.astype(np.int32), np.ones(200,dtype=np.int32), mode='same')>0
print('baseline: fraction of sites called in both with a no-call within 100 bp:', round(float(win[ok].mean()),4))
