"""Fetch assemblies from NCBI Datasets in batches and build cast profiles. Usage: fetch_profile.py SET LISTFILE"""
import sys, os, io, zipfile, subprocess, urllib.request, gzip, time, shutil
from concurrent.futures import ThreadPoolExecutor
S, L = sys.argv[1:3]; accs = [l.strip() for l in open(L) if l.strip()]
CAST = '/home/user/cast/target/release/cast'; W = '/home/user/work/wcs'
os.makedirs(f'{W}/prof/{S}', exist_ok=True); os.makedirs(f'{W}/asm/{S}', exist_ok=True)
todo = [a for a in accs if not os.path.exists(f'{W}/prof/{S}/{a}.castp')]
def batch(b):
    url = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/' + ','.join(b) + '/download?include_annotation_type=GENOME_FASTA&hydrated=FULLY_HYDRATED'
    for t in range(4):
        try: z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(url, timeout=600).read())); break
        except Exception as e: time.sleep(5 * (t + 1)); z = None
    if z is None: return [(a, 'download') for a in b]
    err = []
    for a in b:
        names = [n for n in z.namelist() if f'/{a}/' in n and n.endswith('.fna')]
        if not names: err.append((a, 'nofasta')); continue
        fa = f'{W}/asm/{S}/{a}.fna'; open(fa, 'wb').write(z.read(names[0]))
        r = subprocess.run([CAST, 'profile', '-o', f'{W}/prof/{S}/{a}.castp', fa], capture_output=True, text=True)
        if r.returncode: err.append((a, 'profile ' + r.stderr[-200:]))
        os.remove(fa)
    return err
bs = [todo[i:i + 8] for i in range(0, len(todo), 8)]
with ThreadPoolExecutor(4) as ex: res = list(ex.map(batch, bs))
errs = [e for r in res for e in r]; print(S, 'requested', len(accs), 'todo', len(todo), 'errors', len(errs)); [print(e) for e in errs[:20]]
