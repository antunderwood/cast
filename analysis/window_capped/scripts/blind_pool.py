import pandas as pd, hashlib, json, urllib.request, sys, time
sp = sys.argv[1]  # cj or ec
F = {'cj': 'meta/PDG000000003.2979.reference_target.cluster_list.tsv', 'ec': 'meta/PDG000000004.6537.reference_target.cluster_list.tsv'}[sp]
ORG = {'cj': 'Campylobacter jejuni', 'ec': 'Escherichia coli'}[sp]; LEN = {'cj': (1.4e6, 2.1e6), 'ec': (4.0e6, 6.5e6)}[sp]
excl = set()
for s in ['cj300', 'ec150', 'ec144', 'ecB']: excl |= set(open(f'lists/{s}.txt').read().split())
excl |= set(pd.read_csv('meta/c18_assemblies.tsv', sep='\t').acc)
d = pd.read_csv(F, sep='\t').dropna(subset=['gencoll_acc'])
d['gencoll_acc'] = d.gencoll_acc.str.strip()
g = d.groupby('PDS_acc')
ok = [c for c, x in g if 20 <= len(x) <= 80 and not (set(x.gencoll_acc) & excl)]
ok.sort(key=lambda c: hashlib.sha256(c.encode()).hexdigest())
print(sp, 'clusters total', g.ngroups, 'eligible size 20-80 and no excluded member', len(ok))
rows = []
for c in ok[:40]:
    accs = sorted(g.get_group(c).gencoll_acc)[:40]
    for i in range(0, len(accs), 40):
        url = 'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/' + ','.join(accs[i:i + 40]) + '/dataset_report?page_size=100'
        r = json.load(urllib.request.urlopen(url, timeout=120))
        for x in r.get('reports', []):
            rows.append(dict(cluster=c, acc=x['accession'], org=x['organism']['organism_name'], size=x['assembly_stats'].get('total_sequence_length'), contigs=x['assembly_stats'].get('number_of_contigs'), n50=x['assembly_stats'].get('contig_n50'), bioproject=x['assembly_info'].get('bioproject_accession'), level=x['assembly_info']['assembly_level']))
    time.sleep(0.3)
a = pd.DataFrame(rows); a['rank'] = a.cluster.map({c: i for i, c in enumerate(ok)})
a['keep'] = a.org.str.startswith(ORG) & pd.to_numeric(a['size']).between(*[float(v) for v in LEN])
a.to_csv(f'meta/blind_{sp}_candidates.tsv', sep='\t', index=False)
print(a.groupby('cluster').agg(rank=('rank', 'first'), n=('acc', 'size'), keep=('keep', 'sum')).sort_values('rank').head(40).to_string())
