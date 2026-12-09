"""Issue 64: a consistency check of `cast name merged` on the 160 S.
Enteritidis assemblies of section 5.2 (k 31, filtered d), from the stored pair
table, and the chaining numbers it prints.

The profiles are not in the repo, so `cast name build` cannot run here. This
script makes the founder table and the records that `cast name build` would
make from these distances: labels by the SPEC 7.3 top-down rule
(`schemes.top_down`), and at each level a `within_t` list of every earlier
genome with filtered d <= t. It then runs `cast name merged` and compares its
groups with `schemes.founder_bridges`, and counts the pairs within t that the
merged view puts in two groups.

What this shows, and what it does not:
- It checks the code against the study code. It is not a study result: the
  lists hold every earlier genome within t, so every pair within t is a link,
  and 0 split pairs holds by construction.
- The 90% n rule is not applied: the pair table has n, but not the site count
  of each genome. Without that rule the lists hold more genomes than
  `cast name build` would list, so there are more links. The chaining numbers
  (largest group, longest chain, joins) thus overstate the chaining.
- longest_chain counts joins between clusters, not SNPs. The SNP span of a
  group is not given.
Profile hashes are stand-ins (SHA-256 of the accession).

Usage: merged_view_check.py CAST_BINARY OUT_DIR
"""
import hashlib
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from schemes import LEVELS, L, founder_bridges, top_down  # noqa: E402
from analyse_cast import read  # noqa: E402

cast, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
R = os.path.join(HERE, "results")
names = [l.split("\t")[0].strip() for l in open(os.path.join(R, "cast_enteritidis_order.txt")) if l.strip()]
_, f31, _ = read(os.path.join(R, "pairs_k31.tsv.gz"), names)
N = len(names)
td = top_down(f31)
h = {a: hashlib.sha256(a.encode()).hexdigest() for a in names}
founds = {g: next((li for li in range(L) if td[g, li] == g), None) for g in range(N)}
count, num, rows = [0] * L, {}, []
for g in range(N):
    if founds[g] is None:
        continue
    for li in range(founds[g], L):
        count[li] += 1
        num[(li, g)] = count[li]
    rows.append(g)


def label(g):
    return f"TST1-L{num[(2, td[g, 2])]}:" + ".".join(str(num[(li, td[g, li])]) for li in range(3, L))


table = os.path.join(out, "table.tsv")
with open(table, "w") as f:
    f.write("#cast_founder_table\t1\n#spec_version\tcast:1-dev.1\n#species\tTST\n"
            "#ladder\t250,100,50,25,10,5,2,0\n#snapshots\tS1\n")
    f.write("accession\tprofile_hash\tsnapshot_id\tfirst_public_date\tfounds_at\t"
            "f250\tf100\tf50\tf25\tf10\tf5\tf2\tf0\tlabel\n")
    for g in rows:
        f.write("\t".join([names[g], h[names[g]], "S1", "2020-01-01", str(LEVELS[founds[g]])]
                          + [names[td[g, li]] for li in range(L)] + [label(g)]) + "\n")
recs = []
for g in range(N):
    lv = []
    for li, t in enumerate(LEVELS):
        w = ",".join('{"accession":"%s","profile_hash":"%s","founder":"%s"}'
                     % (names[e], h[names[e]], names[td[e, li]])
                     for e in range(g) if f31[g, e] <= t)
        F = names[td[g, li]]
        lv.append('{"t":%d,"founder":"%s","founder_profile_hash":"%s","within_t":[%s]}' % (t, F, h[F], w))
    recs.append('{"spec_version":"cast:1-dev.1","species":"TST","accession":"%s","profile_hash":"%s",'
                '"levels":[%s]}' % (names[g], h[names[g]], ",".join(lv)))
records = os.path.join(out, "records.jsonl")
with open(records, "w") as f:
    f.write("".join(r + "\n" for r in reversed(recs)))  # reversed on purpose
paths = {k: os.path.join(out, k + ".tsv") for k in ["merged", "groups", "joins"]}
subprocess.run([cast, "name", "merged", "--table", table, "--records", records, "-o", paths["merged"],
                "--groups", paths["groups"], "--joins", paths["joins"]], check=True, stdout=subprocess.DEVNULL)


def tsv(p):
    """Data rows of a TSV with header lines, as dicts keyed by the column line."""
    rows = [l.rstrip("\n").split("\t") for l in open(p) if not l.startswith("#")]
    return [dict(zip(rows[0], r)) for r in rows[1:]]


idx = {a: i for i, a in enumerate(names)}
grp = {(int(r["t"]), idx[r["founder"]]): idx[r["group"]] for r in tsv(paths["merged"])}
merged = np.array([[grp[(int(t), int(td[g, li]))] for li, t in enumerate(LEVELS)] for g in range(N)])
bridges = founder_bridges(f31, td)
iu = np.triu_indices(N, 1)
groups, joins = tsv(paths["groups"]), tsv(paths["joins"])
print("t\tpairs_within_t\tsplit_labels\tsplit_merged\tsplit_founder_bridges\tgroups_merged\t"
      "groups_founder_bridges\tpairs_grouped_differently\tlargest_group_clusters\t"
      "largest_group_genomes\tlongest_chain\tjoins\tbridge_joins")
for li, t in enumerate(LEVELS):
    close = f31[iu] <= t

    def splits(c):
        return int((c[iu[0], li] != c[iu[1], li])[close].sum())

    same_m = merged[:, li][:, None] == merged[:, li][None, :]
    same_b = bridges[:, li][:, None] == bridges[:, li][None, :]
    gt = [r for r in groups if int(r["t"]) == t]
    big = max(gt, key=lambda r: (int(r["clusters"]), int(r["genomes"])))
    jt = [r for r in joins if int(r["t"]) == t]
    print(f"{t}\t{int(close.sum())}\t{splits(td)}\t{splits(merged)}\t{splits(bridges)}\t"
          f"{len(set(merged[:, li]))}\t{len(set(bridges[:, li]))}\t{int((same_m != same_b)[iu].sum())}\t"
          f"{big['clusters']}\t{big['genomes']}\t{max(int(r['longest_chain']) for r in gt)}\t{len(jt)}\t"
          f"{sum(r['bridge'] == 'bridge' for r in jt)}")
