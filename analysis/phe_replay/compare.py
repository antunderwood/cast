"""Compare the month-by-month CAST replay with the SnapperDB SNP addresses.

Usage: python3 -I compare.py WORK_DIR OUT_DIR [REF_ADDRESS_TSV]

Without REF_ADDRESS_TSV the reference clusters are the SnapperDB addresses of
phe.tsv (t250 to t0). With it (wgmlst.py output: a "#levels" line, then
asm_acc and one cluster per level), its clusters are the reference instead.
Genomes of the replay without a reference row are left out of the pairs.

Reads WORK_DIR/phe.tsv, snapshots/months.txt, inc/<month>.records.jsonl and
merged/<month>.view.tsv. Writes to OUT_DIR:
  pairs_per_level.tsv  per level t: pairs in one SnapperDB cluster (tN) and in
                       one CAST label cluster or one merged group, split and
                       joined pairs, adjusted Rand index (ARI).
  churn_per_month.tsv  per month and level: genomes named so far, genomes whose
                       label changed (must be 0), genomes whose merged group
                       changed since the month before.
  chains_per_month.tsv per month and level: largest merged group (genomes) and
                       longest chain, joins, bridge joins.
  rules_per_level.tsv  per CAST level and labelling scheme (leader = the CAST
                       label, SPEC 7.3; nearest = HierCC-style rule: join the
                       cluster of the nearest earlier genome within t, ties to
                       the earliest, clusters never merge; merged = merged
                       view): clusters, largest, widest (largest CAST d inside
                       one cluster; ">250" if a pair is not in any t250 list),
                       pairs within t split, and against the reference at that
                       level (if it has one): split, joined, ARI.
  returns.tsv          SnapperDB clusters with a gap of 90 days or more between
                       two dated cases: what links the case after the gap.
  split_pairs.tsv      final state: pairs in one SnapperDB cluster that CAST
                       labels split, with CAST d and whether the merged view joins.
A CAST cluster at level t is the founder of the genome at t (the label).
The merged group of a genome is the group of its founder in the merged view
(single linkage over all pairs within t that pass the 90% rule). Python
standard library only.
"""
import json
import sys
from collections import defaultdict
from datetime import date
from itertools import combinations
from math import comb
from pathlib import Path

SNAP = [250, 100, 50, 25, 10, 5, 0]          # SnapperDB address levels
LEVELS = [250, 100, 50, 25, 10, 5, 2, 0]     # CAST levels
GAP = 90


def ari(pairs_a, pairs_b, both, n, sizes_a, sizes_b):
    tot = comb(n, 2)
    exp = pairs_a * pairs_b / tot if tot else 0
    mx = (pairs_a + pairs_b) / 2
    return (both - exp) / (mx - exp) if mx != exp else 1.0


def read_view(path):
    g = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("t\t"):
            continue
        t, founder, _num, group, _gn = line.rstrip("\n").split("\t")
        g[(int(t), founder)] = group
    return g


def read_groups(path, joins_path):
    best = {}
    for line in open(path):
        if line.startswith("#") or line.startswith("t\t"):
            continue
        t, _g, _gn, _cl, genomes, chain = line.rstrip("\n").split("\t")
        t = int(t)
        a, b = best.get(t, (0, 0))
        best[t] = (max(a, int(genomes)), max(b, int(chain)))
    joins = defaultdict(lambda: [0, 0])
    for line in open(joins_path):
        if line.startswith("#") or line.startswith("t\t"):
            continue
        f = line.rstrip("\n").split("\t")
        joins[int(f[0])][0] += 1
        joins[int(f[0])][1] += f[8] == "bridge"
    return best, joins


def main(work, out, ref=None):
    global SNAP
    work, out = Path(work), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    snap, sdate = {}, {}
    for line in open(work / "phe.tsv").read().splitlines()[1:]:
        a, _run, d, addr = line.split("\t")[:4]
        snap[a] = dict(zip(SNAP, (".".join(addr.split(".")[: i + 1]) for i in range(7))))
        sdate[a] = date.fromisoformat(d) if len(d) == 10 else None
    if ref:
        lines = open(ref).read().splitlines()
        SNAP = [int(x) for x in lines[0].split("\t")[1].split(",")]
        snap = {f[0]: dict(zip(SNAP, f[1:])) for f in (l.split("\t") for l in lines[2:])}
    months = open(work / "snapshots/months.txt").read().split()
    founder, month_of, label, dmap = {}, {}, {}, defaultdict(dict)
    nearest, order = {}, {}
    groups_by_month = {}
    churn_rows, chain_rows = [], []
    prev_group = {}
    for m in months:
        rp = work / f"inc/{m}.records.jsonl"
        vp = work / f"merged/{m}.view.tsv"
        if not (rp.exists() and vp.exists()):
            break
        for line in open(rp):
            r = json.loads(line)
            a = r["accession"]
            month_of[a] = m
            label[a] = r["label"]
            order[a] = len(order)
            for lv in r["levels"]:
                founder[(lv["t"], a)] = lv["founder"]
                near = sorted((w["d_filtered"], order[nearest[(lv["t"], w["accession"])]], w["accession"])
                              for w in lv["within_t"])
                nearest[(lv["t"], a)] = nearest[(lv["t"], near[0][2])] if near else a
                for w in lv["within_t"]:
                    dmap[a][w["accession"]] = w["d_filtered"]
        view = read_view(vp)
        grp = {(t, a): view[(t, founder[(t, a)])] for a in month_of for t in LEVELS}
        groups_by_month[m] = grp
        for t in LEVELS:
            old = [a for a in month_of if (t, a) in prev_group]
            changed = sum(prev_group[(t, a)] != grp[(t, a)] for a in old)
            churn_rows.append((m, t, len(month_of), 0, len(old), changed))
        best, joins = read_groups(work / f"merged/{m}.groups.tsv", work / f"merged/{m}.joins.tsv")
        for t in LEVELS:
            g, c = best.get(t, (1, 0))
            chain_rows.append((m, t, g, c, joins[t][0], joins[t][1]))
        prev_group = grp
    accs = sorted(a for a in month_of if a in snap)
    n = len(accs)
    last = groups_by_month[months[len(groups_by_month) - 1]]

    def d(a, b):
        return dmap[a].get(b, dmap[b].get(a))

    rows, split_rows = [], []
    for t in SNAP:
        cnt = defaultdict(int)
        for a, b in combinations(accs, 2):
            s = snap[a][t] == snap[b][t]
            lab = founder[(t, a)] == founder[(t, b)]
            mg = last[(t, a)] == last[(t, b)]
            dd = d(a, b)
            w = dd is not None and dd <= t
            cnt["S"] += s; cnt["L"] += lab; cnt["M"] += mg; cnt["W"] += w
            cnt["SL"] += s and lab; cnt["SM"] += s and mg
            cnt["WL"] += w and lab; cnt["WM"] += w and mg; cnt["SW"] += s and w
            if s and not lab and t <= 25:
                split_rows.append((t, a, b, "" if dd is None else dd, "yes" if mg else "no"))
        rows.append((t, n, cnt["S"], cnt["L"], cnt["M"], cnt["W"],
                     cnt["SL"], cnt["S"] - cnt["SL"], cnt["L"] - cnt["SL"],
                     round(ari(cnt["S"], cnt["L"], cnt["SL"], n, 0, 0), 4),
                     cnt["SM"], cnt["S"] - cnt["SM"], cnt["M"] - cnt["SM"],
                     round(ari(cnt["S"], cnt["M"], cnt["SM"], n, 0, 0), 4),
                     cnt["W"] - cnt["WL"], cnt["W"] - cnt["WM"], cnt["S"] - cnt["SW"]))
    rule_rows = []
    for t in LEVELS:
        schemes = {"leader": {a: founder[(t, a)] for a in accs},
                   "nearest": {a: nearest[(t, a)] for a in accs},
                   "merged": {a: last[(t, a)] for a in accs}}
        for name, c in schemes.items():
            mem = defaultdict(list)
            for a in accs:
                mem[c[a]].append(a)
            width = 0
            for g in mem.values():
                for a, b in combinations(g, 2):
                    dd = d(a, b)
                    width = 10**9 if dd is None else max(width, dd)
            cnt = defaultdict(int)
            for a, b in combinations(accs, 2):
                same = c[a] == c[b]
                dd = d(a, b)
                w = dd is not None and dd <= t
                cnt["W"] += w; cnt["Wsplit"] += w and not same; cnt["C"] += same
                if t in SNAP:
                    sr = snap[a][t] == snap[b][t]
                    cnt["R"] += sr; cnt["RC"] += sr and same
            ref_cols = (cnt["R"] - cnt["RC"], cnt["C"] - cnt["RC"],
                        round(ari(cnt["R"], cnt["C"], cnt["RC"], n, 0, 0), 4)) if t in SNAP else ("", "", "")
            rule_rows.append((t, name, len(mem), max(map(len, mem.values())),
                              ">250" if width == 10**9 else width, cnt["W"], cnt["Wsplit"],
                              cnt["R"] if t in SNAP else "") + ref_cols)
    with open(out / "rules_per_level.tsv", "w") as fh:
        fh.write("t\tscheme\tclusters\tlargest\twidest_cast_d\tpairs_within_t\twithin_t_split\t"
                 "ref_pairs\tref_split\tref_join\tref_ari\n")
        for r in rule_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    hdr = ("t\tgenomes\tpairs_ref\tpairs_cast_label\tpairs_cast_merged\tpairs_cast_d_within_t\t"
           "label_agree\tlabel_split\tlabel_join\tlabel_ari\tmerged_agree\tmerged_split\tmerged_join\tmerged_ari\t"
           "within_t_pairs_label_split\twithin_t_pairs_merged_split\tref_pairs_not_within_t_by_cast_d\n")
    with open(out / "pairs_per_level.tsv", "w") as fh:
        fh.write(hdr)
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(out / "split_pairs.tsv", "w") as fh:
        fh.write("t\tgenome_a\tgenome_b\tcast_d\tmerged_view_joins\n")
        for r in sorted(split_rows):
            fh.write("\t".join(map(str, r)) + "\n")
    with open(out / "churn_per_month.tsv", "w") as fh:
        fh.write("month\tt\tgenomes\tlabel_changed\tgenomes_before\tmerged_group_changed\n")
        for r in churn_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(out / "chains_per_month.tsv", "w") as fh:
        fh.write("month\tt\tlargest_group\tlongest_chain\tjoins\tbridge_joins\n")
        for r in chain_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    # Returning outbreaks.
    with open(out / "returns.tsv", "w") as fh:
        fh.write("t\tref_cluster\tdated_cases\tgap_days\tbefore\tafter\tsame_label\tsame_merged_group_at_return\t"
                 "return_genome\tnearest_before_cast_d\n")
        for t in (25, 10, 5, 0):
            cl = defaultdict(list)
            for a in accs:
                if sdate[a]:
                    cl[snap[a][t]].append(a)
            for c, mem in sorted(cl.items()):
                mem.sort(key=lambda a: (sdate[a], a))
                gaps = [((sdate[y] - sdate[x]).days, i) for i, (x, y) in enumerate(zip(mem, mem[1:]))]
                if not gaps or max(gaps)[0] < GAP:
                    continue
                gd, i = max(gaps)
                before, after = mem[: i + 1], mem[i + 1:]
                ret = after[0]
                same_label = any(founder[(t, ret)] == founder[(t, b)] for b in before)
                grp = groups_by_month[month_of[ret]]
                same_m = any(grp[(t, ret)] == grp[(t, b)] for b in before if (t, b) in grp)
                ds = [d(ret, b) for b in before if d(ret, b) is not None]
                fh.write(f"{t}\t{c}\t{len(mem)}\t{gd}\t{len(before)}\t{len(after)}\t{same_label}\t{same_m}\t"
                         f"{ret}\t{min(ds) if ds else '>250'}\n")
    print(f"genomes {n}; months {len(groups_by_month)} of {len(months)}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
