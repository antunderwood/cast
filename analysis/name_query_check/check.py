"""Outbreak query check on a replay (issue #93; spec issue 81, rule 1).

Usage: python3 -I check.py CAST WORK_DIR SET_TSV DIST_TSV SITES_TSV OUT_DIR

WORK_DIR is a replay folder of analysis/phe_replay/run.sh: snapshots/months.txt
and inc/<month>.table.tsv and inc/<month>.records.jsonl. The founder table of
the last month and the records of every month are the query input.
SET_TSV is the set (asm_acc, run, date) of make_sets.py: every genome of it
must have a record. DIST_TSV is `cast dist` over every pair of the genomes (one
header line; columns a_hash, b_hash, d, n, ..., d_filtered). SITES_TSV maps
profile_hash to the profile's site count (tab separated, no header).

For every genome with a record, runs
`cast name query --accession A --levels 250,100,50,25,10,5,2,0` and checks:
  1. every listed pair (B in the within_t list of A's record at t): B is a
     candidate of A at t and A is a candidate of B at t;
  2. every same-cluster pair (same founder at t): both ways;
  3. every pair within t by `cast dist` (d_filtered <= t) that passes the
     90% shared-site rule of SPEC 7.3 (n before the filter at least 90% of the
     smaller profile's sites): both ways. Pairs within t that fail the rule are
     not searched by design (SPEC 7.3) and are counted apart.
Checks 1 and 3 test the same pairs: `cast name build` builds a list with the
rule of check 3, so the two counts agree unless the build lost a pair. Check 3
is therefore a check of the build's pair search, and the query arm is a check
of the query.

The run stops (exit 2) when the check could pass without checking: a genome of
the set with no record, a `cast dist` file that is not all the pairs, a level
not answered, or a listed genome with no record. Missed pairs give exit 3.

Writes OUT_DIR/queries/<acc>.tsv, OUT_DIR/counts.tsv (one row per level and
check), OUT_DIR/missed.tsv (every missed pair), OUT_DIR/flagged_pairs.tsv
(every pair within 25 SNPs that holds a genome flagged mixed) and
OUT_DIR/shared_sites.tsv (how close the pairs come to the 90% rule).
Python standard library only.
"""

import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LADDER = [250, 100, 50, 25, 10, 5, 2, 0]


def query(cast, table, records, acc, out):
    """Run the query for one genome; return its candidates and its headers."""
    p = out / f"{acc}.tsv"
    if not p.exists() or p.stat().st_size == 0:
        tmp = out / f"{acc}.tsv.tmp"
        try:
            subprocess.run(
                [cast, "name", "query", "--table", table, "--records", *records,
                 "--accession", acc, "--levels", ",".join(map(str, LADDER)), "-o", tmp],
                check=True, capture_output=True, text=True,
            )
        except subprocess.CalledProcessError as e:
            sys.exit(f"cast name query failed for {acc}: {e.stderr}")
        tmp.rename(p)
    cand, head = set(), {}
    for line in p.read_text().splitlines():
        if line.startswith("#"):
            f = line.split("\t")
            head[f[0]] = f[1] if len(f) > 1 else ""
            continue
        if line.startswith("t\t"):
            continue
        f = line.split("\t")
        cand.add((int(f[0]), f[1], f[3]))
    return acc, cand, head


def main(cast, work, set_tsv, dist_tsv, sites_tsv, out_dir):
    work, out = Path(work), Path(out_dir)
    qdir = out / "queries"
    qdir.mkdir(parents=True, exist_ok=True)
    months = (work / "snapshots/months.txt").read_text().split()
    table = str(work / "inc" / f"{months[-1]}.table.tsv")
    records = [str(work / "inc" / f"{m}.records.jsonl") for m in months]

    hash_of, listed, founder, mixed = {}, {}, {}, set()
    rec_d = {}
    for r in records:
        for line in open(r):
            v = json.loads(line)
            a = v["accession"]
            if a in hash_of:
                sys.exit(f"{a} has a record in two months")
            hash_of[a] = v["profile_hash"]
            if "mixed" in v.get("flags", []):
                mixed.add(a)
            for lv in v["levels"]:
                t = lv["t"]
                founder[(a, t)] = lv["founder"]
                listed[(a, t)] = [w["accession"] for w in lv["within_t"]]
                for w in lv["within_t"]:
                    rec_d[(a, w["accession"])] = (w["d_filtered"], w["n"])
    accs = sorted(hash_of)
    acc_of = {h: a for a, h in hash_of.items()}
    if len(acc_of) != len(hash_of):
        sys.exit("two genomes share one profile hash; pairs by hash are ambiguous")

    in_set = [l.split("\t")[0] for l in Path(set_tsv).read_text().splitlines()[1:]]
    missing = sorted(set(in_set) - set(accs))
    if missing:
        sys.exit(f"{len(missing)} genomes of the set have no record, e.g. {missing[:3]}")
    if len(accs) != len(in_set):
        sys.exit(f"{len(accs)} records against {len(in_set)} genomes in the set")

    with ThreadPoolExecutor(4) as ex:
        answers = list(ex.map(lambda a: query(cast, table, records, a, qdir), accs))
    cand = {a: c for a, c, _ in answers}
    at = {a: {(t, b) for t, b, _ in c} for a, c in cand.items()}
    bad = [a for a, _, h in answers if h.get("#levels_not_answered", "-") != "-"]
    if bad:
        sys.exit(f"{len(bad)} queries did not answer every level, e.g. {bad[:3]}")
    no_rec = sum(int(h.get("#listed_without_record", 0)) for _, _, h in answers)
    if no_rec:
        sys.exit(f"{no_rec} listed genomes have no record")

    counts = {}  # (check, t) -> [pairs, missed]
    missed = []

    def check(name, t, a, b):
        c = counts.setdefault((name, t), [0, 0])
        c[0] += 1
        miss = [x for x, y in ((a, b), (b, a)) if (t, y) not in at[x]]
        if miss:
            c[1] += 1
            missed.append((name, t, a, b, ",".join(miss)))

    for (a, t), bs in sorted(listed.items()):
        for b in bs:
            check("listed", t, a, b)
    by_founder = {}
    for (a, t), f in founder.items():
        if f is not None:
            by_founder.setdefault((t, f), []).append(a)
    for (t, _f), members in sorted(by_founder.items()):
        members.sort()
        for i, a in enumerate(members):
            for b in members[i + 1:]:
                check("same_cluster", t, a, b)

    sites = dict(l.split("\t")[:2] for l in Path(sites_tsv).read_text().splitlines())
    failing_n = {t: 0 for t in LADDER}
    pairs = 0
    fails_rule_any_d = 0
    closest = {5: 2.0, 2: 2.0}   # smallest n / smaller profile among close pairs
    disagree = []                # record d or n against the dist file
    flagged_pairs = []
    with open(dist_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ia, ib, i_n, idf = (head.index(k) for k in ("a_hash", "b_hash", "n", "d_filtered"))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ia] == f[ib]:
                continue
            a, b = acc_of[f[ia]], acc_of[f[ib]]
            pairs += 1
            n, df = int(f[i_n]), int(f[idf])
            smaller = min(int(sites[f[ia]]), int(sites[f[ib]]))
            share = n / smaller
            passes = 10 * n >= 9 * smaller
            if not passes:
                fails_rule_any_d += 1
            for t in LADDER:
                if df <= t:
                    if passes:
                        check("dist_within_t", t, a, b)
                    else:
                        failing_n[t] += 1
            for t in (5, 2):
                if df <= t:
                    closest[t] = min(closest[t], share)
            if df <= 25 and (a in mixed or b in mixed):
                rel = sorted(r for tt, x, r in cand[a] if x == b and tt <= 25)
                flagged_pairs.append((a, b, df, n, ",".join(rel) or "-"))
            for x, y in ((a, b), (b, a)):
                if (x, y) in rec_d:
                    rd, rn = rec_d[(x, y)]
                    if (rd, rn) != (df, n):
                        disagree.append((x, y, rd, rn, df, n))
    expected = len(accs) * (len(accs) - 1) // 2
    if pairs != expected:
        sys.exit(f"{dist_tsv} holds {pairs} pairs, not {expected}")
    if disagree:
        sys.exit(f"{len(disagree)} records disagree with cast dist, e.g. {disagree[:2]}")
    for name in ("listed", "same_cluster", "dist_within_t"):
        if not any(counts.get((name, t), [0])[0] for t in LADDER):
            sys.exit(f"no {name} pair was checked; the inputs are not what they should be")

    with open(out / "counts.tsv", "w") as o:
        o.write(f"#genomes\t{len(accs)}\n#flagged_mixed\t{len(mixed)}\n#dist_pairs\t{pairs}\n")
        o.write(f"#pairs_failing_n_rule_at_any_d\t{fails_rule_any_d}\n")
        o.write(f"#record_d_equals_dist_d\t{len(rec_d)}\n")
        for t in (5, 2):
            o.write(f"#smallest_shared_fraction_within_t{t}\t{closest[t]:.4f}\n")
        rel = {}
        for c in cand.values():
            for _t, _b, r in c:
                rel[r] = rel.get(r, 0) + 1
        for r in sorted(rel):
            o.write(f"#query_rows_{r}\t{rel[r]}\n")
        o.write("check\tt\tpairs\tmissed\n")
        for name in ("listed", "same_cluster", "dist_within_t"):
            for t in LADDER:
                p, m = counts.get((name, t), [0, 0])
                o.write(f"{name}\t{t}\t{p}\t{m}\n")
        for t in LADDER:
            o.write(f"dist_within_t_fails_n_rule\t{t}\t{failing_n[t]}\tNA\n")
        for t in LADDER:
            o.write(f"query_rows\t{t}\t{sum(1 for c in cand.values() for x in c if x[0] == t)}\tNA\n")
    with open(out / "missed.tsv", "w") as o:
        o.write("check\tt\ta\tb\tnot_found_in_query_of\n")
        for m in missed:
            o.write("\t".join(map(str, m)) + "\n")
    with open(out / "flagged_pairs.tsv", "w") as o:
        o.write("a\tb\td_filtered\tn\trelations_up_to_t25\n")
        for r in sorted(flagged_pairs):
            o.write("\t".join(map(str, r)) + "\n")
    with open(out / "shared_sites.tsv", "w") as o:
        o.write("measure\tvalue\n")
        o.write(f"pairs\t{pairs}\n")
        o.write(f"pairs_failing_n_rule_at_any_d\t{fails_rule_any_d}\n")
        for t in (5, 2):
            o.write(f"smallest_shared_fraction_within_t{t}\t{closest[t]:.4f}\n")
    print((out / "counts.tsv").read_text(), end="")
    sys.exit(3 if missed else 0)


if __name__ == "__main__":
    main(*sys.argv[1:7])
