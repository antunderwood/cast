"""Federated query check: a lab that holds only part of the records (issue #100).

Usage: python3 -I partial.py CAST WORK_DIR SET_TSV DIST_TSV SITES_TSV OUT_DIR

WORK_DIR, SET_TSV, DIST_TSV and SITES_TSV are the inputs of check.py (the full
records of a replay, the set, `cast dist` over every pair, site counts).

A pair is listed in the record of exactly one of its two genomes: the later one
lists the earlier one (SPEC 7.4). A lab that holds the records of a part S of the
genomes runs `cast name query` for every genome of S, with the full founder table
(published, SPEC 7) and only the records of S. For every pair within t by
`cast dist` that passes the 90% shared-site rule, this script tells whether the
queries of the lab return the pair, split by which genome the lab holds:

  both     the lab holds both records
  later    the lab holds the later genome only (its record lists the earlier)
  earlier  the lab holds the earlier genome only (no record it holds lists the pair)

The partial sets are fixed (seed in the name): random50, random25 (genomes drawn
at random with random.Random(100)), and window_early, window_mid, window_late
(the first, middle and last third of the genomes by date).

Writes OUT_DIR/<set>/queries/<acc>.tsv, OUT_DIR/partial_counts.tsv (one row per
partial set, level and class), OUT_DIR/partial_headers.tsv (what the query output
of the lab says about missing records) and OUT_DIR/partial_lost.tsv (every lost
pair). Python standard library only.
"""

import importlib.util
import json
import random
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

LADDER = [250, 100, 50, 25, 10, 5, 2, 0]


def load_check(here):
    spec = importlib.util.spec_from_file_location("check", here / "check.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def partial_sets(accs_by_date):
    """accs_by_date: accessions sorted by (date, accession)."""
    n = len(accs_by_date)
    rng = random.Random(100)
    shuffled = sorted(accs_by_date)
    rng.shuffle(shuffled)
    return {
        "random50": set(shuffled[: n // 2]),
        "random25": set(shuffled[: n // 4]),
        "window_early": set(accs_by_date[: n // 3]),
        "window_mid": set(accs_by_date[n // 3 : 2 * n // 3]),
        "window_late": set(accs_by_date[2 * n // 3 :]),
    }


def main(cast, work, set_tsv, dist_tsv, sites_tsv, out_dir):
    here = Path(__file__).resolve().parent
    check = load_check(here)
    work, out = Path(work), Path(out_dir)
    months = (work / "snapshots/months.txt").read_text().split()
    table = str(work / "inc" / f"{months[-1]}.table.tsv")
    rec_files = [work / "inc" / f"{m}.records.jsonl" for m in months]

    hash_of, listed_in = {}, {}  # listed_in[(t, a, b)]: the record of a lists b
    lines = {}
    for r in rec_files:
        for line in open(r):
            v = json.loads(line)
            a = v["accession"]
            hash_of[a] = v["profile_hash"]
            lines.setdefault(r, []).append((a, line))
            for lv in v["levels"]:
                for w in lv["within_t"]:
                    listed_in[(lv["t"], a, w["accession"])] = True
    acc_of = {h: a for a, h in hash_of.items()}
    rows = [l.split("\t") for l in Path(set_tsv).read_text().splitlines()[1:]]
    date = {r[0]: r[2] for r in rows}
    if set(date) != set(hash_of):
        sys.exit("the set and the records name different genomes")
    by_date = sorted(hash_of, key=lambda a: (date[a], a))
    sets = partial_sets(by_date)

    # Truth: every pair within t by cast dist that passes the 90% rule.
    sites = dict(l.split("\t")[:2] for l in Path(sites_tsv).read_text().splitlines())
    truth = {t: [] for t in LADDER}  # (later, earlier)
    with open(dist_tsv) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ia, ib, i_n, idf = (head.index(k) for k in ("a_hash", "b_hash", "n", "d_filtered"))
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ia] == f[ib]:
                continue
            a, b = acc_of[f[ia]], acc_of[f[ib]]
            n, df = int(f[i_n]), int(f[idf])
            if 10 * n < 9 * min(int(sites[f[ia]]), int(sites[f[ib]])):
                continue
            for t in LADDER:
                if df <= t:
                    ab, ba = (t, a, b) in listed_in, (t, b, a) in listed_in
                    if ab == ba:
                        sys.exit(f"pair {a} {b} at t{t} is listed in {'both' if ab else 'no'} records")
                    truth[t].append((a, b) if ab else (b, a))

    out.mkdir(parents=True, exist_ok=True)
    counts, headers, lost = [], [], []
    for name, held in sets.items():
        sdir = out / name
        (sdir / "queries").mkdir(parents=True, exist_ok=True)
        recs = []
        for r in rec_files:
            p = sdir / "records" / r.name
            p.parent.mkdir(exist_ok=True)
            p.write_text("".join(l for a, l in lines[r] if a in held))
            recs.append(str(p))
        recs = [r for r in recs if Path(r).stat().st_size > 0]
        with ThreadPoolExecutor(4) as ex:
            answers = list(ex.map(lambda a: check.query(cast, table, recs, a, sdir / "queries"), sorted(held)))
        cand = {a: {(t, b): None for t, b, _ in c} for a, c, _ in answers}
        rel = {a: {(t, b): r for t, b, r in c} for a, c, _ in answers}
        if any(h.get("#levels_not_answered", "-") != "-" for _, _, h in answers):
            sys.exit(f"{name}: a query did not answer every level")
        unrec = sum(int(h.get("#listed_without_record", 0)) for _, _, h in answers)
        fwr = {h.get("#founders_without_record") for _, _, h in answers}
        headers.append((name, len(held), unrec, ",".join(sorted(fwr))))
        for t in LADDER:
            tally = {}
            for later, earlier in truth[t]:
                hl, he = later in held, earlier in held
                cls = "both" if hl and he else "later" if hl else "earlier" if he else "neither"
                c = tally.setdefault(cls, {"pairs": 0, "seen": 0, "seen_by": {}})
                c["pairs"] += 1
                seen_by = [x for x, y in ((later, earlier), (earlier, later)) if x in held and (t, y) in cand[x]]
                if seen_by:
                    c["seen"] += 1
                    r = rel[seen_by[0]][(t, earlier if seen_by[0] == later else later)]
                    c["seen_by"][r] = c["seen_by"].get(r, 0) + 1
                elif cls != "neither":
                    lost.append((name, t, later, earlier, cls))
            for cls in ("both", "later", "earlier", "neither"):
                c = tally.get(cls, {"pairs": 0, "seen": 0, "seen_by": {}})
                counts.append((name, t, cls, c["pairs"], c["seen"], c["pairs"] - c["seen"],
                               ";".join(f"{k}={v}" for k, v in sorted(c["seen_by"].items())) or "-"))
    with open(out / "partial_counts.tsv", "w") as o:
        o.write("set\tt\tclass\tpairs\tseen\tlost\tseen_by_relation\n")
        for r in counts:
            o.write("\t".join(map(str, r)) + "\n")
    with open(out / "partial_headers.tsv", "w") as o:
        o.write("set\tgenomes_held\tlisted_without_record_total\tfounders_without_record\n")
        for r in headers:
            o.write("\t".join(map(str, r)) + "\n")
    with open(out / "partial_lost.tsv", "w") as o:
        o.write("set\tt\tlater\tearlier\tclass\n")
        for r in lost:
            o.write("\t".join(map(str, r)) + "\n")
    print((out / "partial_counts.tsv").read_text(), end="")


if __name__ == "__main__":
    main(*sys.argv[1:7])
