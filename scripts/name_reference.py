"""Second implementation of the leader rule of SPEC 7.3 (issue 62).

    python3 scripts/name_reference.py --species TST --dist DIST.tsv --sites SITES.tsv \
        --table OUT_TABLE.tsv --labels OUT_LABELS.tsv [--report OUT_REPORT.tsv] \
        SNAPSHOT.tsv [SNAPSHOT.tsv ...]

Written from docs/SPEC.md section 7, records 0004, 0005 and 0013, spec issue 57
and the project lead's decisions of 2026-12-09, by an author other than the one of
src/name.rs, without reading that file or its tests and expected outputs.

Inputs:

- SNAPSHOT.tsv: snapshot lists in the record 0013 layout, in their published order.
  The order on the command line is the snapshot index.
- DIST.tsv: `cast dist` output (default filter, w = 1000, alpha = 0.001) over the
  profiles of every genome of the snapshots. Genomes are identified by profile
  hash; the snapshot lists map accession to hash. Two genomes with the same hash
  have byte-identical profiles; if `cast dist` holds no row for that hash with
  itself, the pair takes d = 0, n = sites (the profile compared with itself).
- SITES.tsv: header `profile_hash<TAB>sites`, one row per profile: the `sites`
  line that `cast profile` prints.

Rule, as SPEC 7.3 states it:

- Order key: (snapshot index, INSDC first-public date, accession bytes). The
  profile hash is not in the key (record 0013).
- For each genome in that order and each level t of 250, 100, 50, 25, 10, 5, 2, 0:
  the candidates are the founders at t whose founder at the next coarser level
  is the genome's founder there (at 250: all founders at 250). The first
  candidate, in order-key order, with filtered d <= t and unfiltered n at least
  90% of the smaller site count (whole numbers: 10 n >= 9 min) is the genome's
  founder at t. If none passes, the genome founds at t and at every finer level.
- Label (SPEC 7.5): `<CODE><major>-L<n50>:<n25>.<n10>.<n5>.<n2>.<n0>`, where each
  n is the number of the genome's founder at that level among all founders at
  that level in the species, in order-key order, from 1.

Outputs:

- OUT_TABLE.tsv: the founder table in the record 0013 layout, byte for byte.
- OUT_LABELS.tsv: one row per genome in order-key order: accession, profile
  hash, founder accession at each level (f250 to f0), label.
- OUT_REPORT.tsv (optional, a report and not a gate, spec issue 57 "Matching
  rules and metrics"): per level, for the leader rule, for single linkage
  (poc/cast.py `priority_names` on the same filtered d, priority = order key)
  and for single linkage whose links also need the 90% n rule (this file's own
  `components`): clusters, pairs with filtered d <= t, boundary splits (pairs
  with filtered d <= t in different clusters at t), the same two counts among
  the pairs that also pass the 90% n rule, and the largest filtered d between
  two genomes of one cluster.

Not implemented: `--previous` (growing a founder table), `assign` and `exclude`.

Python standard library only; `--report` also imports poc/cast.py (numpy).
"""

import argparse
import itertools
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LADDER = [250, 100, 50, 25, 10, 5, 2, 0]
LABEL_LEVELS = [50, 25, 10, 5, 2, 0]
SNAPSHOT_HEADERS = ["#cast_snapshot", "#spec_version", "#species", "#snapshot_id",
                    "#cutoff_date"]
SNAPSHOT_COLUMNS = ["accession", "first_public_date", "profile_hash", "read_platform"]
DIST_COLUMNS = ["spec_version", "a_hash", "b_hash", "d", "n", "d_per_mb_shared",
                "d_filtered", "n_filtered", "masked_sites", "masked_differences", "w",
                "alpha"]
TABLE_COLUMNS = (["accession", "profile_hash", "snapshot_id", "first_public_date",
                  "founds_at"] + [f"f{t}" for t in LADDER] + ["label"])
LABEL_COLUMNS = ["accession", "profile_hash"] + [f"f{t}" for t in LADDER] + ["label"]
DATE = re.compile(r"^\d{4}-\d{2}-\d{2}$")
HASH = re.compile(r"^[0-9a-f]{64}$")


def check(ok, what):
    """Fail on a bad input even under `python -O` (which strips assert)."""
    if not ok:
        raise SystemExit(f"name_reference.py: {what}")


def read_lines(path):
    data = Path(path).read_bytes().decode("utf-8")
    check(data.endswith("\n"), f"{path}: last line has no \\n")
    return data[:-1].split("\n")


def read_snapshot(path, index):
    lines = read_lines(path)
    check(len(lines) >= 6, f"{path}: too short")
    head = {}
    for want, line in zip(SNAPSHOT_HEADERS, lines[:5]):
        key, _, value = line.partition("\t")
        check(key == want and value and "\t" not in value,
              f"{path}: header line {want} expected, got {line!r}")
        head[key] = value
    check(head["#cast_snapshot"] == "1", f"{path}: layout {head['#cast_snapshot']}")
    check(DATE.match(head["#cutoff_date"]), f"{path}: cut-off date")
    check(lines[5].split("\t") == SNAPSHOT_COLUMNS, f"{path}: column line")
    rows = []
    for line in lines[6:]:
        f = line.split("\t")
        check(len(f) == 4, f"{path}: row {line!r}")
        acc, date, h, platform = f
        check(acc and "/" not in acc and "\\" not in acc and not acc.startswith("."),
              f"{path}: accession {acc!r}")
        check(DATE.match(date), f"{path}: date {date!r}")
        check(date <= head["#cutoff_date"], f"{path}: {acc} first-public date {date} "
              f"after cut-off {head['#cutoff_date']}")
        check(HASH.match(h), f"{path}: profile hash {h!r}")
        rows.append({"accession": acc, "date": date, "hash": h, "platform": platform,
                     "snapshot": head["#snapshot_id"], "index": index})
    return head, rows


def read_dist(path, spec_version):
    lines = read_lines(path)
    check(lines[0].split("\t") == DIST_COLUMNS, f"{path}: not `cast dist` output")
    dist = {}
    for line in lines[1:]:
        cols = line.split("\t")
        check(len(cols) == len(DIST_COLUMNS), f"{path}: row {line!r} has {len(cols)} columns")
        f = dict(zip(DIST_COLUMNS, cols))
        for k in ("d", "n", "d_filtered"):
            check(f[k].isdigit(), f"{path}: {k} {f[k]!r} is not a whole number")
        check(HASH.match(f["a_hash"]) and HASH.match(f["b_hash"]), f"{path}: hash in {line!r}")
        check(f["spec_version"] == spec_version,
              f"{path}: spec version {f['spec_version']}, snapshots {spec_version}")
        check(f["w"] == "1000" and f["alpha"] == "0.001",
              f"{path}: filter w={f['w']} alpha={f['alpha']}, SPEC 1 needs 1000 and 0.001")
        key = tuple(sorted((f["a_hash"], f["b_hash"])))
        value = (int(f["d_filtered"]), int(f["n"]))
        check(dist.get(key, value) == value, f"{path}: pair {key} twice, different values")
        dist[key] = value
    return dist


def read_sites(path):
    lines = read_lines(path)
    check(lines[0] == "profile_hash\tsites", f"{path}: header")
    sites = {}
    for line in lines[1:]:
        f = line.split("\t")
        check(len(f) == 2 and HASH.match(f[0]) and f[1].isdigit(), f"{path}: row {line!r}")
        h, s = f[0], int(f[1])
        check(sites.get(h, s) == s, f"{path}: {h} twice, different counts")
        sites[h] = s
    return sites


def spec_major(version):
    m = re.match(r"^cast:(\d+)", version)
    check(m, f"spec version {version!r}")
    return m.group(1)


def leader_rule(genomes, dist, sites):
    """Founder accession at each level for every genome, in place (key 'f')."""
    founders = {t: [] for t in LADDER}  # founders at each level, in order-key order

    def passes(g, f, t):
        a, b = g["hash"], f["hash"]
        if a == b and (a, b) not in dist:
            d, n = 0, sites[a]
        else:
            key = tuple(sorted((a, b)))
            check(key in dist, f"no `cast dist` row for {g['accession']} and {f['accession']}")
            d, n = dist[key]
        return d <= t and 10 * n >= 9 * min(sites[a], sites[b])

    for g in genomes:
        g["f"] = {}
        founding = False
        parent = None
        for t in LADDER:
            if not founding:
                chosen = None
                for f in founders[t]:
                    if parent is not None and f["f"][parent] != g["f"][parent]:
                        continue
                    if passes(g, f, t):
                        chosen = f
                        break
                if chosen is None:
                    founding = True
                    g["founds_at"] = t
            if founding:
                g["f"][t] = g["accession"]
                founders[t].append(g)
            else:
                g["f"][t] = chosen["accession"]
            parent = t
    return founders


def labels(genomes, founders, code):
    number = {t: {f["accession"]: i + 1 for i, f in enumerate(founders[t])}
              for t in LABEL_LEVELS}
    for g in genomes:
        n = [number[t][g["f"][t]] for t in LABEL_LEVELS]
        g["label"] = f"{code}-L{n[0]}:" + ".".join(str(x) for x in n[1:])


def write(path, text):
    Path(path).write_bytes(text.encode("utf-8"))


REPORT_COLUMNS = ["t", "rule", "clusters", "pairs_within_t", "boundary_splits",
                  "pairs_within_t_n_rule", "boundary_splits_n_rule", "max_d_in_cluster"]


def components(accs, linked):
    """Connected components of the graph with an edge where linked(a, b): a dict
    from accession to the first accession (in `accs` order) of its component."""
    parent = {a: a for a in accs}

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in itertools.combinations(accs, 2):
        if linked(a, b):
            ra, rb = root(a), root(b)
            if ra != rb:
                # Keep the root that comes first in accs order.
                if accs.index(ra) < accs.index(rb):
                    parent[rb] = ra
                else:
                    parent[ra] = rb
    return {a: root(a) for a in accs}


def report(genomes, dist, sites, key):
    """Boundary splits and chaining: the leader rule, single linkage, and single
    linkage whose links also need the 90% n rule of SPEC 7.3."""
    sys.path.insert(0, str(ROOT / "poc"))
    from cast import priority_names  # noqa: E402  (numpy)

    by_acc = {g["accession"]: g for g in genomes}
    accs = [g["accession"] for g in genomes]

    def dn(a, b):
        ha, hb = by_acc[a]["hash"], by_acc[b]["hash"]
        if ha == hb and (ha, hb) not in dist:
            return 0, sites[ha]
        return dist[tuple(sorted((ha, hb)))]

    def n_rule(a, b):
        n = dn(a, b)[1]
        return 10 * n >= 9 * min(sites[by_acc[a]["hash"]], sites[by_acc[b]["hash"]])

    single = priority_names(accs, lambda a, b: dn(a, b)[0], LADDER, lambda a: key[a])
    rows = []
    for i, t in enumerate(LADDER):
        single_n = components(accs, lambda a, b: dn(a, b)[0] <= t and n_rule(a, b))
        for rule, cluster in (("leader", lambda a: by_acc[a]["f"][t]),
                              ("single_linkage", lambda a: single[a][i]),
                              ("single_linkage_n_rule", lambda a: single_n[a])):
            within = split = within_n = split_n = 0
            widest = 0
            for a, b in itertools.combinations(accs, 2):
                dab = dn(a, b)[0]
                same = cluster(a) == cluster(b)
                if dab <= t:
                    within += 1
                    split += not same
                    if n_rule(a, b):
                        within_n += 1
                        split_n += not same
                if same:
                    widest = max(widest, dab)
            clusters = len({cluster(a) for a in accs})
            rows.append([t, rule, clusters, within, split, within_n, split_n, widest])
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--species", required=True)
    ap.add_argument("--dist", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--table", required=True)
    ap.add_argument("--labels", required=True)
    ap.add_argument("--report")
    ap.add_argument("snapshots", nargs="+")
    args = ap.parse_args()

    genomes, ids, version = [], [], None
    for i, path in enumerate(args.snapshots):
        head, rows = read_snapshot(path, i)
        version = version or head["#spec_version"]
        check(head["#spec_version"] == version,
              f"{path}: spec version {head['#spec_version']}, first snapshot {version}")
        check(head["#species"] == args.species,
              f"{path}: species {head['#species']}, run {args.species}")
        check(head["#snapshot_id"] not in ids, f"{path}: snapshot {head['#snapshot_id']} twice")
        ids.append(head["#snapshot_id"])
        genomes += rows
    accs = [g["accession"] for g in genomes]
    check(len(set(accs)) == len(accs), "an accession is listed twice")
    genomes.sort(key=lambda g: (g["index"], g["date"], g["accession"].encode()))

    dist = read_dist(args.dist, version)
    sites = read_sites(args.sites)
    for g in genomes:
        check(g["hash"] in sites, f"{args.sites}: no site count for {g['accession']}")

    founders = leader_rule(genomes, dist, sites)
    labels(genomes, founders, f"{args.species}{spec_major(version)}")

    out = ["#cast_founder_table\t1", f"#spec_version\t{version}", f"#species\t{args.species}",
           "#ladder\t" + ",".join(map(str, LADDER)), "#snapshots\t" + ",".join(ids),
           "\t".join(TABLE_COLUMNS)]
    for g in genomes:
        if "founds_at" in g:
            out.append("\t".join([g["accession"], g["hash"], g["snapshot"], g["date"],
                                  str(g["founds_at"])] + [g["f"][t] for t in LADDER]
                                 + [g["label"]]))
    write(args.table, "\n".join(out) + "\n")

    out = ["\t".join(LABEL_COLUMNS)]
    for g in genomes:
        out.append("\t".join([g["accession"], g["hash"]] + [g["f"][t] for t in LADDER]
                             + [g["label"]]))
    write(args.labels, "\n".join(out) + "\n")

    if args.report:
        key = {g["accession"]: (g["index"], g["date"], g["accession"].encode())
               for g in genomes}
        out = ["\t".join(REPORT_COLUMNS)]
        out += ["\t".join(map(str, r)) for r in report(genomes, dist, sites, key)]
        write(args.report, "\n".join(out) + "\n")


if __name__ == "__main__":
    main()
