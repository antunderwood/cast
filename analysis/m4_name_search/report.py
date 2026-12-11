"""Report of the issue 55 measurement (see README.md in this folder).

Usage: python3 -I report.py WORK_DIR

Reads, from WORK_DIR (the layout that run.sh writes):
  snapshots/years.txt               snapshot IDs, in order
  inc/<year>.table.tsv, inc/<year>.records.jsonl
                                    the year-by-year build (one run per snapshot)
  full/table.tsv, full/records.jsonl
                                    one run over all snapshots (if done)
  merged/view.tsv                   cast name merged on the records
  dist/summary.txt                  the cast dist check
  compare.txt                       year by year against one run
  time/*.time                       GNU time -v output of each step
The founder table and records are those of the year-by-year build when it is
complete, else those of the one run.

Writes WORK_DIR/report/: report.txt (all the numbers below), per_genome.tsv,
per_snapshot.tsv and per_level.tsv, and prints report.txt.

Leader-rule comparisons (SPEC 7.3 steps 2 to 4) are counted from the founder
table and the records. At level t, the candidates of genome g are the founders
at t (founds_at >= t) that come before g and lie in g's cluster at the next
coarser level (at 250, all earlier founders). The leader rule compares them in
order up to and including the one that g joins, or all of them where g founds.
The full search is every earlier genome. Since issue 64, `cast name build`
computes the full search to fill within_t; the leader-rule count is what a
leader-first search needs to give the label only.

Checks of this count against the distances in the records (each must be 0):
  - the founder joined is a candidate and is in within_t at t;
  - no candidate before it (or, where g founds, no candidate) is in within_t at t
    (within_t lists every earlier genome that passes the rule of 7.3 step 3);
  - every anchor is a genome that the count says was compared.

A boundary split at t is a pair (h, g), h before g, with g's record listing h in
within_t at t (filtered d <= t and the 90% rule of 7.3 step 3), and the two with
different founders at t. For each split, the report gives filtered d from g to
h's founder, where the records hold it (within_t at 250), as the margin over t
that a search of h's cluster from g would need. Pairs with filtered d <= t that
fail the 90% rule are not in the records, so they are not counted.
"""

import json
import statistics
import sys
from pathlib import Path

LADDER = [250, 100, 50, 25, 10, 5, 2, 0]


def read_table(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("accession\t"):
                continue
            f = line.rstrip("\n").split("\t")
            rows.append({"acc": f[0], "snapshot": f[2], "founds_at": int(f[4]),
                         "f": dict(zip(LADDER, f[5:13]))})
    return rows


def read_records(paths):
    recs = []
    size = 0
    for p in paths:
        size += Path(p).stat().st_size
        with open(p) as fh:
            for line in fh:
                r = json.loads(line)
                rec = {"acc": r["accession"], "snapshot": r["snapshot_id"],
                       "founder": {}, "within": {}, "anchors": [a["accession"] for a in r["anchors"]]}
                for lv in r["levels"]:
                    t = lv["t"]
                    rec["founder"][t] = lv["founder"]
                    rec["within"][t] = [(e["accession"], e["founder"], e["d_filtered"])
                                        for e in lv["within_t"]]
                recs.append(rec)
    return recs, size


def read_time(path):
    out = {"wall_s": None, "max_rss_kb": None, "exit": None}
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            v = line.rsplit(": ", 1)[1].split(":")
            s = 0.0
            for x in v:
                s = s * 60 + float(x)
            out["wall_s"] = s
        elif line.startswith("Maximum resident set size"):
            out["max_rss_kb"] = int(line.rsplit(": ", 1)[1])
        elif line.startswith("Exit status"):
            out["exit"] = int(line.rsplit(": ", 1)[1])
    return out


def q(values):
    """median, mean, min, max as text."""
    if not values:
        return "NA"
    return (f"median {statistics.median(values):g}, mean {statistics.fmean(values):.1f}, "
            f"min {min(values)}, max {max(values)}")


def main():
    work = Path(sys.argv[1])
    out_dir = work / "report"
    out_dir.mkdir(exist_ok=True)
    years = (work / "snapshots/years.txt").read_text().split()
    inc_done = all((work / f"inc/{y}.records.jsonl").exists() for y in years)
    if inc_done:
        source = "year-by-year build (inc/)"
        table = read_table(work / f"inc/{years[-1]}.table.tsv")
        recs, rec_bytes = read_records([work / f"inc/{y}.records.jsonl" for y in years])
    elif (work / "full/records.jsonl").exists():
        source = "one run over all snapshots (full/)"
        table = read_table(work / "full/table.tsv")
        recs, rec_bytes = read_records([work / "full/records.jsonl"])
    else:
        sys.exit("no complete build to report")

    order = {r["acc"]: i for i, r in enumerate(recs)}
    founds_at = {row["acc"]: row["founds_at"] for row in table}
    for row in table:
        if row["acc"] not in order:
            sys.exit(f"founder {row['acc']} has no record")
    # Founders at each level, in order.
    founders_at = {t: [row["acc"] for row in table if row["founds_at"] >= t] for t in LADDER}
    founder_of = {r["acc"]: r["founder"] for r in recs}

    lines = []
    w = lines.append
    w(f"Source of table and records: {source}")
    w(f"Genomes {len(recs)}; snapshots {len(years)}: {', '.join(years)}")
    w(f"Founder table rows {len(table)}; records {rec_bytes:,} bytes")
    w("")

    # Leader-rule comparisons.
    check_join = check_earlier = check_anchor = 0
    per_genome = []
    for i, r in enumerate(recs):
        g = r["acc"]
        compared = set()
        per_level = {}
        for k, t in enumerate(LADDER):
            parent = None if k == 0 else r["founder"][LADDER[k - 1]]
            cands = [f for f in founders_at[t] if order[f] < i
                     and (parent is None or founder_of[f][LADDER[k - 1]] == parent)]
            within = {e[0] for e in r["within"][t]}
            f = r["founder"][t]
            if f == g:
                used = cands
                if any(c in within for c in cands):
                    check_earlier += 1
            else:
                if f not in cands or f not in within:
                    check_join += 1
                    used = cands
                else:
                    used = cands[:cands.index(f) + 1]
                    if any(c in within for c in used[:-1]):
                        check_earlier += 1
            per_level[t] = len(used)
            compared.update(used)
        if any(a not in compared for a in r["anchors"]):
            check_anchor += 1
        per_genome.append({"acc": g, "snapshot": r["snapshot"], "earlier": i,
                           "levels": per_level, "distinct": len(compared),
                           "level_sum": sum(per_level.values()),
                           "founds_at": founds_at.get(g, "none")})

    w("1. Comparisons per genome (leader rule against the full search)")
    w(f"   checks (each must be 0): founder joined not a candidate or not within t {check_join}; "
      f"earlier candidate within t {check_earlier}; anchor not compared {check_anchor}")
    full = [p["earlier"] for p in per_genome]
    dist = [p["distinct"] for p in per_genome]
    w(f"   full search (earlier genomes): total {sum(full):,}; {q(full)}")
    w(f"   leader rule, distinct genomes compared: total {sum(dist):,}; {q(dist)}")
    w(f"   leader rule, sum over levels: total {sum(p['level_sum'] for p in per_genome):,}")
    if sum(full):
        w(f"   leader rule / full search, all genomes: {sum(dist) / sum(full):.4f}")
    last = per_genome[-50:]
    w(f"   last 50 genomes in order: full search {q([p['earlier'] for p in last])}; "
      f"leader rule {q([p['distinct'] for p in last])}")
    for t in LADDER:
        v = [p["levels"][t] for p in per_genome]
        w(f"   t{t}: {q(v)}")
    w("")

    # Founders per level.
    w("2. Founders per level (clusters)")
    for t in LADDER:
        w(f"   t{t}: {len(founders_at[t])}")
    w(f"   genomes that found at no level: {len(recs) - len(table)}")
    w("")

    # Boundary splits and the merged view.
    group = {}
    mv = work / "merged/view.tsv"
    if mv.exists():
        for line in mv.read_text().splitlines():
            if line.startswith("#") or line.startswith("t\t"):
                continue
            t, founder, _num, grp, _gnum = line.split("\t")
            group[(int(t), founder)] = grp
    within250 = {r["acc"]: {e[0]: e[2] for e in r["within"][250]} for r in recs}
    per_level = []
    w("3. Boundary splits (pairs within t, 90% rule passed, with different founders at t)")
    for t in LADDER:
        pairs = splits = rejoined = unknown = 0
        margins = []
        sizes = []
        for r in recs:
            lst = r["within"][t]
            sizes.append(len(lst))
            for h, fh, _df in lst:
                pairs += 1
                if fh == r["founder"][t]:
                    continue
                splits += 1
                if group and group.get((t, fh)) == group.get((t, r["founder"][t])):
                    rejoined += 1
                dgf = within250[r["acc"]].get(fh)
                if dgf is None:
                    unknown += 1
                else:
                    margins.append(dgf - t)
        per_level.append({"t": t, "founders": len(founders_at[t]), "pairs_within_t": pairs,
                          "splits": splits, "rejoined": rejoined if group else "NA",
                          "margin_max": max(margins) if margins else "NA",
                          "margin_unknown": unknown, "within_mean": statistics.fmean(sizes),
                          "within_median": statistics.median(sizes), "within_max": max(sizes),
                          "within_total": sum(sizes)})
        mtxt = (f"filtered d from the later genome to the other founder minus t: {q(margins)}; "
                f"not in the records (above 250 or 90% rule failed) {unknown}")
        w(f"   t{t}: pairs {pairs:,}, splits {splits:,} "
          f"({100 * splits / pairs if pairs else 0:.1f}%), merged view rejoins "
          f"{rejoined if group else 'NA (no merged view)'}; {mtxt}")
    w("")

    w("4. Size of the within_t lists (entries per record)")
    for p in per_level:
        w(f"   t{p['t']}: total {p['within_total']:,}; median {p['within_median']:g}, "
          f"mean {p['within_mean']:.1f}, max {p['within_max']}")
    w("")

    # Time and memory.
    w("5. Run time and peak memory per step (GNU time -v)")
    tdir = work / "time"
    times = {}
    for f in sorted(tdir.glob("*.time")) if tdir.exists() else []:
        times[f.stem] = read_time(f)
        x = times[f.stem]
        rss = f"{x['max_rss_kb'] / 1024:,.0f} MiB" if x["max_rss_kb"] else "NA"
        wall = f"{x['wall_s']:.0f} s" if x["wall_s"] is not None else "NA"
        w(f"   {f.stem}: wall {wall}, peak RSS {rss}, exit {x['exit']}")
    w("")

    # Growth per snapshot.
    w("6. Growth per yearly snapshot")
    snap_rows = []
    cum = 0
    seen = set()
    for y in years:
        new = [p for p in per_genome if p["snapshot"] == y]
        cum += len(new)
        seen.update(p["acc"] for p in new)
        row = {"snapshot": y, "new": len(new), "genomes": cum}
        for t in LADDER:
            row[f"founders_t{t}"] = sum(1 for f in founders_at[t] if f in seen)
        row["full_search_new"] = sum(p["earlier"] for p in new)
        row["leader_distinct_new"] = sum(p["distinct"] for p in new)
        row["leader_mean_new"] = (f"{statistics.fmean(p['distinct'] for p in new):.1f}"
                                  if new else "NA")
        row["full_mean_new"] = f"{statistics.fmean(p['earlier'] for p in new):.1f}" if new else "NA"
        newset = {p["acc"] for p in new}
        for t in (25, 10, 5):
            row[f"splits_t{t}_new"] = sum(
                1 for r in recs if r["acc"] in newset
                for h, fh, _ in r["within"][t] if fh != r["founder"][t])
        row["within_entries_new"] = sum(len(r["within"][t]) for r in recs
                                        if r["acc"] in newset for t in LADDER)
        x = times.get(f"inc_{y}", {})
        row["inc_wall_s"] = f"{x['wall_s']:.0f}" if x.get("wall_s") is not None else "NA"
        row["inc_max_rss_gib"] = (f"{x['max_rss_kb'] / 1024 / 1024:.2f}"
                                  if x.get("max_rss_kb") else "NA")
        snap_rows.append(row)
    cols = list(snap_rows[0].keys())
    w("   " + "\t".join(cols))
    for row in snap_rows:
        w("   " + "\t".join(str(row[c]) for c in cols))
    w("")

    w("7. Checks")
    for name in ("compare.txt", "dist/summary.txt"):
        p = work / name
        w(f"   {name}: " + (p.read_text().strip().replace("\n", "; ") if p.exists() else "not yet run"))

    # Files.
    with open(out_dir / "per_genome.tsv", "w") as fh:
        fh.write("accession\tsnapshot\tearlier_genomes\tleader_distinct\tleader_level_sum\tfounds_at\t"
                 + "\t".join(f"leader_t{t}" for t in LADDER) + "\n")
        for p in per_genome:
            fh.write(f"{p['acc']}\t{p['snapshot']}\t{p['earlier']}\t{p['distinct']}\t"
                     f"{p['level_sum']}\t{p['founds_at']}\t"
                     + "\t".join(str(p["levels"][t]) for t in LADDER) + "\n")
    with open(out_dir / "per_snapshot.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in snap_rows:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")
    with open(out_dir / "per_level.tsv", "w") as fh:
        keys = list(per_level[0].keys())
        fh.write("\t".join(keys) + "\n")
        for p in per_level:
            fh.write("\t".join(f"{p[k]:.2f}" if isinstance(p[k], float) else str(p[k])
                               for k in keys) + "\n")
    text = "\n".join(lines) + "\n"
    (out_dir / "report.txt").write_text(text)
    print(text, end="")
    if check_join or check_earlier or check_anchor:
        sys.exit("a check of the leader-rule count failed")


if __name__ == "__main__":
    main()
