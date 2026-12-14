"""Score returning outbreaks in the UK replay.

Usage: python3 -I uk_returns.py WORK_DIR NCBI_DIST_TSV OUT_DIR

WORK_DIR holds uk.tsv (uk_select.py), the monthly records (inc/) and merged
views (merged/) of run.sh. For each recurring NCBI SNP cluster, each case after
the gap (a "return case") is compared with the cases before the gap, at each
CAST level t:
  truth_within_t  the nearest earlier case is within t by the NCBI SNP distance
                  (cluster VCF; uk_ncbi_dist.py) - "a true return at t";
  cast_within_t   ... and within t by CAST filtered d (from the records);
  same_label      the return case has the CAST label of an earlier case at t;
  merged_only     not the same label, but the merged view of the return month
                  puts it in the group of an earlier case (a bridge links it);
  no_link         neither.
Writes OUT_DIR/returns_per_case.tsv and OUT_DIR/returns_summary.tsv (per t,
over true returns at t). Python standard library only.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

LEVELS = [250, 100, 50, 25, 10, 5, 2, 0]


def main(work, ncbi, out):
    work, out = Path(work), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    rows = [l.split("\t") for l in open(work / "uk.tsv").read().splitlines()[1:]]
    role = {r[0]: (r[4], r[5]) for r in rows}
    nd = {}
    for l in open(ncbi).read().splitlines()[1:]:
        _p, a, b, d = l.split("\t")
        nd[frozenset((a, b))] = int(d)
    founder, month_of, cd = {}, {}, {}
    months = open(work / "snapshots/months.txt").read().split()
    groups = {}
    for m in months:
        for line in open(work / f"inc/{m}.records.jsonl"):
            r = json.loads(line)
            a = r["accession"]
            month_of[a] = m
            for lv in r["levels"]:
                founder[(lv["t"], a)] = lv["founder"]
                for w in lv["within_t"]:
                    cd[frozenset((a, w["accession"]))] = w["d_filtered"]
        view = {}
        for line in open(work / f"merged/{m}.view.tsv"):
            if line.startswith("#") or line.startswith("t\t"):
                continue
            t, f, _n, g, _gn = line.rstrip("\n").split("\t")
            view[(int(t), f)] = g
        groups[m] = view
    by = defaultdict(lambda: {"before": [], "after": []})
    for a, (p, ro) in role.items():
        if ro in ("before", "after") and a in month_of:
            by[p][ro].append(a)
    case_rows = []
    summ = defaultdict(lambda: defaultdict(int))
    for p in sorted(by):
        before, after = by[p]["before"], by[p]["after"]
        for a in sorted(after):
            m = month_of[a]
            view = groups[m]
            ds = [nd.get(frozenset((a, b))) for b in before]
            ds = [x for x in ds if x is not None]
            nmin = min(ds) if ds else None
            cs = [cd.get(frozenset((a, b))) for b in before]
            cs = [x for x in cs if x is not None]
            cmin = min(cs) if cs else None
            for t in LEVELS:
                same = any(founder[(t, a)] == founder[(t, b)] for b in before)
                merged = any(view.get((t, founder[(t, a)])) == view.get((t, founder[(t, b)])) for b in before)
                cls = "same_label" if same else ("merged_only" if merged else "no_link")
                truth = nmin is not None and nmin <= t
                cw = cmin is not None and cmin <= t
                case_rows.append((p, a, m, t, "" if nmin is None else nmin, "" if cmin is None else cmin,
                                  truth, cw, cls))
                if truth:
                    s = summ[t]
                    s["true_returns"] += 1
                    s["cast_within_t"] += cw
                    s[cls] += 1
    with open(out / "returns_per_case.tsv", "w") as fh:
        fh.write("pds\treturn_case\tmonth\tt\tncbi_min_d\tcast_min_d\ttruth_within_t\tcast_within_t\tlink\n")
        for r in case_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    with open(out / "returns_summary.tsv", "w") as fh:
        fh.write("t\ttrue_returns\tcast_within_t\tsame_label\tmerged_only\tno_link\n")
        for t in LEVELS:
            s = summ[t]
            fh.write(f"{t}\t{s['true_returns']}\t{s['cast_within_t']}\t{s['same_label']}\t{s['merged_only']}\t{s['no_link']}\n")
    print(f"clusters {len(by)}, return cases {sum(len(v['after']) for v in by.values())}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
