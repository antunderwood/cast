"""Join the per-genome outputs of run_one.sh into one table and summaries.

Usage: python3 -I summarise.py QUEUE_TSV OUT_DIR RESULTS_DIR

Writes RESULTS_DIR/genomes.tsv (one row per finished genome: set, species,
read pairs, cast mask report columns, mixcheck counts, parity columns),
RESULTS_DIR/parity.tsv (PHE 146 rule 6 counts), RESULTS_DIR/species.tsv
(mixed positions per Mb by species: n, quantiles, counts above some limits)
and prints the same summaries. Python standard library only.
"""
import statistics
import sys
from pathlib import Path


def kv(path):
    d = {}
    for line in open(path):
        k, _, v = line.rstrip("\n").partition("\t")
        d[k] = v
    return d


def report(path):
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#")]
    return dict(zip(rows[0], rows[1]))


def quantile(xs, q):
    xs = sorted(xs)
    if not xs:
        return float("nan")
    i = (len(xs) - 1) * q
    lo, hi = int(i), min(int(i) + 1, len(xs) - 1)
    return xs[lo] + (xs[hi] - xs[lo]) * (i - lo)


def main(queue, out, res):
    out, res = Path(out), Path(res)
    res.mkdir(parents=True, exist_ok=True)
    q = [l.rstrip("\n").split("\t") for l in open(queue)][1:]
    cols = ["asm_acc", "set", "species", "run", "read_pairs", "kept_every", "bases",
            "masked_bases", "positions_tested", "median_tested_depth", "mixed_positions",
            "mixed_per_mb", "mixcheck_mixed", "mixcheck_tested", "cast_mask_equals_mask_py",
            "cast_mask_equals_stored", "profile_hash_equal"]
    rows, missing = [], []
    for a, s, sp, run in q:
        r = out / f"{a}.result.tsv"
        if not r.exists():
            missing.append(a)
            continue
        k = kv(r)
        m = report(out / f"{a}.mask.tsv")
        row = {"asm_acc": a, "set": s, "species": sp, "run": run, **k, **m}
        if s == "phe146":
            row["profile_hash_equal"] = (
                "yes" if k["profile_hash_cast_mask"] == k["profile_hash_stored"] else "no")
        rows.append(row)
    with open(res / "genomes.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "NA")) for c in cols) + "\n")

    p = [r for r in rows if r["set"] == "phe146"]
    lines = ["check\tyes\tno",
             *(f"{c}\t{sum(r[c] == 'yes' for r in p)}\t{sum(r[c] != 'yes' for r in p)}"
               for c in ("cast_mask_equals_stored", "cast_mask_equals_mask_py", "profile_hash_equal")),
             f"mixed_equals_mixcheck_all_sets\t"
             f"{sum(r['mixed_positions'] == r['mixcheck_mixed'] and r['positions_tested'] == r['mixcheck_tested'] for r in rows)}\t"
             f"{sum(not (r['mixed_positions'] == r['mixcheck_mixed'] and r['positions_tested'] == r['mixcheck_tested']) for r in rows)}",
             f"cast_mask_equals_mask_py_all_sets\t{sum(r['cast_mask_equals_mask_py'] == 'yes' for r in rows)}\t"
             f"{sum(r['cast_mask_equals_mask_py'] != 'yes' for r in rows)}"]
    (res / "parity.tsv").write_text("\n".join(lines) + "\n")

    limits = (25, 50, 75, 100)
    sp_lines = ["species\tset\tn\tmin\tq50\tq90\tq95\tq99\tmax\tmedian_depth\t"
                + "\t".join(f"over_{x}" for x in limits)]
    groups = {}
    for r in rows:
        groups.setdefault((r["species"], "phe+uk" if r["set"] != "conc" else "conc"), []).append(r)
    for (sp, s), rs in sorted(groups.items()):
        x = [float(r["mixed_per_mb"]) for r in rs]
        dep = statistics.median(float(r["median_tested_depth"]) for r in rs)
        sp_lines.append("\t".join([sp, s, str(len(x)), *(f"{v:.1f}" for v in (
            min(x), quantile(x, .5), quantile(x, .9), quantile(x, .95), quantile(x, .99), max(x))),
            f"{dep:.0f}", *(str(sum(v > L for v in x)) for L in limits)]))
    (res / "species.tsv").write_text("\n".join(sp_lines) + "\n")
    print(f"finished {len(rows)}, not yet {len(missing)}")
    print("\n".join(lines))
    print("\n".join(sp_lines))


if __name__ == "__main__":
    main(*sys.argv[1:])
