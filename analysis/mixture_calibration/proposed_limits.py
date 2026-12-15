#!/usr/bin/env python3
"""Per-species mixture limits (issue 84) against real and mixed genomes.

Usage: python3 -I proposed_limits.py results/genomes.tsv mix/results/limits.tsv OUT.tsv

The limits were chosen on 2026-12-15 for record 0017 (TB, K. pneumoniae and
pneumococcus provisional).
A real genome counts only when it has tested positions on >= 50% of its bases
(see README, "Low read support").
"""
import csv
import sys

CANDIDATE = {"senterica": 75, "mtb": 100, "kpneumoniae": 100, "spneumoniae": 300}
MIN_TESTED_FRACTION = 0.5


def main(genomes, mixtures, out):
    rows = list(csv.DictReader(open(genomes), delimiter="\t"))
    mix = list(csv.DictReader(open(mixtures), delimiter="\t"))
    with open(out, "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["species", "limit_per_mb", "real_n", "real_low_support",
                    "real_tested_n", "real_over_limit", "real_over_limit_acc",
                    "far_mixes_p_ge_0.20_counted", "far_mixes_p_ge_0.30_counted",
                    "far_mix_min_per_mb_d_minor_le_10", "close_mixes_counted"])
        for sp, lim in CANDIDATE.items():
            r = [x for x in rows if x["species"] == sp]
            ok = [x for x in r
                  if int(x["positions_tested"]) >= MIN_TESTED_FRACTION * int(x["bases"])]
            over = sorted(x["asm_acc"] for x in ok if float(x["mixed_per_mb"]) > lim)
            m = [x for x in mix if x["species"] == sp]
            far = [x for x in m if x["kind"] == "far"]
            close = [x for x in m if x["kind"] == "close"]

            def counted(xs):
                return f"{sum(float(x['mixed_per_mb']) > lim for x in xs)}/{len(xs)}"

            danger = [float(x["mixed_per_mb"]) for x in far if int(x["d_mix_B"]) <= 10]
            w.writerow([sp, lim, len(r), len(r) - len(ok), len(ok), len(over),
                        ",".join(over) or "-",
                        counted([x for x in far if float(x["p"]) >= 0.2]),
                        counted([x for x in far if float(x["p"]) >= 0.3]),
                        f"{min(danger):.1f}" if danger else "NA",
                        counted(close)])


if __name__ == "__main__":
    main(*sys.argv[1:4])
