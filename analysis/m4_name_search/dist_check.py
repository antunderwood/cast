"""Independent check: the d and n in the records equal `cast dist` output.

Usage:
  python3 -I dist_check.py sample RECORDS_JSONL N SEED OUT_TSV
  python3 -I dist_check.py compare PAIRS_TSV DIST_DIR OUT_TSV

sample: collects every pair of genomes for which the records give d and n
(the founder of each level, each genome of each within_t list and each
anchor), and checks that a pair has the same values each time it is given.
A pair is (earlier genome, later genome), as the build compared them. Then it
draws N pairs (all of them if there are fewer) with random.Random(SEED) from
the pairs sorted by accession, and writes OUT_TSV: a, b, d, n, d_filtered,
n_filtered. A self comparison (the founder of a level where the genome founds)
is not a pair and is not drawn.

compare: for each pair of PAIRS_TSV, reads DIST_DIR/<a>__<b>.tsv (the output
of `cast dist a.castp b.castp`) and compares d, n, d_filtered and n_filtered.
Writes OUT_TSV (the pair, the record values, the cast dist values, ok 0/1),
prints a summary line, and exits non-zero if any pair differs or is missing.
Python standard library only.
"""

import json
import random
import sys
from pathlib import Path

KEYS = ("d", "n", "d_filtered", "n_filtered")


def sample(records, n, seed, out):
    pairs = {}
    mentions = 0
    conflicts = 0
    with open(records) as fh:
        for line in fh:
            r = json.loads(line)
            me = r["accession"]
            entries = []
            for lv in r["levels"]:
                entries.append({"accession": lv["founder"], **{k: lv[k] for k in KEYS}})
                entries.extend(lv["within_t"])
            entries.extend(r["anchors"])
            for e in entries:
                other = e["accession"]
                if other == me:
                    continue
                vals = tuple(e[k] for k in KEYS)
                key = (other, me)
                mentions += 1
                if key in pairs and pairs[key] != vals:
                    conflicts += 1
                pairs.setdefault(key, vals)
    if conflicts:
        sys.exit(f"{conflicts} mentions give other values for a pair seen before")
    keys = sorted(pairs)
    chosen = sorted(random.Random(seed).sample(keys, min(n, len(keys))))
    with open(out, "w") as fh:
        fh.write("a\tb\t" + "\t".join(KEYS) + "\n")
        for a, b in chosen:
            fh.write(f"{a}\t{b}\t" + "\t".join(map(str, pairs[(a, b)])) + "\n")
    print(f"pairs with d in the records {len(keys)} ({mentions} mentions, all consistent); "
          f"drawn {len(chosen)} with seed {seed}")


def compare(pairs_tsv, dist_dir, out):
    rows = [l.split("\t") for l in open(pairs_tsv).read().splitlines()[1:]]
    bad = 0
    with open(out, "w") as fh:
        fh.write("a\tb\trec_d\trec_n\trec_d_filtered\trec_n_filtered\t"
                 "dist_d\tdist_n\tdist_d_filtered\tdist_n_filtered\tok\n")
        for a, b, *want in rows:
            path = Path(dist_dir) / f"{a}__{b}.tsv"
            got = ["NA"] * 4
            if path.exists():
                lines = path.read_text().splitlines()
                if len(lines) == 2:
                    head = lines[0].split("\t")
                    vals = dict(zip(head, lines[1].split("\t")))
                    got = [vals.get(k, "NA") for k in KEYS]
            ok = int(got == want)
            bad += 1 - ok
            fh.write(f"{a}\t{b}\t" + "\t".join(want + got) + f"\t{ok}\n")
    print(f"cast dist check: {len(rows) - bad} of {len(rows)} pairs agree on d, n, "
          f"d_filtered and n_filtered")
    if bad:
        sys.exit(1)


def main():
    if sys.argv[1] == "sample":
        sample(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    elif sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit("usage: dist_check.py sample|compare ...")


if __name__ == "__main__":
    main()
