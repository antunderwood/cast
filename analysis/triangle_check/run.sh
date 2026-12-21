#!/usr/bin/env bash
# Triangle check on one set of genomes (docs/decisions/0024).
#
# Usage: run.sh WORK_DIR SPECIES SET_TSV MASK_DIR
#   SET_TSV: accession, run, date (analysis/name_query_check/make_sets.py).
#   MASK_DIR: <accession>.masked.fa.gz and <accession>.mask.tsv (cast mask).
# Steps: profile each masked assembly, one snapshot of every genome in date
# order (the labels of a single build equal those of a yearly build, issue 55),
# `cast name build` with the mask reports, `cast name triangle` at t10, t5, t2.
# Profiles are about 75 MB each: 525 genomes need 37 GB. Run in the foreground
# of a session that stays active; the build has no checkpoint.
set -euo pipefail
export LC_ALL=C
W=$(mkdir -p "$1" && cd "$1" && pwd); SP=$2; SET=$(realpath "$3"); M=$(realpath "$4")
root="$(cd "$(dirname "$0")/../.." && pwd)"; C="$root/target/release/cast"
mkdir -p "$W/castp" "$W/masks"; cd "$W"; : > hashes.tsv; : > sites.tsv
tail -n +2 "$SET" | cut -f1 | while read -r a; do
  o=$("$C" profile "$M/$a.masked.fa.gz" -o "castp/$a.castp" </dev/null)
  h=$(echo "$o" | sed -n "s/^profile_hash\t//p"); s=$(echo "$o" | sed -n "s/^sites\t//p")
  printf '%s\t%s\n' "$a" "$h" >> hashes.tsv; printf '%s\t%s\n' "$h" "$s" >> sites.tsv
  ln -sf "$M/$a.mask.tsv" "masks/$a.mask.tsv"
done
cp "$SET" set.tsv
python3 -I - "$SP" <<'PY'
import sys
sp = sys.argv[1]
h = dict(l.split("\t")[:2] for l in open("hashes.tsv").read().splitlines())
rows = []
for l in open("set.tsv").read().splitlines()[1:]:
    a, _run, d = l.split("\t")[:3]
    if len(d) == 4:
        d = f"{d}-12-31"
    rows.append((d, a))
rows.sort()
with open("all.tsv", "w") as f:
    f.write(f"#cast_snapshot\t1\n#spec_version\tcast:1-dev.1\n#species\t{sp}\n#snapshot_id\tALL\n"
            "#cutoff_date\t2099-12-31\naccession\tfirst_public_date\tprofile_hash\tread_platform\n")
    for d, a in rows:
        f.write(f"{a}\t{d}\t{h[a]}\tunknown\n")
PY
"$C" name build --species "$SP" --profiles castp --threads 4 --max-profiles-in-memory 70 \
  --mask-reports masks --snapshots all.tsv -o all.table.tsv --records all.records.jsonl > build.out
"$C" name triangle --table all.table.tsv --records all.records.jsonl --profiles castp \
  --levels 10,5,2 --threads 4 -o tri.tsv --groups tri.groups.tsv > tri.out
python3 -I "$(dirname "$0")/summarise.py" tri.tsv
