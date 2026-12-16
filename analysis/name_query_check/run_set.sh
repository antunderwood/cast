#!/usr/bin/env bash
# Rebuild the records of one set from its masked genomes and run the query
# check (issue #93).
#
# Usage: run_set.sh SET_TSV MASK_DIR WORK_DIR
#   SET_TSV: asm_acc, run, date (make_sets.py). MASK_DIR: <acc>.masked.fa.gz
#   and <acc>.mask.tsv of mask_all.sh.
# Steps (each skipped when its output exists):
#   1. `cast profile` of each masked assembly (WORK/castp; hashes.tsv, sites.tsv);
#   2. monthly snapshots (../phe_replay/snapshots.py, spec cast:1-dev.1, SAL);
#   3. monthly builds and merged views (../phe_replay/run.sh) with the mask
#      reports (--mask-reports: mixture flag of record 0017, SAL 75 per Mb);
#   4. `cast dist` over every pair (dist_blocks.py; DIST_BLOCK, DIST_WORKERS);
#   5. check.py: query every genome at all 8 levels (WORK/check), and
#      genomes_table.py: one row per genome (WORK/genomes.tsv).
# The profiles (75 MB each) are deleted at the end. A rerun remakes them: step 1
# runs again whenever WORK/castp does not hold one profile per genome.
# Set RESUME=1 to keep the query answers of an earlier run of the same records;
# by default WORK/check is made again.
set -euo pipefail
export LC_ALL=C
set_tsv=$(realpath "$1") masks=$(realpath "$2"); mkdir -p "$3"; work=$(realpath "$3")
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
cast="$root/target/release/cast"
mkdir -p "$work/castp" "$work/masks"
want=$(( $(wc -l < "$set_tsv") - 1 ))
have=$(ls "$work/castp" 2>/dev/null | grep -c '\.castp$' || true)
if [[ ! -s $work/sites.tsv || $have -lt $want ]]; then
    : > "$work/hashes.tsv.tmp"; : > "$work/sites.tsv.tmp"
    tail -n +2 "$set_tsv" | cut -f1 | while read -r a; do
        o=$("$cast" profile "$masks/$a.masked.fa.gz" -o "$work/castp/$a.castp" < /dev/null)
        h=$(echo "$o" | sed -n "s/^profile_hash\t//p"); s=$(echo "$o" | sed -n "s/^sites\t//p")
        [[ -n $h && -n $s ]] || { echo "cast profile gave no hash for $a" >&2; exit 1; }
        printf '%s\t%s\n' "$a" "$h" >> "$work/hashes.tsv.tmp"
        printf '%s\t%s\n' "$h" "$s" >> "$work/sites.tsv.tmp"
        ln -sf "$masks/$a.mask.tsv" "$work/masks/$a.mask.tsv"
    done
    mv "$work/hashes.tsv.tmp" "$work/hashes.tsv"; mv "$work/sites.tsv.tmp" "$work/sites.tsv"
fi
if [[ ! -s $work/snapshots/months.txt ]]; then
    cp "$set_tsv" "$work/set.tsv"
    python3 -I "$root/analysis/phe_replay/snapshots.py" "$work/set.tsv" "$work/hashes.tsv" cast:1-dev.1 SAL "$work/snapshots"
fi
MASK_REPORTS="$work/masks" "$root/analysis/phe_replay/run.sh" "$work"
[[ -s $work/dist.tsv ]] || python3 -I "$here/dist_blocks.py" "$cast" "$work/castp" "$work/dist.tsv" \
    "${DIST_BLOCK:-20}" "${DIST_WORKERS:-2}"
[[ ${RESUME:-0} == 1 ]] || rm -rf "$work/check"
python3 -I "$here/check.py" "$cast" "$work" "$set_tsv" "$work/dist.tsv" "$work/sites.tsv" "$work/check" && ok=0 || ok=$?
python3 -I "$here/genomes_table.py" "$work" "$masks" "$work/genomes.tsv"
rm -rf "$work/castp"
exit $ok
