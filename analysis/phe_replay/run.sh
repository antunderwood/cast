#!/usr/bin/env bash
# PHE S. Enteritidis replay, month by month (see README.md in this folder).
#
# Usage: analysis/phe_replay/run.sh WORK_DIR
#   WORK_DIR holds phe.tsv (phe_table.py), castp/<asm_acc>.castp and
#   snapshots/ (snapshots.py). Each step is skipped when its output exists,
#   so a stopped run goes on from the last finished month.
# Environment: MAX_PROFILES (default 70), THREADS (default 4), MASK_REPORTS
# (folder of `cast mask` reports, passed as --mask-reports; default: none).
set -euo pipefail
export LC_ALL=C
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="$(cd "$1" && pwd)"
cast="$root/target/release/cast"
log() { echo "$(date -u +%FT%TZ) $*" >&2; }
exec 9> "$work/run.lock"
flock -n 9 || { echo "another run holds $work/run.lock" >&2; exit 1; }
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml"
opts=(--species SAL --profiles "$work/castp" --threads "${THREADS:-4}" --max-profiles-in-memory "${MAX_PROFILES:-70}")
[[ -n ${MASK_REPORTS:-} ]] && opts+=(--mask-reports "$MASK_REPORTS")
mkdir -p "$work/inc" "$work/merged" "$work/time"
prev=""
recs=()
for m in $(cat "$work/snapshots/months.txt"); do
    out="$work/inc/$m"
    if [[ ! -s "$out.records.jsonl" ]]; then
        log "build $m starts"
        p=()
        [[ -n $prev ]] && p=(--previous "$work/inc/$prev.table.tsv" --previous-records "${recs[@]}")
        /usr/bin/time -v -o "$work/time/$m.time" "$cast" name build "${opts[@]}" --snapshots "$work/snapshots/$m.tsv" "${p[@]}" \
            -o "$out.table.tsv.tmp" --records "$out.records.jsonl.tmp" > "$out.out"
        mv "$out.table.tsv.tmp" "$out.table.tsv"
        mv "$out.records.jsonl.tmp" "$out.records.jsonl"
        log "build $m done: $(tr '\n' ' ' < "$out.out")"
    fi
    recs+=("$out.records.jsonl")
    # Merged view of everything named up to this month.
    if [[ ! -s "$work/merged/$m.view.tsv" ]]; then
        "$cast" name merged --table "$out.table.tsv" --records "${recs[@]}" -o "$work/merged/$m.view.tsv.tmp" \
            --groups "$work/merged/$m.groups.tsv" --joins "$work/merged/$m.joins.tsv" > "$work/merged/$m.summary.txt"
        mv "$work/merged/$m.view.tsv.tmp" "$work/merged/$m.view.tsv"
    fi
    prev=$m
done
log "REPLAY_DONE"
