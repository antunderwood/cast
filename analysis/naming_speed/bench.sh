#!/usr/bin/env bash
# Name the PHE genomes month by month up to 2014-07 with one cast binary, and
# write the merged (bridges) view after each month.
# Usage: analysis/naming_speed/bench.sh CAST_BINARY OUT_DIR WORK_DIR
#   WORK_DIR is the folder made by setup.sh. Resumable: a month with records is
#   skipped. Same options as analysis/phe_replay/run.sh (4 threads, at most 70
#   profiles in memory). GNU time writes OUT_DIR/time/<month>.time.
set -euo pipefail
export LC_ALL=C
cast="$1"; work="$2"; src="$3"
mkdir -p "$work/inc" "$work/time"
exec 9> "$work/run.lock"; flock -n 9 || { echo "locked" >&2; exit 1; }
opts=(--species SAL --profiles "$src/castp" --threads 4 --max-profiles-in-memory 70)
prev=""; recs=()
for m in $(cat "$src/snapshots/months.txt"); do
  out="$work/inc/$m"
  if [[ ! -s "$out.records.jsonl" ]]; then
    echo "$(date -u +%FT%TZ) build $m starts" >&2
    p=()
    [[ -n $prev ]] && p=(--previous "$work/inc/$prev.table.tsv" --previous-records "${recs[@]}")
    /usr/bin/time -v -o "$work/time/$m.time" "$cast" name build "${opts[@]}" --snapshots "$src/snapshots/$m.tsv" "${p[@]}" \
        -o "$out.table.tsv.tmp" --records "$out.records.jsonl.tmp" > "$out.out"
    mv "$out.table.tsv.tmp" "$out.table.tsv"; mv "$out.records.jsonl.tmp" "$out.records.jsonl"
    echo "$(date -u +%FT%TZ) build $m done" >&2
  fi
  recs+=("$out.records.jsonl")
  if [[ ! -s "$work/merged/$m.view.tsv" ]]; then
    mkdir -p "$work/merged"
    "$cast" name merged --table "$out.table.tsv" --records "${recs[@]}" -o "$work/merged/$m.view.tsv.tmp" \
      --groups "$work/merged/$m.groups.tsv" --joins "$work/merged/$m.joins.tsv" > "$work/merged/$m.summary.txt"
    mv "$work/merged/$m.view.tsv.tmp" "$work/merged/$m.view.tsv"
  fi
  prev=$m
done
echo "$(date -u +%FT%TZ) BENCH_DONE" >&2
