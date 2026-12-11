#!/usr/bin/env bash
# Leader-rule search cost on Enteritidis, issue 55 (see README.md in this folder).
#
# Usage: analysis/m4_name_search/run.sh ACCESSIONS_TSV ASM_DIR WORK_DIR [SUBSET]
#
#   ACCESSIONS_TSV  analysis/m3_dominant_clone/accessions.tsv (issue 52).
#   ASM_DIR         assemblies named <accession>.fna.gz. Missing ones are
#                   downloaded with ../m3_dominant_clone/download.py.
#   WORK_DIR        all output. No genome data goes into the repository.
#   SUBSET          0 or absent: all 400 genomes. k > 0: a test run on k genomes
#                   spread over the date order (the snapshots stay yearly).
# Environment:
#   MAX_PROFILES    --max-profiles-in-memory of cast name build (default 70).
#   THREADS         --threads of cast name build (default 4).
#   REUSE_PROFILES  folder of profiles made before (<accession>.castp). A genome
#                   with a profile there is profiled again into a temporary
#                   file; the two must be byte-identical, then the old file is
#                   hard-linked into WORK_DIR/castp (no extra disk).
#
# Steps, each skipped when its output exists (so a stopped run can go on; a
# build that is cut off starts that build again):
#   1. select_genomes.py: 98 issue 52 queries and 302 drawn genomes.
#   2. dates.py: INSDC assembly release dates from NCBI Datasets v2.
#   3. snapshots.py use: the order of SPEC 7.3 step 1 (and the subset).
#   4. download of missing assemblies; cast profile of each genome.
#   5. snapshots.py write: one snapshot list per calendar year.
#   6. cast name build, one run per snapshot with --previous and
#      --previous-records (year by year).
#   7. cast name merged on all records, with the chaining report.
#   8. dist_check.py: 200 seeded pairs of the records against cast dist.
#   9. report.py.
#  10. cast name build, one run over all snapshots.
#  11. The table and records of 6 and 10 must be byte-identical.
#  12. report.py again; for the run on all genomes, copy the summary tables
#      into this folder (results/).
# Each cast step runs under GNU time -v (WORK_DIR/time/<step>.time).
set -euo pipefail
export LC_ALL=C

root="$(cd "$(dirname "$0")/../.." && pwd)"
here="$root/analysis/m4_name_search"
accessions="$1"
asm="$2"
mkdir -p "$3"
work="$(cd "$3" && pwd)"
subset="${4:-0}"
max_profiles="${MAX_PROFILES:-70}"
threads="${THREADS:-4}"
reuse="${REUSE_PROFILES:-}"
cast="$root/target/release/cast"
species=SAL
start=$SECONDS
log() { echo "$(date -u +%FT%TZ) $*" >&2; }

# One run at a time on one WORK_DIR.
exec 9> "$work/run.lock"
flock -n 9 || { echo "another run.sh holds $work/run.lock" >&2; exit 1; }

cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml"
spec=$(sed -n 's/^pub const SPEC_VERSION: &str = "\(.*\)";$/\1/p' "$root/src/lib.rs")
[[ -n $spec ]] || { echo "no SPEC_VERSION in src/lib.rs" >&2; exit 1; }
mkdir -p "$work/time" "$work/castp" "$work/inc" "$work/full" "$work/merged" "$work/dist/out"
tv() { local name=$1; shift; /usr/bin/time -v -o "$work/time/$name.time" "$@"; }

# 1 to 3. Selection, dates, order.
[[ -s "$work/genomes.tsv" ]] || python3 -I "$here/select_genomes.py" "$accessions" "$work/genomes.tsv"
[[ -s "$work/dates.tsv" ]] || python3 -I "$here/dates.py" "$work/genomes.tsv" "$work/dates.tsv"
[[ -s "$work/use.tsv" ]] || python3 -I "$here/snapshots.py" use "$work/genomes.tsv" "$work/dates.tsv" "$subset" "$work/use.tsv"
accs=$(tail -n +2 "$work/use.tsv" | cut -f1)
log "selection done: $(echo "$accs" | wc -l) genomes"

# 4. Assemblies and profiles, 4 at a time. Values go to bash -c as arguments.
missing=0
for a in $accs; do [[ -s "$asm/$a.fna.gz" ]] || missing=1; done
if [[ $missing == 1 ]]; then
    { echo asm_acc; tail -n +2 "$work/use.tsv" | cut -f1; } > "$work/download.tsv"
    python3 -I "$root/analysis/m3_dominant_clone/download.py" "$work/download.tsv" "$asm" 8
fi
if [[ ! -s "$work/hashes.tsv" ]]; then
    echo "$accs" | tv profiles xargs -P 4 -L 1 bash -c '
        set -euo pipefail
        work=$1 cast=$2 asm=$3 reuse=$4 a=$5
        p="$work/castp/$a.castp"
        [[ -s "$p.hash" ]] && exit 0
        rm -f "$p" "$p.tmp"
        "$cast" profile "$asm/$a.fna.gz" -o "$p.tmp" | sed -n "s/^profile_hash\t//p" > "$p.hash.tmp"
        [[ -s "$p.hash.tmp" ]] || { echo "no profile hash for $a" >&2; exit 1; }
        if [[ -n $reuse && -s "$reuse/$a.castp" ]]; then
            cmp -s "$p.tmp" "$reuse/$a.castp" || { echo "profile of $a differs from $reuse/$a.castp" >&2; exit 1; }
            rm "$p.tmp"
            ln "$reuse/$a.castp" "$p" 2> /dev/null || cp "$reuse/$a.castp" "$p"
            echo "$a" >> "$work/castp/reused.txt"
        else
            mv "$p.tmp" "$p"
        fi
        mv "$p.hash.tmp" "$p.hash"' _ "$work" "$cast" "$asm" "$reuse"
    for a in $accs; do printf '%s\t%s\n' "$a" "$(cat "$work/castp/$a.castp.hash")"; done > "$work/hashes.tsv.tmp"
    mv "$work/hashes.tsv.tmp" "$work/hashes.tsv"
fi
log "profiles done ($( [[ -e $work/castp/reused.txt ]] && sort -u "$work/castp/reused.txt" | wc -l || echo 0) reused, checked byte-identical), $((SECONDS - start)) s"

# 5. Snapshot lists.
[[ -s "$work/snapshots/years.txt" ]] || python3 -I "$here/snapshots.py" write "$work/use.tsv" "$work/hashes.tsv" "$spec" "$species" "$work/snapshots"
years=$(cat "$work/snapshots/years.txt")
last=$(echo "$years" | tail -1)

build_opts=(--species "$species" --profiles "$work/castp" --threads "$threads" --max-profiles-in-memory "$max_profiles")

# 6. Year by year.
prev=""
prev_records=()
for y in $years; do
    out="$work/inc/$y"
    if [[ ! -s "$out.records.jsonl" ]]; then
        log "build snapshot $y (year by year) starts"
        opts=()
        [[ -n $prev ]] && opts=(--previous "$work/inc/$prev.table.tsv" --previous-records "${prev_records[@]}")
        tv "inc_$y" "$cast" name build "${build_opts[@]}" --snapshots "$work/snapshots/$y.tsv" "${opts[@]}" \
            -o "$out.table.tsv.tmp" --records "$out.records.jsonl.tmp" > "$out.out"
        mv "$out.table.tsv.tmp" "$out.table.tsv"
        mv "$out.records.jsonl.tmp" "$out.records.jsonl"
        log "build snapshot $y done: $(tr '\n' ' ' < "$out.out")"
    fi
    prev=$y
    prev_records+=("$work/inc/$y.records.jsonl")
done
log "year-by-year builds done, $((SECONDS - start)) s"

# 7. Merged view.
if [[ ! -s "$work/merged/view.tsv" ]]; then
    tv merged "$cast" name merged --table "$work/inc/$last.table.tsv" --records "${prev_records[@]}" \
        -o "$work/merged/view.tsv.tmp" --groups "$work/merged/groups.tsv" --joins "$work/merged/joins.tsv" \
        > "$work/merged/summary.txt"
    mv "$work/merged/view.tsv.tmp" "$work/merged/view.tsv"
fi
log "merged view: $(tr '\n' ' ' < "$work/merged/summary.txt")"

# 8. cast dist on 200 seeded pairs of the records.
if [[ ! -s "$work/dist/summary.txt" ]]; then
    cat "${prev_records[@]}" > "$work/dist/records.jsonl"
    [[ -s "$work/dist/pairs.tsv" ]] || python3 -I "$here/dist_check.py" sample "$work/dist/records.jsonl" 200 20261210 "$work/dist/pairs.tsv" > "$work/dist/sample.txt"
    rm "$work/dist/records.jsonl"
    tail -n +2 "$work/dist/pairs.tsv" | cut -f1,2 | tv dist_check xargs -P 4 -L 1 bash -c '
        set -euo pipefail
        work=$1 cast=$2 a=$3 b=$4
        o="$work/dist/out/${a}__${b}.tsv"
        [[ -s "$o" ]] && exit 0
        "$cast" dist "$work/castp/$a.castp" "$work/castp/$b.castp" > "$o.tmp"
        mv "$o.tmp" "$o"' _ "$work" "$cast"
    python3 -I "$here/dist_check.py" compare "$work/dist/pairs.tsv" "$work/dist/out" "$work/dist/check.tsv" > "$work/dist/summary.tmp" \
        || { cat "$work/dist/summary.tmp" >&2; exit 1; }
    cat "$work/dist/sample.txt" "$work/dist/summary.tmp" > "$work/dist/summary.txt"
    rm "$work/dist/summary.tmp"
fi
log "$(tr '\n' ' ' < "$work/dist/summary.txt")"

# 9. Report on the year-by-year build.
python3 -I "$here/report.py" "$work" > /dev/null
log "report written: $work/report/report.txt"

# 10. One run over all snapshots.
if [[ ! -s "$work/full/records.jsonl" ]]; then
    log "build over all snapshots (one run) starts"
    snaps=()
    for y in $years; do snaps+=("$work/snapshots/$y.tsv"); done
    tv full "$cast" name build "${build_opts[@]}" --snapshots "${snaps[@]}" \
        -o "$work/full/table.tsv.tmp" --records "$work/full/records.jsonl.tmp" > "$work/full/out.txt"
    mv "$work/full/table.tsv.tmp" "$work/full/table.tsv"
    mv "$work/full/records.jsonl.tmp" "$work/full/records.jsonl"
fi
log "one run done: $(tr '\n' ' ' < "$work/full/out.txt")"

# 11. Year by year against one run, byte for byte.
{
    if cmp -s "$work/inc/$last.table.tsv" "$work/full/table.tsv"; then
        echo "founder table: year by year ($last) and one run are byte-identical"
    else
        echo "founder table: DIFFERS between year by year ($last) and one run"
    fi
    if cat "${prev_records[@]}" | cmp -s - "$work/full/records.jsonl"; then
        echo "records: year by year (all files in order) and one run are byte-identical"
    else
        echo "records: DIFFER between year by year and one run"
    fi
} > "$work/compare.txt"
cat "$work/compare.txt" >&2
grep -q DIFFER "$work/compare.txt" && exit 1

# 12. Final report.
python3 -I "$here/report.py" "$work" > /dev/null
if [[ $subset == 0 ]]; then
    mkdir -p "$here/results"
    {
        printf 'asm_acc\trelease_date\tsnapshot_id\tissue52_query\n'
        join -t $'\t' <(tail -n +2 "$work/use.tsv" | sort) <(tail -n +2 "$work/genomes.tsv" | cut -f1,5 | sort) \
            | sort -t $'\t' -k2,2 -k1,1
    } > "$here/results/genomes.tsv"
    cp "$work/dates.tsv.source" "$here/results/dates_source.tsv"
    cp "$work/report/report.txt" "$work/report/per_snapshot.tsv" "$work/report/per_level.tsv" \
        "$work/report/per_genome.tsv" "$here/results/"
fi
log "all done, $((SECONDS - start)) s; report: $work/report/report.txt"
