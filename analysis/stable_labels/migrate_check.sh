#!/usr/bin/env bash
# Issue 88: `cast name migrate --calibrate --churn` on the real set of the stable-label
# study: 160 public S. Enteritidis assemblies, v1 = k 31 (this build), v2 = k 25 (the
# test-only second spec version). The study (README section 5.2) found that recompute
# renames 15.6% of isolates down to t5 and that the calibrated migration renames 0%.
#
# Usage: analysis/stable_labels/migrate_check.sh WORK_DIR
# Needs the NCBI FTP site, about 15 GB free, 16 GB of memory, and about 12 min on 4 cores.
# Writes results/migrate_k31_k25_band.tsv and results/migrate_k31_k25_churn.tsv.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
res="$here/results"
work="$(mkdir -p "$1" && cd "$1" && pwd)"
cp "$res/cast_enteritidis_160_genomes.tsv" "$work/genomes.tsv"
python3 "$root/analysis/m3_dominant_clone/download.py" "$work/genomes.tsv" "$work/asm" 8
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml"
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml" --features test-versions \
  --target-dir "$work/target_tv"
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml" \
  --example stable_labels_profile_test_v2 --target-dir "$work/target_tv"
cast="$root/target/release/cast"
cast_tv="$work/target_tv/release/cast"
mk="$work/target_tv/release/examples/stable_labels_profile_test_v2"
mkdir -p "$work/p31" "$work/p25"
tail -n +2 "$work/genomes.tsv" | cut -f1 > "$work/accs.txt"
# v1: k 31 profiles and the snapshot list (one snapshot, one date: the order key falls
# to the accession, as in the study).
spec="$(sed -n 's/^pub const SPEC_VERSION: &str = "\(.*\)";/\1/p' "$root/src/lib.rs")"
{
  printf '#cast_snapshot\t1\n#spec_version\t%s\n#species\tSAL\n#snapshot_id\tS1\n#cutoff_date\t2026-12-31\n' "$spec"
  printf 'accession\tfirst_public_date\tprofile_hash\tread_platform\n'
  xargs -P 4 -I{} sh -c \
    "$cast profile --k 31 -o $work/p31/{}.castp $work/asm/{}.fna.gz | awk -v a={} '\$1==\"profile_hash\"{print a\"\\t2020-01-01\\t\"\$2\"\\tillumina\"}'" \
    < "$work/accs.txt" | sort
} > "$work/S1.tsv"
# v2: k 25 profiles with the test-only spec version.
xargs -P 4 -I{} sh -c "[ -s $work/p25/{}.castp ] || $mk $work/asm/{}.fna.gz $work/p25/{}.castp 25" < "$work/accs.txt"
# A profile is about 75 MB: cap what is held in memory.
"$cast" name build --species SAL --snapshots "$work/S1.tsv" --profiles "$work/p31" \
  --threads 4 --max-profiles-in-memory 24 -o "$work/v1.tsv" --records "$work/v1.jsonl"
"$cast_tv" name migrate --old-table "$work/v1.tsv" --old-records "$work/v1.jsonl" \
  --profiles "$work/p25" --calibrate --band-out "$res/migrate_k31_k25_band.tsv" \
  --churn "$res/migrate_k31_k25_churn.tsv" --out-table "$work/v2.tsv" \
  --out-records "$work/v2.jsonl" --map "$work/map.tsv" --threads 4 --max-profiles-in-memory 24
cat "$res/migrate_k31_k25_band.tsv" "$res/migrate_k31_k25_churn.tsv"
