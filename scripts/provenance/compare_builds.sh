#!/bin/bash
# Compare profile, dist and name build output of several cast builds.
# Usage: compare_builds.sh OUTDIR SPECIES FASTA_DIR ACCESSION_LIST DATES_TSV BIN1 [BIN2 ...]
# FASTA_DIR holds <accession>.fa.gz. DATES_TSV has accession<TAB>YYYY-MM-DD (only the order matters).
# Species code TST is for test data. Prints IDENTICAL or DIFFERENT per artefact against BIN1.
set -euo pipefail
out=$1; sp=$2; fa=$3; list=$4; dates=$5; shift 5
i=0
for B in "$@"; do
  o=$out/build$i; rm -rf "$o"; mkdir -p "$o/prof"; : > "$o/hashes.tsv"
  while read -r a; do
    h=$("$B" profile "$fa/$a.fa.gz" -o "$o/prof/$a.castp" | awk '$1=="profile_hash"{print $2}')
    printf '%s\t%s\n' "$a" "$h" >> "$o/hashes.tsv"
  done < "$list"
  (cd "$o" && sha256sum prof/*.castp > profile_sha256.txt)
  "$B" dist "$o"/prof/*.castp > "$o/dist.tsv"
  { printf '#cast_snapshot\t1\n#spec_version\tcast:1-dev.1\n#species\t%s\n#snapshot_id\tS1\n#cutoff_date\t2030-12-31\naccession\tfirst_public_date\tprofile_hash\tread_platform\n' "$sp"
    while IFS=$'\t' read -r a d; do printf '%s\t%s\t%s\tillumina\n' "$a" "$d" "$(awk -v a="$a" '$1==a{print $2}' "$o/hashes.tsv")"; done < "$dates"; } > "$o/S1.tsv"
  "$B" name build --species "$sp" --snapshots "$o/S1.tsv" --profiles "$o/prof" --output "$o/table.tsv" --records "$o/records.jsonl" > "$o/build.log"
  i=$((i+1))
done
for k in $(seq 1 $((i-1))); do
  for f in profile_sha256.txt dist.tsv table.tsv records.jsonl; do
    if cmp -s "$out/build0/$f" "$out/build$k/$f"; then echo "build$k $f IDENTICAL"; else echo "build$k $f DIFFERENT"; fi
  done
done
