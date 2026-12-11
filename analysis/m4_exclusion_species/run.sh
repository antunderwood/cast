#!/usr/bin/env bash
# Exclusion study across species (issues 61 and 69): one species per call.
#
# Usage: analysis/m4_exclusion_species/run.sh SPECIES WORK_DIR [THREADS]
#   SPECIES: tb, kleb, saur, campy or salm (see select_genomes.py).
#   WORK_DIR/pd/ must hold <species>.tsv and <species>.clusters.tsv
#   (pd_fetch.py and the Pathogen Detection cluster list; see README).
#
# Steps (each is skipped when its output exists, so a stopped run continues):
#   1. select_genomes.py -> WORK/<sp>/genomes.tsv
#   2. download of the assemblies (../m3_dominant_clone/download.py)
#   3. release dates (../m4_name_search/dates.py); order = date, accession
#   4. cast profile of each genome (k 31)
#   5. all-pairs d and n, filtered where unfiltered d <= FILTER_MAX
#   6. the assemblies and profiles are deleted (disk); the pair table stays
#      (KEEP_PROFILES=1 keeps the profiles, for validate.sh)
set -euo pipefail
sp=$1; work=$2; threads=${3:-4}
FILTER_MAX=${FILTER_MAX:-300}
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
cast="$root/target/release/cast"; allp="$root/target/release/examples/stable_labels_allpairs"
d="$work/$sp"; mkdir -p "$d"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $sp $*"; }
exec 9>"$d/run.lock"; flock -n 9 || { echo "run for $sp already active" >&2; exit 1; }

[[ -s "$d/genomes.tsv" ]] || python3 -I "$here/select_genomes.py" "$sp" "$work/pd/$sp.tsv" "$work/pd/$sp.clusters.tsv" "$d/genomes.tsv"
if [[ ! -s "$d/pairs.tsv" ]]; then
  [[ -s "$d/asm/downloads.tsv" ]] || { log "download"; python3 -I "$root/analysis/m3_dominant_clone/download.py" "$d/genomes.tsv" "$d/asm" 8; }
  [[ -s "$d/dates.tsv" ]] || { log "dates"; python3 -I "$root/analysis/m4_name_search/dates.py" "$d/genomes.tsv" "$d/dates.tsv"; }
  tail -n +2 "$d/dates.tsv" | sort -t$'\t' -k2,2 -k1,1 | cut -f1 > "$d/order.txt"
  mkdir -p "$d/p"
  awk -v p="$d/p" '{print $1"\t"p"/"$1".castp"}' "$d/order.txt" > "$d/list.tsv"
  log "profiles"
  xargs -P "$threads" -I{} sh -c "[ -s $d/p/{}.castp ] || { $cast profile -o $d/p/{}.castp.tmp $d/asm/{}.fna.gz > /dev/null && mv $d/p/{}.castp.tmp $d/p/{}.castp; }" < "$d/order.txt"
  ls -l "$d/p" | awk 'NR>1{s+=$5} END{print "profile bytes", s}' > "$d/profile_bytes.txt"
  log "all pairs"
  /usr/bin/time -v "$allp" "$d/list.tsv" "$d/pairs.tsv.tmp" 20 "$threads" "$FILTER_MAX" 1000:0.001 2> "$d/allpairs.time"
  mv "$d/pairs.tsv.tmp" "$d/pairs.tsv"
fi
rm -rf "$d/asm"; [[ -n "${KEEP_PROFILES:-}" ]] || rm -rf "$d/p"
log "done: $(($(wc -l < "$d/pairs.tsv") - 1)) pairs"
