#!/usr/bin/env bash
# Inputs of the naming speed benchmark (issue 89): every PHE S. Enteritidis
# genome with a sample date up to July 2014 (284 genomes, 12 monthly snapshots).
#
# Usage: analysis/naming_speed/setup.sh WORK_DIR [CAST_BINARY]
#
# Takes the genome list of the PHE replay (analysis/phe_replay/results/phe525.tsv),
# downloads the NCBI assemblies (analysis/m3_dominant_clone/download.py; MD5
# checked), profiles them with `cast profile` (default: target/release/cast) and
# writes the snapshot lists (analysis/phe_replay/snapshots.py). The assemblies are
# NOT masked with reads, unlike the replay (the masked profiles were not kept), so
# the distances differ from the replay; the work per pair is of the same kind.
# Resumable: a profile already written is not made again.
set -euo pipefail
export LC_ALL=C
root="$(cd "$(dirname "$0")/../.." && pwd)"
work="$1"; cast="${2:-$root/target/release/cast}"
mkdir -p "$work/asm" "$work/castp"
cd "$work"
cp "$root/analysis/phe_replay/results/phe525.tsv" phe.tsv
# A year-only sample date goes to December of that year (snapshots.py), so it is after July 2014.
awk -F'\t' 'NR==1{print;next}{d=$3; if(length(d)==4)d=d"-12-31"; if(substr(d,1,7)<="2014-07") print}' phe.tsv > phe_to_2014-07.tsv
python3 -I "$root/analysis/m3_dominant_clone/download.py" phe_to_2014-07.tsv asm 8
for a in $(tail -n +2 phe_to_2014-07.tsv | cut -f1); do
  [[ -s castp/$a.castp && -s castp/$a.out ]] && continue
  "$cast" profile "asm/$a.fna.gz" -o "castp/$a.castp" --threads 4 > "castp/$a.out.tmp"
  mv "castp/$a.out.tmp" "castp/$a.out"
done
for a in $(tail -n +2 phe_to_2014-07.tsv | cut -f1); do
  printf '%s\t%s\n' "$a" "$(awk '$1=="profile_hash"{print $2}' "castp/$a.out")"
done > hashes.tsv
python3 -I "$root/analysis/phe_replay/snapshots.py" phe_to_2014-07.tsv hashes.tsv cast:1-dev.1 SAL snapshots
