#!/usr/bin/env bash
# Rebuild and keep the profiles of one species (for exclusion_geometry).
# Usage: reprofile.sh SPECIES WORK_DIR [THREADS]
set -euo pipefail
sp=$1; work=$2; threads=${3:-4}
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../.." && pwd)
cast="$root/target/release/cast"; d="$work/$sp"
python3 -I "$root/analysis/m3_dominant_clone/download.py" "$d/genomes.tsv" "$d/asm" 8
mkdir -p "$d/p"
xargs -P "$threads" -I{} sh -c "[ -s $d/p/{}.castp ] || { $cast profile -o $d/p/{}.castp.tmp $d/asm/{}.fna.gz > /dev/null && mv $d/p/{}.castp.tmp $d/p/{}.castp; }" < "$d/order.txt"
rm -rf "$d/asm"
echo "$(date -u +%FT%TZ) $sp profiles kept: $(ls $d/p | wc -l)"
