#!/usr/bin/env bash
# Run mask_one.sh over QUEUE_TSV (asm_acc, set, run) with WORKERS genomes at a
# time. Failures go to OUT_DIR/failed.tsv; a rerun does only what is missing.
# Usage: mask_all.sh QUEUE_TSV ASM_DIR OUT_DIR [WORKERS]
set -uo pipefail
q=$1 asm=$2 out=$3 workers=${4:-2}
here="$(cd "$(dirname "$0")" && pwd)"
tail -n +2 "$q" | cut -f1,3 | xargs -P "$workers" -L 1 bash -c '
    "'"$here"'/mask_one.sh" "$0" "$1" "'"$asm"'" "'"$out"'" 2>> "'"$out"'/errors.log" \
        || echo -e "$0\tfailed" >> "'"$out"'/failed.tsv"'
