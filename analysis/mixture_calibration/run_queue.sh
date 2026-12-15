#!/usr/bin/env bash
# Run run_one.sh over queue.tsv (asm_acc, set, species, run) with WORKERS
# genomes at a time, in queue order. Concordance genomes (set conc) are thinned
# to 1,500,000 read pairs, as in the concordance study; the others use all reads.
# Usage: run_queue.sh QUEUE_TSV ASM_DIR OUT_DIR [WORKERS]
set -uo pipefail
q=$1 asm=$2 out=$3 workers=${4:-2}
here="$(cd "$(dirname "$0")" && pwd)"
tail -n +2 "$q" | while IFS=$'\t' read -r a s sp run; do
    printf '%s\t%s\t%s\n' "$s" "$a" "$run"
done | xargs -P "$workers" -L 1 bash -c '
    s=$0 a=$1 run=$2
    mp=0; [[ $s == conc ]] && mp=1500000
    MAX_PAIRS=$mp "'"$here"'/run_one.sh" "$s" "$a" "$run" "'"$asm"'" "'"$out"'" 2>> "'"$out"'/errors.log" \
        || echo -e "$a\tfailed" >> "'"$out"'/failed.tsv"'
