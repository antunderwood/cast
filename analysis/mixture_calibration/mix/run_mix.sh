#!/usr/bin/env bash
# Known-truth mixture arm (issue #84): run everything, one job at a time.
# Usage (from anywhere): run_mix.sh
#   1. prep_parent.sh for every parent in pairs.tsv (reads kept under $W/reads,
#      own-reads mask of each parent under $W/parents);
#   2. mix_one.sh for every pair x P x D, depth-major (all pairs at D=30, then
#      60, then 120) so that early stops still cover every species;
#   3. deletes the cached reads of a parent once every mixture that needs them
#      has a result (KEEP_READS=1 keeps them).
# Each step is skipped when its result file exists, so a rerun resumes.
# Run inside the pixi environment of mix/pixi.toml; THREADS (default 2) goes
# to bwa mem and fasterq-dump.
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
source "$here/lib.sh"
mkdir -p "$W/out" "$W/tmp"
log() { echo "$(date '+%F %T') $*"; }
log "start; $(tool_versions | tr '\n' ' ')"
tail -n +2 "$here/pairs.tsv" | awk -F'\t' '{print $4"\t"$5; print $6"\t"$7}' | sort -u > "$W/parents.list"
while IFS=$'\t' read -r acc run; do
    [[ -s $W/parents/$acc.result.tsv ]] && continue
    log "parent $acc $run"
    "$here/prep_parent.sh" "$acc" "$run" || { log "FAILED parent $acc"; echo -e "parent\t$acc" >> "$W/failed.tsv"; }
    df -h "$W" | awk 'NR==2{print "disk free " $4}'
done < "$W/parents.list"
pairs=$(tail -n +2 "$here/pairs.tsv" | cut -f2)
for D in 30 60 120; do
    for p in 0.05 0.10 0.15 0.20 0.30 0.50; do
        for pr in $pairs; do
            id=${pr}_p${p}_D${D}
            [[ -s $W/out/$id.result.tsv ]] && continue
            log "mix $id"
            "$here/mix_one.sh" "$pr" "$p" "$D" || { log "FAILED $id"; echo -e "mix\t$id" >> "$W/failed.tsv"; }
        done
    done
    log "D=$D done; $(df -h "$W" | awk 'NR==2{print "disk free " $4}')"
done
if [[ ${KEEP_READS:-0} != 1 ]]; then
    while IFS=$'\t' read -r acc run; do
        need=0
        for pr in $(awk -F'\t' -v a="$acc" 'NR>1 && ($4==a || $6==a){print $2}' "$here/pairs.tsv"); do
            for D in 30 60 120; do for p in 0.05 0.10 0.15 0.20 0.30 0.50; do
                [[ -s $W/out/${pr}_p${p}_D${D}.result.tsv ]] || need=1
            done; done
        done
        [[ $need == 0 ]] && { rm -f "$W/reads/${acc}_1.fq.gz" "$W/reads/${acc}_2.fq.gz"; log "reads of $acc deleted"; }
    done < "$W/parents.list"
fi
log "end"
