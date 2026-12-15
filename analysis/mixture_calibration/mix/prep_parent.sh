#!/usr/bin/env bash
# Known-truth mixture arm (issue #84): prepare one parent.
# Usage: prep_parent.sh ACC RUN
# Downloads all reads of RUN once (kept, gzip, under $W/reads while the arm
# runs), masks ACC's own assembly with its own full reads exactly as a
# mixture is masked (lib.sh map_mask), and writes under $W/parents:
#   ACC.mask.tsv, ACC.masked.fa, ACC.castp, ACC.counts.tsv, ACC.reads.tsv,
#   ACC.result.tsv (written last: checkpoint).
set -euo pipefail
source "$(cd "$(dirname "$0")" && pwd)/lib.sh"
a=$1 run=$2
mkdir -p "$W/reads" "$W/parents" "$W/tmp" "$W/idx"
p=$W/parents/$a
[[ -s $p.result.tsv ]] && exit 0
if [[ ! -s $W/reads/${a}_2.fq.gz ]]; then
    rm -rf "$W/tmp/fetch_${run}_"*  # left by an interrupted or failed download
    fetch_reads "$run" "$W/reads/$a"
fi
if [[ ! -s $W/reads/$a.reads.tsv ]]; then
    read -r n1 b1 < <(fq_stats "$W/reads/${a}_1.fq.gz")
    read -r n2 b2 < <(fq_stats "$W/reads/${a}_2.fq.gz")
    [[ $n1 == "$n2" ]] || { echo "$a: R1 and R2 differ in read count ($n1, $n2)" >&2; exit 1; }
    printf 'pairs\t%s\nbases\t%s\nmean_read_len\t%s\n' "$n1" "$((b1 + b2))" \
        "$(awk -v b=$((b1 + b2)) -v n=$((2 * n1)) 'BEGIN{printf "%.1f", b/n}')" > "$W/reads/$a.reads.tsv.tmp"
    mv "$W/reads/$a.reads.tsv.tmp" "$W/reads/$a.reads.tsv"
fi
asm=$(asm_index "$a")
wd=$W/tmp/parent_$a; rm -rf "$wd"; mkdir -p "$wd"
map_mask "$asm" "$W/reads/${a}_1.fq.gz" "$W/reads/${a}_2.fq.gz" "$wd" "$p"
L=$(awk '!/^>/{l+=length($0)} END{print l}' "$asm")
{
    printf 'accession\t%s\nrun\t%s\nassembly_length\t%s\n' "$a" "$run" "$L"
    cat "$W/reads/$a.reads.tsv"
    awk -v L="$L" '$1=="bases"{printf "full_depth\t%.2f\n", $2/L}' "$W/reads/$a.reads.tsv"
    cat "$p.counts.tsv"
    tool_versions
} > "$p.result.tsv.tmp"
mv "$p.result.tsv.tmp" "$p.result.tsv"
rm -rf "$wd"
