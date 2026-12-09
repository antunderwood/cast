#!/usr/bin/env bash
# Dominant-clone measurement for issue 52 (see README.md in this folder).
#
# Usage: analysis/m3_dominant_clone/run.sh METADATA_TSV WORK_DIR [FILTER_MAX]
#
# Steps, each skipped when its output exists (so a stopped run can go on):
#   1. select_genomes.py: 3,000 Enteritidis assemblies and 100 queries.
#   2. download.py: the assemblies from the NCBI FTP site, MD5 checked.
#   3. cast profile and cast sketch for every assembly. Only the query profiles
#      are kept (a profile is about 77 MB); every sketch is kept.
#   4. examples/m3_exact_scan.rs: exact d and n from each query to every other
#      assembly; the recombination filter runs where unfiltered d <= FILTER_MAX
#      (default 50; the filter takes about 1 s per Salmonella pair, see README.md).
#   5. cast sketch-dist on all sketches.
#   6. SISTR 1.1.3 (sistr_cmd; needs blastn, makeblastdb, mash
#      and mafft on PATH, and SISTR in $SISTR, default "sistr"): serovar of
#      every assembly.
#   7. score.py: candidate set sizes, recall and the mismatch margin.
#   8. A check that m3_exact_scan agrees with `cast dist` on one query pair
#      where the filter removed differences.
#   9. accessions.tsv: the genomes with their SISTR call, compared with the
#      copy in this folder.
set -euo pipefail

root="$(cd "$(dirname "$0")/../.." && pwd)"
here="$root/analysis/m3_dominant_clone"
meta="$1"
mkdir -p "$2"
work="$(cd "$2" && pwd)"
filter_max="${3:-50}"
sistr="${SISTR:-sistr}"
cast="$root/target/release/cast"
start=$SECONDS


cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml"
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml" --example m3_exact_scan

# rows FILE: data rows (lines after the header).
rows() { [[ -s "$1" ]] && echo $(( $(wc -l < "$1") - 1 )) || echo 0; }

# 1, 2. Selection and download. download.py writes downloads.tsv only when
# every assembly is present, so a failed download is retried on a rerun.
[[ -s "$work/sel/genomes.tsv" ]] || python3 -I "$here/select_genomes.py" "$meta" "$work/sel"
n=$(rows "$work/sel/genomes.tsv")
[[ $n == 3000 ]] || { echo "genomes.tsv has $n rows, not 3000" >&2; exit 1; }
[[ -s "$work/asm/downloads.tsv" ]] || python3 -I "$here/download.py" "$work/sel/genomes.tsv" "$work/asm" 8
[[ $(rows "$work/asm/downloads.tsv") == 3000 ]] || { echo "downloads.tsv is not complete" >&2; exit 1; }
accs=$(tail -n +2 "$work/sel/genomes.tsv" | cut -f1)

# 3. Profiles and sketches, 4 at a time. Values go to bash -c as arguments.
mkdir -p "$work/castp" "$work/casts"
tail -n +2 "$work/sel/genomes.tsv" | cut -f1,5 | xargs -P 4 -L 1 bash -c '
    set -euo pipefail
    work=$1 cast=$2 a=$3 q=$4
    s="$work/casts/$a.casts"
    [[ -s "$s.hash" ]] && exit 0
    p="$work/castp/$a.castp"
    "$cast" profile "$work/asm/$a.fna.gz" -o "$p" > /dev/null
    "$cast" sketch "$p" -o "$s" | sed -n "s/^profile_hash\t//p" > "$s.hash.tmp"
    [[ -s "$s.hash.tmp" ]] || { echo "no profile hash for $a" >&2; exit 1; }
    mv "$s.hash.tmp" "$s.hash"
    [[ $q == 1 ]] || rm "$p"' _ "$work" "$cast"
for a in $accs; do printf '%s\t%s\n' "$a" "$(cat "$work/casts/$a.casts.hash")"; done > "$work/profile_hashes.tsv"
echo "profiles and sketches done, $((SECONDS - start)) s" >&2

# 4. Exact d from each query. No checkpoint: a failure repeats the scan.
if [[ ! -s "$work/exact.tsv" ]]; then
    tail -n +2 "$work/sel/genomes.tsv" | awk -F'\t' -v w="$work" '$5 == 1 {print $1 "\t" w "/castp/" $1 ".castp"}' > "$work/queries.tsv"
    tail -n +2 "$work/sel/genomes.tsv" | awk -F'\t' -v w="$work" '{print $1 "\t" w "/asm/" $1 ".fna.gz"}' > "$work/targets.tsv"
    "$root/target/release/examples/m3_exact_scan" "$work/queries.tsv" "$work/targets.tsv" "$work/exact.tsv.tmp" \
        --threads 4 --batch 50 --filter-max "$filter_max" 2> "$work/exact.log" \
        || { tail -5 "$work/exact.log" >&2; exit 1; }
    mv "$work/exact.tsv.tmp" "$work/exact.tsv"
fi
echo "exact scan done, $((SECONDS - start)) s" >&2

# 5. Sketch distances, all pairs.
if [[ ! -s "$work/sketch_dist.tsv" ]]; then
    "$cast" sketch-dist "$work"/casts/*.casts > "$work/sketch_dist.tsv.tmp"
    mv "$work/sketch_dist.tsv.tmp" "$work/sketch_dist.tsv"
fi
echo "sketch-dist done, $((SECONDS - start)) s" >&2

# 6. SISTR, 25 assemblies per call, 4 calls at a time. SISTR messages go to
# sistr/batch_XX.log.
mkdir -p "$work/sistr"
if [[ ! -s "$work/sistr/all.tab" ]]; then
    [[ -e "$work/sistr/batch_aa" ]] || { echo "$accs" | split -l 25 - "$work/sistr/batch_"; }
    ls "$work"/sistr/batch_?? | xargs -P 4 -L 1 bash -c '
        set -euo pipefail
        work=$1 sistr=$2 b=$3
        [[ -s "$b.tab" ]] && exit 0
        tmp=$(mktemp -d); trap "rm -rf \"$tmp\"" EXIT
        while read -r a; do gunzip -c "$work/asm/$a.fna.gz" > "$tmp/$a.fasta"; done < "$b"
        "$sistr" --qc -f tab -t 1 -o "$b.part" "$tmp"/*.fasta 2> "$b.log" \
            || { echo "SISTR failed on $b, see $b.log" >&2; exit 1; }
        mv "$b.part.tab" "$b.tab"' _ "$work" "$sistr"
    { head -1 "$(ls "$work"/sistr/batch_??.tab | head -1)"; for f in "$work"/sistr/batch_??.tab; do tail -n +2 "$f"; done; } > "$work/sistr/all.tab.tmp"
    n=$(rows "$work/sistr/all.tab.tmp")
    [[ $n == 3000 ]] || { echo "SISTR gave $n rows, not 3000" >&2; exit 1; }
    mv "$work/sistr/all.tab.tmp" "$work/sistr/all.tab"
fi
echo "SISTR done, $((SECONDS - start)) s" >&2

# 7. Score.
python3 -I "$here/score.py" "$work" "$filter_max" | tee "$work/score.txt"

# 8. m3_exact_scan against cast dist, on the first query pair (in file order)
# where the filter removed one or more differences.
pair=$(awk -F'\t' 'FNR == NR {if ($5 == 1) q[$1] = 1; next}
    FNR > 1 && ($2 in q) && $5 != "NA" && $3 > $5 {print $1 "\t" $2 "\t" $3 "\t" $4 "\t" $5 "\t" $6; exit}' \
    "$work/sel/genomes.tsv" "$work/exact.tsv")
read -r qa qb d n df nf <<< "$pair"
got=$("$cast" dist "$work/castp/$qa.castp" "$work/castp/$qb.castp" | awk -F'\t' 'NR == 2 {print $4, $5, $7, $8}')
[[ "$got" == "$d $n $df $nf" ]] || { echo "cast dist $got differs from m3_exact_scan $d $n $df $nf for $qa $qb" >&2; exit 1; }
echo "cast dist agrees with m3_exact_scan for $qa $qb: d $d n $n d_filtered $df n_filtered $nf" | tee -a "$work/score.txt"
# 9. The accession list with the SISTR call, compared with the copy in the
# repository (accessions.tsv), so a rerun shows whether it used the same genomes.
awk -F'\t' 'FNR == NR {if (FNR > 1) c[$9] = $16 "\t" $14; next}
    FNR == 1 {print $0 "\tsistr_serovar\tsistr_qc"; next} {print $0 "\t" c[$1]}' \
    "$work/sistr/all.tab" "$work/sel/genomes.tsv" > "$work/accessions.tsv"
if cmp -s "$work/accessions.tsv" "$here/accessions.tsv"; then
    echo "accessions.tsv matches the repository copy" | tee -a "$work/score.txt"
else
    echo "accessions.tsv differs from the repository copy: $work/accessions.tsv" | tee -a "$work/score.txt"
fi
echo "total $((SECONDS - start)) s" >&2
