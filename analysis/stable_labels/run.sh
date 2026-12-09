#!/usr/bin/env bash
# Stable-label study (see README.md in this folder).
#
# Usage: analysis/stable_labels/run.sh [WORK_DIR]
#
# Part A (about 10 min): the PHE S. Enteritidis set of the M6 study under three
#   version-2 distances; the simulation (5 seeds x 3 sizes of change); the label
#   analysis of the stored CAST pair tables (results/pairs_k*.tsv.gz).
# Part B (about 1.5 h on 4 cores; needs WORK_DIR with about 30 GB free and access
#   to the NCBI FTP site): 160 public S. Enteritidis assemblies, profiled at
#   k 31 and k 25, all pairs; checks that the pair tables equal the stored ones.
#   Skipped without WORK_DIR.
# Python 3 with numpy 2.5.3; openpyxl for the sample dates.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
res="$here/results"
mkdir -p "$res"

# ---- Part A ----
python3 "$here/sent14b_order.py" "$res/sent14b_order.txt"
pairs="$root/analysis/explore/results/arms/enteritidis_sent14b/pairs.tsv"
for v2 in d_T1_near dmask_T0_own d_T2_mid; do
  python3 "$here/run_real_table.py" "$pairs" "$res/sent14b_order.txt" d_T0_own "$v2" qc_pass > "$res/sent_$v2.json"
done
python3 "$here/multi.py"
python3 "$here/multi_calibrated.py" > /dev/null
python3 "$here/test_density.py" > /dev/null
python3 "$here/summarise_multi.py" > "$res/multi_summary.txt"
python3 "$here/analyse_cast.py" "$res/pairs_k31.tsv.gz" "$res/pairs_k25.tsv.gz" \
  "$res/cast_enteritidis_order.txt" > "$res/cast_enteritidis.json"

# ---- Part B ----
[[ $# -ge 1 ]] || { echo "Part B skipped (no WORK_DIR)"; exit 0; }
work="$(mkdir -p "$1" && cd "$1" && pwd)"
pdg=PDG000000002.4331
url="https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/$pdg/Clusters/$pdg.reference_target.cluster_list.tsv"
[[ -s "$work/cluster_list.tsv" ]] || curl -sS --fail -o "$work/cluster_list.tsv" "$url"
python3 "$here/select_genomes.py" "$work/cluster_list.tsv" "$work/genomes.tsv"
cmp "$work/genomes.tsv" "$res/cast_enteritidis_160_genomes.tsv"
python3 "$root/analysis/m3_dominant_clone/download.py" "$work/genomes.tsv" "$work/asm" 8
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml"
cargo build --quiet --release --locked --manifest-path "$root/Cargo.toml" --example stable_labels_allpairs
cast="$root/target/release/cast"
for k in 31 25; do
  mkdir -p "$work/p$k"
  tail -n +2 "$work/genomes.tsv" | cut -f1 | sort -t_ -k2,2 \
    | awk -v d="$work/p$k" '{print $1"\t"d"/"$1".castp"}' > "$work/list$k.tsv"
  tail -n +2 "$work/genomes.tsv" | cut -f1 | xargs -P 4 -I{} sh -c \
    "[ -s $work/p$k/{}.castp ] || $cast profile --k $k -o $work/p$k/{}.castp $work/asm/{}.fna.gz > /dev/null"
  [[ -s "$work/pairs_k$k.tsv" ]] || "$root/target/release/examples/stable_labels_allpairs" \
    "$work/list$k.tsv" "$work/pairs_k$k.tsv" 20 4 60 1000:0.001
  cut -f1 "$work/list$k.tsv" | cmp - "$res/cast_enteritidis_order.txt"
  gzip -dc "$res/pairs_k$k.tsv.gz" | cmp - "$work/pairs_k$k.tsv"
done
echo "Part B: pair tables equal the stored ones"
