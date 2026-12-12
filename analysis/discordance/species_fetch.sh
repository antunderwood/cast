#!/bin/bash
# Usage: species_fetch.sh ORG CODE... (env SP = output dir, default ./sp; THREADS default 8); fetch NCBI PD pairwise distances for the genomes of the given sets
HERE=$(cd "$(dirname "$0")" && pwd)
R=${SETS:-$HERE/../m4_exclusion_species/results}
mkdir -p "${SP:-sp}" && cd "${SP:-sp}"
ORG=$1; shift
B=https://ftp.ncbi.nlm.nih.gov/pathogen/Results/$ORG/latest_snps
PDG=$(curl -s $B/Clusters/ | grep -o 'PDG[0-9.]*\.reference_target\.cluster_list\.tsv' | head -1 | sed 's/.reference_target.cluster_list.tsv//')
for c in "$@"; do tail -n+2 $R/$c.genomes.tsv | cut -f1; done | sort -u > $ORG.genomes
curl -s --retry 5 $B/Clusters/$PDG.reference_target.cluster_list.tsv | awk -F'\t' 'NR==FNR{g[$1];next} ($4 in g)' $ORG.genomes - > $ORG.targets
echo "$ORG $PDG genomes $(wc -l < $ORG.genomes) in clusters $(wc -l < $ORG.targets)" > $ORG.info
python3 -I "$HERE/pd_pairs.py" $B/Clusters/$PDG.reference_target.SNP_distances.parquet $ORG.targets $ORG.pd_pairs.tsv ${THREADS:-8} > $ORG.log 2>&1
echo done >> $ORG.info
