#!/bin/bash
# Stream an old NCBI PD SNP_distances.tsv and keep pairs where both gencoll_acc are in the set.
# Usage: stream_old.sh RELEASE GENOME_LIST OUT
B=https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella
curl -s --retry 5 "$B/PDG000000002.$1/Clusters/PDG000000002.$1.reference_target.SNP_distances.tsv" | \
  awk -F'\t' 'NR==FNR{g[$1];next} FNR==1||(($3 in g)&&($7 in g))' "$2" - > "$3"
echo "exit $?" >> "$3.done"
