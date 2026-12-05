#!/bin/bash
# Download reads for the CAST Nanopore check, with checks and retries.
# ONT: stream and keep the first ~300x of bases. Illumina: whole files, size checked against ENA.
set -u
cd ${ONT_ROOT:-/home/user/ont}
get_ill() { # url expected_bytes out
  for t in 1 2 3 4 5; do
    curl -s -C - --retry 4 -o "$3" "https://$1"
    [ "$(stat -c %s "$3" 2>/dev/null)" = "$2" ] && return 0
    sleep $((t*20))
  done; echo "FAIL $3"; return 1; }
get_ont() { # url budget out
  for t in 1 2 3 4 5; do
    curl -s --retry 4 "https://$1" | gzip -dc 2>/dev/null | awk -v B=$2 'NR%4==2{t+=length($0)} {print} NR%4==0 && t>=B {exit}' | gzip -1 > "$3.tmp"
    nb=$(zcat "$3.tmp" | awk 'NR%4==2{t+=length($0)} END{print t+0}')
    if [ "$nb" -gt 100000000 ]; then mv "$3.tmp" "$3"; echo "$3 bases $nb"; return 0; fi
    sleep $((t*20))
  done; echo "FAIL $3"; return 1; }
tail -n +2 meta/samples.tsv | while IFS=$'\t' read iso truth orun oftp obases irun iftp ibases; do
  gsize=$(zcat truth/$truth.fna.gz | grep -v '>' | tr -d '\n' | wc -c)
  [ -s reads/$iso.ont.raw.fq.gz ] || get_ont "$oftp" $((gsize*300)) reads/$iso.ont.raw.fq.gz
  if [ "$irun" != "NA" ]; then
    sizes=$(awk -v r=$irun '$1==r{print $2}' meta/bytes.tsv)
    i=1; for u in ${iftp//;/ }; do
      s=$(echo $sizes | cut -d';' -f$i)
      [ "$(stat -c %s reads/$iso.ill_$i.fq.gz 2>/dev/null)" = "$s" ] || get_ill "$u" "$s" reads/$iso.ill_$i.fq.gz
      i=$((i+1)); done
    echo "$iso ill checked $(date -u +%H:%M)"
  fi
done
echo ALL DONE
