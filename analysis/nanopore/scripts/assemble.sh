#!/bin/bash
# Per-isolate assembly and mask for the CAST Nanopore check. Usage: assemble.sh ISOLATE
set -euo pipefail
iso=$1; T=${THREADS:-4}
R=${ONT_ROOT:-/home/user/ont}; W=$R/work/$iso; mkdir -p $W; cd $W
export MAMBA_ROOT_PREFIX=${TOOLS:-/home/user/tools}/mamba; MM=${TOOLS:-/home/user/tools}/bin/micromamba
asm() { $MM run -n asm "$@"; }; med() { $MM run -n medaka1 "$@"; }  # medaka 1.11.3 from PyPI: ships the sup v4.3.0 model (GitHub model download is blocked here)
line=$(awk -v i=$iso '$1==i' $R/meta/samples.tsv); truth=$(echo "$line" | cut -f2); irun=$(echo "$line" | cut -f6)
log() { echo "$(date -u +%FT%TZ) $iso $*" >> $R/run.log; }
[ -s truth.fa ] || zcat $R/truth/$truth.fna.gz > truth.fa
G=$(grep -v '>' truth.fa | tr -d '\n' | wc -c)
# ONT read prep: length >= 1000, mean Q >= 10 (as Hall 2024), then Rasusa seed 42
if [ ! -s ont.filt.fq.gz ]; then asm seqkit seq -j $T -m 1000 -Q 10 $R/reads/$iso.ont.raw.fq.gz -o ont.filt.fq.gz; fi
for c in 100 30; do
  [ -s ont$c.fq.gz ] || asm rasusa reads -c $c -g $G -s 42 -o ont$c.fq.gz ont.filt.fq.gz
  if [ ! -s ont$c.asm.fa ]; then
    [ -s flye$c/assembly.fasta ] || { log "flye $c start"; asm flye --nano-hq ont$c.fq.gz -o flye$c -t $T > /dev/null 2>&1; }
    log "medaka $c start"; med medaka_consensus -i ont$c.fq.gz -d flye$c/assembly.fasta -o medaka$c -t $T -m r1041_e82_400bps_sup_v4.3.0 > medaka$c.log 2>&1
    cp medaka$c/consensus.fasta ont$c.asm.fa; log "ont$c done"
  fi
  if [ ! -s ont$c.mask.fa ]; then
    asm sh -c "minimap2 -t $T -ax map-ont ont$c.asm.fa ont$c.fq.gz | samtools sort -@2 -o ont$c.bam - && samtools index ont$c.bam && samtools faidx ont$c.asm.fa"
    asm samtools mpileup -a -B -q 1 -Q 0 -d 0 -f ont$c.asm.fa ont$c.bam 2>/dev/null | python3 -I $R/scripts/mask.py ont$c.asm.fa ont$c.maskref.fa > ont$c.mask.fa 2> ont$c.mask.txt
    rm -f ont$c.bam ont$c.bam.bai; log "ont$c mask done"
  fi
done
# Illumina arm
if [ "$irun" != "NA" ]; then
  if [ ! -s ill.asm.fa ]; then
    log "shovill start"; $MM run -n shovill shovill --R1 $R/reads/${iso}.ill_1.fq.gz --R2 $R/reads/${iso}.ill_2.fq.gz --outdir shovill --cpus $T --ram 12 --force > shovill.log 2>&1
    cp shovill/contigs.fa ill.asm.fa; log "shovill done"
  fi
  if [ ! -s ill.mask.fa ]; then
    asm sh -c "bwa index ill.asm.fa 2>/dev/null && bwa mem -t $T ill.asm.fa $R/reads/${iso}.ill_1.fq.gz $R/reads/${iso}.ill_2.fq.gz 2>/dev/null | samtools sort -@2 -o ill.bam - && samtools index ill.bam && samtools faidx ill.asm.fa"
    asm samtools mpileup -a -B -q 1 -Q 0 -d 0 -f ill.asm.fa ill.bam 2>/dev/null | python3 -I $R/scripts/mask.py ill.asm.fa ill.maskref.fa > ill.mask.fa 2> ill.mask.txt
    rm -f ill.bam ill.bam.bai; log "ill mask done"
  fi
fi
log "ALL DONE"
