#!/usr/bin/env bash
# Count assembly positions with mixed read support (minor base 20-80%, depth>=20, base quality>=20).
set -euo pipefail
a=$1 run=$2 asmdir=$3
mkdir -p $a && cd $a
[ -s mixed.txt ] && { cat mixed.txt; exit 0; }
[ -s run_1.fastq ] || { curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"; fasterq-dump --split-files -e 2 -O . ./run.sra >/dev/null 2>&1; }
[ -s asm.fa.bwt ] || { zcat $asmdir/$a.fna.gz > asm.fa; bwa index asm.fa 2>/dev/null; }
bwa mem -t 2 asm.fa run_1.fastq run_2.fastq 2>/dev/null | samtools sort -@2 -o a.bam - 2>/dev/null; samtools index a.bam
samtools mpileup -B -q 1 -Q 20 -d 0 -f asm.fa a.bam 2>/dev/null | awk '{s=toupper($5); gsub(/\^./,"",s); gsub(/[$*]/,"",s);
 while(match(s,/[+-][0-9]+/)){l=substr(s,RSTART+1,RLENGTH-1)+0; s=substr(s,1,RSTART-1) substr(s,RSTART+RLENGTH+l)}
 n=gsub(/[.,]/,"",s); m=length(s); if(n+m>=20){f=m/(n+m); if(f>=0.2&&f<=0.8){c++; print $1"\t"$2"\t"f > "mixed_sites.tsv"} t++}} END{print "mixed",c+0,"of",t}' > mixed.txt
rm -f run.sra a.bam*
cat mixed.txt
