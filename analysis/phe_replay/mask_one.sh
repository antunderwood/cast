#!/usr/bin/env bash
# SPEC 7.2 per-base mask for one genome, then its profile.
# Usage: mask_one.sh ASM_ACC RUN ASM_DIR OUT_DIR
# Own Illumina reads (SRA) mapped to own assembly with bwa mem; samtools
# mpileup -a -B -q 1 -Q 0 -d 0; a base becomes N if depth < 10 or fewer than 90%
# of the reads that cover it carry the assembly base (record 0007, agreement
# rule; analysis/nanopore/scripts/mask.py). Writes OUT_DIR/<acc>.castp,
# <acc>.castp.hash and <acc>.mask.txt. Reads and BAM are deleted afterwards.
# KEEP_MASKED=1 also keeps the masked assembly as <acc>.masked.fa.gz (for
# comparator tools such as SKA2 that must see the same bases).
set -euo pipefail
a=$1 run=$2 asm=$3 out=$4
root="$(cd "$(dirname "$0")/../.." && pwd)"
[[ -s $out/$a.castp.hash ]] && exit 0
# One worker per genome: a second worker skips a genome that is held.
mkdir "$out/lock_$a" 2> /dev/null || { echo "$a: held by another worker" >&2; exit 0; }
trap 'rmdir "$out/lock_$a" 2> /dev/null || true' EXIT
tmp=$out/tmp_$a; rm -rf "$tmp"; mkdir -p "$tmp"; cd "$tmp"
# Reads: the run's SRA file from the NCBI SRA open-data bucket on AWS (ENA
# streams were cut too often), then fasterq-dump (sra-toolkit 3.0.3).
ok=0
for i in 1 2 3 4 5; do
    if curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"; then ok=1; break; fi
    sleep $((i * 5))
done
[[ $ok == 1 ]] || { echo "$a: SRA download failed" >&2; exit 1; }
fasterq-dump --split-files -e 2 -O . ./run.sra > /dev/null 2>&1
[[ -s run_1.fastq && -s run_2.fastq ]] || { echo "$a: no paired reads" >&2; exit 1; }
mv run_1.fastq r1.fq; mv run_2.fastq r2.fq; rm run.sra
gzip -dc "$asm/$a.fna.gz" > asm.fa
bwa index asm.fa 2> /dev/null
bwa mem -t 2 asm.fa r1.fq r2.fq 2> /dev/null | samtools sort -@1 -o a.bam - 2> /dev/null
samtools index a.bam; samtools faidx asm.fa
samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa a.bam 2> /dev/null \
    | python3 -I "$root/analysis/nanopore/scripts/mask.py" asm.fa agree.fa > /dev/null 2> "$out/$a.mask.txt"
"$root/target/release/cast" profile agree.fa -o "$out/$a.castp.tmp" | sed -n "s/^profile_hash\t//p" > "$out/$a.castp.hash.tmp"
[[ -s $out/$a.castp.hash.tmp ]]
mv "$out/$a.castp.tmp" "$out/$a.castp"; mv "$out/$a.castp.hash.tmp" "$out/$a.castp.hash"
if [[ ${KEEP_MASKED:-0} == 1 ]]; then gzip -n -c agree.fa > "$out/$a.masked.fa.gz"; fi
cd "$out"; rm -rf "$tmp"
