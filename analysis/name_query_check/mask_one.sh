#!/usr/bin/env bash
# Read mask (SPEC 7.2) and mixture report (record 0017) of one genome with
# `cast mask`, as in issue #84 (issue #93).
#
# Usage: mask_one.sh ASM_ACC RUN ASM_DIR OUT_DIR
#
# Own Illumina reads (all of them) mapped to the genome's own assembly with
# bwa mem; `samtools mpileup -a -B -q 1 -Q 0 -d 0` (spec #81 section 3.1);
# `cast mask` writes the masked assembly and the mask report. Reads: the NCBI SRA open-data bucket, then
# fasterq-dump; when that fails, the ENA fastq files (the read step of
# analysis/mixture_calibration/run_one.sh). Tools: the pixi environment of
# analysis/mixture_calibration (bwa 0.7.17, samtools 1.19.2, sra-tools 3.0.3).
# Writes OUT_DIR/<acc>.mask.tsv and <acc>.masked.fa.gz, the masked assembly
# last (checkpoint: a genome with it is skipped). Profiles (75 MB each) are made
# later with `cast profile`, one set at a time.
set -euo pipefail
a=$1 run=$2
asm=$(cd "$3" && pwd) out=$(cd "$4" && pwd)
root="$(cd "$(dirname "$0")/../.." && pwd)"
cast="$root/target/release/cast"
threads=${THREADS:-2}
[[ -s $out/$a.masked.fa.gz ]] && exit 0
mkdir "$out/lock_$a" 2> /dev/null || { echo "$a: held by another worker" >&2; exit 0; }
trap 'rmdir "$out/lock_$a" 2> /dev/null || true' EXIT
tmp=$out/tmp_$a; rm -rf "$tmp"; mkdir -p "$tmp"; cd "$tmp"

ok=0
for i in 1 2 3; do
    if curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" 2> /dev/null; then ok=1; break; fi
    sleep $((i * 5))
done
if [[ $ok == 1 ]]; then
    fasterq-dump --split-files -e "$threads" -O . ./run.sra > /dev/null 2>&1 || true
    rm -f run.sra
    if [[ -s run_1.fastq && -s run_2.fastq ]]; then
        mv run_1.fastq r1.fq; mv run_2.fastq r2.fq
    else
        rm -f run_*.fastq; ok=0
    fi
fi
if [[ $ok == 0 ]]; then
    rep=$(curl -sS --fail "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp" | tail -n 1)
    urls=$(echo "$rep" | cut -f2)
    u1=$(echo "$urls" | tr ';' '\n' | grep '_1.fastq.gz$' || true)
    u2=$(echo "$urls" | tr ';' '\n' | grep '_2.fastq.gz$' || true)
    [[ -n $u1 && -n $u2 ]] || { echo "$a: no paired ENA fastq for $run" >&2; exit 1; }
    for p in 1 2; do
        u=$u1; [[ $p == 2 ]] && u=$u2
        for t in $(seq 1 12); do
            curl -sS --fail -C - -o "f$p.fq.gz" "https://$u" && gzip -t "f$p.fq.gz" && break
            gzip -t "f$p.fq.gz" 2> /dev/null && break
            sleep $((t * 5))
        done
        gzip -t "f$p.fq.gz" 2> /dev/null || { echo "$a: ENA download failed" >&2; exit 1; }
        gzip -dc "f$p.fq.gz" > "r$p.fq"; rm "f$p.fq.gz"
    done
fi

gzip -dc "$asm/$a.fna.gz" > asm.fa
bwa index asm.fa 2> /dev/null
bwa mem -t "$threads" asm.fa r1.fq r2.fq 2> /dev/null | samtools sort -@1 -o a.bam - 2> /dev/null
rm -f r1.fq r2.fq
samtools index a.bam; samtools faidx asm.fa
bwa_v=$( (bwa 2>&1 || true) | sed -n "s/^Version: //p")
sam_v=$(samtools --version | sed -n '1s/^samtools //p')
samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa a.bam 2> /dev/null > a.pileup
rm -f a.bam a.bam.bai
"$cast" mask --assembly asm.fa --pileup a.pileup -o masked.fa --report "$out/$a.mask.tsv.tmp" \
    --mixture-limit 75 --bwa-version "$bwa_v" --samtools-version "$sam_v"
rm -f a.pileup
gzip -n -c masked.fa > "$out/$a.masked.fa.gz.tmp"
mv "$out/$a.mask.tsv.tmp" "$out/$a.mask.tsv"
mv "$out/$a.masked.fa.gz.tmp" "$out/$a.masked.fa.gz"
cd "$out"; rm -rf "$tmp"
