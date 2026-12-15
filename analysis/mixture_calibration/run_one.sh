#!/usr/bin/env bash
# Mixture calibration for one genome (issue #84, spec #81 rules 6 and 7).
#
# Usage: run_one.sh SET ASM_ACC RUN ASM_DIR OUT_DIR
#
# Own Illumina reads mapped to the genome's own assembly with bwa mem, then
# one pileup `samtools mpileup -a -B -q 1 -Q 0 -d 0` (spec #81 section 3.1).
# On that pileup:
#   - `cast mask` writes the masked assembly and the mask report
#     (OUT_DIR/<acc>.mask.tsv, with the mixed-position count);
#   - analysis/nanopore/scripts/mask.py (agreement rule, record 0007) writes its
#     masked assembly; the two must be the same file, byte for byte.
# A second pileup `samtools mpileup -B -q 1 -Q 20 -d 0` goes to the awk rule of
# analysis/phe_replay/mixcheck.sh (independent count of mixed positions).
# SET phe146: the cast mask output is also compared with the stored masked
# assembly of the PR 74 run (/mnt/project-files/data/phe146-masked), and the
# `cast profile` hashes of both are written.
#
# Reads: the run's SRA file from the NCBI SRA open-data bucket, then
# fasterq-dump; when the bucket lacks the run, the ENA fastq files. Reads are
# thinned to MAX_PAIRS pairs (every k-th pair, never a prefix) only when
# MAX_PAIRS > 0 (default 0: all reads, as the PR 74 mask run).
# Writes OUT_DIR/<acc>.result.tsv last (checkpoint: a genome with this file is
# skipped). Reads, BAM and pileups are deleted afterwards.
set -euo pipefail
set_name=$1 a=$2 run=$3
asm=$(cd "$4" && pwd) out=$(cd "$5" && pwd)
here="$(cd "$(dirname "$0")" && pwd)"
root="$(cd "$here/../.." && pwd)"
cast="$root/target/release/cast"
threads=${THREADS:-2}
[[ -s $out/$a.result.tsv ]] && exit 0
mkdir "$out/lock_$a" 2> /dev/null || { echo "$a: held by another worker" >&2; exit 0; }
trap 'rmdir "$out/lock_$a" 2> /dev/null || true' EXIT
tmp=$out/tmp_$a; rm -rf "$tmp"; mkdir -p "$tmp"; cd "$tmp"

thin() {  # in1 in2 -> r1.fq r2.fq (every k-th pair when MAX_PAIRS > 0)
    local max=${MAX_PAIRS:-0} n k
    n=$(( $(wc -l < "$1") / 4 ))
    if (( max > 0 && n > max )); then
        k=$(( (n + max - 1) / max ))
        awk -v k=$k 'int((NR-1)/4) % k == 0' "$1" > r1.fq
        awk -v k=$k 'int((NR-1)/4) % k == 0' "$2" > r2.fq
        rm -f "$1" "$2"
    else
        k=1; mv "$1" r1.fq; mv "$2" r2.fq
    fi
    echo -e "read_pairs\t$n\nkept_every\t$k" > reads.txt
}

ok=0
for i in 1 2 3; do
    if curl -sS --fail -o run.sra "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" 2> /dev/null; then ok=1; break; fi
    sleep $((i * 5))
done
if [[ $ok == 1 ]]; then
    # An SRA file stored as alignments needs its reference from an NCBI host
    # that the network refuses; then fasterq-dump fails and ENA is used.
    fasterq-dump --split-files -e "$threads" -O . ./run.sra > /dev/null 2>&1 || true
    rm -f run.sra
    if [[ -s run_1.fastq && -s run_2.fastq ]]; then
        thin run_1.fastq run_2.fastq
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
        # Resume after a reset (the proxy cuts long ENA transfers).
        for t in $(seq 1 12); do
            curl -sS --fail -C - -o "f$p.fq.gz" "https://$u" && gzip -t "f$p.fq.gz" && break
            gzip -t "f$p.fq.gz" 2> /dev/null && break
            sleep $((t * 5))
        done
        gzip -t "f$p.fq.gz" 2> /dev/null || rm -f "f$p.fq.gz"
        [[ -s f$p.fq.gz ]] || { echo "$a: ENA download failed" >&2; exit 1; }
        gzip -dc "f$p.fq.gz" > "f$p.fastq"; rm "f$p.fq.gz"
    done
    thin f1.fastq f2.fastq
fi

gzip -dc "$asm/$a.fna.gz" > asm.fa
bwa index asm.fa 2> /dev/null
bwa mem -t "$threads" asm.fa r1.fq r2.fq 2> /dev/null | samtools sort -@1 -o a.bam - 2> /dev/null
rm -f r1.fq r2.fq
samtools index a.bam; samtools faidx asm.fa
bwa_v=$( (bwa 2>&1 || true) | sed -n "s/^Version: //p")
sam_v=$(samtools --version | sed -n '1s/^samtools //p')

# Pileup of spec #81 section 3.1, read by both masks.
samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa a.bam 2> /dev/null > a.pileup
"$cast" mask --assembly asm.fa --pileup a.pileup -o cast.fa --report "$out/$a.mask.tsv.tmp" \
    --bwa-version "$bwa_v" --samtools-version "$sam_v" 2> cast_mask.err \
    || { echo "$a: cast mask failed: $(cat cast_mask.err)" >&2; exit 1; }
python3 -I "$root/analysis/nanopore/scripts/mask.py" asm.fa py.fa < a.pileup > /dev/null 2> py.txt
rm -f a.pileup
cmp -s cast.fa py.fa && same_py=yes || same_py=no

# Independent mixed count: the awk rule of mixcheck.sh on its own pileup.
samtools mpileup -B -q 1 -Q 20 -d 0 -f asm.fa a.bam 2> /dev/null | awk '{s=toupper($5); gsub(/\^./,"",s); gsub(/[$*]/,"",s);
 while(match(s,/[+-][0-9]+/)){l=substr(s,RSTART+1,RLENGTH-1)+0; s=substr(s,1,RSTART-1) substr(s,RSTART+RLENGTH+l)}
 n=gsub(/[.,]/,"",s); m=length(s); if(n+m>=20){f=m/(n+m); if(f>=0.2&&f<=0.8){c++} t++}} END{print c+0"\t"t+0}' > mixcheck.txt
rm -f a.bam a.bam.bai

{
    printf 'set\t%s\naccession\t%s\nrun\t%s\n' "$set_name" "$a" "$run"
    cat reads.txt
    printf 'mixcheck_mixed\t%s\nmixcheck_tested\t%s\n' $(cat mixcheck.txt)
    printf 'cast_mask_equals_mask_py\t%s\n' "$same_py"
    if [[ $set_name == phe146 ]]; then
        stored=/mnt/project-files/data/phe146-masked/$a.masked.fa.gz
        gzip -dc "$stored" > stored.fa
        cmp -s cast.fa stored.fa && same_st=yes || same_st=no
        h_cast=$("$cast" profile cast.fa -o cast.castp | sed -n "s/^profile_hash\t//p")
        h_st=$("$cast" profile stored.fa -o stored.castp | sed -n "s/^profile_hash\t//p")
        printf 'cast_mask_equals_stored\t%s\nprofile_hash_cast_mask\t%s\nprofile_hash_stored\t%s\n' \
            "$same_st" "$h_cast" "$h_st"
    fi
} > "$out/$a.result.tsv.tmp"
mv "$out/$a.mask.tsv.tmp" "$out/$a.mask.tsv"
mv "$out/$a.result.tsv.tmp" "$out/$a.result.tsv"
cd "$out"; rm -rf "$tmp"
