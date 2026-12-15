# Shared steps of the known-truth mixture arm (issue #84). Sourced by
# prep_parent.sh and mix_one.sh; run inside the pixi environment of
# mix/pixi.toml (bwa 0.7.17, samtools 1.19.2, sra-tools 3.0.3, seqtk 1.4).
W=${MIXARM_DIR:-/home/user/work/mixarm}
MIX_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$MIX_HERE/../../.." && pwd)"
CAST="$ROOT/target/release/cast"
THREADS=${THREADS:-2}
SEED=20261214
ASM_DIR=${ASM_DIR:-/home/user/work/mix/asm}

tool_versions() {  # one line per tool, TSV
    printf 'bwa_version\t%s\n' "$( (bwa 2>&1 || true) | sed -n 's/^Version: //p')"
    printf 'samtools_version\t%s\n' "$(samtools --version | sed -n '1s/^samtools //p')"
    printf 'seqtk_version\t%s\n' "$( (seqtk 2>&1 || true) | sed -n 's/^Version: //p')"
    printf 'cast_version\t%s\n' "$("$CAST" --version 2>/dev/null || echo NA)"
}

fq_stats() {  # fastq(.gz) -> "reads<TAB>bases"
    seqtk size "$1"
}

# Download the paired reads of RUN to OUT_1.fq.gz / OUT_2.fq.gz (all reads).
# SRA open-data bucket and fasterq-dump first, ENA fastq second (as run_one.sh).
fetch_reads() {
    local run=$1 out=$2 tmp ok=0 i
    tmp=$(mktemp -d "$W/tmp/fetch_${run}_XXXX")
    for i in 1 2 3; do
        if curl -sS --fail -o "$tmp/run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run" 2> /dev/null; then ok=1; break; fi
        sleep $((i * 5))
    done
    if [[ $ok == 1 ]]; then
        # An aligned SRA file (loaded from BAM) needs its reference from NCBI,
        # which this machine cannot reach: fasterq-dump fails, and the ENA
        # fastq files are used instead.
        fasterq-dump --split-files -e "$THREADS" -O "$tmp" "$tmp/run.sra" > /dev/null 2>&1 || ok=0
        rm -f "$tmp/run.sra"
        mv "$tmp/run_1.fastq" "$tmp/f1.fastq" 2> /dev/null || true
        mv "$tmp/run_2.fastq" "$tmp/f2.fastq" 2> /dev/null || true
        [[ -s $tmp/f1.fastq && -s $tmp/f2.fastq ]] || ok=0
        [[ $ok == 1 ]] || rm -f "$tmp"/*.fastq
    fi
    if [[ $ok == 0 ]]; then
        local rep urls u p t
        for t in 1 2 3; do
            rep=$(curl -sS --fail --max-time 120 "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=fastq_ftp" | tail -n 1) && break
            sleep $((t * 30))
        done
        urls=$(echo "$rep" | cut -f2)
        for p in 1 2; do
            u=$(echo "$urls" | tr ';' '\n' | grep "_$p.fastq.gz$" || true)
            [[ -n $u ]] || { echo "$run: no paired ENA fastq" >&2; return 1; }
            # transfers through the proxy are sometimes reset: resume (-C -)
            for t in $(seq 1 12); do
                curl -sS --fail -C - -o "$tmp/f$p.fq.gz" "https://$u" && gzip -t "$tmp/f$p.fq.gz" && break
                gzip -t "$tmp/f$p.fq.gz" 2> /dev/null && break
                sleep $((t * 10))
            done
            gzip -t "$tmp/f$p.fq.gz" || { echo "$run: ENA download of read $p failed" >&2; return 1; }
            gzip -dc "$tmp/f$p.fq.gz" > "$tmp/f$p.fastq"; rm -f "$tmp/f$p.fq.gz"
        done
    fi
    [[ -s $tmp/f1.fastq && -s $tmp/f2.fastq ]] || { echo "$run: no paired reads" >&2; rm -rf "$tmp"; return 1; }
    gzip -1 -c "$tmp/f1.fastq" > "${out}_1.fq.gz.tmp"; gzip -1 -c "$tmp/f2.fastq" > "${out}_2.fq.gz.tmp"
    rm -rf "$tmp"
    mv "${out}_1.fq.gz.tmp" "${out}_1.fq.gz"; mv "${out}_2.fq.gz.tmp" "${out}_2.fq.gz"
}

# bwa index of an accession's own assembly, cached under $W/idx.
asm_index() {  # acc -> prints path of asm.fa
    local a=$1 d=$W/idx/$1
    if [[ ! -s $d/done ]]; then
        rm -rf "$d"; mkdir -p "$d"
        gzip -dc "$ASM_DIR/$a.fna.gz" > "$d/asm.fa"
        bwa index "$d/asm.fa" 2> /dev/null; samtools faidx "$d/asm.fa"
        touch "$d/done"
    fi
    echo "$d/asm.fa"
}

# Map reads to an assembly and apply the read mask, as run_one.sh:
#   bwa mem; samtools mpileup -a -B -q 1 -Q 0 -d 0; cast mask (report);
#   a second pileup -B -q 1 -Q 20 -d 0 into the mixcheck.sh awk rule, which
#   here counts both the 20-80% window (rule of record 0017) and a 10-90%
#   window (same rule, wider bounds); cast profile of the masked assembly.
# Usage: map_mask ASM_FA R1 R2 WORKDIR PREFIX
# Writes PREFIX.mask.tsv, PREFIX.masked.fa, PREFIX.castp, PREFIX.counts.tsv
map_mask() {
    local asm=$1 r1=$2 r2=$3 wd=$4 pre=$5 bwa_v sam_v
    bwa_v=$( (bwa 2>&1 || true) | sed -n 's/^Version: //p')
    sam_v=$(samtools --version | sed -n '1s/^samtools //p')
    bwa mem -t "$THREADS" "$asm" "$r1" "$r2" 2> /dev/null | samtools sort -@1 -T "$wd/sort" -o "$wd/a.bam" - 2> /dev/null
    samtools index "$wd/a.bam"
    samtools mpileup -a -B -q 1 -Q 0 -d 0 -f "$asm" "$wd/a.bam" 2> /dev/null > "$wd/a.pileup"
    "$CAST" mask --assembly "$asm" --pileup "$wd/a.pileup" -o "$pre.masked.fa" --report "$pre.mask.tsv" \
        --bwa-version "$bwa_v" --samtools-version "$sam_v" 2> "$wd/cast_mask.err" \
        || { echo "cast mask failed: $(cat "$wd/cast_mask.err")" >&2; return 1; }
    rm -f "$wd/a.pileup"
    samtools mpileup -B -q 1 -Q 20 -d 0 -f "$asm" "$wd/a.bam" 2> /dev/null | awk '{s=toupper($5); gsub(/\^./,"",s); gsub(/[$*]/,"",s);
 while(match(s,/[+-][0-9]+/)){l=substr(s,RSTART+1,RLENGTH-1)+0; s=substr(s,1,RSTART-1) substr(s,RSTART+RLENGTH+l)}
 n=gsub(/[.,]/,"",s); m=length(s); if(n+m>=20){f=m/(n+m); if(f>=0.2&&f<=0.8){c++} if(f>=0.1&&f<=0.9){c10++} t++}}
 END{print "mixcheck_mixed_20_80\t"c+0; print "mixed_10_90\t"c10+0; print "mixcheck_tested\t"t+0}' > "$pre.counts.tsv"
    rm -f "$wd/a.bam" "$wd/a.bam.bai"
    "$CAST" profile "$pre.masked.fa" -o "$pre.castp" > "$pre.profile.txt"
}

report_get() {  # mask report, column name -> value
    awk -F'\t' -v k="$2" '!/^#/{if(!h){for(i=1;i<=NF;i++)c[$i]=i; h=1; next} print $c[k]}' "$1"
}

dist_dn() {  # two profiles -> "d<TAB>n<TAB>d_filtered<TAB>n_filtered"
    "$CAST" dist "$1" "$2" | awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i; next} {print $c["d"]"\t"$c["n"]"\t"$c["d_filtered"]"\t"$c["n_filtered"]}'
}
