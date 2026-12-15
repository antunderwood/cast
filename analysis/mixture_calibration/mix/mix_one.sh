#!/usr/bin/env bash
# Known-truth mixture arm (issue #84): one in-silico mixture.
# Usage: mix_one.sh PAIR_ID P D   (P: minor fraction of bases, D: target depth)
#
# Parents A (majority) and B (minor) come from pairs.tsv; both must have been
# prepared by prep_parent.sh. Read pairs are drawn from A's and B's own reads
# with `seqtk sample -s 20261214` (same seed on R1 and R2, so mates stay
# paired; a random draw over the whole file, never a prefix) so that B's share
# of the bases is P and the total is D x (length of A's assembly). When a
# parent has too few bases, D is lowered for both parents, P is kept, and the
# achieved depth is recorded. The mixture is mapped to A's own assembly and
# masked exactly as a parent (lib.sh map_mask: same bwa and mpileup commands as
# run_one.sh, cast mask, the 20-80% and 10-90% awk counts, cast profile); the
# masked mixture is compared with masked A and masked B by cast dist.
# Writes $W/out/PAIR_pP_DD.result.tsv last (checkpoint: rerun skips it).
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
source "$here/lib.sh"
pair=$1 p=$2 D=$3
id=${pair}_p${p}_D${D}
out=$W/out; mkdir -p "$out" "$W/tmp"
[[ -s $out/$id.result.tsv ]] && exit 0
read -r sp a b dab nab < <(awk -F'\t' -v k="$pair" '$2==k{print $1, $4, $6, $8, $9}' "$here/pairs.tsv")
[[ -n ${a:-} ]] || { echo "$pair: not in pairs.tsv" >&2; exit 1; }
for x in "$a" "$b"; do
    [[ -s $W/parents/$x.result.tsv ]] || { echo "$id: parent $x not prepared" >&2; exit 1; }
done
asm=$(asm_index "$a")
L=$(awk -F'\t' '$1=="assembly_length"{print $2}' "$W/parents/$a.result.tsv")
bA=$(awk -F'\t' '$1=="bases"{print $2}' "$W/reads/$a.reads.tsv")
bB=$(awk -F'\t' '$1=="bases"{print $2}' "$W/reads/$b.reads.tsv")
# achievable depth with P kept, then the fraction of each parent's reads to draw
read -r Dach fA fB < <(awk -v p="$p" -v D="$D" -v L="$L" -v bA="$bA" -v bB="$bB" 'BEGIN{
    d=D; mA=bA/((1-p)*L); mB=bB/(p*L); if(mA<d)d=mA; if(mB<d)d=mB;
    fA=(1-p)*d*L/bA; fB=p*d*L/bB; printf "%.4f %.8f %.8f\n", d, fA, fB}')
wd=$W/tmp/mix_$id; rm -rf "$wd"; mkdir -p "$wd"
draw() {  # fastq.gz frac -> stdout
    if awk -v f="$2" 'BEGIN{exit !(f>=0.99999999)}'; then gzip -dc "$1"
    else seqtk sample -s "$SEED" "$1" "$2"; fi
}
for r in 1 2; do
    draw "$W/reads/${a}_$r.fq.gz" "$fA" > "$wd/A_$r.fq"
    draw "$W/reads/${b}_$r.fq.gz" "$fB" > "$wd/B_$r.fq"
done
read -r nA1 sA1 < <(seqtk size "$wd/A_1.fq"); read -r nA2 sA2 < <(seqtk size "$wd/A_2.fq")
read -r nB1 sB1 < <(seqtk size "$wd/B_1.fq"); read -r nB2 sB2 < <(seqtk size "$wd/B_2.fq")
[[ $nA1 == "$nA2" && $nB1 == "$nB2" ]] || { echo "$id: mates out of step after sampling" >&2; exit 1; }
cat "$wd/A_1.fq" "$wd/B_1.fq" > "$wd/r1.fq"; cat "$wd/A_2.fq" "$wd/B_2.fq" > "$wd/r2.fq"
rm -f "$wd"/A_?.fq "$wd"/B_?.fq
pre=$wd/mix
map_mask "$asm" "$wd/r1.fq" "$wd/r2.fq" "$wd" "$pre"
rm -f "$wd/r1.fq" "$wd/r2.fq"
read -r dA nA dfA nfA < <(dist_dn "$pre.castp" "$W/parents/$a.castp")
read -r dB nB dfB nfB < <(dist_dn "$pre.castp" "$W/parents/$b.castp")
read -r dP nP dfP nfP < <(dist_dn "$W/parents/$a.castp" "$W/parents/$b.castp")
basesA=$((sA1 + sA2)) basesB=$((sB1 + sB2))
{
    printf 'species\t%s\npair\t%s\nA\t%s\nB\t%s\n' "$sp" "$pair" "$a" "$b"
    printf 'd_AB_unmasked\t%s\nn_AB_unmasked\t%s\n' "$dab" "$nab"
    printf 'd_AB\t%s\nn_AB\t%s\nd_AB_filtered\t%s\nn_AB_filtered\t%s\n' "$dP" "$nP" "$dfP" "$nfP"
    printf 'p_target\t%s\nD_target\t%s\nD_planned\t%s\n' "$p" "$D" "$Dach"
    printf 'frac_drawn_A\t%s\nfrac_drawn_B\t%s\nseed\t%s\n' "$fA" "$fB" "$SEED"
    printf 'pairs_A\t%s\npairs_B\t%s\nbases_A\t%s\nbases_B\t%s\n' "$nA1" "$nB1" "$basesA" "$basesB"
    awk -v bA="$basesA" -v bB="$basesB" -v nA="$nA1" -v nB="$nB1" -v L="$L" 'BEGIN{
        printf "p_achieved\t%.4f\nD_achieved\t%.2f\n", bB/(bA+bB), (bA+bB)/L;
        printf "read_len_A\t%.1f\nread_len_B\t%s\n", bA/(2*nA), (nB>0? sprintf("%.1f", bB/(2*nB)) : "NA")}'
    printf 'assembly_length_A\t%s\n' "$L"
    for k in positions_tested median_tested_depth mixed_positions mixed_per_mb masked_bases masked_low_depth masked_disagree; do
        printf '%s\t%s\n' "$k" "$(report_get "$pre.mask.tsv" "$k")"
    done
    cat "$pre.counts.tsv"
    awk -F'\t' '$1=="mixed_10_90"{m=$2} $1=="mixcheck_tested"{t=$2} END{printf "mixed_10_90_per_mb\t%.3f\n", (t>0? m/t*1e6 : 0)}' "$pre.counts.tsv"
    printf 'd_mix_A\t%s\nn_mix_A\t%s\nd_mix_A_filtered\t%s\nn_mix_A_filtered\t%s\n' "$dA" "$nA" "$dfA" "$nfA"
    printf 'd_mix_B\t%s\nn_mix_B\t%s\nd_mix_B_filtered\t%s\nn_mix_B_filtered\t%s\n' "$dB" "$nB" "$dfB" "$nfB"
    printf 'profile_hash_mix\t%s\n' "$(sed -n 's/^profile_hash\t//p' "$pre.profile.txt")"
    tool_versions
} > "$out/$id.result.tsv.tmp"
cp "$pre.mask.tsv" "$out/$id.mask.tsv"
mv "$out/$id.result.tsv.tmp" "$out/$id.result.tsv"
rm -rf "$wd"
