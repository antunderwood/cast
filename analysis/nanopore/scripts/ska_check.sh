#!/bin/bash
# Independent check of d with SKA2 (k=31). SKA2 keeps repeats whose copies share the middle base,
# so small differences from CAST are expected. Usage: ska_check.sh ISO [ISO ...] > results/ska.tsv
export MAMBA_ROOT_PREFIX=${TOOLS:-/home/user/tools}/mamba; MM=${TOOLS:-/home/user/tools}/bin/micromamba
cd ${ONT_ROOT:-/home/user/ont}; T=$(mktemp -d)
echo -e "isolate\tinput\tA\tB\tska_distance\tska_mismatches"
for iso in "$@"; do
  W=work/$iso
  for kind in asm mask; do
    for pair in "ill truth" "ont100 truth" "ont30 truth" "ont100 ill" "ont30 ill"; do
      set -- $pair; a=$1; b=$2
      fa=$W/$a.$kind.fa; fb=$([ $b = truth ] && echo $W/truth.fa || echo $W/$b.$kind.fa)
      [ -s $fa ] && [ -s $fb ] || continue
      printf "%s\t%s\n%s\t%s\n" $a $fa $b $fb > $T/list
      $MM run -n asm ska build -k 31 -f $T/list -o $T/p --threads 2 > /dev/null 2>&1
      r=$($MM run -n asm ska distance $T/p.skf 2>/dev/null | tail -n 1 | cut -f3,4)
      echo -e "$iso\t$kind\t$a\t$b\t$r"
    done
  done
done
rm -rf $T
