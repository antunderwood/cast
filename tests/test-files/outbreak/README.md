# Outbreak tools test files: hand-written read pileup (issue 83)

These files are the input of `tests/feedback_outbreak.rs` for `cast mask`. The
expected mask and mixture result of every position is worked out by hand below,
from the rules of SPEC 7.2 (record 0007, agreement rule) and record 0017 (mixed
position). The code does not make them.

Make the files again with:

```
python3 tests/test-files/outbreak/make_pileup.py tests/test-files/outbreak
```

| File | What it is |
| --- | --- |
| `asm.fa` | 2 contigs: `ctg1` (30 bases on 2 lines, an N at position 20, a description after the name) and `ctg2` (6 bases in lowercase) |
| `asm.pileup` | text as `samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa own.bam` writes it: every position, 1-based, one BAM |
| `asm.q20.pileup` | the same reads without the bases of quality under 20, as `-Q 20` writes them; only for the cross-check with the awk rule of `analysis/phe_replay/mixcheck.sh` |

## Rules used for the hand count

- **Depth** (mask): every read at the position, deletions (`*`) included, all base
  qualities. Read start marks (`^` plus one mapping-quality character), read end
  marks (`$`) and the bases of insertion and deletion marks (`+2AC`, `-3GGT`) are
  not reads.
- **Masked, low depth**: depth under 10.
- **Masked, disagree**: depth 10 or more, and under 90% of the reads carry the
  assembly base (`.` or `,`).
- **Tested for mixture**: 20 or more reads of base quality 20 or more, deletions not
  counted.
- **Mixed**: tested, and the fraction of those reads that do not carry the assembly
  base is from 0.20 to 0.80 (both ends included). This is the rule of `mixcheck.sh`.
  It is not the fraction of the second most common base: where no read carries
  the assembly base (ctg1 7, an assembly error) the fraction is 1.0 and the
  position is not mixed.

Base quality: `?` = 30, `5` = 20, `4` = 19, `+` = 10, `&` = 5.

## Hand count

R = reads with the assembly base, X = reads with another base, D = deletions. All
reads have base quality 30 unless the row says otherwise.

| Position | Reads | Depth | Mask | High-quality reads (R, X) | Tested | Non-assembly fraction | Mixed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| ctg1 1 | 30 R | 30 | kept | 30, 0 | yes | 0 | no |
| ctg1 2 | none | 0 | low depth | 0, 0 | no | | no |
| ctg1 3 | 9 R | 9 | low depth | 9, 0 | no | | no |
| ctg1 4 | 10 R | 10 | kept | 10, 0 | no | | no |
| ctg1 5 | 9 R, 1 X | 10 | kept (0.90) | 9, 1 | no | | no |
| ctg1 6 | 8 R, 2 X | 10 | disagree (0.80) | 8, 2 | no | | no |
| ctg1 7 | 25 X (assembly error: every read disagrees) | 25 | disagree (0.00) | 0, 25 | yes | 1.00 | no |
| ctg1 8 | 15 R, 15 X | 30 | disagree | 15, 15 | yes | 0.50 | **yes** |
| ctg1 9 | 81 R, 19 X | 100 | disagree (0.81) | 81, 19 | yes | 0.19 | no |
| ctg1 10 | 80 R, 20 X | 100 | disagree | 80, 20 | yes | 0.20 | **yes** |
| ctg1 11 | 20 R, 80 X | 100 | disagree | 20, 80 | yes | 0.80 | **yes** |
| ctg1 12 | 19 R, 81 X | 100 | disagree | 19, 81 | yes | 0.81 | no |
| ctg1 13 | 20 R, 10 X at quality 10 | 30 | disagree (0.67) | 20, 0 | yes | 0 | no |
| ctg1 14 | 16 R, 4 X at quality 20, 5 X at quality 19 | 25 | disagree (0.64) | 16, 4 | yes | 0.20 | **yes** |
| ctg1 15 | 15 R, 4 X, 3 X at quality 5 | 22 | disagree (0.68) | 15, 4 | no (19) | | no |
| ctg1 16 | 20 R, 3 D | 23 | disagree (0.87) | 20, 0 | yes | 0 | no |
| ctg1 17 | 12 R with read start and end marks | 12 | kept | 12, 0 | no | | no |
| ctg1 18 | 9 R with insertion and deletion marks (one of 12 bases), 1 X | 10 | kept (0.90) | 9, 1 | no | | no |
| ctg1 19 | 12 R (reverse strand), 2 X | 14 | disagree (0.86) | 12, 2 | no | | no |
| ctg1 20 | 15 X (assembly base is N) | 15 | disagree (0.00) | 0, 15 | no | | no |
| ctg1 21 to 25 | 20 R each | 20 | kept | 20, 0 | yes (5) | 0 | no |
| ctg1 26 to 30 | 12 R each | 12 | kept | 12, 0 | no | | no |
| ctg2 1 | 20 R | 20 | kept | 20, 0 | yes | 0 | no |
| ctg2 2 | 10 R, 10 X | 20 | disagree | 10, 10 | yes | 0.50 | **yes** |
| ctg2 3 | none | 0 | low depth | 0, 0 | no | | no |
| ctg2 4, 5 | 12 R each | 12 | kept | 12, 0 | no | | no |
| ctg2 6 | 30 R | 30 | kept | 30, 0 | yes | 0 | no |

Totals:

- Bases: 36. Masked: 17 (low depth 3: ctg1 2, ctg1 3, ctg2 3; disagree 14: ctg1 6
  to 16, 19, 20 and ctg2 2). Not masked: 19.
- Tested for mixture: 18 (ctg1 1, 7 to 14, 16, 21 to 25; ctg2 1, 2, 6). Mixed: 5
  (ctg1 8, 10, 11, 14; ctg2 2).
- Mixed positions per Mb of tested positions: 5 x 1,000,000 / 18 = 277,777.778.
- Median depth of the tested positions (reads of quality 20 or more, deletions not
  counted; the lower middle value): 10 positions at 20 (ctg1 13, 14, 16, 21 to 25;
  ctg2 1, 2), 1 at 25, 3 at 30, 4 at 100. The 9th of 18 values is 20.
- Tested positions whose assembly base is not A, C, G or T: 0 (ctg1 20 has 15 reads).

Masked FASTA (all bases in uppercase, as `mask.py` writes them; header is the
first word of the name):

```
>ctg1
ANNTTNNNNNNNNNNNATNNAGCTAGGTCA
>ctg2
ANNTAC
```

## Independent checks

- `analysis/nanopore/scripts/mask.py` (agreement rule) on `asm.pileup` gives this
  masked FASTA. Its output is kept in `tests/expected/outbreak/mask_py_agreement.fa`:

  ```
  python3 analysis/nanopore/scripts/mask.py tests/test-files/outbreak/asm.fa \
      tests/expected/outbreak/mask_py_agreement.fa < tests/test-files/outbreak/asm.pileup
  ```

  (stdout is its literal major-allele rule, which keeps the assembly error at
  ctg1 7; it is not used.)
- The awk rule of `analysis/phe_replay/mixcheck.sh` on `asm.q20.pileup` prints
  `mixed 5 of 18`.

## Report columns and behaviour beyond `mask.py`

The report (`#cast_mask_report<TAB>1`, one header row, one value row) has the
columns of spec issue 81 section 3.2 plus `spec_version`, `unmasked_bases`,
`positions_not_in_pileup`, `median_tested_depth` and `tested_non_acgt_assembly`.
`mixed_per_mb` and `median_tested_depth` are `NA` when no position was tested;
`mixture_limit` is `NA` when no limit was given, and is written as a number
(`250000.0` becomes `250000`). The flag compares the unrounded values.

Where `cast mask` differs from `mask.py`:

- A position that the pileup does not list is masked and counted as low depth
  (also in `positions_not_in_pileup`), with a warning. `samtools mpileup -a` omits
  contigs with no read at all (`-aa` lists them), so on real data such contigs
  are masked whole by `cast mask` and kept by `mask.py`.
- A line is refused when: its contig is not in the assembly; its position is 0,
  past the contig end or repeated; its base differs from the assembly base (an N
  in the pileup matches any base that is not A, C, G or T); it does not have
  exactly 6 columns (one BAM); the reads in the bases column differ in number from
  the depth column or the qualities; a mark is malformed. An empty pileup is
  refused. `mask.py` crashes on some of these and uses the others.
- `#` (reverse-strand deletion, samtools `--reverse-del`) is a deletion and `>`/`<`
  (reference skips) are not reads of a base: all count in the mask's depth and
  not in the mixture test. `mixcheck.sh` counts them as another base. Neither
  appears in default samtools text from bwa mem reads.
- The mask's depth counts every base quality and both mates of an overlapping
  pair, as `mask.py` does.
