# Mixture calibration on real reads (issue 84)

Spec issue 81 (rules 6 and 7), record 0017. Two parts:

1. **Real-read run** (`run_one.sh`, `run_queue.sh`, `summarise.py`, `queue.tsv`).
   `cast mask` on the own reads of 906 public genomes. It checks that `cast mask`
   gives the stored PR 74 masks base for base (rule 6) and the same mixed counts as
   `mixcheck.sh` (rule 7 on real data). It measures mixed positions per Mb per species.
2. **Known-truth mixtures** (`mix/`). Reads of two real isolates, mixed at a known
   minor fraction and depth, show how often a mix is counted, and what the mix does to
   CAST d to each parent.

## Tools

Pinned in `pixi.toml` (and `mix/pixi.toml`, which adds seqtk 1.4): bwa 0.7.17,
samtools 1.19.2, sra-tools 3.0.3. These are the versions of the PR 74 mask run, so
rule 6 compares like with like. seqtk 1.5 cannot share an environment with
samtools 1.19.2 (zlib versions); seqtk 1.4 can. Install pixi, then
`pixi install` in each folder.

## Method, real-read run

Per genome (`run_one.sh SET ACC RUN ASM_DIR OUT_DIR`):

1. Reads: the SRA file from the NCBI SRA open-data bucket, then `fasterq-dump`. When
   the bucket lacks the run, or `fasterq-dump` fails (an SRA file stored as
   alignments needs a reference from an NCBI host that this network refuses), the
   ENA fastq files, with resume after a reset.
2. `bwa mem` to the genome's own assembly; `samtools mpileup -a -B -q 1 -Q 0 -d 0`.
3. On that pileup: `cast mask` (masked assembly and report) and
   `analysis/nanopore/scripts/mask.py`; the two masked assemblies must be the same
   file.
4. An independent count of mixed positions: the awk rule of
   `analysis/phe_replay/mixcheck.sh` on a second pileup
   (`samtools mpileup -B -q 1 -Q 20 -d 0`).
5. Set `phe146`: the masked assembly is compared with the stored PR 74 mask
   (`/mnt/project-files/data/phe146-masked`), and the `cast profile` hashes of both
   are written.

Reads: all reads for PHE and UK genomes (as the PR 74 run). Concordance genomes
are thinned to 1,500,000 read pairs (every k-th pair, never a prefix), as in the
concordance study.

Sets (`queue.tsv`, 906 genomes): S. Enteritidis UK returning-outbreak set (250 plus
the 3 genomes of `UK_RETURNS.md` section 4, run first), PHE 146 QC set, PHE 525 (the
375 not in the 146), and the concordance genomes with reads: M. tuberculosis 46,
K. pneumoniae 31, S. pneumoniae 58. The other four concordance species had no
mapped reads in that study and are not here.

Reproduce:

```
python3 -I ../m3_dominant_clone/download.py queue.tsv WORK/asm 8
pixi run bash -c "./run_queue.sh queue.tsv WORK/asm WORK/out 2"
python3 -I summarise.py queue.tsv WORK/out results
python3 -I proposed_limits.py results/genomes.tsv mix/results/limits.tsv results/proposed_limits.tsv
```

A genome with `WORK/out/<acc>.result.tsv` is skipped on a rerun.

## Method, known-truth mixtures

`mix/pairs.tsv` names 8 parent pairs (one close, one far per species; reason for
each choice in the file). For each pair, A (majority) and B (minor) reads are drawn
with `seqtk sample -s 20261214` so that B's share of bases is p in 0.05, 0.10,
0.15, 0.20, 0.30, 0.50 and the total depth on A's assembly is D in 30, 60, 120.
Each mixture is mapped to A's own assembly and masked as above. The count is also
made with a 10% to 90% window (same awk rule, wider bounds), for the open question
of the counting threshold. d and n are from `cast dist` against the parents masked
with their own full reads.

```
cd mix
pixi run bash run_mix.sh          # WORK = /home/user/work/mixarm in the script
python3 -I summarise_mix.py pairs.tsv WORK WORK/res
```

## Results

Run ended 2026-12-15 02:03 UTC: 906 of 906 genomes (`results/`), 144 of 144
mixtures (`mix/results/`). Every number below comes from these tables.

### Rule 6: `cast mask` against the stored PR 74 masks (`results/parity.tsv`)

- PHE 146: 144 of 146 masked assemblies are byte-identical to the stored masks,
  and their `cast profile` hashes are equal.
- All 906: `cast mask` equals `mask.py` in 767 genomes and differs in 139.
- The 139 differences have one cause. Each of the 139 has whole contigs with no
  mapped reads (`positions_not_in_pileup` > 0), and none of the 767 has any. `cast
  mask` writes N on these contigs (no read support). `mask.py` and the stored masks
  leave them unmasked. Checked by hand on GCA_062081809.1: 3 contigs, 41,823 bp.
- So `cast mask` is correct, and the PR 74 and PR 80 masks kept unsupported
  sequence in 2 of 146 PHE genomes (and 62 of 250 UK genomes). In concordance
  genomes (61 of 135), thinning to 1,500,000 pairs adds to the count.
- samtools 1.19.2 `mpileup -a` writes N or another base than the assembly at
  positions with no reads (GCA_006632225.1, GCA_008050695.1). `cast mask` now skips
  the base check at depth 0; such a position is masked for depth.

### Rule 7: mixed counts on real reads

- The `cast mask` mixed count equals the independent `mixcheck` count in 906 of
  906 genomes.
- The 3 UK genomes of `UK_RETURNS.md` section 4 give 495, 161 and 76 mixed
  positions (105.4, 35.4 and 16.2 per Mb), as reported before.

Mixed positions per Mb, 20% to 80% window (`results/species.tsv`):

| species | n | median | q95 | q99 | max | median depth |
|---|---|---|---|---|---|---|
| S. Enteritidis (PHE + UK) | 771 | 26.1 | 40.7 | 58.7 | 437.8 | 51 |
| M. tuberculosis | 46 | 30.2 | 115.9 | 346.4 | 479.9 | 48 |
| K. pneumoniae | 31 | 24.9 | 40.7 | 44.0 | 45.3 | 44 |
| S. pneumoniae | 58 | 96.3 | 203.1 | 479.6 | 795.8 | 73 |

### Low read support

5 genomes have tested positions on less than 50% of their bases (1 Enteritidis,
3 TB, 1 pneumococcus; median tested depth 22 to 26). Three of them have the
highest count of their species (TB 479.9 and 183.2, pneumococcus 795.8 per Mb).
A per-Mb count from a small, depth-biased part of the genome is not a measure of
mixture. Without these 5, the maxima are TB 117.5 and pneumococcus 241.0.

### Known-truth mixtures (`mix/results/limits.tsv`)

Clean parents (20% to 80% window, per Mb): Enteritidis 15 to 22, TB 12 to 35,
K. pneumoniae 30 to 45, pneumococcus 124 to 139. The 10% to 90% window gives 1.6 to
1.9 times these values.

- Far pairs (481 to 617 SNPs). With the 20% to 80% window, the count is at least 2
  times background from p 0.15 to 0.20 at all depths. With the 10% to 90% window,
  the count is 3.5 to 4 times background from p 0.10, and changes less with depth.
- The mix stays at d 0 or 1 to A (the majority parent) in all far mixes. d to B (the
  minor parent) is 248 to 599 at p 0.05 to 0.10, 3 to 86 at p 0.20, 0 to 23 at
  p 0.30, and 0 to 4 at p 0.50.
- A far mix comes within 10 SNPs of B only from p 0.20 (one TB mix) and mostly
  from p 0.30. These are the mixes that can join two unrelated clusters at t5 or
  t10. Every one of them has a 20% to 80% count of at least 110 per Mb (TB),
  164 (Enteritidis), 438 (K. pneumoniae) and 827 (pneumococcus).
- Close pairs (3 to 33 SNPs) are never counted above background, in either
  window, at any p or depth. d to B falls to 0 from p 0.20 to 0.30. A close mix can
  therefore bridge two clusters up to about 33 SNPs apart at t2 or t5, and no
  count of mixed positions can show it.

### Limits (`proposed_limits.py`, `results/proposed_limits.tsv`)

Chosen on 2026-12-15 for record 0017: keep the 20% to 80% window (rule 7), use the
limits below, and flag a genome with tested positions on less than 50% of its
bases. The limits for TB, K. pneumoniae and pneumococcus are provisional. The
Salmonella limit comes from S. Enteritidis only. Limit per Mb, 20% to 80% window,
for genomes with tested positions on at least 50% of their bases:

| species | limit | real genomes over limit | far mixes p >= 0.20 counted | close mixes counted |
|---|---|---|---|---|
| S. Enteritidis | 75 | 2 of 770 | 9 of 9 | 0 of 18 |
| M. tuberculosis | 100 | 2 of 43 | 8 of 9 | 0 of 18 |
| K. pneumoniae | 100 | 0 of 31 | 9 of 9 | 0 of 18 |
| S. pneumoniae | 300 | 0 of 57 | 9 of 9 | 0 of 18 |

### Limits of this study

- One far and one close pair per species. TB, K. pneumoniae and pneumococcus
  have 31 to 58 real genomes each. The limits for these three are provisional.
- The real run has the 20% to 80% count only. The background of the 10% to 90%
  window on real genomes is known from the 16 clean parents only.
- Concordance genomes were thinned to 1,500,000 read pairs; the count changes
  with depth (for example se_far p 0.15: 58, 47 and 41 per Mb at 30x, 60x, 120x).
- Mixtures of reads from two runs are not the same as a mixed culture (no shared
  library, no growth bias).
