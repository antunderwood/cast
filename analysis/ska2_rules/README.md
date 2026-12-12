# CAST against SKA2 plus the same cluster rules; bracket alignment; syncmer brackets

Report: REPORT.md in this folder.
Data: the 146 PHE S. Enteritidis QC genomes of analysis/phe_replay, masked with
their own reads by ../phe_replay/mask_one.sh with KEEP_MASKED=1 (about 3.5 h on
4 cores, 4 genomes in parallel). Truth: Snippy distance from
../phe_replay/results/masked/dist_agree.tsv.

Steps (WORK = a folder outside the repo):

1. Masked assemblies: `KEEP_MASKED=1 mask_one.sh ACC RUN WORK/asm WORK/masked` per genome.
2. SKA2 0.5.1 (`cargo install ska --version 0.5.1 --locked`): `ska build -k 31 -f list.tsv -o ska`,
   then `ska distance --min-freq 0`, on the masked and on the raw assemblies.
3. CAST d: `cast dist` on the masked profiles (the exclusion study table
   phe146_masked/pairs.tsv holds the same values; checked on sample pairs).
4. `rules.py ORDER PAIRS OUT`: leader, nearest-neighbour and merged rules on any
   distance table. Checked: with CAST d it reproduces every number of
   ../phe_replay/results/masked/cmp_snap/rules_per_level.tsv.
5. `score.py`: the rules against SnapperDB, wgMLST (single linkage on
   dist_agree allele distances) and Snippy -> results/rules_score.tsv.
6. `r2_pairs.py` (record 0009 prototype, ../flank_rescue/rescue.py) on the 6,555
   pairs within 25 SNPs -> results/bracket_alignment_pairs.tsv. Set R2_CACHE to
   a folder to keep one profile per genome on disk (about 100 MB each).
7. `bracket_test.py` with SYNCMER="15,7,3;21,11,5;31,15,7;31,7,3;31,5,2" on 30
   random pairs (seed 20261212) -> results/syncmer_sweep.tsv (dnadiff, exact
   CAST, record 0009, syncmer brackets). `syncmer_brackets.py` is the syncmer
   prototype.
8. `trace_pair.py`: copy number of each SKA2-only SNP's flanks in the raw
   assemblies -> results/ska2_only_trace.tsv (15 random pairs, seed 7).

results/pair_distances.tsv: CAST, CAST filtered, SKA2 masked, SKA2 raw and Snippy
d for the 6,555 pairs.

Python prototypes for a study; not the implementation (CLAUDE.md: Rust).
