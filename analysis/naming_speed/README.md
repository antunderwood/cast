# Naming speed (issue 89)

- Date: 2026-12-14. Asked by: Ant.
- Question: `cast name build` cost about 1 CPU-second per genome pair in the PHE replay. July 2014 (185 new genomes) took 4.3 h on 4 cores. Where does the time go, and can it be made faster with no change to any name, record or bridge?
- Answer: the recombination filter (SPEC 4) was about 85% of the cost. It sorted the 4.7 million shared sites of each pair twice. It now uses a position order that each profile makes once. The median time of one comparison fell from 950 ms to 19 ms. July 2014 now takes 5.9 min instead of 4.3 h. The outputs are byte-identical.

## 1. What this means for outbreak calls

1. **Nothing changes in the names.** Labels, founder tables, records (with every `d` and `n`) and the bridges view are the same bytes as before. The change is in how the filter finds its windows, not in what it finds.
2. **A month of a dense outbreak now names in minutes.** July 2014 of the PHE replay (the egg outbreak peak) takes 5.9 min on 4 cores (911 CPU-s).
3. **The cost still grows with the database.** Each new genome is still compared with every earlier genome, because the records list every earlier genome within 250 SNPs (SPEC 7.4). See section 5 for what this means at national scale.

## 2. Where the time went (measured)

One pair of July 2014 genomes, about 4.7 million sites each, `examples/name_cost.rs`, one thread:

| Step | Time |
|---|---|
| Read the profile file (75 MB) | 35 ms |
| Read and parse | 100 to 120 ms |
| Profile hash check | 80 ms |
| Merge of the two site lists (`d`, `n`) | 16 to 22 ms |
| Recombination filter, before | 900 to 1,300 ms |
| Recombination filter, after | 19 to 27 ms |

A naming run reads each earlier profile once for each block of new genomes (SPEC 7.9), so the read, parse and hash cost about 5 ms for each pair. Disk reads were not the main cost.

## 3. What changed

- `src/recomb.rs`: the filter needs the shared sites of each isolate in the order of their positions. Before, it sorted them for every pair. Now each profile makes its position order once (`PositionOrder`: the sites by position, and the place of each site). The place of a shared site among the shared sites is its place in the profile, minus the sites before it that the other isolate does not have. So the filter works from two short lists only: the sites that only one isolate has, and the differences. Its cost no longer grows with the shared sites.
- `src/name.rs`: the profiles of a block and of a window are read on the threads, and the position order is made on the thread that reads the profile.
- Memory: a profile in memory now takes 32 bytes for each site, not 24 (the position order). One comparison now needs about 0.4 profiles of working memory, not 2.7. On the hand-built set the peak falls (`tests/name_memory.rs`). On July 2014 the peak was 10.4 GB with 70 profiles in memory, against 8.8 GB for the old build on the same inputs.
- `docs/SPEC.md` 7.9: memory and read text. No rule of the spec changes.

## 4. Why the output cannot change

The old filter, for each isolate: sort the shared sites by position; count the differences in windows of `w` shared sites from each difference, stopping at contig ends; mark every site of a window with at least `T` differences. Then it unions the marks of the two isolates and counts.

The new filter computes the same three things:

1. **The order.** The position order of all the sites of a profile, restricted to the shared sites, is the sorted order of the shared sites. Positions in one profile are distinct, so the order is total.
2. **The ranks.** The rank of a shared site in that order equals its place among all sites minus the number of unshared sites before it. The ranks of the differences and of the contig starts come from this formula. So the windows, the counts of differences in them (by binary search, in place of a running sum) and the contig limits are the same.
3. **The union.** Both filters union the marked sites of the two isolates. The old filter matched them by their shared-site index; the new one matches them by site identifier. Each shared site has one identifier, so the two unions are equal.

Two cases fall back to the old method, so no input can give another answer: a profile with more than 4,294,967,295 sites, and a profile file in which two sites have the same position (`cast profile` never writes one, but `read_profile` does not check it).

Tests:

- `src/recomb.rs` `position_order_matches_sorting`: the new filter equals the old one on 10,000 random pairs (short windows, many contigs, sparse positions, a shared position), in both argument orders. 2,000 or more of them mask sites. Four planted errors in the new code each made it fail: a window not cut at the contig end, `>` for `>=`, unshared sites not skipped in the range walk, and an off-by-one in the rank formula.
- `dense_and_sorted_orders_agree`: the two ways to make the position order agree.
- The full test suite and `scripts/run_parity.sh` (the Python reference of the filter on the 1,770 simulated pairs, tolerance 0) pass.
- `examples/pair_times.rs`: on 200 random pairs of June and July 2014 genomes, old and new values are equal (18 of the 200 pairs mask sites).
- PHE to July 2014, section 5: the old and the new build write the same bytes.

## 5. Benchmark: PHE S. Enteritidis to July 2014

Inputs: the 284 PHE genomes with a sample date up to July 2014, 12 monthly snapshots (`setup.sh`). These are the NCBI assemblies without the read mask: the masked profiles of the replay were not kept. So the distances are not those of the replay, but each comparison does the same work. 4 threads, at most 70 profiles in memory, as in the replay (`bench.sh`).

| Month (new genomes) | Replay (masked) | Old build, here | New build, here |
|---|---|---|---|
| 2014-06 (63) | 41 min | 20.8 min wall, 4,260 CPU-s, 8.7 GB | 0.7 min wall, 125 CPU-s, 10.3 GB |
| 2014-07 (185) | 4.3 h | 3 h 40 min wall, 43,220 CPU-s, 8.8 GB | 5.9 min wall, 911 CPU-s, 10.4 GB |

July 2014 holds 35,520 comparisons (185 by 99 earlier genomes, and 17,205 inside the month with self). The new build costs 25.7 CPU-ms for each, reads included. Median time of the filtered comparison alone (`pair_times.tsv`, 200 random pairs, one thread): 950 ms before, 19.4 ms after (90th centile 22 ms, largest 28 ms).

Byte check: for every month, the founder table, the records and the merged view (view, groups, joins) of the old and the new build are identical, for all 12 months (2012-02 to 2014-07). The July 2014 records have SHA-256 4907b2a9d6441cd8d38c31d7b8f3de0c9c292fb5f8be244cb266805c4e244a86 from both builds. So July 2014 costs 47 times less CPU (43,220 to 911 CPU-s): 1.22 to 0.026 CPU-s for each pair, reads included. GNU time output: `times/`.

Steps between the two: fix 1 (position order, rank by a pass over each profile) gave 60 ms per pair and July 2014 in 15.6 min; fix 2 (only unshared sites and differences) 19 ms; fix 3 (parallel reads) took the wall time from 8.3 to 5.9 min. All three wrote the same bytes.

## 6. National scale (estimate, not measured)

At 25.7 CPU-ms per pair, a new genome costs 25.7 CPU-s for each 1,000 earlier genomes of its species. With 50,000 earlier genomes, that is about 21 CPU-min per new genome; 1,000 new genomes a day would need about 15 cores at all times. At that size the profile reads also cost: each block reads every earlier profile once (about 75 MB each on disk, so 3.75 TB for 50,000). These numbers are a linear projection from one month of one serovar.

Ways to go further, not done here:

- **Smaller profiles on disk and in memory.** A profile stores 16 bytes per site; most of it repeats between genomes of one species. This changes only how profiles are stored and read.
- **Fewer comparisons.** No exact narrowing is possible while records list every earlier genome within 250 SNPs: the filtered `d` is not a metric (each pair has its own shared sites and its own masked windows), so no triangle rule can skip a pair safely. Narrowing needs a spec change, for example bridge lists only at t25 and below. That is a choice for Ant.

## Reproduce

```
cargo build --release
analysis/naming_speed/setup.sh WORK
analysis/naming_speed/bench.sh target/release/cast OUT_NEW WORK
# the build before issue 89, for the byte check: check out its commit, build, then
analysis/naming_speed/bench.sh OLD_CAST OUT_OLD WORK
cargo build --release --examples
target/release/examples/pair_times WORK/castp LIST 200 20261214 > pair_times.tsv
```

LIST holds the June and July 2014 accessions: `awk -F'\t' 'NR>1 && $3 ~ /^2014-0[67]/{print $1}' WORK/phe.tsv`.
