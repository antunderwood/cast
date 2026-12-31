# 0009. Count the SNPs between neighbouring shared sites with bracket alignment (R2) in cast:2 (a decision record)

- Status: proposed
- Date: 2026-12-07
- Deciders: Ant
- Kind: scientific

## Context

Exact CAST (SPEC 3) compares only sites whose 15-base flanks are identical in both genomes. Any other variant within 15 bases destroys the site in both genomes, so that SNP is not counted (SPEC 3.1). SKA has the same limit. For random SNPs at outbreak distances the loss is small. For clustered changes it is total: adjacent multi-base changes, a SNP next to an indel, and hypervariable loci.

The flank rescue study (`analysis/flank_rescue/README.md`) compared ways to count these SNPs. All commands below run from `analysis/flank_rescue/`.

1. **Targeted simulations.** R2 counted 100% of SNP pairs 1 to 15 bp apart and 94.2 to 100% of SNPs 2 to 10 bp from an indel. Exact CAST counted 0% of both. R2 made no false SNPs from indels alone (`python3 scenarios.py results/scenarios.tsv`).
2. **PoC population.** R2 changed none of the 703 clonal outbreak pairs. For pairs 51 to 2,000 SNPs apart, filtered `d` equalled truth in 52.9% of pairs (exact CAST: 17.8%) (`python3 poc_population.py DATA results`, then `python3 summarise.py results`).
3. **Real genomes.** On 4 pairs of public closed genomes, R2 found 96.6 to 100% of the MUMmer dnadiff SNPs at the loci that both compare. Exact CAST found 31.9 to 100%. Of 102 R2 calls that dnadiff does not report, 60 sit in stretches that dnadiff does not align and 19 in repeats that dnadiff filters (`real_pairs.py`, `compare_dnadiff.py`, `diagnose_dnadiff.py`).
4. **Invariants.** R2 was symmetric, deterministic, zero against self, and independent of contig orientation and order in every test (`check_units.py`, `check_invariants.py` on 20 PoC pairs, `real_pairs.py` on 4 real pairs).

R2 is not a new algorithm. It is the anchor-and-align method of MUMmer and andi, with CAST sites as anchors. The new part is a definition precise enough that two labs get the same number.

## Options considered

1. Keep exact CAST (`cast:1`). Simplest, and every counted SNP has a site name. Clustered changes stay invisible, so such pairs look closer than they are.
2. R1, ungapped comparison between anchors (as andi). No costs to pin, but it misses every SNP next to an indel and made 535 to 986 false SNPs per 240 nearby insertion-plus-deletion pairs.
3. R2, global alignment between anchors with pinned costs, tie-break and caps. Counts clustered SNPs and SNPs next to indels. Needs both assemblies at comparison time, and adds pinned parameters.
4. R3, tolerant site names (flanks within 1 or 2 mismatches). Works on profiles alone, but counts 0 to 3.7% of SNPs next to an indel.

## Decision

Proposed for `cast:2`. For isolates A and B:

1. Find the shared sites as in SPEC 3. Each is an anchor.
2. A bracket is two anchors that are neighbours in A's order and in B's order, on one contig in each genome, with the same relative strand.
3. Compare the bases between the two anchors in A and in B, with B's bases reverse-complemented when the strand differs. If the two stretches have equal length and differ at 2 bases or fewer, count those differences. Otherwise align them end to end with costs of 10 per mismatch, 12 per gap and 3 per gap base. Take the lowest cost, then the fewest substitutions, then the fewest gaps.
4. Skip a bracket when a stretch is longer than 1,000 bases, when the lengths differ by more than 50, when more than 20% of aligned bases differ, or when a stretch holds an N and the lengths differ.
5. `d` = exact `d` + bracket substitutions. `n` = exact `n` + aligned bases. Report with them: exact `d`, the indel count, and the skipped brackets by reason.
6. Run the recombination filter (SPEC 4 as amended by record 0008) on the compared positions: the shared sites and the substituted bases of the compared brackets, in A's order. The matching bases inside a bracket are not filter items, so the filter's `n` (shared sites plus bracket substitutions) is smaller than the reported `n` (which adds every aligned base). Clarified 2026-12-19 after review: the earlier wording "all compared positions" read as every aligned base, which the code never did.
   The 20% rule of item 4 is a share of the aligned bases and applies to the direct comparison of item 3 as well (code fixed to this wording 2026-12-19).
7. Scope: R2 applies to the direct comparison that confirms a match (SPEC 7.7). Site-keyed sketches, index entries and names (SPEC 5 to 7) stay on exact sites, because a rescued SNP has no site name.
8. The spec version pins the costs, the tie-break order, the caps and the filter variant.

## Consequences

- `d` gains the SNPs where variants cluster. Raw `d` rises a lot across imports, so clusters must use filtered `d` (already the SPEC 4 default).
- R2 `d` is never below exact `d`. A pair can share a name on exact `d` and still fail confirmation on R2 `d`. For an outbreak call that is the safe direction.
- Two base errors within 15 bases now count 2, not 0. The quality mask of record 0007 matters more.
- Confirmation needs both masked assemblies, not profiles alone. This depends on OPEN_QUESTIONS 2 (exchange unit); R2 fits its current lean of assemblies as the archival object.
- SPEC 3.1 changes: the undercount next to other variants remains only at contig ends, over the caps, and in ambiguous alignments. On real data, exact CAST and R2 also overcount where a site pairs two copies of a diverged repeat (4 calls in 4 pairs).
- Tests: property tests for symmetry, self-distance, contig orientation and order, and determinism; SPEC 8 conformance vectors for close SNP pairs, a SNP next to an indel, an insertion plus a deletion, and reversed contigs; a comparison against MUMmer dnadiff on public closed-genome pairs.

## Evidence on indels in the flank (2026-12-29)

Question: how many sites does a pair lose to an indel in a flank, and are they enriched for true differences?
Data: 750 pairs of public draft assemblies, 250 each from three sets (C. jejuni cj300, E. coli ec150, E. coli ec144), drawn in strata of the earlier filtered `d`. Truth 1 is MUMmer 1-to-1 (`show-snps -C`). Truth 2 is minimap2 `-x asm5`. Stratum = truth `d` after the SPEC 4 filter. Scripts and tables: `analysis/flank_indel_loss/`.

| Set | Truth d | Pairs | Sites lost to a flank indel per pair (median) | Sites lost to a flank SNP per pair | Surviving true SNPs lost to a flank indel | E (enrichment) |
|---|---|---:|---:|---:|---:|---:|
| C. jejuni | 0 to 5 | 86 | 240 (0.014% of sites) | 107 | 2.3% (minimap2: 4.2%) | 120 (minimap2: 156) |
| C. jejuni | 6 to 25 | 82 | 303 (0.018%) | 458 | 1.6% (minimap2: 1.2%) | 132 (minimap2: 78) |
| E. coli ec150 | 0 to 5 | 82 | 0 | 362 | 1.2% (3 of 255) | wide interval |
| E. coli ec150 | 6 to 25 | 108 | 30 | 719 | 0.1% (1 of 1,150) | wide interval |
| E. coli ec144 | 0 to 5 | 90 | 0 | 274 | 0 of 270 | 0 |
| E. coli ec144 | 6 to 25 | 98 | 5 | 706 | 0 of 1,014 | 0 |

E = (share of true SNPs near an indel) / (share of conserved bases near an indel). E of 1 is random thinning.

- The loss to a flank indel is rare: 0.02% of sites at most. The min-n guard (SPEC 3.2) cannot see it.
- The lost sites are enriched for true differences by a ratio of about 60 to 150 where the counts allow a ratio. The absolute effect is small: 0.1 to 0.7% of the surviving true SNPs over all strata.
- Rulings: an indel loss alone moves 2 or 3 of 47 or 48 C. jejuni pairs out of t2, and 3 of 93 out of t5. In E. coli it moves 0 or 1 pair per set.
- A SNP in the flank of another SNP is the larger loss in E. coli: 5 to 9% of the surviving true SNPs in close pairs, and 11 to 20 pairs per set that would leave t5.
- When bracket alignment changes a ruling, it agrees with MUMmer in 9 of 9 C. jejuni pairs and 52 of 69 E. coli pairs (minimap2: 8 of 9 and 42 of 69). Few of the E. coli changes have an indel loss.
- Bracket alignment adds 1.6 to 2.5% to the mean `n` (up to 10.5%). In close pairs the gain is 18,000 to 127,000 sites, and the flank loss is 170 to 560 sites. The extra bases are not tested for paralogs (open point 1).
- Limits: raw deposits with no read mask; two truths that are both alignments; strata from an earlier `d`; Salmonella, TB, Klebsiella and S. aureus not tested.

## Open points before acceptance

1. **Paralogs.** No guard against a site that pairs two copies of a diverged repeat was tested. Exact CAST has the same weakness.
2. **Stretches with many indels.** One *S. aureus* bracket with 45 extra bases in 40 small insertions, most likely assembly errors, gave 4 SNPs and 35 indel events. A cap on indel events per bracket was not tested.
3. **F2.** Whether `lambda` is estimated again from unmasked sites (F2 in the study) is not decided here.
4. **Scope.** Item 7 keeps names on exact sites. Using R2 for names too would need assemblies for every founder comparison.
5. **Evidence.** The real-data check covers 4 pairs of old Sanger-era assemblies, against a comparator, not truth.
