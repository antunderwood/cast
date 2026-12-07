# Recover SNPs that CAST loses next to other variants

Design study, 2026-12-05 to 2026-12-07. Simulated data, plus 4 public genome pairs compared with MUMmer dnadiff. Python prototype for design, not for release (CLAUDE.md: the implementation is Rust).

## Answer

I recommend **bracket alignment (R2)**, together with two fixes to the recombination filter. After the exact CAST comparison, R2 aligns only the short stretch between each pair of neighbouring shared sites, with fixed costs and a fixed tie-break. `d` stays a function of the two genomes only: symmetric, deterministic and independent of contig orientation.

- **Targeted simulations.** R2 counted 100% of SNP pairs 1 to 15 bp apart and 94.2 to 100% of SNPs 2 to 10 bp from an indel. At 5 SNPs per 100 bases, it counted 99.3% of SNPs. Exact CAST counted 0%, 0% and 18.5%. R2 made no false SNPs from indels alone.
- **PoC outbreak.** R2 changed no clonal outbreak pair. For pairs 51 to 2,000 SNPs apart, filtered `d` equalled truth in 52.9% of pairs (exact CAST: 17.8%).
- **Recombination filter.** SPEC 4 as written depends on contig orientation and contig breaks, and R2 makes imports raise its threshold. With the two fixes (F1, F2), exact CAST and R2 agreed on all 77 recombinant pairs. A re-assembly by a second lab then moved filtered `d` only by its 2 base errors. Under SPEC 4 as written, exact CAST moved by up to 16.
- **Real genomes against MUMmer dnadiff.** On 4 public pairs of closed genomes, R2 found 96.6 to 100% of the dnadiff SNPs at the loci that both compare (exact CAST: 31.9 to 100%). Most R2 calls that dnadiff does not report sit in stretches that dnadiff does not align, or in repeats. In *E. coli* K-12 MG1655 against W3110, all three methods gave the same 7 SNPs.

R2 is the anchor-and-align method of MUMmer and andi, with CAST sites as anchors; it is not a new algorithm. It needs the assemblies, not only the profiles, at the comparison step. I tested it on simulated genomes and on 4 real genome pairs against MUMmer dnadiff.

## Why sites disappear next to other variants

A CAST site is the middle base of a 31-base k-mer, and its name is the 15 bases on each side (the flanks). Any other difference inside those 30 flank bases changes the name. The site is then not shared, and its SNP drops out of `d`.

So two SNPs 1 to 15 bases apart give no count at all, and a SNP within 15 bases of an indel also counts 0. The whole cluster counts 0, not 1 less ([review 2026-12-04](/mnt/project-files/reviews/cast-review-2026-12-04.md), section 2.1). SKA2 has the same limit: "two or more SNPs within the half k-mer arm length of one another cause a mismatch in the flanking bases" ([Derelle et al. 2024](https://doi.org/10.1101/gr.279449.124)).

For random point mutations, the loss is small at outbreak scale. If SNPs fall at random with density `mu` per base, a SNP is lost when another one falls in the 30 bases around it. The lost fraction is about `1 - exp(-30 mu)`.

| Pair | SNPs per 5 Mb | Expected lost fraction | Expected lost SNPs |
| --- | ---: | ---: | ---: |
| Outbreak pair | 10 | 0.006% | 0.0006 |
| t250 level | 250 | 0.15% | 0.4 |
| Same lineage | 5,000 | 3% | 150 |
| Different lineages, 1% | 50,000 | 26% | 13,000 |

The simulation agrees: exact CAST kept 96.8% of random SNPs at 1 SNP per 1,000 bases and 70.9% at 1 per 100.

The loss matters when differences are not independent. Four biological cases put two differences within 15 bases far more often than chance:

1. **Multinucleotide mutations (MNVs).** One mutation event changes two or more nearby bases. In humans, about 2% of polymorphisms come from such events ([Harris and Nielsen 2014](https://doi.org/10.1101/gr.170696.113)). In closely related bacterial and archaeal genomes, codons with two substitutions are about 1 in 16 of codons with one. The authors attribute 53 to 66% of the doubles to one event ([Belinky et al. 2019](https://doi.org/10.1186/s12915-019-0727-4)). In *M. tuberculosis*, dinucleotide substitutions occur in the rifampicin resistance-determining region of *rpoB* in close to 4% of resistant isolates ([Zimenkov and Ushtanit 2025](https://doi.org/10.3389/fmolb.2025.1511372), abstract only). I found no bacterial mutation-accumulation study that reports the MNV rate directly.
2. **A SNP next to a small indel**, for example beside a homopolymer whose length changed.
3. **Recombination and gene conversion**, which bring in dense clusters of differences.
4. **Hypervariable loci**, where several changes collect in a short stretch.

For an outbreak call, the risk is false linkage. Two isolates that differ by one 2-base change have exact `d = 0`, so CAST calls them identical at t0. A pair with 4 isolated SNPs plus one 2-base change has exact `d = 4`, not 6. CAST then puts it inside t5, but it belongs outside. The PoC population has no MNVs, so it cannot show how often this happens; real data must answer that.

## Options considered

Bracket alignment (R2) is the only option that counts both close SNP pairs and SNPs next to indels without a large false SNP count. Percentages are recovered true SNPs from the targeted simulations below.

| Option | How it works | SNP pairs and 2-base changes | SNP next to an indel | Dense clusters | Needs | Verdict |
| --- | --- | --- | --- | --- | --- | --- |
| Smaller or several k | Repeat with k = 21, 15 and so on | Only if the SNPs are further apart than (k-1)/2 | No | No | A profile at each k; more repeats fail the single-copy filter | Reject |
| R3 tolerant names | Match unmatched sites whose 30 flank bases differ at 1 or 2 positions, unique both ways (a spaced-seed idea) | 100% | 0 to 3.7% | 28.7 to 78.9% (h = 2) | Profiles only | Partial; worth a look for read input |
| R1 ungapped brackets | andi-like: count differences between anchors when the two stretches have equal length | 100% | 0% | 100% | Sequence between anchors | Reject: 535 to 986 false SNPs per 240 nearby insertion-plus-deletion pairs |
| **R2 bracket alignment** | R1, plus a fixed global alignment when lengths differ or a gapped alignment costs less | 100% | 94.2 to 100% | 99.4 to 100% | Sequence between anchors; contig, position and strand per site | **Recommend** |
| Graph bubbles | Bubbles in a two-colour de Bruijn graph (Cortex; ska lo) | ska lo misses the inner SNPs of a run of SNPs | ska lo misses SNPs within k-1 of an indel | Yes | Reads or assemblies | Only for read input, run on the two isolates alone |
| Whole-genome aligner | MUMmer dnadiff or minimap2 on the pair | Yes | Yes | Yes | An external tool and its version | A validation comparator, not the definition |

The ska lo limits are the authors' statements ([Derelle et al. 2025](https://doi.org/10.1093/molbev/msaf077)). Its missing-data filter and validation order use the whole sample set, so only a run on the two isolates alone keeps `d` pairwise. Co-phylog used the same flank-plus-middle-base idea five years before SKA ([Yi and Jin 2013](https://doi.org/10.1093/nar/gkt003)); PRIOR_ART.md does not list it yet.

## The recommended algorithm: bracket alignment (R2)

R2 keeps exact CAST and adds the SNPs between neighbouring shared sites. It is the anchor-and-align method of MUMmer and andi, with CAST sites as the anchors; it is not a new algorithm. What is new is a definition precise enough that every lab gets the same number.

For isolates A and B:

1. Find the shared sites as in SPEC 3. Each shared site is an anchor: 30 flank bases identical in A and B, and single-copy in both.
2. Sort the anchors by A's contigs and positions. Sort them again by B's contigs and positions.
3. A **bracket** is two anchors that are neighbours in both orders, on one contig in each genome, with the same relative strand. Skip anchors that are neighbours in one genome only; they mark a rearrangement or a contig break.
4. Take the bases between the two anchors in A and in B. Reverse-complement B's bases when the strand differs.
5. If the two stretches have equal length and differ at 2 bases or fewer, count those differences. No gapped alignment can cost less.
6. Otherwise, align the two stretches end to end. Costs: 10 per mismatch, 12 per gap, 3 per gap base. Take the lowest cost. At equal cost, take the fewest substitutions, then the fewest gaps.
7. Skip the bracket in any of these cases:
    - A stretch is longer than 1,000 bases.
    - The two lengths differ by more than 50.
    - More than 20% of aligned bases differ.
    - A stretch holds an N, and the two lengths differ.
8. Set `d` = exact `d` + substitutions from steps 5 and 6. Set `n` = exact `n` + aligned bases. Report the indel count and the skipped brackets with them.
9. Run the recombination filter on all compared positions (exact sites and aligned bases). The filter section below proposes two changes to SPEC 4 for this step.

Properties, all checked on the prototype:

- **Pairwise intrinsic.** The anchors come from A and B only.
- **Symmetric.** The bracket rule uses both orders, and the optimal alignment does not depend on argument order or strand. All 309 scenario runs and 20 of 20 PoC pairs gave identical results for (A, B) and (B, A).
- **Deterministic.** No random choice; ties break in a fixed order. Profiles rebuilt from the files gave identical results for 20 of 20 pairs.
- **Monotone.** Exact sites stay as they are, so `d` and `n` can only rise.
- **Self-distance zero.** A genome against itself has no brackets with gaps; 32 of 32 PoC isolates gave `d = 0`.
- **Orientation-free (raw values).** With every contig of B reverse-complemented and the contig order reversed, raw `d` and `n` did not change for 20 of 20 pairs.
- **Cost.** Alignment runs only inside brackets; an isolated SNP gives two 15-base stretches. The Python prototype took about 1.3 s per pair of 1.2 Mb genomes, most of it in sorting.

The costs are the BWA-MEM default scores (match 1, mismatch 4, gap open 6, gap extend 1), written as a global-alignment cost. The caps are my choices for this study. A spec version must pin the costs, the tie-break order and the caps.

## Results on targeted simulations

R2 counted 100% of SNP pairs 1 to 15 bp apart and 94.2 to 100% of SNPs 2 to 10 bp from an indel. Exact CAST counted 0% of both. R2 made no false SNPs from indels alone.

Set-up: a random 200 kb genome A, and a genome B made from A by a known list of edits. Events sit 400 bp apart, so they do not interact. Each pattern ran with 3 seeds, and every method ran on (A, B) and on (B, A). Truth is the number of substitutions that survive in both genomes. Full tables: `results/summary.md`.

### SNPs close to other variants

| Pattern | True SNPs | Exact CAST | R1 ungapped | R2 bracket alignment | R3 tolerant, h = 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Isolated SNPs | 300 | 100% | 100% | 100% | 100% |
| Two SNPs 1 to 15 bp apart | 5,400 | 0% | 100% | 100% | 100% |
| Two SNPs 16 to 30 bp apart | 1,800 | 100% | 100% | 100% | 100% |
| Adjacent 2-base change | 360 | 0% | 100% | 100% | 100% |
| Adjacent 3-base change | 540 | 0% | 100% | 89.4% | 100% |
| Adjacent 4-base change | 720 | 0% | 100% | 70.4% | 0% |
| 3 to 20 SNPs inside 10 to 200 bp (6 patterns) | 8,280 | 0 to 9.6% | 100% | 99.4 to 100% | 28.7 to 100% |
| SNP 2 bp from an indel (1, 3 or 10 bp) | 1,440 | 0% | 0% | 94.2% | 0% |
| SNP 5 bp from an indel | 1,440 | 0% | 0% | 99.8% | 0% |
| SNP 10 bp from an indel | 1,440 | 0% | 0% | 100% | 3.7% |
| SNP 15 bp from an indel | 1,440 | 24.7% | 24.7% | 100% | 100% |
| SNP 20 bp from an indel | 1,440 | 100% | 100% | 100% | 100% |
| Two SNPs 5 bp apart, B in 51 contigs | 600 | 0% | 98.0% | 98.0% | 99.0% |

R2 does not lose the missing bases of 3- and 4-base changes silently. It reports them as pairs of 1-base gaps, so the indel count of the pair rises: 46 indel events for 60 adjacent 4-base changes. A SNP 2 bp from an indel is often truly ambiguous. When the new base equals its neighbour, one deletion explains the sequence as well as one deletion plus one SNP. The alignment then takes the simpler explanation.

### False SNPs

| Pattern (truth 0 SNPs) | Events | Exact CAST | R1 ungapped | R2 bracket alignment | R3 tolerant, h = 2 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Indels only, 1 to 10 bp | 300 | 0 | 0 | 0 | 0 |
| Homopolymer length change by 1 | 300 | 0 | 0 | 0 | 0 |
| Insertion and deletion 2 bp apart | 240 | 34 | 535 | 238 | 535 |
| Insertion and deletion 4 bp apart | 240 | 3 | 927 | 41 | 203 |
| Insertion and deletion 8 bp apart | 240 | 0 | 986 | 0 | 0 |
| Insertion and deletion 16 bp apart | 240 | 0 | 92 | 0 | 0 |

An insertion and a deletion a few bases apart shift the bases between them. When the shift is short, the same sequence is also two or three substitutions, and no method can tell which event happened. Exact CAST already counts 34 such SNPs at 2 bp. R2 adds about 1 per event at 2 bp, 0.17 at 4 bp and none from 8 bp. R1 cannot place a gap, so it counts every shifted base, and that is why R1 is rejected.

### Random SNPs and divergence

SNPs placed at random, plus indels at one tenth of the SNP rate.

| SNPs per base | True SNPs | Exact d / truth | R2 d / truth | R3 (h = 2) d / truth | Exact n / genome | R2 n / genome |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0001 | 37 | 100.0% | 100.0% | 100.0% | 99.8% | 100.0% |
| 0.001 | 625 | 96.8% | 100.0% | 99.8% | 96.6% | 100.0% |
| 0.003 | 1,843 | 91.0% | 100.0% | 99.2% | 90.4% | 99.9% |
| 0.01 | 6,072 | 70.9% | 99.9% | 97.0% | 71.3% | 99.8% |
| 0.02 | 12,095 | 50.5% | 99.9% | 93.6% | 51.1% | 99.7% |
| 0.05 | 29,965 | 18.5% | 99.3% | 72.0% | 18.5% | 99.4% |

Exact CAST loses shared sites at the same rate as SNPs. So exact `d / n` stays close to the true divergence while `d` and `n` both shrink. R2 keeps both near the whole genome.

### Recombination

Each of 9 genomes (3 import divergences, 3 seeds) carried 10 clonal SNPs and one 10 kb import at 1%, 3% or 5% divergence. Raw `d` was 75 to 137 for exact CAST and 108 to 544 for R2 (true: 108 to 546). After the pairwise filter, filtered `d` was 10 in all 9 genomes for both methods. R2 makes the import fully visible, so the raw `d` of a recombinant pair becomes much larger.

### Cost sensitivity

The minimap2 asm5 preset scores are match 1, mismatch 19, gap open 39 and gap extend 3. With these scores, rewritten the same way, R2 counted 100% of adjacent 3- and 4-base changes. It also counted 535, 587 and 52 false SNPs for 240 insertion-plus-deletion pairs 2, 4 and 8 bp apart (default costs: 238, 41 and 0). I kept the default costs because they add fewer SNPs that did not happen. This is a convention that a spec version must fix; no choice is right for every case.

## Results on the PoC simulated population

R2 changed no clonal outbreak pair, and it brought pairs 51 to 2,000 SNPs apart much closer to truth. With the SPEC 4 filter as written, R2 did worse than exact CAST on pairs with a recombinant. The next section shows why, and a fix.

Set-up: `poc/sim.py` makes 70 assemblies of about 1.2 Mb: 3 lineages, an L1 outbreak of 40 isolates (OB00 to OB39), and background isolates. Confounders are IS repeats, hypervariable loci on lineage branches, accessory genes, small indels, 15 kb imports from an L3 donor into OB05 and OB17, and contig breaks. A second lab re-assembled 10 outbreak isolates (lab B: 120 more contig breaks and 2 injected base errors each). Truth is the count of substitutions in shared sequence before the imports (`truth.json`, "pan").

The run compared every lab A pair with truth of 2,000 or less (1,245 pairs) and a seeded sample of 60 pairs above 2,000. It also compared each lab B copy against every lab A isolate (600 pairs). The table uses filtered `d`, the SPEC default for clusters. Full tables: `results/summary.md`.

| Pair set | Pairs | Method | Equal to truth | Mean abs error | Max over | Max under |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Clonal, truth 50 or less | 703 | Exact CAST | 94.5% | 0.06 | 0 | 1 |
| Clonal, truth 50 or less | 703 | R2 | 94.5% | 0.06 | 0 | 1 |
| With a recombinant, truth 50 or less | 77 | Exact CAST | 93.5% | 0.06 | 1 | 1 |
| With a recombinant, truth 50 or less | 77 | R2 | 85.7% | 0.29 | 12 | 1 |
| Truth 51 to 2,000 | 465 | Exact CAST | 17.8% | 3.98 | 0 | 24 |
| Truth 51 to 2,000 | 465 | R2 | 52.9% | 0.81 | 1 | 9 |

- **Clonal pairs.** All methods gave the same `d` for all 703 pairs. The 5.5% of pairs 1 below truth are shared by every method; I did not check the cause.
- **Pairs with a recombinant.** In 6 pairs, R2 masked one true SNP that exact CAST kept; in OB05 against OB11, that SNP sits 857 bases past the last import SNP. R2 also left 12 import SNPs unmasked in OB05 against OB17, the one pair with two imports (`diagnose_filter.py`).
- **Pairs above 2,000.** Raw `d` was 50.8% of truth for exact CAST and 98.3% for R2. The filter removes true divergence at this distance, so filtered `d` is not a useful measure here.

### Outbreak calls

Of the 780 pairs of outbreak isolates, this many got a call that differs from truth at each threshold `t` (filtered `d` of `t` or less):

| t | Pairs with truth of t or less | Exact CAST wrong | R2 wrong |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 0 |
| 2 | 10 | 0 | 0 |
| 5 | 37 | 0 | 0 |
| 10 | 107 | 0 | 0 |
| 25 | 678 | 4 | 5 |

The 4 wrong calls that both methods share are pairs with truth 26 and filtered `d` 25. The fifth R2 call is OB05 against OB17 (truth 18, R2 filtered `d` 30).

### Cross-lab reproducibility

The lab B copy of each isolate had `d = 2` to its lab A copy under both methods, which is the 2 injected base errors. For the 390 outbreak-scale pairs (truth 50 or less), the lab B copy moved filtered `d` by 0 to 16 under exact CAST and by 0 to 3 under R2.

All 7 exact CAST changes above 3 involve the lab B copy of OB05, the recombinant. For OB05 against OB19 (truth 11), exact filtered `d` was 11 from the lab A copy and 27 from the lab B copy. A lab that re-assembles a recombinant isolate can thus move it across t10 and t25 under the filter as written. The next section gives the cause.

## The recombination filter needs two changes

With two changes to SPEC 4 (F1 and F2 below), exact CAST and R2 gave the same filtered `d` on all 77 recombinant pairs, with no over-counts. A lab B re-assembly then moved filtered `d` only by its 2 injected base errors. The first change also fixes a defect of SPEC 4 that affects exact CAST today.

### Three problems with SPEC 4 as written

1. **Windows that cross a contig end are dropped.** SPEC 4 step 5 tests only windows of 1,000 sites that lie within a single contig. Import SNPs within 1,000 sites of a contig end escape the scan in that genome's order. Inside an import, exact CAST keeps few sites, so its windows span several kb and often reach a contig end. That is why the lab B copy of OB05, with 120 more contig breaks, moved exact filtered `d` by up to 16.
2. **The scan depends on contig orientation and order.** Windows start at a mismatch and run forward in each genome's contig order. With B's contigs reverse-complemented and in reverse order, filtered `n` changed in 7 of 20 PoC pairs, by 48 to 1,740 sites. Exact filtered `d` changed in 2 between-lineage pairs, by 1 and 9. Two labs can write the same assembly in opposite orientation, so the same isolates can get different answers.
3. **The imports set their own threshold.** The expected count per window, `lambda = d / n x 1,000`, counts all mismatches, imports included. R2 makes an import fully visible. In OB05 against OB17, `lambda` rose from 0.19 to 0.90, and the threshold rose from 6 to 9 mismatches per window. Then 11 SNPs at the edge of the OB17 import escaped the scan. The 2026-12-04 review (section 2.2) flagged this effect and suggested a second pass; F2 tests that suggestion.

### Two proposed changes

- **F1** (`recomb_filter_free` in `rescue.py`): inside each contig, test the window that starts at each mismatch and the window that ends at it. Cut both windows at the contig ends; do not drop them. Mask the union over both genomes' orders, as record 0002 does.
- **F2** (`recomb_filter_iter`): F1, then estimate `lambda` again from the unmasked sites and repeat the scan. Stop when the threshold stops falling. The threshold keeps the floor of 3.

Both stay pairwise, symmetric and deterministic. F1 and F2 gave identical results for (A, B) and (B, A), on rebuilt profiles, and with B's contigs reversed, for 20 of 20 PoC pairs.

### Results

From `check_filter.py` (sets R, X, C, M) and `check_filter.py ... F` (set F):

| Pair set | Pairs | Measure | Method | SPEC 4 | F1 | F2 |
| --- | ---: | --- | --- | ---: | ---: | ---: |
| With a recombinant, truth 50 or less | 77 | Equal to truth | Exact CAST | 93.5% | 93.5% | 87.0% |
| With a recombinant, truth 50 or less | 77 | Equal to truth | R2 | 85.7% | 85.7% | 87.0% |
| With a recombinant, truth 50 or less | 77 | Max over, max under | Exact CAST | 1, 1 | 1, 1 | 0, 1 |
| With a recombinant, truth 50 or less | 77 | Max over, max under | R2 | 12, 1 | 12, 1 | 0, 1 |
| OB05 lab B copy, truth 50 or less | 39 | Change from lab A copy | Exact CAST | 1 to 16 | 1 to 2 | 1 to 2 |
| OB05 lab B copy, truth 50 or less | 39 | Change from lab A copy | R2 | 1 to 2 | 1 to 2 | 1 to 2 |
| Clonal sample, truth 50 or less | 60 | Equal to truth | Both | 98.3% | 98.3% | 98.3% |
| Sample, truth 51 to 2,000 | 60 | Equal to truth | Exact CAST | 20.0% | 20.0% | 20.0% |
| Sample, truth 51 to 2,000 | 60 | Equal to truth | R2 | 68.3% | 68.3% | 68.3% |
| Sample, truth over 2,000 | 60 | Filtered `d` / truth | Exact CAST | 0.478 | 0.478 | 0.478 |
| Sample, truth over 2,000 | 60 | Filtered `d` / truth | R2 | 0.640 | 0.640 | 0.640 |

F2 has a cost. In 6 pairs with OB05, F2 masks one true SNP next to the import under both methods. In OB05 against OB11, that SNP sits 857 bases past the last import SNP that R2 sees. A window-based filter cannot tell such a SNP from the import, and SPEC 4 as written masks it under R2 too. F2 did not run away at large distances: filtered `d` of the pairs above 2,000 stayed the same.

## What changes for outbreak calls

For a typical clonal outbreak, R2 changes nothing; it matters where variants cluster, where isolates recombine, and at the coarse levels.

1. **Typical clonal pairs: no change.** All 703 clonal outbreak pairs in the PoC gave the same `d` under both methods. For 10 random SNPs in 5 Mb, exact CAST loses 0.0006 SNPs on average.
2. **Clustered changes: less false linkage.** An MNV, a SNP next to an indel, or a hypervariable locus counts 0 under exact CAST and its full count under R2. Under exact CAST such pairs look closer than they are. The size of this effect in real outbreaks is not known, because no bacterial study I found reports the MNV rate directly.
3. **Recombinant isolates: cluster on filtered `d` only.** R2 makes an import fully visible, so raw `d` of OB05 pairs rose from about 100 to about 900. SPEC 4 already makes filtered `d` the default for clusters; with R2, raw `d` must never reach a cluster call. R2 also needs the filter changes in the section above.
4. **Re-assembly by another lab.** With the filter changes, a lab B re-assembly of the recombinant moved filtered `d` only by its 2 injected base errors. Under exact CAST with SPEC 4 as written, it moved filtered `d` by up to 16.
5. **Assembly errors count more.** R2 counts every base between anchors. Two assembly errors within 15 bases count 0 under exact CAST and 2 under R2, so the per-base quality mask of record 0007 matters more.
6. **Coarse levels become more complete.** For pairs 51 to 2,000 SNPs apart, R2 filtered `d` was equal to truth in 52.9% of pairs (exact: 17.8%), and the largest under-count fell from 24 to 9. This makes calls at t50 to t250 more reliable.
7. **Public sketches and names stay on exact sites.** A rescued SNP has no site name, because its flanks differ between the two isolates, so it cannot enter a site-keyed sketch. R2 belongs in the direct comparison that confirms a match (SPEC 7.7), which already uses assemblies. R2 only adds SNPs, so raw R2 `d` is never below exact `d`.
8. **Indels are reported, not counted.** R2 reports the count of indel events beside `d`. `d` itself stays a SNP count.

R2 does not solve recombination. It shows imports more completely. The filter still has the known weakness of SPEC 4 on short, mosaic imports from near relatives, as in *S. pneumoniae* and *H. pylori*.

## Spec changes if R2 is adopted

Adoption changes the definition of `d`, so it needs a new spec version (`cast:2`) and a decision record.

1. **SPEC 2.4:** keep a strand flag per site beside contig and offset. It costs 1 bit.
2. **SPEC 3:** define `d` and `n` over exact sites plus bracket columns. Report exact `d`, rescued `d`, the indel count and the skipped brackets with them.
3. **SPEC 3.1:** replace the undercount text. With R2, the remaining losses are SNPs within 15 bp of a contig end, brackets over the caps, and ambiguous alignments next to indels.
4. **SPEC 4:** run the filter on all compared positions, with F1 and F2 from the filter section. Give each aligned column a position in both genomes, so that the scan in each genome's order sees it.
5. **SPEC 6:** the comparison needs the sequence between anchors, so it needs both masked assemblies, not profiles alone. This depends on OPEN_QUESTIONS 2 (exchange unit), which is a decision for the project lead; R2 fits the current lean of assemblies as the archival object.
6. **SPEC 8:** add conformance vectors: the four cluster cases of the 2026-12-04 review, adjacent 2- to 4-base changes, a SNP next to an indel, an insertion plus a deletion, and reversed contigs.
7. **Version pins:** the costs, the tie-break order, the caps and the filter variant.

## Real genomes: R2 against MUMmer dnadiff

I compared exact CAST and R2 with MUMmer dnadiff on 4 pairs of public closed genomes, chromosomes only. The accessions and SHA-256 checksums are in `results/real_pairs_inputs.tsv`. dnadiff came from MUMmer 4.0.1 (Bioconda build pl5321h9948957_0) with its default steps: nucmer `--maxmatch`, a 1-to-1 filter, and SNPs in uniquely aligned sequence only (`show-snps -C`). dnadiff is a comparator, not truth. It aligns whole genomes, and repeats can mislead it too. Tables: `results/real_pairs.md`, `results/dnadiff_compare.md`. Causes of each disagreement: `results/diagnose_dnadiff.txt`.

| Pair (A vs B) | exact `d` (`n`) | R2 `d` (`n`) | R2 indel events | exact F1 `d` | R2 F1 `d` | R2 F2 `d` | dnadiff SNPs |
|---|---:|---:|---:|---:|---:|---:|---:|
| *M. tuberculosis* H37Rv vs H37Ra | 83 (4,304,639) | 154 (4,357,943) | 51 | 72 | 75 | 75 | 160 |
| *M. tuberculosis* H37Rv vs CDC1551 | 940 (4,249,077) | 1,170 (4,322,153) | 269 | 923 | 1,025 | 1,006 | 1,630 |
| *E. coli* K-12 MG1655 vs W3110 | 7 (4,515,768) | 7 (4,568,758) | 6 | 7 | 7 | 7 | 7 |
| *S. aureus* N315 vs Mu50 | 296 (2,688,478) | 970 (2,731,522) | 123 | 188 | 203 | 202 | 1,168 |

"Same locus" below means a CAST shared site or an R2 bracket that dnadiff pairs with the same B position as CAST. Inside a gapped bracket the comparison is by count, not by position, because R2 has no traceback.

| Pair | dnadiff SNPs at the same locus | found by exact CAST | found by R2 | R2 calls not in dnadiff | dnadiff SNPs that CAST does not compare |
|---|---:|---:|---:|---:|---:|
| H37Rv vs H37Ra | 147 | 82 (55.8%) | 142 (96.6%) | 12 of 154 | 13 |
| H37Rv vs CDC1551 | 1,182 | 937 (79.3%) | 1,154 (97.6%) | 16 of 1,170 | 320 |
| MG1655 vs W3110 | 7 | 7 (100%) | 7 (100%) | 0 of 7 | 0 |
| N315 vs Mu50 | 900 | 287 (31.9%) | 896 (99.6%) | 74 of 970 | 254 |

1. **Where both methods compare the same bases, R2 finds what dnadiff finds.** R2 found 96.6 to 100% of the dnadiff SNPs at the same locus. Exact CAST found 31.9 to 100%. In *E. coli* K-12, exact CAST, R2 and dnadiff gave the same 7 SNPs at the same positions.
2. **Most R2 calls that dnadiff does not report are differences of scope.** Of 102 such calls in 3 pairs, 60 sit in stretches that no single dnadiff 1-to-1 alignment covers, for example a 439 bp stretch at about 93% identity in an *S. aureus* prophage. 19 sit in repeats that the dnadiff unique filter removes. 19 come from different alignment choices. 4 come from paralogs: CAST paired a site with a different copy of a repeat than dnadiff did. Exact CAST has the same paralog weakness, because flanks that occur once in each genome do not prove that the two copies are orthologous.
3. **R2 calls fewer SNPs than dnadiff in 37 cases, all alignment choices.** Most are in PE_PGRS genes, where the two aligners place substitutions and indels differently. Both alignments are valid, and the R2 costs decide such cases.
4. **dnadiff has its own errors in repeats.** In H37Rv vs CDC1551, dnadiff pairs 128 H37Rv bases with a different CDC1551 position than CAST does. 92 lie in the 4.4 kb direct repeat (DR) region at 3.12 Mb, mostly at offsets of 70 to 75 bp. 20 lie in a 1,260 bp duplicated segment in PE_PGRS28, where dnadiff pairs the other copy. 16 lie in the paralogous esx genes and in PE_PGRS53. At 109 of these positions, the H37Rv 31-mer occurs once in each genome with the same middle base. These dnadiff SNPs are most likely alignment slips in repeats.
5. **CAST does not compare 0 to 22% of the dnadiff SNPs.** They sit in brackets over the caps, or between anchors that are not neighbours in both genomes. In *M. tuberculosis* most are in PE/PPE genes and in the DR region. In *S. aureus*, 248 of 254 are in the prophage at 2.01 to 2.05 Mb that carries *sak* and *scn*. R2 does not change this: it is the cost of the single-copy rule and the caps.
6. **One stretch shows likely sequence errors.** In N315 vs Mu50, a 206 bp stretch in N315 is 251 bp in Mu50: Mu50 has 45 extra bases in 40 small insertions spread along it. dnadiff reports only indels there. R2 reports 4 SNPs and 35 indel events. The pattern suggests base errors in one of the two 2001 assemblies. A cap on indel events per bracket would make R2 skip such stretches.
7. **Close pairs change little.** In MG1655 vs W3110 all methods agree. In H37Rv vs H37Ra, F1 masks most SNPs that R2 adds, and R2 adds 3 SNPs to exact CAST after the filter (72 to 75).
8. **The filter result holds on real data.** The swapped pair (B, A) gave the same values for every method in 4 of 4 pairs. With B reverse-complemented, filtered `n` under SPEC 4 as written (record 0002) changed in 3 of 4 pairs, for exact CAST and for R2. F1 and F2 did not change.

Published counts used older sequence versions, so I used them as context only. Zheng et al. (2008) found 198 SNVs between H37Ra and H37Rv. Hayashi et al. (2006) confirmed 8 short differences between W3110 and MG1655, and traced 243 other differences to errors in the older MG1655 sequence.

For outbreak calls, this check supports R2 where it matters most: on the bases that both methods compare, R2 agrees with an established whole-genome aligner, and close pairs barely move. It also names two open points for a `cast:2` decision: paralogs (shared with exact CAST) and stretches with many indels.

## Limits of this study

- **Simulated genomes for the main tests.** The targeted genomes are uniform random sequence, without the repeat structure of real genomes. The PoC population has IS copies, accessory genes and fragmented assemblies, but no real assembly errors beyond 2 injected substitutions per lab B copy.
- **Some cases are ambiguous by nature:** a SNP 2 bp from an indel, adjacent 3- and 4-base changes, and an insertion plus a deletion a few bases apart. Any sequence-only method needs a convention there, and the costs are that convention.
- **Contig ends.** SNPs within 15 bp of a contig end stay lost, as in exact CAST, because a bracket must sit inside one contig in each genome.
- **No sketches, no raw reads.** The rescue needs the sequence between anchors. For reads with no assembly, a graph method run on the two isolates alone would be needed.
- **Real data: 4 pairs, old assemblies, no truth.** The genomes are Sanger-era assemblies, first published from 1997 to 2008, and some carry base errors. dnadiff is a comparator, not truth, and it fails in some repeats. Inside gapped brackets the comparison is by count, not by position.
- **Filter fixes: 296 PoC pairs and 4 real pairs.** On the real pairs I tested symmetry and orientation only, not accuracy.
- **Paralogs.** A site whose flanks occur once in each genome can still pair two non-orthologous copies of a diverged repeat. This study saw 4 such calls in 4 pairs (2 at exact sites, 2 in R2 brackets), and did not test a fix.
- **Python prototype.** The Rust implementation would follow milestone 1.

## Sources

- Derelle R et al. 2024. Seamless, rapid, and accurate analyses of outbreak genomic data using split k-mer analysis. Genome Research 34:1661. [doi:10.1101/gr.279449.124](https://doi.org/10.1101/gr.279449.124)
- Derelle R et al. 2025. Reference-free variant calling with local graph construction with ska lo (SKA). Molecular Biology and Evolution 42:msaf077. [doi:10.1093/molbev/msaf077](https://doi.org/10.1093/molbev/msaf077)
- Yi H, Jin L 2013. Co-phylog: an assembly-free phylogenomic approach for closely related organisms. Nucleic Acids Research 41:e75. [doi:10.1093/nar/gkt003](https://doi.org/10.1093/nar/gkt003). Flanks ("context") plus middle base ("object"), five years before SKA. Add to PRIOR_ART.
- Hall BG, Nisbet J 2023. Building phylogenetic trees from genome sequences with kSNP4. Molecular Biology and Evolution 40:msad235. [doi:10.1093/molbev/msad235](https://doi.org/10.1093/molbev/msad235)
- Iqbal Z et al. 2012. De novo assembly and genotyping of variants using colored de Bruijn graphs. Nature Genetics 44:226. [doi:10.1038/ng.1028](https://doi.org/10.1038/ng.1028). Variants within k of each other form one compound bubble.
- Uricaru R et al. 2015. Reference-free detection of isolated SNPs. Nucleic Acids Research 43:e11. [doi:10.1093/nar/gku1187](https://doi.org/10.1093/nar/gku1187)
- Peterlongo P et al. 2017. DiscoSnp++: de novo detection of small variants from raw unassembled read set(s). bioRxiv. [doi:10.1101/209965](https://doi.org/10.1101/209965)
- Haubold B, Klötzl F, Pfaffelhuber P 2015. andi: fast and accurate estimation of evolutionary distances between closely related genomes. Bioinformatics 31:1169. [doi:10.1093/bioinformatics/btu815](https://doi.org/10.1093/bioinformatics/btu815). Ungapped alignments between pairs of unique exact matches.
- Leimeister CA, Sohrabi-Jahromi S, Morgenstern B 2017. Fast and accurate phylogeny reconstruction using filtered spaced-word matches. Bioinformatics 33:971. [doi:10.1093/bioinformatics/btw776](https://doi.org/10.1093/bioinformatics/btw776). Gap-free by definition, so indels are missed.
- Ma B, Tromp J, Li M 2002. PatternHunter: faster and more sensitive homology search. Bioinformatics 18:440. [doi:10.1093/bioinformatics/18.3.440](https://doi.org/10.1093/bioinformatics/18.3.440). Spaced seeds.
- Marçais G et al. 2018. MUMmer4: a fast and versatile genome alignment system. PLoS Computational Biology 14:e1005944. [doi:10.1371/journal.pcbi.1005944](https://doi.org/10.1371/journal.pcbi.1005944)
- Li H 2018. Minimap2: pairwise alignment for nucleotide sequences. Bioinformatics 34:3094. [doi:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)
- Harris K, Nielsen R 2014. Error-prone polymerase activity causes multinucleotide mutations in humans. Genome Research 24:1445. [doi:10.1101/gr.170696.113](https://doi.org/10.1101/gr.170696.113)
- Belinky F et al. 2019. Crossing fitness valleys via double substitutions within codons. BMC Biology 17:105. [doi:10.1186/s12915-019-0727-4](https://doi.org/10.1186/s12915-019-0727-4)
- Zimenkov D, Ushtanit A 2025. Dinucleotide codon substitutions as a signature of diversifying selection in *Mycobacterium tuberculosis*. Frontiers in Molecular Biosciences 12. [doi:10.3389/fmolb.2025.1511372](https://doi.org/10.3389/fmolb.2025.1511372). Abstract only read.
- Drake JW 2007. Mutations in clusters and showers. PNAS 104:8203. [doi:10.1073/pnas.0703089104](https://doi.org/10.1073/pnas.0703089104)
- Zheng H et al. 2008. Genetic basis of virulence attenuation revealed by comparative genomic analysis of *Mycobacterium tuberculosis* strain H37Ra versus H37Rv. PLoS ONE 3:e2375. [doi:10.1371/journal.pone.0002375](https://doi.org/10.1371/journal.pone.0002375)
- Marçais G et al. 2018 (above) for MUMmer 4 and dnadiff.
- Hayashi K et al. 2006. Highly accurate genome sequences of *Escherichia coli* K-12 strains MG1655 and W3110. Molecular Systems Biology 2:2006.0007. [doi:10.1038/msb4100049](https://doi.org/10.1038/msb4100049)
- Fleischmann RD et al. 2002. Whole-genome comparison of *Mycobacterium tuberculosis* clinical and laboratory strains. Journal of Bacteriology 184:5479. [doi:10.1128/JB.184.19.5479-5490.2002](https://doi.org/10.1128/JB.184.19.5479-5490.2002). The CDC1551 genome.
- Kuroda M et al. 2001. Whole genome sequencing of meticillin-resistant *Staphylococcus aureus*. Lancet 357:1225. [doi:10.1016/s0140-6736(00)04403-2](https://doi.org/10.1016/s0140-6736(00)04403-2). The N315 and Mu50 genomes.

## Reproduce

From `analysis/flank_rescue/`, with Python 3.13 and numpy 2.5. `DATA` is any empty folder. The script `poc/sim.py` is seeded, so it gives the same 70 assemblies each time.

```
python3 check_units.py
python3 scenarios.py results/scenarios.tsv
python3 scenarios.py results/scenarios_asm5.tsv asm5
python3 ../../poc/sim.py DATA
python3 poc_population.py DATA results
python3 check_invariants.py DATA results/invariants.json
python3 check_filter.py DATA results
python3 check_filter.py DATA results F
python3 diagnose_filter.py DATA
python3 summarise.py results > results/summary.md
```

Real genomes. `REAL` and `DD` are empty folders. Compare the sequences with the checksums in `results/real_pairs_inputs.tsv`. The dnadiff step needs MUMmer 4.0.1. The feature tables only add gene names to the diagnosis.

```
for acc in NC_000962.3 NC_009525.1 NC_002755.2 NC_000913.3 NC_007779.1 NC_002745.2 NC_002758.2; do
  mkdir -p REAL/$acc
  curl -sS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=fasta&retmode=text" > REAL/$acc/$acc.fa
done
for acc in NC_000962.3 NC_002745.2; do
  curl -sS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$acc&rettype=ft&retmode=text" > REAL/$acc/$acc.ft
done
python3 -I real_pairs.py REAL results
for p in NC_000962.3:NC_009525.1 NC_000962.3:NC_002755.2 NC_000913.3:NC_007779.1 NC_002745.2:NC_002758.2; do
  a=${p%:*}; b=${p#*:}
  dnadiff -p DD/${a}_vs_${b} REAL/$a/$a.fa REAL/$b/$b.fa
  show-snps -rlTH DD/${a}_vs_${b}.1delta > DD/${a}_vs_${b}.snps_noC
done
python3 -I compare_dnadiff.py REAL DD results
python3 -I diagnose_dnadiff.py REAL DD > results/diagnose_dnadiff.txt
```

Run times on 4 CPUs (2 worker processes): scenarios about 3 min, PoC population about 24 min, invariants about 6 min, filter check about 7 min plus 3 min for set F, real pairs about 2 min, dnadiff about 20 s, comparison and diagnosis about 1 min. `results/dnadiff/` holds the dnadiff reports.
