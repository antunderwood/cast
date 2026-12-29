# Site loss from indels in the flank: measurement on C. jejuni and E. coli

Date: 2026-12-29. Pinned code: cast commit c295b33. Nothing is committed.

## Question

A CAST site is the middle base of a 31-base k-mer. Its name is the two 15-base flanks.
An insertion or a deletion inside a flank changes the name. The location then leaves both `d` and `n`.
No flag is raised. The pair only has a slightly smaller `n`.
Ant asked three things:

1. How many sites does a pair lose to an indel in a flank? Report this apart from the loss to a SNP in a flank.
2. Are the lost sites enriched for true differences? This is the main question, because it decides the bias in `d`.
3. Does any ruling change at t2 or t5?

## Short answer

- **The loss to flank indels is small.** In close C. jejuni pairs it is 240 sites per pair (0.014% of the aligned sites). In close E. coli pairs the median is 0 to 5 sites.
- **The lost sites are enriched for true differences, as a ratio.** In the close C. jejuni strata and in E. coli, a true SNP is about 60 to 130 times more likely than a conserved base to sit within 15 bases of an indel. Two aligners agree on this.
- **The enrichment is large, but the effect is small.** Of the true SNPs that survive the recombination filter, 0.1 to 0.7% are lost to a flank indel (both aligners, all strata). In close C. jejuni pairs (truth d of 5 or less) it is 2.3% (MUMmer) or 4.2% (minimap2).
- **Rulings: few change.** An indel loss alone flips 2 or 3 of 47 or 48 C. jejuni pairs at t2, and 3 of 93 at t5. In E. coli it flips 0 or 1 pair per set.
- **A SNP next to another SNP is a bigger cause in E. coli.** That loss flips 11 to 20 pairs per set at t5. It is not the question asked, but it is the larger error.
- **The direction is as expected.** Every lost SNP lowers `d`. The risk is a false link, not a false split.

My earlier expectation was only partly right. The enrichment exists. The loss it causes is rare.

## Data and method

| Item | Detail |
|---|---|
| Sets | C. jejuni cj300 (300 genomes), E. coli ec150 (150), E. coli ec144 (144). All are public draft assemblies from NCBI. No read mask exists, so these are raw deposits. |
| Pairs | 250 per set, drawn at random inside strata of the earlier filtered `d` (0 to 2, 3 to 5, 6 to 10, 11 to 25, 26 to 100, 101 to 1000; 50, 50, 50, 40, 40, 20 pairs). Seed 20261229. 455 genomes in all. |
| CAST | Build of c295b33. `cast profile`, `cast dist` (exact, with the SPEC 4 filter) and `cast bracket` (record 0009, draft) on each pair. |
| Truth 1 | MUMmer 4 `nucmer --maxmatch`, `delta-filter -1`, `show-snps -rlTHC`. Assembly A is the reference. |
| Truth 2 | minimap2 `-x asm5 --cs`, primary alignments only. Run on the 690 pairs with earlier `d` of 100 or less. |
| Geometry | For each truth SNP and each conserved base, a script finds the variants within 15 bases. An indel counts when it touches the 31-base window. Scripts: `02_run_pairs.py` and `04_per_snp.py`. |
| Filter on truth | The SPEC 4 filter (window 1000, alpha 0.001) runs on the truth SNPs. Strata and enrichment use the SNPs that survive it. This is the clonal signal. |

The geometry predicts the exact CAST count well in total. The sum of predicted visible SNPs is 54,793 against 52,384 counted (C. jejuni).
It is 14,405 against 12,249 (ec144) and 17,632 against 14,833 (ec150).
CAST sees 4 to 16% fewer. Multi-copy windows and ambiguous bases explain part of the gap. I did not test the rest.

Strata in the tables below use the truth `d` after the filter.

## Result 1: sites lost per pair, by cause

Each cell is the median per pair, with the range from the 25th to the 75th percentile. Truth 1 (MUMmer).
"Edge" means a site within 15 bases of the end of an alignment block. It is mostly a contig end in a draft assembly.

| Set | Truth d | Pairs | Indel events | Lost to indel only | % of aligned sites | Lost to SNP only | Lost at edge |
|---|---|---:|---|---|---:|---|---|
| C. jejuni | 0 to 5 | 86 | 9 [5 to 11] | 240 [150 to 330] | 0.014 | 107 [30 to 169] | 1,328 [710 to 1,972] |
| C. jejuni | 6 to 25 | 82 | 13 [9 to 22] | 303 [240 to 420] | 0.018 | 458 [299 to 1,412] | 1,857 [1,279 to 2,530] |
| E. coli ec150 | 0 to 5 | 82 | 0 [0 to 1] | 0 [0 to 30] | 0.000 | 362 [157 to 628] | 6,742 [5,648 to 7,572] |
| E. coli ec150 | 6 to 25 | 108 | 1 [0 to 3] | 30 [0 to 60] | 0.0006 | 719 [430 to 1,016] | 7,768 [6,072 to 9,744] |
| E. coli ec144 | 0 to 5 | 90 | 0 [0 to 1] | 0 [0 to 25] | 0.000 | 274 [120 to 471] | 7,339 [6,836 to 8,050] |
| E. coli ec144 | 6 to 25 | 98 | 1 [0 to 2] | 5 [0 to 42] | 0.0001 | 706 [442 to 1,099] | 8,426 [7,006 to 10,069] |

Minimap2 gives the same picture. In C. jejuni the median loss to indel only is 240 and 375 sites in the two close strata.
In E. coli it is 0 to 49 sites.

What this means for biology: a C. jejuni pair of close isolates differs by about 9 indel events.
Each event removes about 30 sites. This is a small share of 1.5 million sites.
The count of events is high in C. jejuni and near zero in E. coli. Phase-variable homopolymer tracts in C. jejuni may explain part of it.
I did not test this. Some events may be assembly errors, because these are raw deposits.

The edge loss is larger than both flank losses (1,300 to 8,000 sites per pair).
It is not the question asked. I list it under further work.

The min-n guard (SPEC 3.2, floor 0.5 of the species median) cannot see any of this.
The loss is 0.02% of `n`, and the floor flags only a loss of 50% or more.

## Result 2: are the lost sites enriched for true differences?

I use the true SNPs that survive the recombination filter. Pairs are pooled inside each stratum.
Enrichment E = (share of true SNPs in the indel zone) divided by (share of conserved bases in the indel zone).
E = 1 means random thinning. The 95% interval comes from a bootstrap over pairs.
The pairs share genomes, so the interval is too narrow.

| Set | Truth d | Surviving SNPs | Visible to exact CAST | Lost to indel only | Lost to SNP only | E (indel zone), MUMmer | E, minimap2 |
|---|---|---:|---|---|---|---|---|
| C. jejuni | 0 to 5 | 220 | 198 (90.0%) | 5 (2.3%) | 4 (1.8%) | 120 [30 to 258] | 156 [68 to 294] |
| C. jejuni | 6 to 25 | 864 | 770 (89.1%) | 14 (1.6%) | 48 (5.6%) | 132 [67 to 211] | 78 [37 to 125] |
| C. jejuni | all | 12,977 | 10,348 (79.7%) | 75 (0.6%) | 2,421 (18.7%) | 19 [13 to 27] | 27 [16 to 40] |
| E. coli ec150 | 0 to 5 | 255 | 217 (85.1%) | 3 (1.2%) | 14 (5.5%) | 2,526 [0 to 5,555] | 795 [0 to 1,704] |
| E. coli ec150 | 6 to 25 | 1,150 | 990 (86.1%) | 1 (0.1%) | 99 (8.6%) | 433 [61 to 1,010] | 102 [0 to 226] |
| E. coli ec150 | all | 13,155 | 12,093 (91.9%) | 21 (0.2%) | 799 (6.1%) | 130 [88 to 198] | 103 [52 to 158] |
| E. coli ec144 | 0 to 5 | 270 | 237 (87.8%) | 0 | 19 (7.0%) | 0 | 708 [0 to 2,434] |
| E. coli ec144 | 6 to 25 | 1,014 | 902 (89.0%) | 0 | 77 (7.6%) | 0 | 218 [46 to 431] |
| E. coli ec144 | all | 10,167 | 9,506 (93.5%) | 7 (0.1%) | 504 (5.0%) | 84 [44 to 142] | 62 [20 to 122] |

(The "indel only" counts in the tables exclude the SNPs that also have a SNP in the flank. Those are in a separate column in `results/final_tables.md`.)

Reading the table:

- In the close C. jejuni strata (E of 78 to 156) and in E. coli (E of 62 to 130 when strata are pooled), a true SNP is far more likely than a random conserved base to sit near an indel. Both aligners show this.
- The counts in the close strata are tiny: 5, 14, 3, 1, 0 and 0 SNPs. The intervals for E. coli are very wide. For ec144 the MUMmer count is zero.
- The effect is small. Of the surviving SNPs, 0.1 to 0.6% are lost to an indel in the flank.
  In close C. jejuni pairs it is 1.2 to 4.2%.
- The enrichment falls with distance (E of 5 to 8 in the 26 to 100 stratum, C. jejuni). Recombination dilutes it.
- A caution on cause: an alignment can place a SNP next to an indel by error. MUMmer and minimap2 may share this bias. I cannot separate real clustering from an alignment artefact without read-level truth.

So the question "are the lost sites enriched for true differences" has a two-part answer.
Yes, in ratio. No, in size. In close C. jejuni pairs the loss is 0.06 SNP per pair (5 SNPs in 86 pairs) and 0.17 SNP per pair for truth d of 6 to 25 (14 SNPs in 82 pairs). In E. coli it is 0.04 SNP per pair or less (3 SNPs in 82 pairs, then 1 in 108, 0 in 90 and 0 in 98 for ec144).

## Result 3: rulings at t2 and t5

### 3a. Which cause would flip a ruling (counterfactual)

I count pairs that exact CAST places at or below t (geometry of the surviving SNPs).
Then I restore one class of lost SNPs and count the pairs that move above t.

| Set | t | Pairs in (exact) | Flip by indel loss alone | Flip by SNP-in-flank loss alone | Flip only with all classes | Truth in |
|---|---:|---:|---:|---:|---:|---:|
| C. jejuni | 2 | 47 | 2 | 1 | 3 | 42 |
| C. jejuni | 5 | 93 | 3 | 3 | 2 | 86 |
| E. coli ec150 | 2 | 35 | 0 | 1 | 5 | 29 |
| E. coli ec150 | 5 | 104 | 1 | 12 | 9 | 82 |
| E. coli ec144 | 2 | 43 | 0 | 5 | 4 | 34 |
| E. coli ec144 | 5 | 106 | 0 | 11 | 5 | 90 |

The minimap2 truth gives 3, 3, 1, 0, 0 and 1 for the indel column. It gives larger SNP-in-flank counts for E. coli (10 and 15 pairs in ec150).
The pairs are a stratified sample. They show which cause acts. They are not a population rate.

### 3b. What bracket alignment does to rulings

`cast bracket` uses the filtered `d`. I compared it with exact CAST on the same pairs.
When the two disagree, I asked which one the MUMmer truth supports.

| Set | t | Pairs | Rulings changed by bracket | In to out | Out to in | Bracket matches MUMmer | Exact matches MUMmer | Of the changed pairs, with an indel loss |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C. jejuni | 2 | 250 | 3 | 3 | 0 | 3 | 0 | 2 |
| C. jejuni | 5 | 250 | 6 | 6 | 0 | 6 | 0 | 5 |
| E. coli ec144 | 2 | 250 | 14 | 6 | 8 | 11 | 3 | 0 |
| E. coli ec144 | 5 | 250 | 22 | 5 | 17 | 16 | 6 | 0 |
| E. coli ec150 | 2 | 250 | 16 | 12 | 4 | 14 | 2 | 2 |
| E. coli ec150 | 5 | 250 | 17 | 4 | 13 | 11 | 6 | 1 |

Against the minimap2 truth, bracket matches in 3 of 3 and 5 of 6 (C. jejuni) and 42 of 69 (E. coli). Exact matches in 0, 1 and 27 of those.

- In C. jejuni, bracket changes 3 (t2) and 6 (t5) rulings of 250. All go from in to out. All agree with the truth. Most of these pairs have an indel loss.
  So the indel effect is real in C. jejuni, but it concerns about 6% of the pairs called in (3 of 47 and 6 of 93).
- In E. coli, bracket changes 14 to 22 rulings per set, in both directions. Almost none of these pairs have an indel loss.
  The cause is SNP clusters (and the filter, which sees more compared positions), not flank indels.
  Bracket still agrees with the truth for about three in four of them (MUMmer) or three in five (minimap2).
- Strata were chosen by the earlier `d`, so close pairs are over-represented. Expect fewer changes in a real database.

### 3c. Rulings against the filtered truth

Exact and bracket each disagree with the filtered truth in 5 to 40 pairs of 250.
This disagreement is large in E. coli (33 to 40 pairs for exact at t2).
My filter on the truth items is not the same as the filter on shared sites.
I do not use this comparison to judge either method. It is in `results/rulings_vs_filtered_truth.tsv` for reference.

## Bracket alignment compared with exact CAST and the truth

Strata here come from the earlier `d`, not from the truth. This avoids a selection bias.
(An earlier cut by truth `d` made bracket look like an over-counter at low `d`. That was regression to the mean.)

Filtered `d`, mean absolute error against the MUMmer truth after the filter:

| Set | Earlier d | Exact | Bracket |
|---|---|---:|---:|
| C. jejuni | 0 to 2 | 0.84 | 0.58 |
| C. jejuni | 3 to 5 | 0.98 | 0.64 |
| C. jejuni | 6 to 10 | 2.64 | 2.20 |
| E. coli ec150 | 0 to 2 | 1.96 | 1.44 |
| E. coli ec150 | 3 to 5 | 1.96 | 1.90 |
| E. coli ec144 | 0 to 2 | 1.74 | 1.48 |
| E. coli ec144 | 3 to 5 | 1.76 | 1.48 |

Bracket lowers the error in every row, by a small amount. The mean error stays negative for both (about minus 0.6 to minus 1.5 SNPs).
Bracket recovers only part of the gap. Some of the gap is not due to a flank variant.
Against minimap2 the picture differs in C. jejuni: bracket exceeds the minimap2 count by more than 2 in 11 of 98 close pairs.
So the two truths do not agree on the bracket accuracy for C. jejuni.

Cost on `n`: bracket adds aligned bases between anchors. The mean `n` rises by 1.6% (C. jejuni, up to 10.5%), 2.2% (ec144) and 2.5% (ec150).
For close pairs the gain is 18,000 sites (C. jejuni) and 98,000 to 127,000 sites (E. coli).
The sites lost to flank variants are only 170 to 560 per pair. So the gain in bracket `n` is 30 to 770 times the loss it should repair.
It aligns bases between anchors that are not single-copy sites, such as repeats.
I did not test whether this is correct. Record 0009 open point 1 (paralogs) is therefore still open.

## What this decides

**Normal distance path.** Do not move bracket alignment into `cast dist` or `cast name` on this evidence.
The flank-indel loss is too small to justify the change.
Bracket changes `n` for every pair, and I did not test its paralog behaviour.

**Record 0009.** Keep it "proposed". My recommendation is a decision for Ant (card).

- The indel part of its Context is weak. It names "a SNP next to an indel" as a main case.
  The data show that a SNP next to a SNP is the larger loss in E. coli.
- The confirmation scope of the record (SPEC 7.7, names stay exact) fits the data.
  When bracket changes a ruling, it usually moves toward the truth.
- Open point 1 (paralogs) and the `n` inflation are not resolved. They need a measurement before acceptance.

**SPEC 3.1.** Add a measured statement: in close C. jejuni pairs, a flank indel removes about 240 sites per pair and 2 to 4% of true SNPs.
In E. coli it is 0 to 5 sites per pair and 0.1 to 1.2% of true SNPs. The proposed text is in `docs/decisions/0009-bracket-alignment-for-cast2.md`.

## Limits

- Two species, three sets. Not tested: Salmonella (clonal, indel-poor, earlier result), TB, Klebsiella, S. aureus, Streptococcus.
- Raw deposits. No read mask was applied. Some indels may be assembly errors, mainly in homopolymers. A masked read pipeline may lose more or fewer sites.
- Both truths are alignments. They may place a SNP next to an indel by error. The enrichment may be partly artefact.
- The truth leaves out repeats (`show-snps -C`, primary alignments). CAST also leaves out multi-copy sites, but not in the same way.
- Strata came from an earlier `d`, so the pairs are not a population sample. The pairs share genomes. The intervals are too narrow.
- The truth filter is a port of SPEC 4 onto truth items. It is not the same as the filter on sites. I use it only for strata and for the enrichment, not as a verdict.
- C. jejuni sets cj300 and the two E. coli sets share no genomes. Results are per set. No pooled figure is claimed.

## Files

| File | Content |
|---|---|
| `01_sample_pairs.py` | Draws the 750 pairs. |
| `02_run_pairs.py` | Runs CAST and MUMmer for each pair and counts the loss by cause. |
| `03_analyse.py` | First tables. |
| `04_per_snp.py` | Flank geometry and the filter for each truth SNP. |
| `05_minimap2_truth.py` | Second truth. |
| `06_final_tables.py` | Final tables. |
| `results/final_tables.md` | All tables for both truths. |
| `results/pairs_geometry.tsv` | One row per pair: CAST values, truth values, loss counts. |
| `results/ruling_flips.tsv`, `results/error_by_repo_stratum.tsv` | Ruling and error tables. |
| `docs/decisions/0009-bracket-alignment-for-cast2.md` | Proposed text for record 0009 and SPEC 3.1. Not applied. |

To reproduce: download the 455 genomes listed in `results/genomes.tsv` with `analysis/m3_dominant_clone/download.py`.
Profile them with `cast profile`. Run `02_run_pairs.py`, then `04`, `05`, `06`.
The environment holds mummer4 4.0.1 and minimap2 (conda).

## Further work (not done)

1. A paralog guard for bracket. Measure the bracket SNPs that fall in multi-copy regions.
2. The loss at alignment and contig edges: 1,300 to 8,000 sites per pair, and about 5% of close-pair SNPs lie within 15 bases of an edge.
3. A test on masked reads, and on a clonal genus with many homopolymer indels, such as a second Campylobacter set.
4. A check of the real indel events in C. jejuni close pairs against the raw reads. This separates assembly error from true variation.
