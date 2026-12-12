# CAST against SKA2 plus the same cluster rules; bracket alignment; syncmer brackets

- Date: 2026-12-12.
- Question 1: the review says the fair null is "SKA2 distances fed into a HierCC- or LIN-style rule". Does CAST add anything to that?
- Question 2: does bracket alignment (record 0009, proposed) recover real outbreak SNPs that sit next to indels or other SNPs?
- Question 3 (added during the study): does the syncmer-bracket proposal (SBCCT) hold its claims?
- Data: the 146 QC-pass PHE *S.* Enteritidis isolates of the M6 study and the PHE replay (116 in the 2014 outbreak). NCBI SKESA assemblies, masked with each isolate's own reads (SPEC 7.2). The masked assemblies are kept outside the repository (README step 1 rebuilds them).
- Truth: Snippy SNP distance on each isolate's own closed reference (M6 study; read-based). MUMmer dnadiff was also run on a sample (section 5 explains why it is not used as truth).
- Outbreak pairs: the 6,555 pairs within 25 SNPs by CAST.
- Code and tables: analysis/ska2_rules. Each number below comes from a file in analysis/ska2_rules/results.

## 1. What this means for outbreak calls

1. **On the same masked assemblies, CAST counts SNPs like the reads do; SKA2 adds SNPs at repeats.** CAST equals the Snippy count in 5,325 of 6,555 outbreak pairs (81%), within 1 SNP in 6,473 (99%). SKA2 equals it in 3,363 (51%), within 1 SNP in 5,523 (84%). SKA2 is never below CAST and is above it in 2,530 pairs (by 1 to 8 SNPs).
2. **The cause is one rule, not a new algorithm.** All 26 SKA2-only SNPs in a random sample of 15 pairs sit where the flanks occur 2 or more times in the unmasked assembly (repeat copies). The read mask hides one copy. SKA2 then compares the other copy as if it were unique, so paralogous copies count as SNPs. CAST counts copies before the mask (SPEC 2.3, record 0011) and drops these sites. SKA2 could adopt this rule.
3. **For 0 to 2 SNP transmission calls, this matters.** Snippy calls 664 pairs identical. With the label alone (leader rule), SKA2 puts 385 of them in different t0 clusters; CAST puts 9. At t2 (1,378 Snippy pairs within 2 SNPs), SKA2 splits 380 and CAST 202 (the known weakness of the leader label, SPEC 7.9). With the HierCC-style nearest-neighbour rule at t2: SKA2 207, CAST 7.
4. **With bridges (merged view), SKA2 and CAST give the same outbreak clusters at 5, 10 and 25 SNPs** (adjusted Rand index against Snippy 1.000 for both). At t0 and t2 they differ by 1 to 3 split pairs. So the review is right that the clustering layer alone adds nothing over "SKA2 plus a rule".
5. **Without the read mask, CAST and SKA2 are equally poor.** On raw NCBI assemblies (4,753 pairs with both values), CAST equals Snippy in 687 pairs (14%) and SKA2 in 607 (13%); both read about 2 SNPs too many on average. The mask, not the k-mer method, is what makes a 2 to 5 SNP call possible.
6. **Bracket alignment recovers real SNPs, but none next to indels or other SNPs in this outbreak.** It added 138 SNPs in 135 of 6,555 pairs (2%). All 138 sit next to a masked base, where exact CAST loses the site because the window holds an N. In 116 of the 135 pairs, the new count is closer to Snippy (18 further, 1 the same). Exact agreement with Snippy rises from 5,325 to 5,414 pairs. No pair moves across 0, 2 or 5 SNPs; 9 move across 10 SNPs.
7. **The indel blind spot of exact CAST (and SKA2) cost no outbreak SNP here.** Bracket alignment aligned 5,244 small indels in 3,901 pairs and found 0 substitutions next to them. In this clonal serovar at outbreak scale, SNPs within 15 bases of an indel or another SNP did not occur in the read-supported data. This is one serovar; a recombining or hypermutable species can differ.
8. **The syncmer-bracket proposal fails its central claim.** With primary syncmer loci, as proposed, 0 to 8 of 235 Snippy-confirmed SNPs were found across 5 parameter sets (0% to 3.4%), although 97% to 99.6% of loci were shared. A SNP changes which nearby k-mers are syncmers, so the locus that holds the SNP gets a new ID and has no partner. With nested brackets (anchors shared by both isolates, as record 0009), it found 234 of 235: the same as bracket alignment on CAST sites. Its payload is 6.6 to 12.8 MB per isolate (gzip), not 150 to 300 KB.

## 2. SNP distance on outbreak pairs (6,555 pairs within 25 SNPs by CAST)

| Method (input) | Equal to Snippy | Within 1 SNP | Mean minus Snippy |
|---|---|---|---|
| CAST (masked) | 5,325 (81.2%) | 6,473 (98.7%) | -0.05 |
| CAST + bracket alignment (masked) | 5,414 (82.6%) | 6,481 (98.9%) | |
| SKA2 0.5.1 (masked) | 3,363 (51.3%) | 5,523 (84.3%) | +0.56 |

SKA2 minus CAST on the same masked assemblies: 0 in 4,025 pairs, +1 in 1,612, +2 in 550, +3 in 235, +4 to +8 in 133. Never negative.

On raw assemblies (4,753 pairs; the unmasked CAST table of the PHE replay covers 106 genomes only): CAST (filtered d) equal to Snippy 687, within 1 SNP 2,118, mean +1.91; SKA2 607, 1,883, +2.19.

The recombination filter (SPEC 4) changed no outbreak pair on the masked set. On raw assemblies it removed clusters of contig-end errors: in one traced pair, SKA2 and raw CAST both read 7 SNPs, 6 of them within 400 bases of contig ends; filtered CAST read 1 and Snippy 0. This is a side effect of the filter, not its purpose, and it is not tested further.

## 3. The same cluster rules on CAST d and SKA2 d (masked)

Pairs that Snippy puts within t SNPs but the rule puts in different clusters ("split"), and agreement with Snippy single linkage (adjusted Rand index, ARI):

| t | Rule | CAST split | SKA2 split | CAST ARI | SKA2 ARI |
|---|---|---|---|---|---|
| 0 | leader (label) | 9 | 385 | 0.964 | 0.555 |
| 0 | nearest neighbour | 4 | 145 | 0.969 | 0.845 |
| 0 | merged (bridges) | 4 | 5 | 0.969 | 0.968 |
| 2 | leader | 202 | 380 | 0.715 | 0.596 |
| 2 | nearest neighbour | 7 | 207 | 0.990 | 0.902 |
| 2 | merged | 0 | 3 | 0.998 | 0.993 |
| 5 | leader | 61 | 84 | 0.892 | 0.885 |
| 5 | nearest neighbour | 15 | 18 | 0.979 | 0.978 |
| 5 | merged | 0 | 0 | 1.000 | 1.000 |
| 10 | leader | 42 | 104 | 0.604 | 0.590 |
| 10 | merged | 0 | 0 | 1.000 | 1.000 |
| 25 | all three | 0 | 0 | 1.000 | 1.000 |

Snippy pairs within t: 664 at t0, 1,378 at t2. Against SnapperDB the merged view gives the same ARI for both (t0 0.977, t5 0.566, t10 0.977); SnapperDB t5 clusters chain through isolates outside this set (PHE replay report). In the SKA2 merged view, one t0 group holds two isolates 6 SNPs apart by SKA2's own count (CAST: at most 1); repeat-copy SNPs make the chains noisier.

Check of the rule code: analysis/ska2_rules/rules.py fed with CAST d reproduces every number of the PHE replay (cast name build plus compare.py): cluster counts, largest and widest clusters, split pairs and ARI, at every level.

## 4. Bracket alignment (record 0009) on all 6,555 outbreak pairs

- Prototype: analysis/flank_rescue/rescue.py, unchanged, with copies counted before the mask as in SPEC 2.3. Its exact d equals `cast dist` d in 6,454 of 6,555 pairs (98.5%); the rest differ by window rules at N and palindromes.
- Added substitutions: 138 in 135 pairs. Ungapped brackets: 138; all hold a masked base. Aligned (gapped) brackets: 0.
- Effect on calls: no pair crosses t0, t2 or t5; 9 cross t10.
- Three isolates (GCA_008037315.1, GCA_008071815.1, GCA_008367655.1) take part in 92 of the 135 pairs. Their masks are dense near the recovered SNPs; the cause is not confirmed.
- Indels: 5,244 small indels aligned in 3,901 pairs; no substitution next to any of them.

Meaning: in this outbreak, record 0009 does not fix an indel problem, because there was none to fix. It does recover a few real SNPs that the mask hides from exact CAST. This is a smaller benefit than the design study expected.

## 5. Why dnadiff is not the truth here

On 30 random outbreak pairs, dnadiff on the masked assemblies reported 441 substitutions; Snippy reported 237 and CAST 235. In one traced pair (CAST 2, Snippy 2, dnadiff 18), 14 of the 16 extra substitutions sit in one 834 bp contig aligned to a paralogous copy (14 differences in 400 bases), and 2 sit 35 bases from a contig end. Assembly against assembly on draft genomes counts paralog and contig-end differences as SNPs. The near-SNP and near-indel classes of dnadiff are therefore not evidence of SNPs that CAST misses.

## 6. Syncmer brackets (SBCCT idea)

Prototype: analysis/ska2_rules/syncmer_brackets.py. Canonical open syncmers (Edgar 2021), single-copy anchors only, the record 0009 alignment costs and caps. Sweep on 30 random outbreak pairs (235 Snippy SNPs at the shared sites; exact CAST 235):

| k, s, t | Primary loci: SNPs found | Loci shared | Nested brackets: SNPs found | Payload, gzip |
|---|---|---|---|---|
| 15, 7, 3 | 0 | 99.4% | 234 | 12.8 MB |
| 21, 11, 5 | 8 | 99.6% | 234 | 6.8 MB |
| 31, 15, 7 | 0 | 99.6% | 234 | 9.9 MB |
| 31, 7, 3 | 0 | 99.2% | 234 | 7.1 MB |
| 31, 5, 2 | 0 | 97.1% | 234 | 6.6 MB |

Payload: one 4.69 Mb genome, 8-byte locus hash plus the bracket bases at 2 bits per base. The bases alone need at least 1.17 MB at 2 bits per base. A payload of 150 to 300 KB cannot hold the bracketed sequence.

Claims, one by one:

- "Adjacent SNPs and indels inside the bracket do not alter the Locus Context ID": **false.** The SNP changes the syncmer choice near it, so the locus ID changes in one isolate.
- "Nested brackets preserve identity": **true in effect, but then it is record 0009** (anchor-and-align over shared anchors, as in MUMmer and andi), with syncmers in place of CAST sites. No gain over bracket alignment on these pairs.
- "Version-free": **false.** k, s, t, the s-mer hash, the alignment costs and the caps all change the result, so a spec must fix them.
- "Compact 150 to 300 KB payload": **false** if the payload holds the bracket alleles (section above).
- Not tested: unitig input, ONT homopolymer jitter, the recombination scan, the LSH prefix.

## 7. Answer to the review

- The review is right that CAST's distance is SKA2's split k-mer distance, and that the clustering rules add nothing that SKA2 plus the same rule would not give with bridges at 5 to 25 SNPs.
- One measured difference remains: on read-masked assemblies, CAST's copy count before the mask keeps 0 to 2 SNP calls in line with the reads, and SKA2 does not. This is a definition rule that SKA2 could adopt. It is part of what a typing standard must fix, not an algorithm.
- Bracket alignment is not, on this evidence, what CAST adds over SKA2 for outbreak calls.

## 8. Limits

- One clonal serovar and one dense outbreak. Recombining species (Campylobacter, pneumococcus) and species with frequent small indels in homopolymers can differ.
- SKA2 was run on assemblies. SKA2 can also build from reads; that mode is not tested here and is the fairest SKA2 comparison still missing.
- Snippy truth uses one closed reference per isolate and calls only its core; it is not independent of every artefact.
- The wgMLST ARI in this thread uses single linkage on the allele distances of dist_agree.tsv. At t5 it differs from the PR 74 report (leader 0.977 here, 0.892 there). The cause is not confirmed; this report uses Snippy and SnapperDB for its conclusions.
