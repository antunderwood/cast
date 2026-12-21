# Window-capped signatures: pre-registration (21 Dec 2026, written before any blind-set distance or signature exists)

## Question
Does a signature that caps the contribution of each genomic window (instead of one toggle per derived SNP, plus a per-genome density mask) reach recall >= 0.99 at d <= 10 (and <= 5) on untouched data, at a candidate cost no worse than shortlist2 frozen M(3,500) margin 12?
Screen only. Truth = d_filtered from `cast dist` (default filter, SPEC 4), full pair matrix.

## Windows are in the FOUNDER's frame
Genome g is compared with its primary founder F (t250 cover, f = 0.5, delta = 1, snapshot order = accession order, as shortlist2). The derived set of g is the shared sites with different alleles. Each derived site gets the window (F contig index, floor(F offset / W)). Two genomes compared against the same F therefore agree on window ids. (Windows in g's own order would put one shared SNP in different windows for two genomes, and nothing would cancel.)

## Candidate families (frozen list)
UC (unary counter): window w holding c derived sites toggles bits h(w,k) mod B for k = 1..min(c, C). Signature distance is then the sum over windows of |min(cA,C) - min(cB,C)|, which is never above the unfiltered d (property, tested), and an import window adds at most C bits, whatever its SNP count.
HY (hybrid): windows with c <= C keep one site-hash toggle per derived site; windows with c > C are replaced by C window bits.
Grid: W in {500, 1000, 2000} bp; C in {1, 2, 3} (HY: {2, 3}); B in {256, 512, 1024}; margin m in {0, 2, 4, 8, 12}. Candidate rule: signature distance <= t + m.
Baselines on the same pairs: S0 raw m8; shortlist2 frozen M(T0=3, w=500 shared sites) m12 (re-implemented from the bundle code, checked against the stored round 2 counts).

## Selection (tuning sets cj300, ec150, ec144, ecB; all seen, whole sets)
Admissible: recall >= 0.99 at d <= 5 and d <= 10 on every tuning set. Among admissible at B = 256: minimise the mean over sets of median candidates per query divided by the same for S0 m8 (set median zero counted as 1). Ties: smaller C, smaller W, smaller m. Then the same at B = 512 and B = 1024 with the other parameters frozen, reported, not chosen separately: the frozen config is the B = 256 winner, and 512 and 1024 are shown as sensitivity. If no config is admissible, report the best pooled recall and call the family FAILED.

## Blind sets (never used to tune anything)
Pool: NCBI Pathogen Detection SNP clusters (reference_target.cluster_list.tsv, PDG000000003.2979 for Campylobacter, PDG000000004.6537 for E. coli). Keep species by assembly organism name (C. jejuni; E. coli). Drop every assembly in cj300, ec150, ec144, ecB or the C18 set, and every cluster that holds one. Keep clusters with 20 to 80 members that have an assembly accession. Order clusters by sha256 of the PDS accession. Take up to 40 assemblies per cluster (first 40 by accession). Drop assemblies whose total length is outside 1.4 to 2.1 Mb (C. jejuni) or 4.0 to 6.5 Mb (E. coli). Add clusters in blocks of 5 until the full `cast dist` matrix of the pool holds at least 300 pairs with d_filtered <= 10, or 800 genomes. The matrix is computed for ALL pairs, never within-project only. The stopping rule looks at the truth matrix only, never at any signature.
Frozen config is evaluated once per blind set. Reported: recall at d <= 2, 5, 10 with exact Clopper-Pearson 95% bounds (pairs are not independent, so the bounds are optimistic), candidates per query (median, p99, mean), bytes per genome (B/8 per founder in the t250 ball plus primary), time per comparison.
Bars: recall d<=10 >= 0.99 with at least 300 true pairs; median candidates per query not more than 1.5 times shortlist2 frozen on the same set.
Limit declared now: tuning sets are the C18 E. coli and C. jejuni genomes, so the C18 sets cannot serve as blind sets. The blind pools exclude those assemblies but may share BioProjects or outbreaks with them.

## Addendum A (21 Dec 2026, after the tuning grid, before any blind signature)
Tuning result: no UC or HY config reached recall >= 0.99 at d <= 5 and d <= 10 on all four tuning sets at margins up to 12. Per the selection rule the family is FAILED as pre-registered. The only blocker for the best config (UC, W 2000, C 1, B 256, margin 12) is ecB: 20 of 21 pairs at d <= 10 (shortlist2 frozen: 21 of 21); on the other three sets it reaches 0.999, 0.999, 0.997. Recall rises with W in the grid (500, 1000, 2000), so a post hoc extension is run: C = 1, B = 256, W in {4000, 8000, 16000} bp, margin in {8, 12, 16}. This is exploratory and labelled so.
Frozen for the blind sets, before any blind signature exists: (i) the grid's best by pooled recall, UC W 2000 C 1 B 256 margin 12; (ii) the extension winner if one is admissible by the same rule (ties: smaller W, smaller margin); (iii) shortlist2 frozen M3_500 margin 12; (iv) raw margin 8. All four are reported on both blind sets; no config is chosen on the blind sets.

## Addendum B (21 Dec 2026, after the extension grid, before any blind signature or any blind distance matrix is read)
Extension result (tuning sets, margins 4, 8, 12, 16): 9 admissible at B = 256 by the rule. Winner by the rule (lowest rounded candidate ratio, then smaller C, W, margin): UC, W 8000 bp, C 1, B 256, margin 8 (recall at d <= 10 on cj300, ec150, ec144, ecB: 1.000, 0.996, 0.996, 1.000; candidate ratio to S0 m8 1.44; shortlist2 frozen 1.69).
Frozen for the blind sets: (i) UC W 2000 C 1 B 256 m12; (ii) UC W 8000 C 1 B 256 m8 (the extension winner, a post hoc search on seen data); (iii) shortlist2 M3_500 m12; (iv) raw m8. Sensitivity (not chosen): (ii) at B 512 and 1024, and (ii) at margins 12 and 16.

## Addendum C (21 Dec 2026, after the first blind results; written before the confirmation set is fetched)
First blind results (full matrices): C. jejuni blind, 327 genomes, 1,096 true pairs at d <= 10: shortlist2 M3_500 m12 1096/1096, (ii) m8 1096/1096, (i) 1094/1096. E. coli blind, 161 genomes, 365 true pairs: shortlist2 338/365 = 0.926 (bar 0.99 NOT met), (i) 342/365, (ii) m8 339/365 (bar not met); (ii) at margin 12: 364/365, at margin 16: 365/365 (sensitivity rows, not frozen; the blind set is now seen). So no frozen config met the E. coli bar, and margin 12 or 16 for (ii) is a post hoc choice made after seeing this set.
Confirmation set (E. coli only; the C. jejuni bar was met): the next kept clusters in the same hash order after those used (clusters 6 onward), same rules, blocks of 5 clusters until at least 300 pairs with d_filtered <= 10 or 800 genomes, truth by the full `cast dist` matrix. Frozen now: (ii) UC W 8000 C 1 B 256 at margin 12, and at margin 16, with shortlist2 M3_500 m12 and (ii) at m8 as references. Pass bar for a margin: recall >= 0.99 at d <= 10 with at least 300 true pairs, and mean candidates per query not above 1.5 times shortlist2 on the same set.
Process note: the first E. coli matrix had a block-merge bug of mine (16 genomes had no distances); it was found when the first E. coli numbers looked wrong, fixed, and the matrix recomputed. The wrong-matrix numbers were never used. No config was changed by it.
