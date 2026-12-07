# Lab log: reference-swap study (milestone 6)

Scoping note: `docs/scoping/2026-12-04-reference-swap-study.md`. Decision records: 0001 (data policy open), 0003 (study design, proposed).

## 2026-12-04: Setup

- Data policy: open (record 0001). All data are public SRA runs and NCBI assemblies.
- Answers carried over from the scoping note (Ant, 2026-12-04):
  - Arm 1: four empirical Timme et al. 2017 sets (PeerJ 5:e3893). Sheets from github.com/WGS-standards-and-analysis/datasets at commit f12bc8f (2019-08-04), copied to `analysis/explore/data/timme/` with SHA-256 in `data/SHA256SUMS`.
  - Independent check: Timme simulated *S.* Bareilly set with truth VCF (150 variable sites, TreeToReads, anchor GCA_000439415.1).
  - Pipeline: Snippy plus snippy-core, one run per reference.
  - References: Mash distance tiers plus each set's own suggested reference.
  - Thresholds: 5, 10, 25 SNPs; t10 is the headline.
- Answers from the /bio-explore questions (Ant, 2026-12-04):
  - Arm 2: *S.* Enteritidis European outbreak (Dallman et al. 2016, Microb Genom, PMC5320589). 530 SRA runs with PHE SNP addresses (t250 to t0) from github.com/timdallman/sent_14b commit e688969 (`supplementary_table.xlsx`). Outbreak membership was defined by SNP address 1.2.3.38.38.38 against AM933172, not by epidemiology. This is a selection bias by one reference. Log it in every result for this arm.
  - Input: reads, downsampled to 50x with rasusa (seed 42).
  - Headline denominator: all pairs in a set. A pair crosses threshold t when its minimum distance over references is at most t and its maximum is above t.
  - Negative control: the set's own reference and a rotated, contig-reordered copy of it. Expected crossings: 0.
  - Long runs: in the cloud now.
- Environment: micromamba 2.10.0, env `study` (conda-forge, bioconda, strict priority). Snippy 4.6.0, snippy-core 4.6.0, bwa 0.7.18, Mash 2.3, rasusa 5.1.1, seqkit 2.14.0, sra-tools 3.4.1. Explicit lock: `analysis/explore/env/study.lock.txt`.
- Network: ENA and NCBI hosts were added to the cloud environment on 2026-12-04.
- Timing check (not an outcome result): SRR498373 against GCA_000439415.1. Download 52 s, rasusa 26 s, Snippy 54 s on 4 CPUs. 89 SNPs called; this isolate is an outgroup.

## Open before the plan is frozen

- RESOLVED (Ant, 15:29): distance = snp-dists on core.full.aln (pairwise, sites called in both); core.aln (core-only) is a robustness run.
- RESOLVED (Ant, 15:29): intervals = bootstrap over isolates within each set, 2,000 resamples, fixed seed. Record 0003 must change from exact binomial.
- RESOLVED (Ant, 15:29): arm 2 = seeded random 150 of the 530 isolates (seed 20261204).

## 2026-12-04: Reference choice (design step, no outcome seen)

- Script: `analysis/explore/01_pick_references.py`, then `02_repick_bands.py`. Pool: NCBI RefSeq complete genomes of each species, atypical excluded, seeded random 200 (seed 20261204). Mash 2.3, sketch size 10,000.
- First bands (T1 0.0002 to 0.002, T2 0.004 to 0.012, T3 0.015 to 0.035) left Listeria with no T1 and no T3, and Bareilly with no T1. Post hoc design change (made after seeing Mash distance distributions, before any SNP distance): T1 [0.0002, 0.003], T2 [0.004, 0.012], T3 [0.015, 0.05], each pick nearest to 0.001, 0.008 and 0.025. Old picks kept in `work/refs/references.v1.tsv`.
- Listeria and Bareilly have no genome between 0.0002 and 0.003 in the sample (Listeria: 4 genomes under 0.00005, which are likely the same strain, then 0.0037). These two sets have no T1 tier.

| Set | T0 own | T1 near | T2 mid | T3 far |
| --- | --- | --- | --- | --- |
| Listeria 1408MLGX6 | GCA_001047715.1 CFSAN023463 | none | GCF_002208215.1 (0.0077) | GCF_008807875.1 (0.0372) |
| Bareilly 1203NYJAP | GCA_000439415.1 CFSAN000189 | none | GCF_040822535.1 (0.0100) | GCF_000493295.2 Poona (0.0183) |
| Campylobacter 0810PADBR | GCA_001879185.1 D7331 (27 scaffolds) | GCF_000025425.1 IA3902 (0.0006) | GCF_037671125.1 (0.0080) | GCF_001506705.1 (0.0250) |
| E. coli 1405WAEXK | GCA_000703365.1 2011C-3609 (7 contigs) | GCF_024300765.1 (0.0004) | GCF_900636795.1 NCTC9064 (0.0087) | GCF_052907965.1 (0.0252) |
| Enteritidis sent14b | GCA_000009505.1 P125109 | GCF_001973785.2 CFSAN051827 (0.0010) | GCF_003590755.1 Dublin (0.0060) | GCF_000493295.2 Poona (0.0178) |

- Negative control reference R0rot: each T0 contig rotated by half its length, contig order reversed. Draft T0s (E. coli, Campylobacter) are not circular, so rotation adds an artificial junction per contig; reads that span it do not map. Expected effect: a few hundred bases fewer called; no SNP change.

## Analysis plan (2026-12-04), frozen before any SNP distance is viewed

- Question: In public outbreak sets, what fraction of all isolate pairs falls on different sides of t = 5, 10, 25 SNPs depending only on which reference Snippy maps to? Headline: pooled arm 1 rate and arm 2 rate at t10.
- Prior knowledge: PoC simulation gave 4.0% (45 of 1,128) at t10. Pightling 2014, Bush 2020, Valiente-Mullor 2021 show reference effects on calls. I have not seen SNP distances for these sets. Dallman 2016 SNP addresses are known (389 of 530 in 1.2.3.38.38.38).
- Unit: the isolate. Pairs share isolates and are not independent. n: arm 1 sets 9, 22, 22, 31 isolates (outbreak 3, 14, 18, 28); arm 2 150. Intervals: bootstrap over isolates within each set, 2,000 resamples, seed 20261204, percentile 95%.
- Design: per set, all references in the table plus R0rot. Reads downsampled to 50x (rasusa 5.1.1, seed 42, genome size from T0). Snippy 4.6.0 defaults. snippy-core 4.6.0 defaults (no mask). Distance: snp-dists on core.full.aln (pairwise, sites called in both). A pair crosses t when min over references <= t < max over references, over the real tiers only (not R0rot).
- Positive control (independent check): Timme simulated set against GCA_000439415.1. Pass: per isolate, Snippy SNP recall >= 0.95 against the truth VCF, and at most 2 false-positive SNP sites per isolate; pairwise distances equal truth distances for >= 95% of pairs. Fail: stop and report before arm runs count.
- Negative control: crossings between T0 and R0rot, per set. Acceptable: 0. Any crossing is a finding and sets the noise floor; the headline is then reported beside it.
- Robustness set: (1) leave-one-set-out for the pooled arm 1 rate; (2) alternative distance: core.aln (core-only) with snp-dists; (3) depth covariate: full depth instead of 50x for arm 1 only; (4) alternative method: none planned (SnapperDB is out of scope). Fragile: headline changes by more than half its value, or its interval includes the negative-control rate, under any of (1) to (3).
- Refutation: the t10 crossing rate is not above the R0rot rate (interval overlaps), or is below 1% in both arms.
- Diagnostics: per isolate per reference, fraction of reference called (non-gap, non-N) and SNP count; flag isolates whose T0 fraction is under 0.90. Failure looks like: one isolate drives most crossings (check leave-one-isolate-out counts).
- Sample QC and exclusion (fixed now): exclude an isolate from its set if the downsampled depth is under 30x, or under 90% of T0 is called, or Mash distance to T0 is above 0.05 (wrong species). Log each exclusion; rerun the headline with and without excluded isolates.
- Filters: Snippy defaults only (mincov 10, minfrac 0, minqual 100 as in 4.6.0). Independent of the outcome because they are fixed before any distance.
- Test family: descriptive rates with intervals; no hypothesis tests. Three thresholds x two arms = 6 rates; all are reported.
- Status target: pre-specified (public data; the hypothesis came from the PoC simulation, not from these data).
- Post hoc run budget before asking Ant: 3.

## 2026-12-04: Run fixes (implementation only, no outcome seen)

- ENA lookups and EBI FTP downloads failed now and then (curl exit 35, empty API reply). Added retries with backoff; an isolate that still fails is skipped and listed in `runs/<set>/skipped.txt`.
- The species QC used `mash dist -r -m 2` on reads. It gave 0.197 for a simulated isolate of the reference strain itself, because read errors add k-mers. Changed to `mash screen` (identity of T0 contained in the reads). The rule "Mash distance to T0 above 0.05" is applied as "screen identity below 0.95". This is a change of tool for the same rule, decided before any SNP distance.
- Snippy's `ref.fa` is a link into its `reference/` folder; the clean-up step now keeps `reference/ref.fa` and its index.
- Convention defect in the Timme simulated truth VCF: for all 151 records the REF base matches GCA_000439415.1 contig 1 at POS-1, and only 45 match at POS. The file's POS is one past the 1-based position. `05_check_sim.py` subtracts 1. Found when a first check gave 0 true positives for every isolate. That first check also ran early on 16 of 23 isolates (a wait-condition bug); it does not count.

## 2026-12-04: Independent check, Timme simulated set (result)

- Plan reference: positive control in the frozen plan. Pass: per isolate recall >= 0.95 and <= 2 false positives; >= 95% of pairs exact.
- Method: `05_check_sim.py work results/sim_check`. 23 isolates, reads at about 39x (below 50x, so not downsampled), mash screen identity to T0 0.9991 for all. Snippy 4.6.0 to GCA_000439415.1; snippy-core; snp-dists 0.8.2 (`-m`) on core.full.aln.
- Scoring bugs found in my check script before the result below, all in the scorer, none in the pipeline:
  1. Truth VCF POS is one past the true position (see above).
  2. Counted only Snippy `TYPE=snp`; adjacent SNPs come as `mnp` or `complex`. Now scored from `snps.aligned.fa`, the same input snp-dists uses.
  3. Snippy writes `snps.aligned.fa` records in varying order; now selected by name.
  4. Truth GT 2 (multi-allelic) was ignored; now scored by allele.
- Result:
  - Per isolate: 19 of 23 isolates have 0 FN and 0 FP. The 4 outgroup isolates (76 to 92 SNPs from the anchor) each miss the same 3 sites (79663, 3682309, 4430717), where Snippy reports no coverage (`-`). 0 FP in all isolates. Isolate criterion: PASS.
  - Pairs: 177 of 253 exact (0.70). Pair criterion (>= 0.95): FAIL.
  - All 173 pairs with truth distance <= 40 SNPs are exact. All 76 mismatches have truth distance >= 81 and are undercounts by 3 to 5 SNPs (the 3 uncovered sites). All 153 outbreak-outbreak pairs are exact.
- Interpretation: Snippy at about 40x is exact at every distance that matters for t5, t10 and t25 in this set. The frozen pair criterion fails only because of pairs far above every threshold. Status: positive control failed as frozen; the threshold-range result is post hoc.
- Decision asked of Ant: accept the check for the threshold range, or treat it as a fail.
- Decision (Ant, 2026-12-04 16:47): accept the check for the threshold range (pairs up to 40 SNPs), and add a coverage check. The report states that the frozen pair criterion failed.
- Coverage check, defined now, before any arm result: for each set, reference and pair, count the sites where one isolate has a non-reference A/C/G/T in `snps.aligned.fa` and the other has no call (`-` or `N`). This is an upper bound on SNPs that the pairwise distance can miss. Report, per threshold, the number of pairs whose distance is at or below t but whose distance plus that bound is above t. These pairs are listed beside the crossing counts; they are not removed.
- 2026-12-04 16:47: the cloud container restarted while idle and killed the detached run during E. coli isolate 1 (T3_far). Files on disk survived. The driver now runs as a tracked background task of up to 2 hours, restarted each time it ends; finished runs are skipped and partial ones are redone.
- 2026-12-04 17:10, diagnosis of the 3 sites missed in the simulated check (no arm result seen): sites 79663, 3682309 and 4430717 lie inside blocks of 1.7 to 4.9 kb that have no call in every isolate, outbreak and outgroup alike (e.g. 78590 to 83223). The 31-mers at these sites occur 2 to 5 times in the reference, so these are repeat regions (likely rRNA operons, not confirmed). Snippy drops reads with mapping quality under 60, so it calls nothing there. This is not a per-isolate coverage failure. Consequence: the coverage check as defined (one isolate called, the other not) cannot see this case, because both isolates are uncalled.
- Decision (Ant, 2026-12-04 17:11): extend the coverage check. Defined now, before any arm result:
  1. n per pair and reference: positions in `core.full.aln` where both isolates have A, C, G or T. Reported beside every distance.
  2. No-call length per reference: positions where every isolate of the set has `-` or `N`, plus the mean no-call length per isolate.
  3. Flag: a pair whose n varies by more than 5% of its median n across the real tiers (T0 to T3). Flagged pairs are listed beside the crossing counts; they are not removed. The 5% cut-off is my choice, made before any result.
- 2026-12-04 18:48: the tracked task reached its 2 h limit during Campylobacter (6/22 done). Relaunched; finished runs are skipped.
- 2026-12-04 20:48: the tracked task reached its 2 h limit during Campylobacter (16/22 done). Relaunched; finished runs are skipped.
- Decision (Ant, 2026-12-04 21:32): keep all 150 sampled Enteritidis isolates in arm 2, although the run now ends about 08:00 UTC on 6 Dec.
- 2026-12-04 22:48: the tracked task reached its 2 h limit during S. Bareilly (14 of 23 started or done). A prefetch of SRR498433 had an MD5 mismatch; the main loop retries it. Relaunched.
- 2026-12-05 00:48: the tracked task reached its 2 h limit during Listeria (16 of 31 done). S. Bareilly finished with 23 of 23. Relaunched.

## Arm 1, preliminary (2026-12-05 01:30 UTC; 3 of 4 sets, Listeria still mapping)

- Scripts: `06_analyse_set.py SET work results/arms` per set, then `07_pool.py results/arms`. numpy 2.5.5 added to env `study` (lock updated; additions only). `06` asserts that its own d equals snp-dists for every pair and reference; the assertion passed for all 3 sets.
- No isolate failed QC (E. coli 9, Campylobacter 22, S. Bareilly 23).
- Pooled arm 1 (3 sets, 520 pairs), from `results/arms/summary.md`: t10 crossing 258 of 520 (0.496, 95% CI 0.345 to 0.675). t5 the same; t25 254. Negative control (T0 vs R0rot): 0 crossings at every threshold in every set. Core-only (robustness 2): t10 209, t25 90.
- Pattern: pairs at 0 to 4 SNPs on T0 and T1 go to 9 to 36 on T2 and 40 to 140 on T3 (examples in `summary.json`, `crossing_pairs`). The crossings come from the T2 and T3 references, not from T0 vs T1.
- Mechanism check, `08_inspect_pair.py` on 3 pairs (Bareilly SRR498397 vs SRR498399 on T2 and T3; Campylobacter SRR1993270 vs SRR1993271 on T3): 61 of 62, 111 of 111 and 43 of 43 differing sites have a no-call in one of the two isolates within 100 bp. The baseline for sites called in both is 0.15, 0.16 and 0.10. So the extra differences sit at the edges of uncalled blocks. This is 3 pairs only, not the whole set.
- The coverage check (one-sided bound) does not catch most of these: for Bareilly at t10, 154 pairs cross and 0 are coverage-flagged. All crossing pairs carry the n flag (n spread over 5% across tiers).
- 2026-12-05 02:48: the tracked task reached its 2 h limit during S. Enteritidis (11 of 150 done; Listeria finished 31 of 31). Relaunched.

## Arm 1, all 4 sets (2026-12-05 03:00 UTC)

- Listeria: 31 isolates; 1 excluded by QC (SRR1556289, depth 28.4x, under 30x). 30 pass, 435 pairs.
- Pooled arm 1 (955 pairs), `07_pool.py results/arms`: t5 403 (0.422, CI 0.320 to 0.541); t10 497 (0.520, CI 0.407 to 0.655); t25 495 (0.518, CI 0.410 to 0.649). Negative control 0 at every threshold. With the excluded isolate: t10 502.
- Robustness (1), leave-one-set-out t10: 0.488 to 0.548. Robustness (2), core-only t10: 450. Neither changes the headline by more than half. Robustness (3), full depth, is not run yet.
- Refutation criteria: not met in arm 1 (rate is above the negative control and above 1%).
- Interpretation note: the headline counts a crossing when any tier disagrees, and the T2 and T3 references drive most of it (see the preliminary section). The rate is a property of Snippy defaults with references at Mash 0.006 to 0.037, not of CAST.
- 2026-12-05 04:48: the tracked task reached its 2 h limit during S. Enteritidis (27 of 150 done). Relaunched. Disk space: 13 GB free, with about 12 GB more needed for arm 2. Freed 7 GB: deleted the simulated reads (check is done; ENA has them), hard-linked identical per-run copies of each reference, and deleted the core-only full alignments and VCFs (06 now deletes them after use).
- 2026-12-05 05:10: fault found. On restart, the prefetch thread downloaded reads for isolates that were already finished (it did not check before the download). After I deleted the simulated reads, the 04:49 restart spent 21 minutes downloading them again, and earlier arm 2 restarts likely downloaded finished isolates again. No result changed: finished runs were skipped. Fix: prefetch now skips finished isolates. Relaunched at 05:10.
- 2026-12-05 07:10: the tracked task reached its 2 h limit during S. Enteritidis (48 of 150 done). Relaunched.
- 2026-12-05 09:10: the tracked task reached its 2 h limit during S. Enteritidis (70 of 150 done). Relaunched.
- Decision (Ant, 2026-12-05 09:17): add a post hoc edge-mask check, labelled post hoc. Defined now, before it is computed: for each pair and reference, drop every site that has a no-call ('-' or 'N') in either isolate within 100 bp on either side (window p-100 to p+100 in `core.full.aln`). Masked d and masked n use only the remaining sites. Crossings use the frozen rule on masked d. Reported beside the headline; it does not replace it. The 100 bp value came from the 3-pair inspection, so it is data-informed.
- Post hoc edge mask, arm 1 (`07_pool.py results/arms`): t5 201 of 955 (0.211, CI 0.145 to 0.293); t10 151 (0.158, CI 0.094 to 0.238); t25 62 (0.065, CI 0.024 to 0.114). Unmasked: 403, 497, 495. Check: a brute-force count for Bareilly SRR498397 vs SRR498399 on T2 gives masked d 1 and n 3,701,667, equal to `06` (unmasked d 62).
- Context for the headline (one-off count from `pairs.tsv`, QC-passing pairs): every pair with min d <= 10 crosses at t10 in all 4 sets (4, 100, 154, 239 pairs; total 497). T0 vs T1 alone gives 0 crossings at t10 in the 2 sets that have a T1 (E. coli, Campylobacter).
- 2026-12-05 11:11: the tracked task reached its 2 h limit during S. Enteritidis (87 of 150 done). Relaunched.
- 2026-12-05 13:11: the tracked task reached its 2 h limit during S. Enteritidis (105 of 150 done). SRR1965742 failed its MD5 check after retries and was skipped; restarts retry it. `06` now ignores skipped.txt and counts an isolate when all its runs exist. Relaunched.
- 2026-12-05 15:11: the tracked task reached its 2 h limit during S. Enteritidis (124 of 150 done; SRR1965742 retried and finished). Relaunched.
- 2026-12-05 17:11: the tracked task reached its 2 h limit during S. Enteritidis (141 of 150 done). Relaunched. The same task now starts the full-depth run (`09_full_depth.py`, work/full) when arm 2 ends.
- Decision (Ant, 2026-12-05 17:46): use similar depths across sets in robustness (3); 150x is too much. `09_full_depth.py` now caps every isolate at 100x (rasusa, seed 42); an isolate below 100x keeps all reads. Approximate raw depth from file sizes: E. coli and S. Bareilly about 58x, Listeria about 108x, Campylobacter about 350x. Ant confirmed 100x on a card (17:47).
- 2026-12-05 18:01: arm 2 mapping finished, 150 of 150 isolates on all 5 references. The depth check (100x) started at once in the same task. Arm 2 analysis started.

## Arm 2 results (2026-12-05 18:50 UTC)

- S. Enteritidis: 150 isolates; 4 excluded by QC, all for depth under 30x (SRR3410208, SRR3585359, SRR3049783, SRR3049549). 146 pass, 10,585 pairs.
- `07_pool.py results/arms`: t5 3,606 (0.341, CI 0.254 to 0.431); t10 4,199 (0.397, CI 0.312 to 0.486); t25 6,555 (0.619, CI 0.515 to 0.731). Negative control 0 at every threshold. With excluded isolates, t10 4,258 of 11,175. Core-only t10 4,438. Post hoc edge mask t10 2,695 (0.255, CI 0.199 to 0.310); t25 377.
- Median pairwise d per reference: T0 15, T1 15, T2 (S. Dublin) 39, T3 (S. Poona) 103.
- Context (one-off count from `pairs.tsv`, QC-passing pairs): every pair with min d <= 10 crosses at t10 (4,199 of 4,199). T0 vs T1 alone (Mash 0.0010): 38 crossings at t10 (0.36% of pairs). T0, T1 and T2 together: 4,153 (T0 vs T2 alone: 4,118, from the review).
- Refutation criteria: not met in arm 2.
- 2026-12-05 19:11: the tracked task reached its 2 h limit during the depth check (E. coli 7 of 9). Relaunched `09_full_depth.py` alone; finished runs are skipped.
- 2026-12-05 21:11: depth check restarted after its 2 h limit (E. coli and S. Bareilly done; Listeria next).
- 2026-12-05 23:12: depth check restarted after its 2 h limit (Listeria 25 of 31). Disk had 5.4 GB free. Freed 13 GB: deleted leftover arm 2 reads, the full-depth reads of E. coli and S. Bareilly (their depth check is done; ENA has them), and hard-linked identical reference copies again.

## Robustness (3): depth check at 100x (2026-12-06 01:00 UTC)

- `09_full_depth.py work work/full`, then `06_analyse_set.py SET work/full results/full_depth` and `07_pool.py results/full_depth`. Same isolates and QC decisions as the 50x run.
- Pooled arm 1 at 100x: t5 403 (0.422), t10 497 (0.520, CI 0.407 to 0.655), t25 474 (0.496). At 50x: 403, 497, 495. Negative control 0. The t10 headline does not change; it is not fragile under (1) to (3).
- Post hoc edge mask at 100x: t10 176 (0.184), at 50x 151.
- Biological reading: deeper sequencing does not rescue a distant reference at t10. CORRECTION (2026-12-06, after review): an earlier version of this line said the differences do not come from low coverage. That is wrong. Close-pair inflation falls at 100x (Listeria T3 median 181 to 129; Campylobacter T2 13 to 8), but stays above t, so the crossing count does not change. Snippy writes the reference base wherever MAPQ-60 depth is 10 or more and no variant passes, so a missed variant call appears as a reference call. Depth and mapping quality near divergent regions decide where that happens.

## Review (2026-12-06)

- Three-axis review (engineering, plan faithfulness, science): /mnt/project-files/reviews/2026-12-06-reference-swap-code-review.md. Three scientific blockers: the headline equals the share of close pairs, not reference sensitivity; false SNPs on T1 to T3 are not shown against truth; the depth statement above was wrong (now corrected).
- Engineering check after review: all 1,515 snps.aligned.fa files have the full reference length, so the restart risk had no effect.
- 2026-12-06 01:40: started the recommended review follow-up while Ant's card is open: the 23 simulated isolates mapped to T0, T2 and T3 (set sim_bareilly_swap in 03). Truth distances do not depend on the reference, so any excess on T2 or T3 is false by construction. Post hoc, review-driven.
- 2026-12-06 02:40, truth test result (`10_sim_swap.py work results/sim_swap`): the 23 simulated isolates (substitutions only, no accessory-genome differences) mapped to T0, T2 and T3. For the 154 pairs with truth d <= 25: T0 exact for all 154; T2 (Mash 0.010) adds 18 to 76 SNPs (median 38), none exact; T3 (S. Poona, Mash 0.018) adds 50 to 138 (median 91). All 154 close pairs fall on the wrong side of t10 on both T2 and T3. Since truth does not depend on the reference, these extra differences are false by construction. This resolves review blocker 2 for S. Bareilly.
- Decisions (Ant, card answers seen 2026-12-06 09:04): (1) the write-up leads with close pairs per reference (of pairs within t on T0, how many cross on each other reference, and by how much); the frozen headline is kept and explained. (2) Run the truth test on T2 and T3 (done above) plus a repeat downsample of T0 and a mixed-sample check.
- Mixed-sample check (`11_mixed_check.py work results/arms`, post hoc; rule: HET on T0 above 5 times the set median): no isolate flagged in arm 1. Enteritidis: 8 flagged (HET 9,739 to 45,218; median 1,939). Without them, t10 crossings 3,763 of 9,591 pairs (before 4,199 of 10,585). T0 vs T1 alone: 7 (before 38). So most of the near-reference crossings in Enteritidis came from isolates that look mixed or contaminated, not from the reference.
- Close-pair summary (`13_close_pairs.py results/arms`; lead result as Ant chose). Among QC-passing pairs within 10 SNPs on T0, the share that exceeds 10 on each other reference, with the median shift d_Tk - d_T0:
  - T1 (near, Mash about 0.001): E. coli 0 of 4 (shift -1.5); Campylobacter 0 of 100 (0); Enteritidis 3 of 4,164 (0). Reverse direction (pairs above 10 on T0 that fall to 10 or below on T1): Enteritidis 35, 5 without the mixed-sample isolates.
  - T2 (mid): E. coli 4 of 4 (+15); Campylobacter 70 of 100 (0.70, CI 0.46 to 0.89; +13); Bareilly 154 of 154 (+53); Listeria 201 of 239 (0.84, CI 0.73 to 0.92; +12); Enteritidis 4,118 of 4,164 (0.99; +21).
  - T3 (far): all close pairs in every set (shifts +35 to +181).
- Repeat downsample (`12_seed_replicate.py work results/seed_replicate`; rasusa seed 43 vs 42, T0 only): among pairs within 10 SNPs, d changed for 17 of 244 Listeria pairs (by 0 to 1) and 14 of 100 Campylobacter pairs (by -1 to 2). 0 pairs cross t10. For distant pairs, d changed by up to 6 (Listeria) and 21 (Campylobacter). Read sampling alone moves close-pair distances by at most 2 SNPs.

## Findings (2026-12-07)

Status: pre-specified study, with review-driven post hoc checks labelled as such. Snippy 4.6.0 defaults. Within-species only; recombination not addressed.

1. A reference from the same lineage gives the same outbreak clusters. Among pairs within 10 SNPs on the outbreak's own genome, a near genome (Mash about 0.001) excluded 0 of 4 (E. coli), 0 of 100 (Campylobacter) and 3 of 4,164 (S. Enteritidis). This is inside the read-sampling noise (close-pair shifts of at most 2 SNPs). Most remaining near-reference disagreements in Enteritidis came from 8 isolates that look mixed (38 crossings fall to 7 without them).
2. A reference from another lineage or serovar breaks outbreak clusters. On the mid reference, 70% to 100% of close pairs exceed 10 SNPs (median shift +12 to +53). On the far reference, 100% do (+35 to +181).
3. These extra differences are false. Simulated S. Bareilly isolates with known point mutations gained 18 to 76 SNPs on the mid reference and 50 to 138 on S. Poona, while the own reference gave the exact truth for all 154 close pairs.
4. Mechanism (partly shown): Snippy writes the reference base wherever MAPQ-60 depth is 10 or more and no variant passes. A missed variant call in one isolate therefore reads as a confident reference call, and the pair gains a difference. These sites cluster next to low-coverage and uncalled positions in regions that differ between lineages. Masking 100 bp around uncalled sites removes about 70% of crossings in arm 1 and 35% in Enteritidis, so it is not the whole cause. Depth lowers the inflation (Listeria far reference +181 to +129 at 100x) but does not remove it.
5. The frozen headline (52% of all arm 1 pairs and 40% of Enteritidis pairs cross t10) is correct as computed, but it equals the share of close pairs in each set. It does not measure reference sensitivity and should not be quoted alone.

Implication for CAST: the risk to cross-border comparison is real when labs use references from different lineages, and absent when they use a close reference. CAST's case is that no lab has to agree on, or find, a close reference per lineage. This study measured a mapping pipeline, not CAST. CAST must still show that its distances match close-reference distances, including in regions that differ between lineages.

Limits: one genome per tier (reference-pick variance not in the intervals); T2 and T3 are other serovars or lineages, so they are a stress test; the simulated truth set has no pair between 5 and 26 SNPs and covers one species; arm 1 sets are small (E. coli 9 isolates).

## Targeted rerun: no reference base without read support (2026-12-07)

Rule (Ant, 2026-12-07, fixed before results): keep a REF base in snps.aligned.fa only if ref reads >= 10 and >= 90% of reads (bcftools mpileup, MAPQ 60, BQ 13); else N. Script: explore/14_supported_ref.py. Output work/supref.

Simulated S. Bareilly (python -I 10_sim_swap.py work/supref results/supref_sim), 154 pairs with truth <= 25:
- T0: exact 154/154 (unchanged). Mean drop ~70 REF positions per isolate.
- T2: false SNPs median 8.5 (0 to 19), was 38 (18 to 76); wrong side of t10: 57, was 154.
- T3: median 29 (0 to 63), was 91 (50 to 138); wrong side of t10: 148, was 154.

Real S. Bareilly (python -I 06_analyse_set.py bareilly_1203NYJAP work/supref results/supref), 253 QC pairs, 154 close at t10 on T0:
- Mean REF positions dropped per isolate: T0 15,184; T2 17,933; T3 17,950; R0_rot 15,386. Median n per pair falls by about 25,000 (0.5%).
- d change vs main run: T0 median 0 (-3 to 0); T2 median -47 (-121 to -17); T3 median -83 (-175 to -36).
- Close pairs excluded at t10: T2 12/154 (was 154/154), shift median +3 (0 to 12); T3 80/154 (was 154/154), shift median +10.5 (0 to 266). Joined on tier: 0. R0_rot crossings: 0.

Open item (2026-12-07, Ant): one real S. Bareilly pair, SRR498403 vs SRR498442, has d = 0 on T0_own and d = 266 on T3_far (n = 4,073,956) after the read-support rule. The cause is not known. Not investigated in this study. The residual false SNPs on T2 and T3 after the rule are also not explained.
