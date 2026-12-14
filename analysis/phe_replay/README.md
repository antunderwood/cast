# PHE S. Enteritidis replay, month by month

Reproduce (work directory outside the repo; about 6 h on 4 cores for the 146 set):

1. `phe_table.py` joins the PHE SnapperDB table (../explore/data/sent14b) with the NCBI
   Pathogen Detection metadata (PDG000000002.4332) to get one GCA assembly per run.
2. Download the assemblies with ../m3_dominant_clone/download.py.
3. `mask_one.sh` masks each assembly with its own reads (SPEC 7.2, agreement rule;
   reads from the NCBI SRA open-data bucket, sra-toolkit 3.0.3, bwa 0.7.17,
   samtools 1.19.2) and profiles it with `cast profile`.
4. `snapshots.py` writes one snapshot list per month of sample date.
5. `run.sh WORK_DIR` names the genomes month by month and writes the merged view
   after each month.
6. `compare.py WORK_DIR OUT [wgmlst_address.tsv]` scores the leader label, the
   nearest-neighbour rule and the merged view against SnapperDB or wgMLST.
7. wgMLST: chewBBACA 3.5.4 AlleleCall --no-inferred on the INNUENDO Salmonella
   scheme (chewie-NS species 14, schema 1, 8,558 loci), then `wgmlst.py`.
8. `dist_agree.py` compares CAST d with the Snippy distance of the M6 study and
   the wgMLST allele distance.
9. HierCC: `hiercc_address.py` turns an EnteroBase export (cgMLST V2 + HierCC V1)
   into a reference address for `compare.py`.
10. Returning outbreaks (UKHSA, PRJNA248792): `uk_select.py` (seed 20261211),
    `uk_ncbi_dist.py` (NCBI cluster-VCF SNP distances), then steps 3 to 7, then
    `uk_returns.py WORK NCBI_DIST OUT`. `mixcheck.sh` counts mixed read positions.

Reports: this file (146 QC set), UK_RETURNS.md (UK returning outbreaks, 251 genomes),
PHE525.md (all 525 PHE genomes, masked).

Tables: results/masked, results/unmasked, results/uk and results/phe525. The report follows.

# PHE S. Enteritidis replay, 146 QC genomes, month by month

- Date: 2026-12-11. Asked by: Ant.
- Data: the 146 QC-pass isolates of the M6 study (PHE, 2012 to 2015; 116 of them in one 2014 outbreak cluster). NCBI SKESA assemblies (GCA), masked with each isolate's own reads (SPEC 7.2, agreement rule). 21 monthly snapshots, by sample date.
- References: SnapperDB SNP addresses (PHE table), wgMLST (INNUENDO Salmonella scheme, 8,558 loci, chewBBACA 3.5.4), and a read-based SNP distance (Snippy on the own closed reference, M6 study). HierCC: added later from an EnteroBase export (results/masked/cmp_hc).
- Code and tables: analysis/phe_replay.

## 1. What this means for outbreak calls

1. **Mask first.** On raw NCBI assemblies, isolates that Snippy calls identical were often several SNPs apart by CAST (up to 8). After the read mask, CAST and Snippy agree on 3,539 of 3,598 pairs within 5 SNPs. A public assembly without the mask is not fit to call a 2 to 5 SNP outbreak.
2. **CAST finds the same outbreak as SnapperDB and wgMLST at t10 and t25.** The merged view (bridges) gives one group of 115 at t10 and t25, with no pair split against SnapperDB or wgMLST.
3. **A SnapperDB t5 cluster is not "all within 5 SNPs".** The SnapperDB t5 cluster of 114 spans 23 SNPs by CAST d. Both CAST and Snippy put a group of 21 isolates at least 7 to 8 SNPs from the rest. SnapperDB joins them through isolates of its full database that are not in this set. CAST does not, because it sees only these 146. So the CAST "split" at t5 is a true distance difference, not a label error.
4. **The CAST label alone still splits close pairs; the merged view does not.** At t5 the leader label splits 27 of 3,557 pairs within 5 SNPs; at t2 it splits 202 of 1,432. The merged view splits none at any level. A different label at t2 or t5 never rules an isolate out.
5. **The nearest-neighbour (HierCC-style) rule splits far fewer close pairs at t2 (8 vs 202) and t5 (17 vs 27), but more at t10 (73 vs 44).** Its clusters are wider: 14 SNPs at t5 against 7 for the leader rule.
6. **Returning outbreaks cannot be tested on this set.** No SnapperDB cluster at t0 to t25 has a gap of 90 days or more.
7. **Merged groups barely move as months are added:** at t5, 2 genome moves over 21 months; at t2, 8. CAST labels never change.

## 2. Distances: CAST against Snippy and wgMLST (pairs within 250 SNPs)

| Threshold | Masked: both within | CAST only | Snippy only | Unmasked: both | CAST only | Snippy only |
|---|---|---|---|---|---|---|
| 2 | 1,311 | 121 | 67 | 600 | 41 | 637 |
| 5 | 3,539 | 18 | 41 | 1,899 | 2 | 1,110 |
| 10 | 4,156 | 22 | 8 | 3,123 | 1 | 103 |

The read mask removed a median of 4,971 bases per genome (range 448 to 155,571). At threshold 5, 1,029 pairs are within 5 SNPs by CAST d but more than 5 wgMLST alleles apart; 72 pairs are the other way round. The cause is not confirmed. chewBBACA ran on the unmasked assemblies, so an assembly error that the mask removes for CAST can still make a new allele; this is the likely main cause. An allele also changes with an indel or a call at a contig end, and CAST cannot see a SNP that has another variant in its flanks. wgMLST counts alleles over shared loci, not SNPs, so its thresholds are not equal to SNP thresholds.

## 3. Labelling rules against the references (masked)

Pairs within t that get two labels (split), and the widest cluster in CAST SNPs:

| t | Leader split | Nearest split | Merged split | Width leader / nearest / merged |
|---|---|---|---|---|
| 100 | 24 / 6,672 | 3 | 0 | 120 / 135 / 135 |
| 25 | 0 / 6,555 | 0 | 0 | 23 / 23 / 23 |
| 10 | 44 / 4,178 | 73 | 0 | 14 / 14 / 23 |
| 5 | 27 / 3,557 | 17 | 0 | 7 / 14 / 14 |
| 2 | 202 / 1,432 | 8 | 0 | 5 / 7 / 7 |
| 0 | 5 / 667 | 0 | 0 | 1 / 1 / 1 |

Agreement with the references (adjusted Rand index, 1 = same clusters):

| t | SnapperDB: leader / nearest / merged | wgMLST: leader / nearest / merged |
|---|---|---|
| 25 | 0.977 / 0.977 / 0.977 | 1.000 / 1.000 / 1.000 |
| 10 | 0.590 / 0.580 / 0.977 | 0.604 / 0.593 / 1.000 |
| 5 | 0.482 / 0.549 / 0.566 | 0.892 / 0.979 / 1.000 |
| 2 | (no SnapperDB level) | 0.694 / 0.931 / 0.940 |
| 0 | 0.973 / 0.977 / 0.977 | 0.424 / 0.421 / 0.421 |

Widest cluster of the references, in CAST SNPs: SnapperDB t5 23, t0 7; wgMLST t5 14, t0 2.

## 4. Chaining in the merged view (end of replay)

| t | Largest group | Longest chain | Joins | Bridge joins |
|---|---|---|---|---|
| 10 | 115 | 1 | 1 | 0 |
| 5 | 90 | 2 | 3 | 2 |
| 2 | 85 | 2 | 11 | 8 |
| 0 | 33 | 1 | 1 | 1 |

## 5. Limits

- One serovar, one dense outbreak, 146 genomes. Do not generalise from this set.
- SnapperDB clusters come from the full PHE database; this subset lacks the isolates that bridge some SnapperDB clusters.
- The Snippy distance is not independent truth: it uses one reference and calls only the core.
- HierCC, the full 525 set and returning outbreaks: see results/masked/cmp_hc, PHE525.md and UK_RETURNS.md.
