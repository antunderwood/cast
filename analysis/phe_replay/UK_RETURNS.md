# CAST replay: returning Enteritidis outbreaks in UKHSA data, 2015 to 2022

Date: 2026-12-12. Status: UK set complete. The PHE 525 run continues (separate section later).

## What this means for outbreak calls

1. **CAST finds returning outbreaks.** We tested 40 UKHSA S. Enteritidis SNP clusters that went quiet for 12 months or more and then came back. At 5 SNPs, 13 return cases were within 5 SNPs of a case before the gap (NCBI SNP distance). CAST distance found all 13. The label alone kept 9 of 13. The bridges (merged) view linked the other 4. No true return was lost. At 2 SNPs, all 6 true returns kept the same label.
2. **CAST distances agree with an independent reference-based SNP pipeline.** Over 386 within-cluster pairs, CAST distance equals the NCBI Pathogen Detection SNP distance for 42% of the return cases, is within 1 SNP for 76% of pairs and within 2 SNPs for 88% of pairs. The median difference is 0. CAST needs no reference genome to get this.
3. **wgMLST and HierCC put pairs together that are not close by SNPs.** wgMLST allele distance is a median 5 lower than the NCBI SNP distance (alleles count changed genes, not changed bases). In HierCC HC5 clusters, 50 of 128 pairs (39%) are more than 5 SNPs apart by NCBI (maximum 24). In HC2 clusters, 21 of 73 pairs are more than 2 SNPs apart (maximum 18). HierCC did not miss a true close pair. So HierCC is sensitive, but a shared HC2 or HC5 code does not mean an outbreak link at 2 or 5 SNPs.
4. **One genome bridged two lineages 465 SNPs apart.** Its read data looks mixed. This is the strongest single argument in this data for the leader rule over the nearest-neighbour (HierCC-style) rule and the merged view. See section 4.

Caveats: this is one species and one serovar. The truth (NCBI SNP distance) is another pipeline with its own errors, and it covers only pairs inside one NCBI cluster. UKHSA BioSamples give the month only, so the replay uses monthly order. Public data stop in 2022 for this BioProject.

## 1. Data and method

- Genomes: BioProject PRJNA248792 (UKHSA routine surveillance), S. Enteritidis, 2015 to 2022, each with an NCBI GCA assembly and its own Illumina run. `analysis/phe_replay/uk_select.py`, seed 20261211.
- Recurring clusters: NCBI SNP clusters (PDS) with 3 or more UK cases and a gap of 12 months or more. 40 clusters drawn at random; 3 cases before and 3 after the largest gap; plus 60 background genomes. Total 251.
- Truth: SNP distance from each NCBI cluster VCF (`uk_ncbi_dist.py`; differing PASS genotypes). 386 pairs.
- CAST: each assembly masked with its own reads (SPEC 7.2, record 0007 agreement rule; `mask_one.sh`), 251 of 251, no failure. Named month by month with `cast name build` and the merged view (`run.sh`), 74 monthly snapshots.
- wgMLST: chewBBACA 3.5.4, INNUENDO Salmonella scheme (8,558 loci), `--no-inferred`; allele distance over shared loci (median 3,729 loci called per genome). Single linkage per threshold (`wgmlst.py`).
- HierCC: EnteroBase export (cgMLST V2 + HierCC V1), 249 of 251 genomes.
- Scoring: `uk_returns.py` (return cases), `compare.py` (rules and clusters). Tables: `results/uk/`.

## 2. Returning outbreaks (per level, true returns by NCBI SNP distance)

| t | true returns | CAST d within t | same label | bridge only | no link |
|---|---|---|---|---|---|
| 250 | 94 | 94 | 94 | 0 | 0 |
| 100 | 94 | 94 | 84 | 10 | 0 |
| 50 | 84 | 83 | 74 | 9 | 1 |
| 25 | 57 | 57 | 49 | 8 | 0 |
| 10 | 25 | 25 | 23 | 2 | 0 |
| 5 | 13 | 13 | 9 | 4 | 0 |
| 2 | 6 | 6 | 6 | 0 | 0 |

A return case is a case after the gap. It is a true return at t if its nearest case before the gap is within t SNPs by NCBI. CAST also called a few returns that NCBI does not (CAST d within t, NCBI d above t): t50 2, t25 2, t10 3, t5 1, t2 1. The one miss at t50 has NCBI d at or below 50 and CAST d above 50.

Some UKHSA clusters return after more than a year within 2 SNPs. This fits a persistent source (for example one supply chain), not new introductions.

## 3. Distance agreement and the other schemes (386 within-cluster pairs)

| | CAST d | wgMLST allele d |
|---|---|---|
| median difference from NCBI SNP d | 0 | -5 |
| within 1 of NCBI | 293 (76%) | 93 (24%) |
| within 2 of NCBI | 341 (88%) | 126 (33%) |

| level | NCBI pairs within t | CAST within t (agree / extra) | wgMLST within t alleles (agree / extra) |
|---|---|---|---|
| 2 | 56 | 56 / 4 | 48 / 7 |
| 5 | 79 | 78 / 3 | 78 / 13 |
| 10 | 118 | 117 / 7 | 116 / 31 |

HierCC: HC2 same-cluster pairs 73, of which 21 are more than 2 SNPs apart; HC5 128, of which 50 more than 5; HC10 238, of which 121 more than 10. HierCC put every NCBI close pair in one cluster at HC5 and HC10, and 52 of 55 at HC2.

Label rules on all 251 (pairs within t by CAST d split by the rule):

| t | leader split | nearest split | merged split | widest cluster, CAST d (leader / nearest / merged) |
|---|---|---|---|---|
| 10 | 19 of 145 | 2 | 0 | 15 / above 250 / above 250 |
| 5 | 10 of 87 | 1 | 0 | 6 / above 250 / above 250 |
| 2 | 4 of 62 | 1 | 0 | 3 / 3 / 4 |

Merged-group moves over 74 months: 38 over all levels, 1 at t2, 5 or 10 (labels never change by construction).

## 4. One mixed sample joins two lineages

At t5 the nearest rule and the merged view put three genomes in one cluster: GCA_009058005.1 (2015, PDS000026863), GCA_008879725.1 (2015, same PDS) and GCA_008624835.1 (2019, PDS000065758). CAST d: 0 between the two 2015 genomes, 5 from GCA_008879725.1 to the 2019 genome, but 465 between GCA_009058005.1 and the 2019 genome (`cast dist`, about 4.5 million shared sites each). So CAST d is not a metric here: the 465 differing sites are absent from GCA_008879725.1.

Read check (`mixcheck.sh`: bwa mem to own assembly, positions with depth 20 or more and a minor base at 20 to 80%): GCA_008879725.1 has 495 mixed positions, against 161 and 76 in the other two. This fits a mixed culture of two strains. The read mask removed the mixed positions (correct), but the remaining sites match both strains. The result is a bridge.

Meaning: a single mixed sample can join two unrelated lineages under single linkage (merged view) and under the nearest-neighbour rule. The leader rule kept them apart (widest t5 cluster 6 SNPs). This supports flagging mixture at the read-mask stage (SPEC 7.2), and it suggests a mixed-position count as that flag. Three genomes do not set a threshold. The link to the A-C differing positions is not yet shown site by site.

## Reproduce

```
cd analysis/phe_replay
python3 -I uk_select.py ...            # set (seed 20261211)
python3 -I uk_ncbi_dist.py ...         # NCBI cluster VCF distances
mask_dir.sh WORK; replay_dir.sh WORK   # mask and monthly naming
python3 -I uk_returns.py WORK WORK/ncbi_dist.tsv WORK/returns
python3 -I compare.py WORK OUT REF_ADDRESS_TSV   # pds, wgMLST, HierCC
```
