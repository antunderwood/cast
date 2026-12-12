# Do real typing systems disagree on outbreak calls? First pass

- Date: 2026-12-12. Follows an independent review of CAST (2026-12-11).
- Question: on the same isolates, how often do public-health typing systems disagree at outbreak thresholds, and why?
- Status: first pass on data that already exists. One serovar for the full comparison; seven species for NCBI against CAST only.
- Code and tables: this folder (`results/`). Reproduce: see section 6.

## 1. What this means for outbreak calls

1. **Read-checked SNP pipelines agree with each other.** On the PHE *S.* Enteritidis set, Snippy and masked CAST give identical single-linkage clusters at 5 SNPs (ARI 1.000). NCBI Pathogen Detection agrees with both at 10 SNPs. At 5 SNPs NCBI splits 420 more pairs, because it reads 1 to 5 more SNPs for a few isolates. So the choice of a close-reference SNP pipeline is not where the outbreak calls differ. This supports the review: the reference problem is narrow.
2. **The large disagreement is in what a cluster label means.** SnapperDB t5 and EnteroBase HierCC HC5 put many pairs in one cluster that are 6 to 23 SNPs apart by every SNP method (SnapperDB: 2,787 of 6,216 same-t5 pairs; HierCC: 2,379). Most of these pairs (2,212) are joined through isolates outside this set, in the full PHE or EnteroBase database. A shared t5 label in these systems does not mean "within 5 SNPs", and the answer depends on which database made the label.
3. **The two incumbent label systems disagree with each other.** SnapperDB t5 against HierCC HC5: 540 of 6,324 linked pairs differ (8.5%), ARI 0.887. At t10: 112 pairs (1.8%), all from one isolate (item 4).
4. **One case is missed by one system only.** SnapperDB puts GCA_008063815.1 (run SRR1966351) in another 100-SNP lineage (address 1.3.154.272...). Snippy, NCBI and CAST put it 1 to 3 SNPs from 89 outbreak isolates; wgMLST 2 to 5 alleles; HierCC in the same HC2 cluster. In a SnapperDB-only investigation this case falls out of the outbreak. The cause is not confirmed. A sample or record mix-up in the published table is the most likely cause.
5. **NCBI's displayed SNP distance changes as its database grows.** NCBI shows the patristic distance on a tree of the whole SNP cluster (`compatible_distance`). For the 113 outbreak isolates present since January 2021, this value changed for 2,452 of 6,328 pairs (39%) by 1 to 2 SNPs up to December 2026. It flipped the call for 474 pairs at 2 SNPs, 70 at 5 SNPs and 185 at 10 SNPs. Every one of the 113 isolates was affected. The raw pairwise SNP count changed for only 111 pairs (by 1). From January 2024 to December 2026 alone, the tree distance changed for 1,069 pairs (36 calls flipped at 5 SNPs, 65 at 2 SNPs); from December 2025 it changed for 112 pairs (17 flips at 10 SNPs); from October to December 2026 nothing changed. Most drift came before 2024, and it comes in steps. The cluster name also changed: in 2020 the outbreak was PDS000030337; from 2021 it was part of PDS000065758 (now 62,999 isolates). One isolate carried 9 different cluster accessions from 2020 to 2026. This is the one discordance found here that CAST's design removes: CAST d is a function of the two genomes only. Section 4b shows the same drift in six more species, largest in *Campylobacter* (30% of 5-SNP calls flipped since January 2023) and smallest in *S. aureus* and *Listeria* (under 1%).
6. **wgMLST alleles are not SNPs.** INNUENDO wgMLST counts alleles over loci, not SNPs. On raw assemblies, 998 pairs are within 5 SNPs by masked CAST but more than 5 alleles apart; for 529 of the discordant pairs, raw-assembly CAST makes the same call as wgMLST, so assembly errors are a likely cause. Single-linkage clusters still agree at t10 to t50.
7. **Where CAST is worse: raw public assemblies and recombining species.** Without the read mask, CAST misses many 5-SNP links that NCBI finds (section 4). In *Campylobacter* and pneumococcus, 46 pairs that NCBI calls 6 to 20 SNPs apart are 154 to 1,556 SNPs apart by unfiltered CAST. The CAST pairwise recombination filter brings them down to 21 to 343, still well above NCBI. NCBI removes dense SNP regions across the whole cluster, which is not pairwise intrinsic, but here it gives the plausible outbreak answer and CAST does not.

**Answer to the review's question, so far:** real systems do disagree at outbreak thresholds, but not mainly because of the reference. The disagreement comes from (a) database-dependent cluster labels (single linkage through isolates the user cannot see), (b) a database-dependent displayed distance (NCBI), (c) allele against SNP units, and (d) record errors. CAST removes (b) by design and (c) by using SNPs. It does not remove (a) for its own labels (the leader label and the merged view also depend on which isolates exist) and it cannot fix (d). In recombining species CAST is currently worse than NCBI.

## 2. Data

- 146 QC-pass PHE *S.* Enteritidis isolates (2012 to 2015; 115 in the 2014 outbreak SNP cluster). 142 are in all six systems; 10,011 pairs.
- SnapperDB: PHE SNP addresses (published table). HierCC: EnteroBase export of 2026-12-11 (cgMLST V2, HierCC V1; ../phe_replay). wgMLST: INNUENDO scheme, chewBBACA 3.5.4, raw assemblies. Snippy: reads, own closed reference (M6 study). CAST: SKESA assemblies masked with own reads (SPEC 7.2); raw CAST is on 106 genomes only.
- NCBI Pathogen Detection: `SNP_distances` for release PDG000000002.4333 (2026-12-11), read by column from the Parquet file; cluster lists of 13 releases (2020-01 to 2026-12); full `SNP_distances.tsv` of PDG000000002.2076 (2021-01) and 4248 (2026-10, Parquet). Releases 2876 (2024-01) and 3820 (2025-12) are also compared.
- Seven species: the genome sets of the exclusion study (12 SNP clusters each, plus background), NCBI distance inside each cluster against CAST d from raw assemblies (filtered d where unfiltered d <= 300).

Distances are matched, not equal: HC20 stands for t25 and HC50 for t50. A distance system is compared in two ways: "pair within t" and single-linkage cluster at t within this set (the CAST merged view). A label system (SnapperDB, HierCC) has only the cluster call.

## 3. PHE set: agreement by level

Single-linkage cluster calls (ARI; discordant pairs of all pairs linked by either):

| t | Snippy vs CAST | NCBI vs CAST | wgMLST vs CAST | HierCC vs CAST | SnapperDB vs CAST | SnapperDB vs HierCC |
|---|---|---|---|---|---|---|
| 0 | 0.969 (40) | 0.802 (217) | 0.398 (516) | 0.710 (373) | 0.979 (26) | 0.693 (399) |
| 2 | 0.998 (11) | 0.959 (186) | 0.897 (462) | 0.996 (17) | no level | no level |
| 5 | 1.000 (0) | 0.912 (420) | 0.908 (439) | 0.655 (1,780) | 0.563 (2,280) | 0.887 (540) |
| 10 | 1.000 (0) | 1.000 (0) | 1.000 (0) | 1.000 (0) | 0.976 (112) | 0.976 (112) |
| 25 | 1.000 (0) | 1.000 (0) | 1.000 (0) | 0.999 (6) | 0.976 (112) | 0.975 (118) |

Adjusted Wallace at t5: HierCC to CAST 0.487, CAST to HierCC 1.000. So every CAST t5 cluster sits inside a HierCC HC5 cluster; HierCC clusters are wider. SnapperDB to CAST 0.402, CAST to SnapperDB 0.944 (the gap is the outlier isolate). Full table: results/cluster_calls.tsv.

Pair calls ("within t"), discordant share:

| t | Snippy vs CAST | NCBI vs CAST | NCBI vs Snippy | wgMLST vs CAST | raw vs masked CAST |
|---|---|---|---|---|---|
| 2 | 13.0% | 8.8% | 18.1% | 37.6% | 50.2% |
| 5 | 1.7% | 8.6% | 9.7% | 30.2% | 36.2% |
| 10 | 0.7% | 2.2% | 2.3% | 8.0% | 3.2% |

NCBI minus CAST, pairs within 25 SNPs: 0 for 3,747 pairs, +1 for 1,547, +2 for 530, +3 to +5 for 199, -1 to -2 for 305. The excess is concentrated: GCA_008102235.1 averages +4 per close pair; three more isolates average about +2. The cause is not confirmed.

## 4. Seven species: NCBI against CAST (raw assemblies, no read mask)

| Species | Pairs | Median CAST minus NCBI | t5 both | CAST only | NCBI only |
|---|---|---|---|---|---|
| *S. aureus* | 538 | 0 | 286 | 2 | 24 |
| *Listeria* | 239 | 0 | 69 | 1 | 5 |
| *Salmonella* | 919 | 0 | 94 | 0 | 4 |
| *Klebsiella* | 478 | 2 | 51 | 2 | 15 |
| *Campylobacter* | 548 | 4 | 73 | 3 | 24 |
| pneumococcus | 298 | 3 | 26 | 4 | 34 |
| *M. tuberculosis* | 548 | 3 | 49 | 2 | 62 |

The TB excess (median +3, up to 30 per genome) fits assembly errors in raw public assemblies, as in *Salmonella* before the mask. This is not confirmed for TB until the read mask runs. Recombination pairs: results/recomb_pairs.tsv.

## 4b. NCBI distance drift, January 2023 to December 2026, six species

All pairs that NCBI lists in both releases, matched by target accession with version (so both isolates have the same assembly and reads in both releases). Any change comes from the rest of the database: the cluster reference, the cluster-wide density filter, or the tree. Which of these is not confirmed. "Flips" = pairs that crossed the threshold, of all pairs within t in either release.

| Species | Pairs | Tree distance changed | t2 flips | t5 flips | t10 flips | Raw count: t5 flips |
|---|---|---|---|---|---|---|
| *S. aureus* | 791,741 | 25% | 0.7% | 0.4% | 0.4% | 0.4% |
| *Listeria* | 5,917,638 | 40% | 1.1% | 0.8% | 0.7% | 0.6% |
| pneumococcus | 613,933 | 64% | 3.2% | 3.7% | 4.8% | 3.4% |
| *Klebsiella* | 3,122,990 | 70% | 5.2% | 5.2% | 5.1% | 4.9% |
| *M. tuberculosis* | 201,208 | 24% | 8.6% | 5.8% | 2.4% | 9.6% |
| *Campylobacter* | 4,484,167 | 68% | 45.8% | 30.1% | 21.8% | 18.3% |

Meaning for outbreak calls: a link that NCBI reported at 5 SNPs in 2023 may not be one today, with no new data for the two isolates. In *Campylobacter* this happens to almost a third of 5-SNP calls. In TB, 1,469 pairs moved inside 5 SNPs on the raw count and 79 moved out. In clonal, well-sampled species (*S. aureus*, *Listeria*) the effect is below 1%. Even the raw pairwise count drifts, so the cause is not only the tree. Releases: results/ncbi_drift_sources.txt; table: results/ncbi_drift_2023_2026.tsv; code: drift.py.

## 5. Limits

- The six-system comparison is one serovar and one dense outbreak. Do not generalise from it.
- SnapperDB and HierCC see their full databases; the distance systems see only this set. This is the operational reality, but it makes the label "discordance" partly a database-size effect.
- wgMLST and raw CAST ran on raw assemblies; NCBI uses read-based base quality.
- The Salmonella history covers one cluster; its change between October and December 2026 was zero, so the drift comes in steps, not continuously.
- No truth is known. Agreement between methods is not correctness.

## 6. Reproduce

Work directory outside the repo; `A=path/to/cast/analysis`. Python 3 with pandas, pyarrow, fsspec, aiohttp. NCBI releases change daily: the release names used are in `results/*.info`, `results/release_dates.txt` and `results/ncbi_drift_sources.txt`.

1. PHE set, current NCBI distances: take the `Clusters/<PDG>.reference_target.cluster_list.tsv` rows of the 146 genomes (`g_pd.tsv`), then `python3 -I $A/discordance/pd_pairs.py <SNP_distances.parquet URL> g_pd.tsv pd_pairs_146.tsv 8`. More than 8 threads, or several runs at once, can run out of memory at 15 GB.
2. `python3 -I $A/discordance/discordance.py $A/phe_replay/results/phe525.tsv <HierCC export> $A/phe_replay/results/masked/dist_agree.tsv $A/phe_replay/results/unmasked/dist_agree.tsv pd_pairs_146.tsv <genome list> out` (g_pd.tsv must sit next to pd_pairs_146.tsv). Then `causes.py out/pair_values.tsv out/discordant_t5.tsv 5`.
3. History: `stream_old.sh RELEASE g146.txt OUT` per old release (45 to 330 GB streamed, 15 to 75 min each), then `hist_cmp.py pd_pairs_146.tsv OUT...`.
4. Seven species: `species_fetch.sh ORG SET...` per organism, then `species_cmp.py out/species_ncbi_vs_cast.tsv`.
5. Recombination re-check: download the genomes of `results/recomb_pairs.tsv`, `cast profile`, `cast dist` (CAST 1-dev.1 at commit 097b296).
6. Drift: download the January 2023 `SNP_distances.tsv` and the current Parquet per species, then `drift.py ORG OLD NEW results/ncbi_drift_2023_2026.tsv`.
