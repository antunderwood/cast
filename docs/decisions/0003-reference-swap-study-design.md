# 0003. Design of the reference-swap study (milestone 6)

- Status: proposed
- Date: 2026-12-04
- Deciders: Ant
- Kind: scientific

## Context

Milestone 6 asks how many pairs cross an operational SNP threshold only because of the reference chosen. On simulation this was 4.0% (45 of 1,128) of clonal pairs at t10 (`docs/VALIDATION.md`). Prior work shows the reference effect on SNP calls (Pightling et al. 2014; Bush et al. 2020; Valiente-Mullor et al. 2021), but not as threshold crossing in outbreak sets.

## Options considered

1. Collection: FDA/GenomeTrakr benchmark sets (chosen); NCBI Pathogen Detection cluster; UKHSA SnapperDB collection.
2. Pipeline: Snippy plus snippy-core (chosen); SnapperDB; both.
3. References: Mash distance tiers plus the set's usual reference (chosen); usual references only.
4. Thresholds: t5, t10, t25 with t10 as headline (chosen); t10 only.

## Decision

We use the four empirical benchmark sets of Timme et al. 2017 (PeerJ 5:e3893), with public reads from SRA. For each set we map reads with Snippy to three or four closed references, chosen by Mash distance tiers (same lineage, same serovar or species other lineage, distant in species) plus the reference given for that set. For each reference we compute pairwise SNP distances from the snippy-core alignment. We count the pairs that fall on different sides of 5, 10 and 25 SNPs between references, with t10 as the headline, and report pairwise ARI between references at each threshold. As a second arm we add one larger public *Salmonella* set of a few hundred isolates of one serovar, run the same way; the specific set is chosen at the start of `/bio-explore`. Outbreak membership from the benchmark metadata is the epidemiological context; the published trees are not used as truth because one reference pipeline built them.

## Consequences

All data are public, so decision 0001 (open) still holds. The benchmark sets are small (10 to 31 isolates), so counts need intervals from a bootstrap over isolates (pairs share isolates and are not independent; changed from exact binomial by Ant on 2026-12-04); the second arm exists to give enough pairs near the thresholds. The Timme simulated set is the independent check of pipeline accuracy. Tool versions and parameters are pinned (bio-repro).
