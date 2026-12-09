# 0004. Name clusters by public founders under a nested leader rule ordered by INSDC first-public date

- Status: proposed
- Date: 2026-12-04
- Deciders: Ant
- Kind: scientific

## Context

SPEC 7 names single-linkage components after a founder chosen by a self-declared timestamp. The outbreak review (`reviews/cast-outbreak-review-2026-12-04.md`) found three problems for cross-border use:

1. A lab cannot compute d to a private founder, so labs that never exchanged data give one outbreak two names.
2. Self-declared timestamps can be backdated (`reviews/cast-review-2026-12-04.md`, section 3).
3. Single linkage chains: 389 of 530 isolates of the *S.* Enteritidis arm share one PHE SNP address (study log, from Dallman et al. 2016).

Quality data in public sources: INSDC assembly fields are declared by the submitter; RefSeq flags anomalous assemblies and excludes large surveillance projects; NCBI Pathogen Detection reassembles Illumina reads with SKESA and gates at 20x depth, contig N50 at least 10 kb and at most 500 contigs (https://www.ncbi.nlm.nih.gov/pathogens/docs/data_processing, read 2026-12-04). No source measures per-base consensus accuracy, which is the error that enters d.

## Options considered

1. Founder source: public only; public plus provisional private (chosen); private founders allowed.
2. Founder eligibility: fixed assembly, public reads and spec QC (chosen); AllTheBacteria only; any INSDC assembly with structural QC.
3. Cluster rule: leader rule by INSDC date (chosen); single linkage with merges (SPEC 7 now); mixed.
4. Level structure: nested (chosen); independent levels.
5. Suppressed founder: stays and is flagged; recompute; stays, and a new spec version can retire it (chosen).
6. Assignment distance: filtered d (chosen); unfiltered d.
7. Minimum overlap: n at least 90% of the smaller profile (chosen); 80%; none. Partial assemblies: isolate must pass founder structural QC (chosen); n at least 80% of the larger; no check.

## Decision

Cluster founders are public genomes. A genome is eligible as a founder if it has a pinned INSDC assembly accession with version, linked public reads, and passes the CAST founder QC. The founder QC is defined in the spec as a function of the assembly and its reads: structural gates (default: the NCBI Pathogen Detection gates above) plus a per-base mask. The mask maps the genome's own public short reads to its assembly and sets to N every base with depth under 10 or a major-allele fraction under 90% (Ant, 2026-12-04). Aligner and versions are pinned by the spec version. Anyone can recompute the mask. Genomes with ONT reads only cannot be founders in this version; hybrid genomes with public short reads can. This is revisited after the ring trial (VALIDATION study 3).

Private isolates must apply the same mask before their record is published. The record states the mask and the read platform. A private isolate with ONT reads only uses a provisional ONT mask (its own long reads mapped to its own assembly, same limits), and its record carries the flag `ont-only` (Ant, 2026-12-04).

The threshold ladder is 250, 100, 50, 25, 10, 5, 2 and 0 SNPs. Eligible genomes are processed in order of the snapshot in which each first became eligible (decision 0005), then INSDC first-public date, then the smaller profile hash. (Changed by Ant, 2026-12-09: then the smaller accession, with no profile hash, because the hash changes with the spec version; record 0013.) For each genome, at each level from coarse to fine, the address is the earliest founder within t SNPs among the founders inside the genome's cluster at the next coarser level. If there is none, the genome founds a cluster at that level and at every finer level. Distance is the filtered d (SPEC 4 with decision 0002); unfiltered d is also reported. A founder is assigned only if n is at least 90% of the smaller of the two profiles and the isolate passes the founder structural QC.

A private isolate follows the same steps but never founds a cluster; it gets a provisional name instead (decision 0005).

A founder stays for the whole spec version, even if INSDC suppresses it; it is flagged. A new spec major version may retire it.

## Consequences

- Addresses never merge or split within a spec version. Every node with the same eligible set computes the same founders.
- Two isolates closer than t can sit under two founders at a boundary. The d values in the record (decision 0005) show this.
- Reads-only isolates with no assembly, and ONT-only genomes, cannot be founders in this version.
- The mask makes n smaller where depth is low. The ring trial can tighten the limits.
- SPEC 7.2, 7.3 and 7.5 must be rewritten. CLAUDE.md "no central state" should read "no central identifier issuer".
- Tests: names identical over 1,000 random input orders; nesting holds for every isolate; a founder suppressed in INSDC does not change any address within the version.
- Validation: plasmid sites count toward d (Ant, 2026-12-04); measure their effect on outbreak pairs.
