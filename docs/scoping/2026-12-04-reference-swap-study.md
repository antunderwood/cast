# Scoping: CAST reference-swap study (milestone 6)

- Date: 2026-12-04
- Requested by: Ant (`/bio-scope`)
- Workflow: Analysis, full path (result is meant for publication). Milestone 1 (Rust tool) follows later.
- Next command: `/bio-explore`
- Status: confirmed by Ant, 2026-12-04. Decision records 0002 and 0003 are proposed.

## Request

Scope the next unit of CAST work: compute site profiles and pairwise (d, n) (milestone 1), or measure the reference-swap effect on real data (milestone 6), and fix the spec defects that block either.

## Why this workflow (pending)

- Milestone 6 is an Analysis: a question with an unknown answer, standard tools, no new reusable code. `docs/OPEN_QUESTIONS.md` item 5 and the 2026-12-04 review both recommend it first.
- Milestone 1 is a Rust tool (`.bio-skills.yaml` `project_types: [rust-tool]`). CLAUDE.md says "Start at milestone 1".
- These two repo documents disagree on the order. The owner must choose.

## Premise check

The 2026-12-04 review (`reviews/cast-review-2026-12-04.md` in the project's shared files, not in this repo) was re-read against commit `2bc99cc`. The repo is unchanged since the review: one commit, no code, no tests. The review findings still apply.

## Prior art for the study

The reference effect itself is not new. The new element is the count of pairs that cross an operational threshold on a real outbreak collection.

| Work | Finding | Fit |
| --- | --- | --- |
| Pightling et al. 2014, PLoS One, PMC4140716 | Reference and assembler choice change SNP error rates in *Listeria* | Direct precedent; cite |
| Valiente-Mullor et al. 2021, PLoS Comput Biol, doi:10.1371/journal.pcbi.1008678 | One reference is not enough; reference choice changes downstream results across species | Direct precedent; cite |
| Bush et al. 2020, GigaScience (bioRxiv 10.1101/653774) | SNP pipeline accuracy falls with reference divergence | Direct precedent; cite |

## Prior art for CAST itself

| Candidate | Version | Licence | Maintained? | Fit | Decision |
| --- | --- | --- | --- | --- | --- |
| SKA2 / ska.rust (bacpop) | crates.io 0.5.1, 2026-01-08 (docs.rs, visited 2026-12-04); GitHub v0.5.2 per review | Apache-2.0 (from memory, unverified) | Yes | Computes the CAST site (same 60-bit layout, same min-strand rule, base order A,C,T,G) and pairwise (d, n) with `ska distance --min-freq 0` | Use as comparison oracle for milestone 1; reuse primitives if Rust |
| kSNP4 | 4.1 (SourceForge, bioconda recipe `ksnp`, visited 2026-12-04) | not checked | Yes (2023 paper) | Same SNP locus idea (odd k-mer, variable middle base, in-genome conflicts removed). Not cited in PRIOR_ART.md | Cite. Not suitable as a tool (population-wide, phylogeny output) |
| Sketchy, genomic neighbour typing (bioRxiv 10.1101/2022.02.05.479210) | preprint | not checked | unknown | Whole k-mer bottom sketch, Jaccard only. Does not keep alleles | Not the site-keyed sketch. Cite as contrast |
| Optimised SKA (Connor 2025, PMC11936374) | paper | n/a | n/a | k = 19 from reads | Already cited |

Site-keyed sketch: one extended web search (2026-12-04) found no method that hashes flanks and compares alleles at sampled sites. This is not a full literature search. Do not claim novelty yet.

## Findings

### Facts

- Repo state: docs and Python PoC only, commit `2bc99cc` (git log).
- SKA2 overlap and kSNP prior art: review section 1.
- `.bio-skills.yaml`: `data_policy: open` (decision record 0001), `tracker: files` (stale, a GitHub repo exists), `science_reviewer: none`.
- README headline numbers come from `poc/clonal_cmp.json`, which has no generating script. This breaks the CLAUDE.md reproducibility rule.
- Owner's general preference is Python first; this repo's CLAUDE.md and `.bio-skills.yaml` set Rust.

### Risks

| Risk | Likelihood | Impact | Mitigation |
| --- | --- | --- | --- |
| Milestone 1 reimplements what SKA2 already does | High | Effort with small new value | Scope M1 as "SKA2 plus single-copy filter plus versioned identifier"; use SKA2 as oracle |
| SPEC 4 filter asymmetry carried into code | Certain if unfixed | Breaks symmetry invariant | Fix SPEC 4 before milestone 2 |
| SPEC 3.1 understates cluster loss | Certain | Wrong documented accuracy | Fix the text |
| Reads: one flank error removes a site | Unknown | Design fails ring trial | VALIDATION study 3 |
| Benchmark sets are small: 10 to 31 isolates each, so 45 to 465 pairs per set | Certain | Few threshold-crossing pairs; wide uncertainty | Pool the four empirical sets; report counts with exact binomial intervals; state the small-sample limit |
| Benchmark "truth" trees came from one reference-based pipeline (CFSAN SNP Pipeline, one reference per set) | Certain | Truth is not reference-free | Use epidemiological outbreak membership as truth, not the tree; treat the tree only as context |
| Founder timestamps can be backdated | Medium | Name capture | External time source or state trust model (before milestone 4) |

### Open questions

| Question | Owner | Blocking? |
| --- | --- | --- |
| Which larger public Salmonella set (a few hundred isolates, one serovar, public reads, outbreak context) | Ant, at /bio-explore | Yes for arm 2 |
| Repeat rule: keep CAST single-copy filter or match SKA2 | Ant | Round 2, M1 |
| Base encoding: keep A,C,G,T or adopt SKA2 A,C,T,G | Ant | Round 2, M1 |

## Cost of being wrong

The study is the main argument for the whole programme. A wrong or inflated count would mislead the field and the CAST case. The study needs an independent check and a named human science reviewer. Outputs are proposed for public-health typing, so a wrong distance or name can merge or split outbreak clusters. Human scientific review is required; `science_reviewer` is unset.

## Smallest version

Four empirical benchmark sets (checked core) plus one larger public Salmonella set (second arm). Each set mapped with Snippy to three or four references (Mash tiers plus the set's own reference). Report pairs that change side at t5, t10, t25, and pairwise ARI between references, with exact binomial intervals.

## Independent check

1. Run the same pipeline on the Timme 2017 simulated *Salmonella* set, where true SNP positions are known. Per reference, the SNP calls must match the truth VCF within a stated tolerance before the empirical result counts.
2. Hand-check two or three pairs that change side: inspect alignments in the regions that differ.

## Pre-mortem (agent's top three)

1. Too few pairs near the thresholds, so the headline is 0 or 1 pair with a wide interval. Mitigation: pool sets, report intervals, add a larger set if Ant agrees.
2. The effect comes from Snippy defaults (masking, minimum depth), not the reference. Mitigation: pin and report parameters; a SnapperDB repeat is a later check.
3. Reviewers say the result is known (Pightling 2014, Valiente-Mullor 2021). Mitigation: frame the result as threshold crossing in outbreak sets, and cite them.

## Not now

- SnapperDB runs, CAST code, CAST distances on these sets, figures beyond one summary table, non-public data.

## Decisions

- Order: milestone 6 study first (Ant, 2026-12-04).
- Milestone 1 language: Rust, per CLAUDE.md (Ant, 2026-12-04). Engineering choice; no decision record.
- Study collection: FDA/GenomeTrakr benchmark sets, Timme et al. 2017, PeerJ 5:e3893, data list at github.com/WGS-standards-and-analysis/datasets (Ant, 2026-12-04).
- Study pipeline: Snippy plus snippy-core per reference (Ant, 2026-12-04).
- Second arm: add one larger public Salmonella set of a few hundred isolates; the four benchmark sets stay the checked core (Ant, 2026-12-04).
- Decision record 0003 (draft): study design (truth, references, thresholds, metric).
- Decision record 0002 (draft): SPEC 4 recombination filter masks the union of windows found in both contig orders (Ant, 2026-12-04).

## Out of scope

- Milestones 2 to 5 code.
- Any real non-public data (needs a new data-policy record).
