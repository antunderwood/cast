# CAST: context-addressed site typing

A reference-free, federated SNP typing scheme for bacteria. Handoff pack for
implementation.

## What this is

Name every variable position by the 30 bases flanking it rather than by a coordinate
on a reference genome, and a pairwise SNP distance becomes a property of two genomes
alone: computable anywhere, by anyone, with no shared reference, no allele registry
and no central database.

The site identifier deliberately excludes the variable base, so every allele at that
position shares one name. That is why it is *context*-addressed. Content addressing
applies one level up, to profiles and cluster founders, which are named by the hash of
what they contain.

## Layout

```
CLAUDE.md                     start here; invariants and working agreements
docs/SPEC.md                  normative specification, draft v1
docs/IMPLEMENTATION_PLAN.md   six milestones with exit criteria
docs/VALIDATION.md            what "working" means, and abandonment criteria
docs/OPEN_QUESTIONS.md        decisions reserved for the human
docs/PRIOR_ART.md             what exists already and what is genuinely new
docs/decisions/               decision records; these supersede the proposal
docs/proposal/                the original 2026-12-04 proposal, kept verbatim as history
poc/                          Python proof of concept with known-truth simulation
```

## Running the proof of concept

```
cd poc
python3 sim.py data          # simulate 60 isolates with known truth, ~15 s
python3 analyse.py data out  # run CAST and the comparators, ~9 min on 4 cores
```

Needs numpy and mappy. Outputs are already committed as `results.json`,
`clonal_cmp.json` and `crosslab_L1.json`.

The PoC is reference behaviour, not production code. Port from it; do not extend it.

## Headline results, with their caveat

On simulated data CAST reproduced the exact true distance on 94.5% of outbreak pairs
and never overcounted. Three reference-based pipelines on the same assemblies scored
14.5 to 27.7%, but part of that gap is definitional rather than bias: reference
pipelines target core-only differences and CAST targets shared-content differences,
and against a core-only truth the reference pipelines score 28 to 34%.

The finding that survives that objection: the three references disagreed with *each
other* enough that 4.0% of clonal pairs fell on different sides of a 10 SNP threshold
depending only on which reference was used, with pairwise ARI between references of
0.58 to 0.81 at that threshold.

## What this does not do

- It does not solve recombination. The pairwise filter handles long, divergent, clean
  imports and is expected to fail on short mosaic imports from near relatives.
- It is a within-species method. Across species boundaries recall roughly halves.
- It replaces a fixed denominator with a variable one, which is a real change in
  operational practice.
- Its names are not human-readable in the way ST131 or a SNP address is. See open
  question 4.
- Cross-platform behaviour is untested. See validation study 3, the highest-risk
  assumption in the design.

## Status

Design and simulated proof of concept only. Nothing here has touched real data.
