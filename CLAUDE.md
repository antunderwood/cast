# CAST: context-addressed site typing

You are implementing CAST, a reference-free, federated SNP typing scheme for bacteria.

## Read these first, in order

1. `docs/SPEC.md` is normative. Where this file and the spec disagree, the spec wins.
2. `docs/IMPLEMENTATION_PLAN.md` is the work breakdown. Start at milestone 1.
3. `docs/OPEN_QUESTIONS.md` lists decisions that are NOT yours to make. If a task
   depends on one of them, stop and ask the human rather than picking a default.
4. `docs/VALIDATION.md` defines what "working" means. A milestone is not done until
   its acceptance tests in that file pass.
5. `docs/PRIOR_ART.md` is background. Read it before claiming anything is novel.
6. `poc/` is a Python proof of concept with known-truth simulation. It is reference
   behaviour, not production code. Do not extend it; port from it.

## The one-paragraph summary

A *site* is the middle base of an odd-length k-mer. Its identifier is the two flanks,
2-bit packed and canonicalised over strands. The identifier deliberately excludes the
variable base, so every allele at that position shares one name, derivable by any lab
from its own data with no reference genome and no registry. A *profile* is the set of
(site, allele) pairs whose flanks are single-copy in that genome. The distance between
two isolates is the number of shared sites carrying different alleles. Because that is
a function of the two genomes alone, distances never change when the database grows,
and cluster names can be made to converge across independent nodes without a curator.

## Non-negotiable invariants

Any change that breaks one of these is wrong, however convenient:

- **Pairwise intrinsic.** `d(A, B)` must depend only on A, B and the spec version.
  Never on the dataset, the insertion order, or any other isolate. Any population-wide
  step (a shared alignment, a global mask, a Gubbins run) violates this.
- **Determinism.** Same inputs and same spec version must give byte-identical output,
  including the serialised profile. No hash seeds that vary per run, no iteration over
  unordered containers where order reaches the output, no parallelism that reorders
  results.
- **Report `n` with `d`.** The count of shared sites is part of the answer, never
  dropped. A distance without its denominator is meaningless under CAST because gene
  content varies between isolates.
- **Spec version in every artefact.** Profiles, sketches and index entries all carry
  it. Comparing across versions must be refused, loudly, not silently coerced.
- **No central identifier issuer.** No service that must be running, no registry
  that must be consulted, no identifier that someone has to issue. A published
  founder table (SPEC 7) is allowed, because anyone can recompute it from the public
  snapshot lists and the spec.

## Working agreements

- Rust for the implementation. The PoC is Python; do not ship Python.
- Build on `ska.rust` primitives where they fit rather than rewriting bit-twiddling.
  Credit it. CAST's novelty is in the identifier, the sketch and the nomenclature,
  not in split k-mer encoding.
- Property-based tests for everything with an invariant: canonicalisation is
  idempotent, distance is symmetric, distance to self is zero, adding isolates
  never changes an existing distance, labels never change within a spec version.
- Every numeric claim in a commit message or a doc must be reproducible by a command
  in the repo. If you cannot reproduce it, do not write it.
- Do not oversell. This scheme does not solve recombination, and it is a within-species
  method. Say so where it matters rather than burying it.
