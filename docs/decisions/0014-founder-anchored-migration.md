# 0014. Carry labels across spec major versions by founder-anchored migration, with a measured band and a release gate

- Status: accepted (Ant, 2026-12-09); SPEC 7.8 and SPEC 1 carry the rule (issue 88)
- Date: 2026-12-09
- Deciders: Ant
- Kind: scientific

## Context

SPEC 7.8 recomputes every label at a new spec major version and publishes an
old-to-new map, with 12 months of dual labels (record 0005, option 7). Ant asked on
2026-12-09 whether names change between spec versions, and asked for a label system
that stays stable.

A change of k, of the site filters, of the mask or of the recombination filter changes
d. A label rule that reads only the new d must then rename some isolates: an isolate
at exactly t from its founder moves out at t + 1 (`analysis/stable_labels/README.md`,
result 2). Measured effect of recompute:

- PHE *S.* Enteritidis outbreak set of the M6 study (146 isolates): a near-reference
  change of d renamed 4.1% of isolates down to t5 (top-down rule); an edge mask, which
  only lowers d, renamed 87.7%.
- Real CAST d, 160 public *S.* Enteritidis genomes: a change of k from 31 to 25 renamed
  15.6% of isolates down to t5 (top-down rule), although pairs within 5 SNPs moved by
  at most 3 SNPs.
- Simulation (5 seeds, about 3,500 isolates): recompute renamed 19.7% to 48.9% of
  isolates and 36.5% to 67.0% of outbreaks, over three sizes of change.

Prior art keeps labels fixed within one scheme (LIN codes, HierCC, PHAC GAS, BacTaxID)
but has no stated rule across a scheme change; Palma et al. 2026 (PLoS Biol 24:
e3003781) call a change of the cgMLST scheme a risk to LIN codes. GTDB keeps species
representatives across releases unless a replacement scores at least 10 points higher,
which is a hysteresis rule for representatives.

## Options considered

1. Founder-anchored migration with a band set from the measured change in d, and a
   release gate on label churn (chosen).
2. Recompute plus map and dual labels (SPEC 7.8 now): simple; renames 4% to 88% on the
   PHE tests.
3. A frozen naming distance: names never change, but fixes to d never reach the names.

## Decision

When spec major version v2 replaces v1, labels are carried over as follows.

1. The order key of v1 is kept. It does not depend on the spec version (snapshot, INSDC
   first-public date, accession).
2. Genomes are taken in that order. A founder stays a founder at every level where it
   founded under v1; a founder is never demoted. An isolate keeps its founder at level
   t while that founder is still inside its parent cluster and the v2 filtered d to it is
   at most t + h_t.
3. Where the check fails, the isolate looks again at that level under v2, with strict
   t, among founders inside its parent cluster. If none passes, it founds a cluster.
4. New genomes are named under v2 with strict t.
5. Founders keep their integers. A new founder gets the next free integer.
6. The band h_t at each level is the 99th percentile of the change in filtered d,
   between v1 and v2, over the pairs of an isolate and its founder at that level whose
   v1 d is above t/2 (all pairs at t0), and at least 1 SNP. Only a pair near t can
   cross t + h_t; the many close pairs would make the band too narrow. It is published
   with the release.
7. Release gate: the maintainer runs steps 1 to 6 on the public founder table before
   release. If more than 1% of eligible genomes change label down to t5, the version is
   fixed, or the release note justifies the change and publishes the old-to-new map of
   SPEC 7.8 for the genomes that changed.

A label then depends on the public sequence of spec versions, not on the current
version alone.

## Consequences

- No label changes when every isolate stays within t + h_t of its founders under v2
  (proof in `analysis/stable_labels/README.md`, result 3). On the PHE set: 0% renamed
  for the near-reference change and for the edge mask. In the simulation, with the
  calibrated band: 0.2% to 0.6% of isolates and 0% to 0.75% of outbreaks renamed
  (means over 5 seeds; single seeds up to 0.58% under the top-down rule and 2.25% under
  the bottom-up rule). On real CAST d of 160 public *S.* Enteritidis genomes, a
  change of k from 31 to 25 moved pairs within 5 SNPs by at most 3 SNPs; recompute
  renamed 15.6% of isolates down to t5, and the migration with the calibrated band 0%.
  The recombination filter on against off: 2.5% against 0%.
- A kept member can be up to t + h_t from its founder under v2. The record shows the v2
  d. In the simulation, 4% to 18% of kept t5 members were 1 to 3 SNPs beyond t5.
- A change that only lowers d (a stricter mask or filter) changes no label, even with
  h_t = 0. Some founders then sit closer than t to each other.
- A change that adds false SNPs (the M6 far reference: about 22 per pair) renames about
  82% under every rule, and fails the gate.
- Each version's founder table must stay published, because a label depends on it.
- The gate needs one d per isolate and level to its founders, not d for every pair.
  In the simulation, a 1% gate refused 2 of 15 bottom-up migrations (1.1% and 2.25%)
  and none of 15 top-down ones; the simulation is a stress test with wide outbreaks.
- SPEC 7.8 must be rewritten, and SPEC 1 must name the band and the gate. Tests: a
  hand-built pair of versions where one isolate moves by h_t (kept) and h_t + 1 (moved);
  a change that only lowers d keeps every label; the gate counts churn exactly.
