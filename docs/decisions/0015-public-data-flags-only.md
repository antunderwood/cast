# 0015. Public data only flags candidates; it never rules an isolate out

- Status: proposed
- Date: 2026-12-11
- Deciders: Ant
- Kind: scientific
- Changes: 0006 (the "exclude" conclusion is withdrawn; "confirm directly" stays)

## Context

Record 0006 let a lab exclude isolate B from an outbreak with isolate A when the bound
`L = |d(A,F) - d(B,F)|` over the genomes F of B's record was above `t + m`. The bound is
exact only if A, B and F share the same sites. Issue 61 held the rule after a check on
160 public *S.* Enteritidis genomes gave false exclusions, and issue 69 asked for a
founder QC rule.

`analysis/m4_exclusion_species` tested the rule on about 140 public genomes in each of
five species (NCBI Pathogen Detection SNP clusters plus background). With F = the
founders of B:

- *M. tuberculosis*: pairs within 2 SNPs falsely excluded, 4 of 34; within 5 SNPs, 4
  of 70.
- *K. pneumoniae*: within 5 SNPs, 2 of 38.
- *S. aureus* and *C. jejuni*: none below t100.
- In each species, one or two founders caused every false exclusion. At t2 and t5
  they were 34 to 48 SNPs from the pair. A pair with d = 0 got L = 8: A and B held
  different sets of the sites shared with F, although their shared-site counts with F
  differed by only 0.3%. The founders were not outliers in one direction of
  shared-site count.
- A 4% distance slack, a shared-site gap rule, and using only near founders were
  tested. None removed every false exclusion and kept the power to exclude: with near
  founders only, the power fell below 1.2%.

## Options considered

1. Public data only flags candidates; only a direct comparison rules in or out
   (chosen).
2. Exclusion at t25 and coarser only, with a 4% slack: still wrong at t25 in
   *K. pneumoniae* (6 of 218) and at t100 in *S.* Enteritidis.
3. More study with the read mask and larger sets before a decision.

## Decision

Option 1 (Ant, 2026-12-11). SPEC 7.7 defines candidate, confirmed and ruled out. Public
records MUST NOT be used to rule an isolate out. There is no `cast name exclude`.
Issue 61 closes with this record. Issue 69 (founder QC for exclusion) closes, because
its only use was exclusion.

## Consequences

- A missed outbreak link from a wrong exclusion cannot happen through CAST public data.
- A receiving lab must exchange data privately to rule a case out. Labels, bridges
  and the record `d` values still show which public genomes are near.
- The sentinel advice of SPEC 7.7 stays: an early public genome of a new clone makes
  candidates easier to find.
