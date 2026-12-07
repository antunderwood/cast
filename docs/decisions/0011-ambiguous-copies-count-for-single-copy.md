# 0011. A repeat copy with one ambiguous base still counts for the single-copy filter

- Status: accepted
- Date: 2026-12-07
- Deciders: Ant
- Kind: scientific

## Context

The single-copy filter (SPEC 2.3) removes a site whose identifier occurs more than
once in the genome, so that two labs never compare two copies of a repeat
(paralogs). SPEC 2.3 also discards every window that holds an N or an IUPAC code,
and no base is ever filled in (rule 12 of #7).

The two rules interact. When one copy of a repeat has an ambiguous base, the
windows of that copy are discarded. If they are also left out of the copy count,
the matching windows of the other copy look single-copy and enter the profile.
Assemblers write N or an IUPAC code where the reads do not settle a base, which
can be one copy of an IS element. The per-base read mask (SPEC 7.2) is a separate
matter: record 0007 counts copies on the assembly before the mask, so the mask
never makes a site single-copy. This record covers ambiguous bases that the
assembly itself holds.

Evidence:

- Ticket 1 (#11): the Python PoC keeps the other copy when the middle base of one
  copy is N (`tests/test-files/m1/c.fa`, `tests/expected/m1/poc_differs_c.tsv`).
- Review of ticket 2 (#12): one N in a flank of one copy of a 1 kb synthetic repeat
  let 30 sites of the other copy into the profile.
- `tests/prop_site.rs`, `repeat_genome_hand_count` and the tests after it: in a
  200 bp genome with a 61 bp repeat, one N in a flank of copy 2 gives 99 sites
  without this rule (11 paralog sites) and 88 with it.

If lab A has the N in copy 2 and lab B has it in copy 1, each lab keeps a
different copy under the same identifier, and any base where the copies differ is
reported as a SNP between the isolates.

## Options considered

1. Count only windows with no ambiguous base (the PoC). Simple, but one N lets
   paralogs in.
2. Also count a window whose flanks are clean and whose middle base is ambiguous
   (decision of 2026-12-07, #11). Closes the middle-base case only.
3. Also count a window with exactly one ambiguous flank base under every
   identifier it could spell (decisions of 2026-12-07, #13: first per IUPAC
   code, then, after review, all 4 bases for any single character). Closes the
   isolated-N case; at most 4 identifiers per window.
4. Spell out windows with any number of ambiguous bases. A run of N would give
   4 to the power of its length spellings; not practical.

## Decision

Options 2 and 3. For the single-copy filter, a window that is discarded for an
ambiguous base still counts as a copy of every identifier it could have: its one
identifier when only the middle base is ambiguous, and one identifier for each of
the 4 bases when exactly one flank character is not A, C, G or T. That character
is not trusted: N, R, Y, a gap and U all give 4 spellings. Such a window never
becomes a site, and no base is filled in. A window with two or more non-ACGT
flank characters counts as no copy.

Methods sentence: "Windows containing any base other than A, C, G or T were
excluded from the profile. For the single-copy filter, such a window was still
counted as a copy of all four identifiers obtained by setting its one ambiguous
flank base to A, C, G or T, if at most one of its 30 flank bases was ambiguous,
whatever ambiguity code the assembler wrote. Windows with two or more ambiguous flank bases were
not counted, so a repeat copy interrupted by a run of N can leave the other copy
in the profile."

## Consequences

- One N, IUPAC code, gap or other odd character in one copy of a repeat no longer
  lets the other copy in. So rule 12 ("one ambiguous base gains no site") holds
  for any single character, not only for N.
- An IUPAC code is not trusted. A first version spelled R as A or G only. Review
  showed that a wrong code (for example Y where both copies read G) then lets the
  other copy in. Spelling all 4 bases costs a few extra lost sites at most, and
  never adds a difference.
- Limit: a run of two or more ambiguous bases within one window still lets the matching windows of the other copy in. Scaffold
  gaps are runs of N, so this limit is not a corner case. How often assembly Ns
  are isolated against in runs is not measured here. The rule protects against
  isolated ambiguous bases only.
- A larger limit: the filter cannot see a copy that the assembly does not hold,
  for example a repeat collapsed into one copy, or a copy inside a scaffold gap or
  at a contig break. In short-read assemblies this is likely the main way IS
  paralog sites enter a profile. This rule does not close paralog leakage.
- One ambiguous base can also remove a different site: when one spelling of the
  window matches the identifier of another single-copy window (a paralog pair
  that differs only at that base), that site leaves the profile. So rule 12 of #7
  ("loses exactly the windows that hold it") becomes "loses at least those
  windows".
- A palindromic spelling is not counted. It can only share its identifier with
  another palindromic window, and those are always removed. Rule 12 of #7 ("one N gains no site") holds only when no other
  ambiguous base lies within k - 1 bases; `tests/prop_site.rs` tests it on that
  condition.
- The Python PoC does neither; `c.fa` is the only test file where the two differ
  (4 sites; `tests/expected/m1/poc_differs_c.tsv`). The simulated set has no
  ambiguous base, so the tolerance-0 comparison with the PoC there is not affected.
- Spec version: SPEC 1 says a change to the site filters needs a new major
  version. Ant decided (2026-12-07) that cast:1 may still change until the first
  release, because no cast:1 profile is published. SPEC 1 now says so. The version
  stays cast:1; after the first release a change like this one needs cast:2.
- Cost: up to 4 extra identifiers per window near an ambiguous base.
- Tests: `tests/prop_site.rs` (hand counts on a repeat genome, and a brute-force
  string method on random genomes and on short contigs, for k = 3 to 31),
  `tests/feedback_m1.rs` (c.fa). The brute-force method shares no code with the
  crate but encodes the same reading of this rule, so it checks that the code
  follows the rule, not that the rule is right.
