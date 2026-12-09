# Implementation plan

Six milestones. Each is independently useful and independently killable: if a
milestone's exit criteria cannot be met, that is a finding, and the correct response
is to report it rather than to loosen the criterion.

Language: Rust. Build on `ska.rust` (github.com/bacpop/ska.rust) primitives for split
k-mer encoding rather than rewriting them.

---

## Milestone 0: decide nothing, read everything

Read `SPEC.md`, `PRIOR_ART.md` and `poc/cast.py`. Confirm against the SKA2 source
whether the site identifier as specified (flank pair, strand canonical, excluding the
middle base) is already exposed as a stable public value, and whether `.skf` files from
different builds are mergeable. If SKA2 already offers the identifier as a public
object, say so: it shrinks the novelty claim and should change how this is written up.

Exit: a short written answer to that question with file and line references.

---

## Milestone 1: profile

Implement sections 2 and 3 of the spec.

- Encode and canonicalise sites; handle palindromes and ambiguity.
- Single-copy filter.
- Deterministic serialisation and profile hash.
- `d` and `n` for a pair, always together.
- CLI: `cast profile`, `cast dist`.

Property tests: canonicalisation idempotent; `revcomp` of a window gives the same
identifier; `d(A, A) = 0`; symmetry; `d(A, B)` unchanged by the presence of other
isolates.

Exit: profile hashes identical for the same assembly on Linux and macOS; distances
reproduce `poc/results.json` on the simulated data within 0 SNPs.

---

## Milestone 2: recombination filter

Implement section 4. Expose filtered and unfiltered values plus the masked count.

Exit: on `poc/sim.py` output, mean error on the two recombinant isolates falls from
about 103 to under 2, and clonal pairs are unchanged. Window size and alpha are
configurable and their effect is documented in a short sensitivity table.

---

## Milestone 3: sketch

Implement section 5. Serialise sketches to a compact self-describing format carrying
the spec version and scale.

Exit: about 10 kB per 1.6 Mb genome; 100% recall of true neighbours within 25 SNPs on
the simulation; bit-identical sketches from the same profile.

Also measure, and report honestly, what the candidate set size is in a real dominant
clone. This is the known weak point. Use a few thousand public *Salmonella* genomes
of one serovar rather than a diverse set, because the diverse case flatters it.

---

## Milestone 4: nomenclature

Implement section 7: the leader rule over published snapshot lists, the label of
record 0005, and the snapshot list, founder table and record of record 0013 (spec
issue 57).

Exit (issue 57, rules 1 to 4):

1. Input order: the same snapshot sequence, with the genomes given in 1,000 random
   input orders, gives byte-identical founder tables and records.
2. Growth: after a later snapshot is added, every record of every earlier genome is
   byte-identical, except the anchor block date line. No label merges or splits
   within a spec version (SPEC 7.3).
3. Incremental equals replay: building snapshot `k` from the founder table of
   `k - 1` gives the same founder table as a replay of snapshots 1 to `k`.
4. Late start: a lab that holds the founder table of snapshot `k`, all the
   published records up to snapshot `k` and the profiles of every public genome
   gives a private isolate the same label and record as a lab that has run since
   snapshot 1. (Issue 64 changed this rule. Before, the table and the founders'
   profiles were enough. Now each record lists every earlier genome within `t`,
   so a lab compares the isolate with every public genome.)
5. Two labs with the same snapshot sequence agree. A lab refuses to name against a
   snapshot that it does not hold.

---

## Milestone 5: index and federation

Implement section 6: signed append-only entries, set-union merge, gossip between at
least three simulated nodes, and the shortlist-then-recompute query path.

Exit: ten simulated nodes with staggered deposition over 50,000 genomes converge on
identical names once indexes converge; query latency and candidate set size reported;
a third party can verify a published distance from the index alone.

---

## Milestone 6: the comparison that actually matters

This is a study, not a feature, and it does not depend on CAST working.

Run a real collection through a reference-based pipeline against three or four
reference genomes at different distances, and count how many pairs cross the
operational threshold depending only on the reference chosen. On simulation that was
4.0% of clonal pairs at a 10 SNP threshold, with pairwise ARI between references of
0.58 to 0.81. The real number is the argument for the whole programme, and it is
worth publishing whether or not CAST is adopted.

Exit: that number, on real data, with the collection and pipeline fully specified.

---

## Sequencing of effort

If time is short, milestones 1 and 6 are the ones to do. Milestone 1 proves the
mechanism; milestone 6 proves the problem is real. Everything else is engineering
that follows from those two.
