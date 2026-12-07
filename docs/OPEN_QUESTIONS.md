# Open questions

These are not implementation details. Each changes the design, and each belongs to the
human, not to an agent. If a task depends on one, stop and ask.

Where a default is given, implement it behind a flag or a trait so that changing it
later is cheap. Do not harden it and do not write documentation that presents it as
settled.

---

## 1. k

Default 31, because the flank pair packs into exactly 64 bits and that makes the site
identifier lossless and collision-free.

Against: Connor et al. 2025 found k = 19 optimal for MDRO transmission detection from
reads. Nineteen packs into 36 bits with room for a version tag, but shorter flanks
mean more repeat collisions and more sites lost to the single-copy filter.

Likely resolution: per-species empirical answer, with k pinned by the spec version.
Cost of that resolution: profiles built under different k are not comparable, which
fragments the federation along species lines.

**Decide after:** milestone 1, by running both on the same real collections.

---

## 2. Exchange unit: profiles or masked assemblies

Masked assemblies are simpler, already flow through INSDC, and let anyone recompute
under a future spec version. Profiles are neither smaller nor more private (checked
2026-12-07, issue 30):

- Size: the LT2 profile file is 77,461,289 bytes, about 53 times the gzip FASTA;
  the sites part alone is 38,730,624 bytes (`analysis/m1_bench/README.md`). Site
  identifiers are random 60-bit numbers, so no layout can shrink a profile near
  the size of the gzip assembly. Profiling the assembly again takes under 1 s.
- Privacy: a profile holds every single-copy 31-mer of the genome (the flanks and
  the middle base), so most of the assembly can be rebuilt from it.

Current lean: assemblies as the archival object, profiles as a cache. This weakens the
privacy argument for federation, which may matter to some partners more than others.

**Decide before:** milestone 5.

---

## 3. Raw counts or normalised per megabase

CAST compares shared sites, so the denominator varies between pairs. Raw counts match
existing practice and existing thresholds; normalising per megabase of shared sites is
more defensible when gene content varies.

Both must be computed and reported. Only one can drive cluster thresholds.

This is a bigger change in practice than it looks: SnapperDB users are accustomed to a
fixed denominator, and thresholds carry years of operational meaning.

**Decide before:** milestone 4.

---

## 4. Founder identifier rendering

The founder is identified by the first 64 bits of its profile hash. How those bits are
displayed is open.

| Option | For | Against |
| --- | --- | --- |
| Base32, git-style abbreviation | Compact, obviously content-derived | Not sayable, not memorable, not ordered |
| Proquint-style pronounceable, 16 bits per word | Same bits, same convergence, can be spoken on a phone | Longer, still unordered |
| INSDC accession of the founder | Human-tractable, carries provenance, no new registry | Name depends on a database not the genome; founder must be deposited first; a withdrawn accession breaks the name |

None of these restores what integer SNP addresses give, which is an ordered label that
hints at relatedness. That loss is the price of removing the central counter, and
whether it is acceptable is an operational judgement, not a technical one.

**Decide before:** milestone 4. Implement behind a trait so it stays cheap.

**Proposed resolution (2026-12-04):** decision records 0004 and 0005. Founders are
eligible public genomes under a nested leader rule, so integers can be assigned with no
central counter. Label form `SAL1-L12045:3.1.1.2.1`, frozen by monthly snapshots. See
SPEC section 7.

---

## 5. Whether this is a spec, software, or a study

Three ways to spend the effort:

- the reference-swap study (milestone 6), which needs no new software and makes the
  case independently of CAST;
- a Rust implementation (milestones 1 to 5);
- the spec and governance model, which is slowest and least enjoyable and is the part
  that actually determines adoption.

**Standing recommendation:** the study first, because it is cheap and it is persuasive
whichever design eventually wins.

---

## 6. Governance questions that have no technical answer

Recorded so they are not mistaken for solved:

- Clock disputes between indexes are broken by content hash. That works technically.
  Whether public health agencies will accept a cluster name assigned by a hash tiebreak
  is a different question.
- Permanent single-linkage chaining is a deliberate trade for stability. Epidemiologists
  will object, and they are not wrong to.
- Who publishes and maintains the conformance suite, which is the real shared object.
