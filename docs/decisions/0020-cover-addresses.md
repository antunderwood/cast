# 0020: Cover addresses for stable, merge-only, human-usable labels (draft)

- Status: draft, not posted, for Margus to review. **Alternative since 19 Dec:** the label decision of the workflow thread (record 0022) keeps only the t250 table of this record and names the finer levels by single linkage; the cover ball, delta, check character and seven-level ladder stay in the code and tests as an alternative. Supersedes nothing until accepted. Candidate to replace the leader rule of SPEC 7.3 for the public address, and to be ported by the Rust thread.
- Date: 2026-12-19
- Kind: scientific
- Evidence: `RESULTS.md` (held-out simulated seeds 11 to 20, real 200 S. Enteritidis assemblies, real 39 genome Klebsiella outbreak). Pre-registered tests: `acceptance_tests.md`.
- Reference implementations: the research Python and crate `cast-labels` of the labels work, cross-checked on a golden file. The port in this repository is `src/cover.rs`.

## Context

Records 0004 and 0005 give each isolate a label from a leader rule (first founder within t, public order). Measured: that label splits 14 to 34% of close pairs, and a nearest-founder postcode (the 16 Dec discussion preference) splits 34 to 87% and also renames 2 to 12% of isolates when founders are added. A bottom-up rule splits 4 to 30%. The proven limit (stable, no false split, bounded width cannot all hold for a single label per level) stands for any rule that gives one token per level and calls two isolates related when tokens are equal.

## Decision (proposed)

Give each isolate an address with two parts per level, and compare addresses by containment, not by equality.

**Parameters (part of the specification version).** Ladder t = 250, 100, 50, 25, 10, 5, 2 SNPs. Separation s = floor(t / 2). Ball radius R = s + t + delta, delta = 1 (the validated value; delta = 2 failed its pre-registered validation on a new real set, see "Open items"). Distance d is the filtered distance of SPEC 7.2 (the n rule of SPEC 7.3 still decides whether a pair is comparable).

**Founder table (per species, per snapshot).** Genomes in public order (INSDC first-public date, then accession). For each level independently: a genome founds a cell if no earlier founder of that level is within s; otherwise it takes the earliest founder within s as its **primary**. The table is the list of founder accessions per level, published with the snapshot. Founder ordinals are 1-based ranks in public order, so a new founder gets the next number and no old number changes.

**Address of a genome, registered once.** For each level: `primary` = the earliest founder at or before the genome within s (itself if it founded); `ball` = every founder at or before the genome within R. Founders after the genome in public order are never consulted, so the registered address never changes when genomes or founders arrive. The address is stored with the record and is immutable within a specification version.

**Address of a new sample (query).** Same computation against all founders. If no founder is within s at a level, the primary there is `0` (not covered): the sample would found a cell, and its address stops being a public address at that level (provisional part, as in record 0005).

**Link.** For an earlier genome a and a later genome b, at level t: a and b are linked if primary(a) is in ball(b). Two addresses of one sample or two queries: linked if either primary is in the other's ball. `SameCell` (equal primaries) is the strong form.

**Guarantees, conditional on d being a metric and the founder net property (every genome has an earlier founder within s).**
1. d(a, b) at most t implies a link at level t (no false split). Proof: a's primary f has d(a, f) at most s, so d(b, f) at most s + t at most R.
2. `SameCell` implies d at most 2s, that is at most t (bounded width). Any link implies d at most 2R.
3. A registered address is a function of the genome and the table prefix before it (stable). A later genome can only add founders after it, never change it.
4. The merged view (connected components of founders under links, per level, named by the earliest founder, losers kept as aliases) only merges as genomes arrive (merge-only). Its width is unbounded (chaining), as for any single-linkage view.

The proof of the impossibility result needs one token per level and equality as the relation. The cover address has a set per level and a containment relation, which is not transitive, so the relation is not a partition. That is the assumption it gives up.

**Spoken and written forms.** Spoken: the primary ordinals read coarse to fine with a check character, `2.79.121.159.174.179.183-7`. Written (record and software): the same plus `~` and the ball, `level:ordinal,ordinal;level:...`, levels counted from 1 at the coarsest. The check character is a weighted sum modulo 11 (weights 1 to 10 repeating, `X` for 10) over the digits of the primary path; it detects every single digit error and every adjacent swap. Compare two spoken addresses by the longest shared prefix (family, subfamily, cluster), and two written addresses by containment at the finest level of interest.

**Alias and merge record.** When two founders of one level become linked through a registered address, the later-numbered founder is recorded as an alias of the earlier one; the earlier name wins. Aliases are appended, never removed. Nothing is renamed.

**Table order (required by the stress tests).** Genomes enter the founder table in snapshot order: ordered by (snapshot, public date, accession), where the snapshot is the one in which the genome was first seen. Pure public-date order is not allowed: a backdated genome changes up to 55% of registered addresses. A merge of two founder sets is a new table version made by appending one set to the other; old addresses remain valid under the old table and the old-to-new map is the rename record. **The low-coverage and mixture evidence is modelled, not measured** (thinning ratios from aggregate C6/C16 tables, assumed mixture rules; no per-genome re-sequenced twins were available), so the guard threshold is a model-based proposal. A registration is refused when n is below 0.5 of the species median n (a query may still be shown as provisional with a warning) and when the mixture flag of record 0017 is set (the n guard cannot see mixtures).

**Cost.** The link is a screen: at t250 and t100 it links 20 to 50% of all pairs in a species-scale set and 12 to 64% of linked pairs are not within t. Only t10 and finer give short shortlists (median 0 to 5). Say so wherever the address is presented.

**Versioning.** Changing the ladder, s, delta or the distance definition is a new specification version. The table of the new version is recomputed from the public snapshot; the old addresses stay valid under the old version, and a published old-to-new map is the rename record (as record 0014 for migration). The founder-anchored migration of record 0014 is not tested here for cover addresses and is an open item.

## What the tests show (held-out unless stated; numbers in RESULTS.md)

- No false split: 0 unlinked close pairs of 6.3M, 0.74M, 0.53M, 0.29M, 128k, 78k and 28k at t = 250 to 2 (simulated, seeds 11 to 20); 0 of 9,102, 4,576, 885, 203, 31, 11 and 5 at the same levels in 200 real Enteritidis assemblies (genome order is file order, not date); 0 of 741, 741, 740, 703, 604, 423 and 1 of 179 at t = 2 in a real 39 genome Klebsiella outbreak (real d violates the triangle inequality, 5.4% of triples, largest excess 13 SNPs).
- With pair noise calibrated to measured shifts of d at 30x and 20x coverage, the unlinked share of close pairs is at most 0.43% (t = 2), 0.04% (t = 5) and 0 above. Leader, bottom-up and postcode rules: 4 to 87%.
- A re-profiled isolate always stays linked to its original (0 of the twin trials, all levels), but its primary changes: 0.6 to 1.3% at t = 250 and 100, 3 to 5% at 50 and 25, 7 to 9% at 10, 14 to 23% at 5 and 2 (30x model). This fails the pre-registered 1% bar below t = 100. The bottom-up rule renames less (0.1 to 14%).
- Registered primaries do not change when the table grows (0%); a nearest-founder primary changes in 2 to 5% of isolates, and the postcode in 2 to 12%.

## Consequences

- Convergence needs a published table. Two labs with the same table, rule and sample compute identical addresses; a lab that builds its own table from the data it holds gets a different primary for 5 to 29% of genomes (70% subset), and a table built in arrival order differs for 15 to 97%. So the table is a published snapshot object, not recomputed from a private subset.
- Fine levels are not a small public object. Founders are 4.6, 19, 40, 51, 66, 79 and 86% of genomes at t = 250 to 2 in simulation, and they grow with the database (9% to 36% at t = 100 from 2,505 to 11,980 genomes). Real Enteritidis (200): 12.5, 42.5, 65.5, 85, 94.5, 97.5 and 99.5%. Only t = 250 is compact at these sizes. Whether real species saturate at 10^4 to 10^5 genomes is unmeasured.
- Balls are small only at fine levels in sparse data (median 1 to 3 at t = 50 and finer in simulation) and large at t = 250 and 100 (median 28 and 7). So spoken addresses carry the primary only, and the ball stays in the record.
- A label still never excludes a case: no link means "no sign of closeness at this level, under a metric and the net property", and real d breaks the metric assumption.
- Inside a dense clone (39 genomes within 55 SNPs) a fine address does not discriminate: at t = 5, a covered query is linked to 21 to 27 of 30 public genomes; only 4 of 9 private isolates get a full address (a founder within s at all 7 levels), the other 5 are provisional at one or more fine levels (public set of 30, the first 30 by accession).

## Open items and kill criteria

- delta: frozen at 1. The pre-registered validation of delta = 2 on 300 real C. jejuni assemblies failed criterion (a): delta = 2 leaves 1, 3, 2, 1 close pairs of 5,111 / 3,084 / 1,013 / 555 unlinked at t50, t25, t5, t2 (delta = 1: 1, 3, 7, 5). Cause: filtered d is not a metric (triangle excess up to 23 SNPs on the failing t50 pair). Delta is a table parameter; a delta chosen on this set cannot be validated on it. Kill criterion stands: any false split at t = 5 or coarser on a real set reopens this record, and it is already open for jejuni (11 unlinked of 25,441 close pairs at t5 and coarser with delta = 1, 6 with delta = 2). The guarantee in the Decision section must be read as conditional: it holds for a metric, and on real polymorphic data fails by 0 to 0.9% of close pairs at delta = 1 (0.7% at t5, 0.9% at t2; 0 to 0.2% at delta = 2).
- Primary rename under re-profiling at t = 10 and finer is not met. A hysteresis rule (keep the registered primary while d to it is at most s + noise margin) is not tested and cannot fix a new lab's first registration. Do not publish t = 10 and finer as stable names; publish them as the link record only.
- Not tested: real all-pairs distances at scale (the C18 all-pairs tables are not in the repositories), recombination-heavy species, another platform, migration across specification versions, the private exchange step that follows a link.
- Tickets A (single copy before mask) and B (minimum n) of the other threads change d, and so the table; re-run the T3 to T8 tests after them.

## Implementation in this repository (local branch, not pushed)

`src/cover.rs` is the port of the reference crate. Every rule that decides a table is a parameter of the table version and a header line of the table file, so a rule change is a new table, not a rewrite: the ladder, the separation fraction (1/2), delta (1), the refusal fraction for low n (1/2), whether a mixture flag refuses (true), and the order rule (`snapshot,public_date,accession`, the only one defined). A merge appends one table to another and gives a new table version with a rename map. Registration is refused for low n or the mixture flag, and a refused genome founds nothing.

Commands: `cast cover build` (distance matrix plus genome list to a founder table file), `cast cover address` (a query, from its distances to the founders, with an optional registration check), `cast cover relate` (two written or spoken addresses, level by level). The table file is `#cast_cover_table<TAB>1`, deterministic, and the reader checks that every founder is a genome, every primary is a founder, founders are their own primary and refused genomes have none. A table for another spec version is refused by `cast cover address`.

Tests: `tests/cover_props.rs` (T1, T2, T3 and T4 on an L1 metric, T13, text round trips, and a byte-for-byte cross-check against the Python golden file on a simulated matrix), `tests/cover_rules.rs` (table order, refusal, provisional queries, append merges, delta, the table file), `tests/cover_cli.rs` (the commands on the real Klebsiella matrix) and `tests/cover_real.rs`.

**What the tests establish, and what they do not.** The no-false-split and bounded-width guarantees are proven only for a metric, and the Rust tests check them on an L1 grid. On real filtered d they are measured. `tests/cover_real.rs` replays the labels results on real matrices of public assemblies (filtered d from released cast a6b85ce, accession order standing in for public order) and pins the counts: Klebsiella outbreak, 39 genomes, 0 of 741, 741, 740, 703, 604, 423 and 1 of 179 close pairs unlinked at t250 to t2 (delta 1); C. jejuni, 300 genomes, 0, 0, 1, 3, 0, 7 and 5 of 8,292, 6,171, 5,111, 3,084, 1,770, 1,013 and 555 (delta 1), and 0, 0, 1, 3, 0, 2 and 1 (delta 2). So on real polymorphic data some close pairs are not linked; the code reproduces the numbers, it does not remove them. A change of rule that moves these counts makes the test fail, and that is the point.

**Table id and verification (added 19 Dec).** Each table has a hash chain, `h_k = SHA-256(h_(k-1), spec version, snapshot, sorted accessions of snapshot k)` with `h_0` of 32 zero bytes and length-prefixed fields; the last hash is the table id. The id and every `h_k` are stored in the table file and recomputed when the file is read, so an edited genome list or id is refused. `cast cover id` prints them; `cast cover verify A B` compares two tables by binary search over the prefix hashes and reports identical, behind, ahead, or the first differing snapshot with the number of comparisons; `cast cover rebuild` rebuilds from a snapshot on and equals a full rebuild byte for byte. Founder order is only `(snapshot, public date, accession)`: shuffled input gives the same table. Tested in `tests/cover_chain.rs` with a golden file (`tests/expected/cover_chain_golden.txt`) holding the chain bytes and a fault case (the same genomes with their snapshot membership changed from snapshot 3 on: ids equal for snapshots 1 and 2, different after, found at index 2 in 3 comparisons, addresses of genomes in snapshots 1 and 2 unchanged). Limits: the chain names accessions only, not profile hashes, so it does not yet pin the bytes of a replaced assembly (the design asks for that); it detects a difference, it does not decide which table is right; hash-priority ordering, salted nets and the pivot index were not implemented because they failed their tests in the labs work.

Not done: no wiring into `cast name`; the existing Damm-checked spoken form of SPEC 7.5 is untouched, so two check characters coexist until this record is decided; no CLI merge command (the library has `Table::merge_append`); the distance input is a matrix file, not profiles, so `cast cover` does not run `cast dist` itself.

## Chain version 3 (review fix, 2026-12-19)

Version 2 of the table id hashed the accessions sorted inside a snapshot, their profile hashes and the rules. It left out the public date order, the registration status (low n, mixture) and the species, so two tables with different regions and names could share one id. Version 3 hashes every genome in table order with its position, accession, profile hash, public date and status, and puts the species in the seed. New tables are version 3; version 1 and 2 files are still read and written unchanged. A tail rebuild refuses a kept prefix whose refusal status would change under the median n it is given. Tests: `tests/cover_chain.rs`, `version_3_ids_differ_when_only_date_order_refusal_or_species_differ` and `cover_chain_v3_golden.txt`.
