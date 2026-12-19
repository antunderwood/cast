# 0022: Single-linkage cluster names, alias log, one chain head (draft)

- Status: draft, for Margus and Ant to review. Nothing here is accepted or pushed.
- Date: 2026-12-19
- Kind: scientific, implementation of the label decision of the workflow thread
- Evidence: `manuscript/workflow_labels/SYNTHESIS.md` (decision M2, sections 2, 6, 8) and the labels and labels2 results it cites. Supersedes nothing until accepted. Cover addresses (record 0020) stay in the code as an alternative.
- Depends on: 0020 (founder table, chain), 0018 (refusal at registration), 0021 (bundle).

## Decision (as implemented)

1. **Region.** One pinned founder table at t250 only: `cast cover build --ladder 250`. It is the region and the anchor of the signature shortlist.
2. **Clusters.** At t50, t25, t10 and t5 a cluster is a connected component of the graph "d at most t" over the registered genomes. It is named by its earliest member in table order (snapshot, public date, accession). A new genome never takes an existing name. A genome refused at registration (low n or the mixture flag) is not a member and never bridges. t100 and t2 are not named.
3. **Provisional keys.** A private isolate has a key `~LAB-id`. Provisional keys sort after every registered key, so a registered member always names a cluster that holds one; a cluster of provisional keys only is named by the smallest key. `deposit` replaces the key by the accession and logs an alias if the cluster's name changes.
4. **Alias log.** Append-only rows `(level, old name, new name, date, bridging isolate)`, written when two clusters join or a deposit renames a cluster. The new name always ranks before the old one, so a forward lookup ends. `resolve` follows the rows forward. Nothing is edited. The log file names the table it extends and carries its row count and head; the reader recomputes both.
5. **One chain head.** `head = SHA-256(tag, table id, row count, last log chain hash)`. The table id covers the spec version, the table's rules (ladder, delta, separation, refusal fractions; added to the chain in this change, so two tables built under different rules never share an id), the snapshots, the accessions and the profile hashes.

Commands: `cast cover names` (names table and log), `cast cover resolve`, `cast cover head` (refuses a log of another table and checks the log against the table's order).

## What the tests show (real data where stated)

`tests/cluster_names.rs`, on the real 39 genome Klebsiella and 300 genome C. jejuni matrices (filtered d, accession order standing in for public order):
- names equal the components of an independent union-find, named by the earliest member, at t50 to t5 on both sets;
- no close pair is split at any named level (the cover address splits 1, 3, 7 and 5 pairs of jejuni at t50, t25, t5, t2; single linkage splits none, by construction, and the code agrees);
- the widest pair in a cluster is 170, 118, 29 and 15 SNPs at t50, t25, t10 and t5 on jejuni, the published floor: a name is not "within t";
- a new genome never takes an existing name; any name that changed resolves forward through the log to the member's current name; every name ever held resolves to a live name;
- the log of a prefix table is a prefix of the log of the full table, and the genome list's input order does not matter;
- a refused genome never bridges (a chain a, x, b with x refused stays two clusters);
- provisional keys: a private isolate near a public cluster takes its name, an isolated one is named by its own key, one that bridges two public clusters leaves the registered name and logs the bridge, a deposit renames a provisional-only cluster with a logged alias;
- the head changes with the table, with one more row, and a reordered, dropped or edited log row is refused.

## Limits (state these wherever the names are shown)

- Candidate edges (SYNTHESIS section 11): a new genome is compared by exact d with every earlier genome whose t250 primary lies in its t250 ball (`cluster_table_by_region`, the default of `cast cover names`; `--all-pairs` opts out). No signature index. On the real sets this gave names identical to all pairs at t50 to t5 (0 genomes differ on Klebsiella 39 and jejuni 300) and skipped 0 of 741 and 36,208 of 44,850 earlier pairs (81%). On a metric no edge of at most t is lost when t is at most the ball radius minus the separation; filtered d is not a metric, so this is measured, on two sets. Founder distances are counted too, so computed can exceed the pairs on small sets (780 against 741 on Klebsiella). Names are exact over the edges that were given. A missed edge delays a merge, it never makes a false claim. Signature recall on real sets beyond 200 Enteritidis is not measured (synthesis section 9 item 3).
- Single linkage chains: width is not bounded by t and giant clusters occur in clonal species and at coarse levels. Widths are published, not promised.
- The incremental code is O(members) per arrival per level; it is a reference implementation, not a scalable one.
- Order is pinned by the table; a lab on another head gets other regions and other earliest-key choices until it appends. The chain detects it.
- Re-sequencing renames fine names under every rule (synthesis section 2.7); a repeat is a new entry linked to the original.
- M2 has not been pre-registered or run as one object (synthesis section 9 item 2). Provisional-key edge cases (several isolates depositing at once, a deposit into an older snapshot) are only partly covered.
- The release bundle of 0021 carries the log (optional `log.tsv`; manifest pins `log_sha256`, `log_rows` and the head; `cast cover bundle --log`, checked by `cast cover verify`). Integrity only, as before. `name build` and `name assign` of the leader rule are untouched.

- A masked derived-set signature screen is specified as an open item in record 0023 (draft, not implemented, untested at scale).

## Review fixes (2026-12-19)

- The log file is version 2: each field of a row is length prefixed in the hash (version 1 hashed the tab-joined row, so a tab inside a name could make two rows hash alike); version 1 files are still read. Names and dates may not hold whitespace or control characters.
- Reading a log checks, without the table, that levels are named levels, that an old name is aliased at most once per level, that no alias maps a name to itself and that no chain of aliases cycles; `check_log` adds that the bridge is a registered, unrefused genome of the table or a provisional key. `resolve` stops at a cycle instead of looping.
- `deposit` refuses an accession that is earlier in the table than a registered member already present.
- `cluster_table_by_region` computes each exact distance once. `--all-pairs` is the only mode that guarantees no close pair is split: filtered d is not a metric (an independent review counted triangle-inequality violations on about 17 to 32 percent of triples of the real sets, figure still being recomputed), so the region shortcut is measured, not proven. `--levels` accepts only 50, 25, 10 and 5.
