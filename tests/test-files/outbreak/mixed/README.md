# Hand-built mixed genome M (issue 85, record 0017, spec issue 81 rules 8 and 9)

These files are the input of `feedback_outbreak::mixed_genome_never_bridges` and
the other mixture-flag tests in `tests/feedback_outbreak.rs`. The labels,
lists and merged groups of the public build below were worked out by hand from
the construction and the rules (SPEC 7.3, record 0013, record 0017, spec issue
81 section 3.4) before the code was written, and the code agreed with them.
One hand value was wrong: the label of the private isolate `PRIV_MIX` (section
"M as a private isolate"). It was corrected after the code disagreed, and the
correction is shown there. The distances and site counts in the tables are
derived by hand from the construction and checked with `cast dist` and the
profile's site count by the test (`mixed_genome_distances_match_construction`);
the `n` values marked as approximate were not derived exactly. Nobody but the
implementer has signed off these expected values yet.

Make the genome again with:

```
python3 tests/test-files/outbreak/mixed/make_mixed_genome.py tests/test-files/outbreak/mixed
```

| File | What it is |
| --- | --- |
| `TEST_M.fa.gz` | the masked assembly of a 50:50 mix of `TEST_J` and `TEST_B` of `tests/test-files/m4` (60,000 bases, 417 of them N) |
| `S1.tsv` | the snapshot list `m4/S1.tsv` with one more row: `TEST_M.1`, first public 2020-02-15 (between B and C). The second snapshot is `m4/S2.tsv`, unchanged |
| `mask_reports/TEST_M.1.mask.tsv` | a mask report (`#cast_mask_report<TAB>1`, the layout `cast mask` writes) of M: 417 mixed positions in 60,000 tested positions |
| `mask_reports/TEST_A.1.mask.tsv` to `TEST_J.1.mask.tsv` | one report for each m4 genome, all copies of A's: 0 mixed positions in 60,000 tested |
| `mask_reports/PRIV_MIX.mask.tsv` | the report of M again, for M named as a private isolate `PRIV_MIX` by `cast name assign` |

The mask reports are written by hand, not by `cast mask`: `cast mask` needs a
pileup of the reads, and a 60 kb pileup is too large to check by eye. Their
values are what `cast mask` would write for these genomes with
`--mixture-limit 1000`.

`cast name build` and `cast name assign` do not use the `flag` and
`mixture_limit` columns of a report (Ant, 2026-12-14; record 0017). They
read `bases`, `mixed_positions` and `positions_tested`, and make the flag
again with the mixture limit that the spec version fixes for the species
(`SAL` 75 from 2026-12-15, issue 84; `--mask-reports` is refused for a species
with no limit). A genome with fewer than half of its bases tested is also
flagged; every report here has 60,000 of 60,000 bases tested. For
the test species `TST` only, a test build (the cargo feature `test-limits`,
which `cargo test` turns on and `cargo build` does not) has the limit 1,000
mixed positions per Mb tested. For M, 417 / 60,000 is 6,950 per Mb, above
1,000, so M is flagged. For the m4 genomes, 0 per Mb, so none is flagged.
A report whose `flag` column differs from the flag made from its counts gives
a warning on stderr, and the flag made from the counts is used.

## How a mask report is matched to a genome

`--mask-reports DIR` names a folder. The report of a genome is
`DIR/<accession>.mask.tsv`, as its profile is `<accession>.castp` in the
profile folder. For `cast name assign`, the accession of a private isolate is
its profile file stem, so its report is `DIR/<stem>.mask.tsv`
(`PRIV_MIX.mask.tsv` for `PRIV_MIX.castp`). Every genome that the run names
(every new genome of a build, every isolate of an assign) must have a report;
if one or more have none, the run is refused and the error lists them all. A
report of another spec version is refused. A `*.mask.tsv` file that matches no
genome of the run is named in a warning and is not used. Genomes read from
earlier records (`--previous-records`, or `--records` of assign) keep the
flags of their records.

## Construction

The m4 set (`tests/test-files/m4/README.md`) is one random 60,000-base sequence
with substitutions at chosen slots (positions 100 + 40 i). B carries every
third slot (400 slots). J carries 3 of them (slots 0, 600 and 900, at
positions 100, 24,100 and 36,100) and a dense block of 20 substitutions at
48,200 to 48,580 that the recombination filter removes. So J is in lineage A
(filtered d to A is 3) and B is 400 SNPs from both.

In a 50:50 mix of J and B, the reads agree where J and B carry the same base,
and split half and half where they differ. The read mask (SPEC 7.2) sets to N
every base where under 90% of the reads carry the assembly base. So M is the
base sequence with:

- the substituted base at slots 0, 600 and 900 (both J and B carry it);
- N at the other 397 slots of B;
- N at the 20 positions of J's block.

A 31-base window that holds an N is not a site (SPEC 2.3). B's slots are 120
bases apart and all lie below position 48,000, and the block windows (starts
48,170 to 48,580, 411 windows) touch no slot window. So M has
59,970 - 397 x 31 - 411 = 47,252 sites.

Every site of M is a window without N. Outside slots 0, 600 and 900, such a
window is the base sequence, so it is a site of A, of B and of J with the same
middle base. Thus:

| Pair | filtered d | n | Why |
| --- | --- | --- | --- |
| M-A | 3 | 47,252 - 90 = 47,162 | the 3 slots; each removes 30 shared sites (slot in a flank) |
| M-B | 0 | 47,252 | B carries the 3 slots; every window of M is a window of B |
| M-J | 0 | 47,252 | J carries the 3 slots; the block is N in M |
| M-C | 33 | | C's 30 slots plus M's 3 |
| M-D | 37 | | 34 + 3 |
| M-F | 63 | | 60 + 3 (no block in M, so F's slot at 47,220 is not removed) |
| M-G | 48 | | 45 + 3 |
| M-H, M-I | 34 | | 31 + 3 |
| M-E | 3 | about 47,252 - 9,000 | E differs from A at 50,000 to 58,999 |

The 90% rule (SPEC 7.3 step 3) uses the smaller profile, which is M's
(47,252 sites, 90% = 42,526.8). Every pair but M-E passes it: the smallest `n`
is M-F, 47,252 - 63 x 30 = 45,362. M-E fails it (about 38,250). This is the
point of the case: the mask removes the sites where the two strains differ,
so what is left of M matches both lineages, and the 90% rule of the smaller
profile does not stop it. The values above are checked with `cast dist` by
the test.

## Order (SPEC 7.3 step 1)

A, B, M, C, D, E (S1), then F, G, H, I, J (S2). M is early on purpose: if it
founded a cluster, it would take a number before C, D, E, F, G, H and J at the
levels where it founds, and would be a candidate for J. A later genome that
founds nothing would test less.

## Leader rule for M by hand

At t250 the founders are A and B. A comes first and passes (3 <= 250). At
t100, t50, t25, t10 and t5 the only candidate in A's cluster is A, and it
passes (3 <= t). At t2 the only founder in A's t5 cluster is A (J is not named
yet), and it fails (3 > 2). So M would found a cluster at t2.

**Without the flag** (a build with no `--mask-reports`): M founds at t2 and t0.

**With the flag** `mixed` (record 0017; spec issue 81 section 3.4): M is not
eligible to found. It joins A at t250 to t5, and its label stops there, with
no provisional part (it is public):

| | t50 | t25 | t10 | t5 | Label |
| --- | --- | --- | --- | --- | --- |
| M, flagged | A (1) | A (1) | A (1) | A (1) | `TST1-L1:1.1.1` |

Its record has all 8 levels (Ant, 2026-12-14). At t250 to t5 the founder is A,
filtered d 3. At t2 and t0 the founder and its distances are null (M joins no
cluster there), but the list of genomes within t is kept. The record has the
key `"flags":["mixed"]` after `read_platform`. Its anchors are the founders
compared: A only (d 3). It has no row in the founder table.

## Every other genome: the build without M is the expected output

A flagged genome never founds, so it is never a candidate of the leader rule
for a later genome. The labels, founders and anchors of every other genome are
those of the build of `m4/S1.tsv` and `m4/S2.tsv` without M, and the founder
table is the same, byte for byte (rule 8). The test builds both and compares;
the labels are also those worked out by hand in `m4/README.md`:

| Genome | Label |
| --- | --- |
| A | `TST1-L1:1.1.1.1.1` |
| B | `TST1-L2:2.2.2.2.2` |
| C | `TST1-L1:3.3.3.3.3` |
| D | `TST1-L1:3.3.3.4.4` |
| E | `TST1-L3:4.4.4.5.5` |
| F | `TST1-L4:5.5.5.6.6` |
| G | `TST1-L1:6.6.6.7.7` |
| H, I | `TST1-L1:3.3.3.3.8` |
| J | `TST1-L1:1.1.1.8.9` |

Their records differ from m4 only by M in their lists (M is an earlier
genome within t).

**Control: the same build without the flag.** M founds at t2 and t0, with
number 3 at both (after A and B). Then J, at t2, has two candidates in A's t5
cluster, A and M. A fails (3) and M passes (0), so J joins M at t2 and t0 and
founds nowhere. The numbers move: t2 is A 1, B 2, M 3, C 4, D 5, E 6, F 7, G 8;
t0 is A 1, B 2, M 3, C 4, D 5, E 6, F 7, G 8, H 9. Labels: M and J
`TST1-L1:1.1.1.3.3`, C `TST1-L1:3.3.3.4.4`, D `TST1-L1:3.3.3.5.5`, H and I
`TST1-L1:3.3.3.4.9`. So the flag is what keeps every other label as it was.

## Lists of genomes within t

M's own record (flagged) has a list at all 8 levels. At t250 to t5 the
earlier genomes within t are A (3) and B (0), in that order, with founders A
and B. At t2 and t0 the list is B (0) alone, founder B (A is 3 from M).

Later genomes list M where it is within t (from the distances above): C (33),
D (37), G (48), H and I (34) at t250, t100 and t50; F (63) at t250 and t100;
J (0) at every level. M's founder is A at t250 to t5. At t2 and t0 M has no
cluster, so the entry of M in J's list there has `"founder":null`. E lists
nothing of M (90% rule). Every entry of M in a list ends with `"mixed":true`
(after its distances); no other entry has the key.

## Merged view by hand

A **link** is a genome in a list. Rule (record 0017; spec issue 81 sections
3.2 and 3.4): a link with a flagged genome at either end joins nothing. A join
between two clusters that only such links hold is not made, and the joins
report lists it with `bridge` = `mixed-not-joined` and `NA` for the group.

Links with M, by level:

- M (cluster A) lists B (cluster B) at t250 to t5: these would join A and B,
  two lineages 400 SNPs apart. They are the only links between A and B, so
  the join is not made: 6 rows `mixed-not-joined`.
- M lists B at t2 and t0, but M's own founder is null there: M has no
  cluster at these levels, so there is no link and no row.
- M lists A, and C, D, F, G, H, I and J list M, only inside cluster A
  (F's cluster at t100 and t250 is A, and G's, H's and I's at t50 is A).
- J lists M at t2 and t0 with founder null: no cluster, no link.

So the merged view is that of m4 (`tests/expected/m4/merged_view.tsv`), byte
for byte. The joins report is m4's two joins plus:

| t | cluster a (number) | cluster b (number) | links | genomes a | genomes b | bridge | group |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 250, 100, 50, 25, 10, 5 | A (1) | B (2) | 1 (M-B) | 1 (M) | 1 (B) | `mixed-not-joined` | `NA` `NA` |

In the groups report, M counts as one more genome of A's group at t250 to t5
(t250 and t100: 9; t50: 9 in 2 clusters; t25, t10 and t5: 3, namely A, J and
M). At t2 and t0, M is in no cluster and is not counted.

**Control without the flag.** M's links to B join A and B at t250 to t5
(`bridge`, one genome on each side), and M's own t2 and t0 clusters with B.

## M as a private isolate (`cast name assign`)

`PRIV_MIX` is TEST_M's profile named as a private isolate against the m4 table
and records (no M there). It joins A at t250 to t5, as the public M does. At
t2 the candidates in A's t5 cluster of the m4 table are A and J: A fails (3)
and J passes (0). At t0 the only candidate in J's t2 cluster is J, and it
passes (0). So it joins a founder at every level and needs no provisional
part: its label is J's, `TST1-L1:1.1.1.8.9`, and `provisional_at` is null,
with or without the flag. Its record carries `"flags":["mixed"]` with its
report, `"flags":[]` without, and `"flags":["ont-only","mixed"]` with the
report and `--ont-only`.

Correction, made after the code disagreed: the first hand value here was
`TST1-L1:1.1.1.P-LABX-1-f8fe` (would found at t2). It took the candidates of
the public build, where J is named after M; against the m4 table J is already
a t2 founder. The code gave `TST1-L1:1.1.1.8.9`. The reasoning above was then
redone by hand and agrees with the code, but this value is not an independent
check made before the code.

Its lists name B (0) at every level, and B is in its own cluster. So, in the
merged view of the m4 records plus this private record:

- without the flag, its links to B join A and B at t250 to t5, and J's
  cluster and B at t2 and t0 (`bridge`, one genome on each side);
- with the flag, the view is m4's, and the joins report has m4's two joins
  plus 8 rows `mixed-not-joined`: A (1) and B (2) at t250 to t5, B (2) and
  J (8) at t2, B (2) and J (9) at t0.

**A flagged private isolate that would found** (Ant, 2026-12-14: it keeps its
provisional part). `PRIV_L` of m4 would found at t5 (m4/README.md:
`TST1-L1:3.3.P-LABX-1-78e7`). Flagged with M's report, it has the same label,
`provisional_at` 5, and the flag, and the counter goes from 1 to 2
(`flagged_private_isolate_keeps_its_provisional_part`).

## A node without M's record (the flag in each list entry)

`PRIV_BX` is B's profile named as a private isolate against the build with M
flagged. It is B's profile, so it joins B at every level (d 0) and its label
is B's, `TST1-L2:2.2.2.2.2`. Its lists hold B (0) and M (0) at every level.
The entry of M has founder A at t250 to t5 and null at t2 and t0, and says
`"mixed":true` at each level.

The merged view of the public records WITHOUT M's record, plus `PRIV_BX`'s
record, must not join A and B. The node does not have M's record, so it can
only know that M is flagged from the entry. With the entry flag the view
equals the view of those public records alone, and the joins report has a
row `mixed-not-joined` for A and B at each of t250 to t5. Control: with `,"mixed":true` taken out of the entries, the links
`PRIV_BX`-M (cluster B to cluster A) join A and B
(`merged_view_without_the_flagged_record_never_bridges`).

## What this case covers

- A flagged genome that would found (at t2) gets a label cut at t5, and no
  number (rule 8).
- Every other label and the founder table are byte-identical to the build
  without M (rule 8, metamorphic check).
- The merged view does not join lineages A and B through M (rule 8), and the
  joins report shows the join that was not made.
- A later genome lists M at a level where M has no cluster (`founder` null).
- Reports with 0 mixed positions (A to J) give no flag; a report whose own
  `flag` column says `mixed` but whose counts are under the limit gives a
  warning and no flag.
- A run where a named genome has no report is refused, and the error lists
  every such genome (`bad_mask_reports_are_refused`); so is a species with no
  mixture limit (`SAL`).
- A flagged genome that is first in the order (A) joins nothing: all 8
  founders are null, its label is `TST1`, and `--spoken` writes no spoken line
  for it (`flagged_genome_that_joins_nothing_has_no_spoken_form`).
- Rule 9 (a flagged genome that founds and bridges nothing changes no label):
  on the m4 set, I is flagged by a report that `cast mask --mixture-limit`
  writes for `tests/test-files/outbreak/asm.pileup`, and the labels, founder
  table and merged view equal the unflagged build byte for byte
  (`rule9_flagging_a_quiet_genome_changes_nothing`; I founds nowhere and its
  links stay inside its clusters, m4/README.md). With random sets, in
  `tests/prop_name.rs`.
- The `cast mask` report reaches the record (`cast_mask_report_reaches_the_record`).
- A report in the folder that matches no genome of the run is named in a
  warning on stderr (here `PRIV_MIX.mask.tsv` for `build`, `TEST_A.1` to
  `TEST_M.1` for `assign`) (`mask_report_counts_and_warnings`).
