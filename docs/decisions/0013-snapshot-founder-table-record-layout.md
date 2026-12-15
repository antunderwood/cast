# 0013. Snapshot list, founder table and record layouts

- Status: proposed
- Date: 2026-12-09
- Deciders: Ant
- Kind: engineering

## Context

SPEC 7 sets the leader rule, the label and the record, but not their files. Spec
issue 57 (milestone 4) asks `cast name build` to read snapshot lists and write a
founder table and one record per genome, with the layouts in this record. Ant
decided on 2026-12-09:

- the snapshot list is an input: milestone 4 does not build snapshots from INSDC;
- labs name against a published founder table that anyone can recompute;
- the record is JSON with a fixed key order;
- the anchors are the 3 nearest founders compared while naming;
- the 90% rule of SPEC 7.3 uses `n` before the filter;
- no `cast:1-dev.N` bump for these first layouts (as for the sketch, record 0012).

## Options considered

1. TSV for the snapshot list and the founder table, JSON lines for the records:
   the two tables are flat and are read by people and by `awk`; a record has
   nested levels and anchors.
2. JSON for all three: one parser, but a founder table of 10,000 rows is hard to
   check by eye and to diff.
3. A binary founder table: smaller, but a second layout to keep byte-identical
   across implementations, for a file that is small (one row per founder).

## Decision

Option 1. All files are UTF-8 text with `\n` line ends, and every line ends with
`\n`. Accessions, snapshot IDs and read platforms are one word with no comma and
no `"`. Dates are `YYYY-MM-DD`. Profile hashes are the 64 lowercase hex digits of
record 0010.

**Snapshot list** (TSV). The header lines come in this order, then the column
line, then one row per genome:

```
#cast_snapshot	1
#spec_version	cast:1-dev.1
#species	TST
#snapshot_id	S1
#cutoff_date	2020-12-31
accession	first_public_date	profile_hash	read_platform
```

A first-public date after the cut-off date is refused. Row order has no meaning.

**Order key** (SPEC 7.3 step 1): the index of the snapshot in the sequence (the
snapshots of the previous founder table first, then those given on the command
line, in that order), then the first-public date, then the accession bytes.
Spec issue 57 put the profile hash before the accession. Ant removed it (card,
2026-12-09): the hash changes with the spec version, so it could reorder genomes
of one date in a later version and change founders for no biological reason. The
accession and the date do not change between versions. Two isolates of one clone
can have the same profile; the same profile hash twice is not an error (Ant, card,
2026-12-09). The other option was to refuse a repeated hash, but that refuses
clonal outbreak isolates.

**Founder table** (TSV). Header lines in this order, then the column line, then one
row per founder in order-key order:

```
#cast_founder_table	1
#spec_version	cast:1-dev.1
#species	TST
#ladder	250,100,50,25,10,5,2,0
#snapshots	S1,S2
accession	profile_hash	snapshot_id	first_public_date	founds_at	f250	f100	f50	f25	f10	f5	f2	f0	label
```

`founds_at` is the coarsest level at which the genome founds a cluster. `f250` to
`f0` are its founder accessions at each level. From `founds_at` on, the founder is
the genome itself. A genome that founds at no level has a record but no row.

A reader refuses a table:

- whose ladder differs from the spec version's;
- whose `#snapshots` value is empty or names a snapshot twice;
- with an accession that holds `/` or `\`, starts with a dot, or comes twice;
- whose rows are not in order-key order;
- where a founder above `founds_at` is not an earlier row that founds at that
  level or coarser, inside the same parent cluster;
- where a label is not the label that the founder columns give (checked by
  `cast name build`).

`cast name build` checks the spec version and species of the table against the
run.

**Founder table, layout 2** (issue 87; Ant chose it, card, 2026-12-14). In
layout 1 a founder's number at a level is its place among that level's founders
in row order. After a migration across spec versions (record 0014) founders keep
their v1 numbers and a new founder gets the next free number, so the numbers no
longer follow the row order. Such a table is written in layout 2: magic line
`#cast_founder_table<TAB>2`, and 8 columns `n250` to `n0` between `f0` and
`label`, with the founder's number from `founds_at` on and `.` above it. A
table whose numbers follow the row order is always written in layout 1, so the
bytes of every table of `cast name build` do not change. A reader of layout 2
also refuses a number column above `founds_at` that is not `.`, a number that
is not a whole number from 1, and a number given twice at one level. A later
build on a layout 2 table numbers a new founder one more than the largest
number at its level.

**Record** (JSON lines, one object per genome, in order-key order). Keys in this
order, with no space between tokens:

```
spec_version, species, snapshot_id, label, accession, profile_hash,
first_public_date, read_platform, mask,
levels: [ {t, founder, founder_profile_hash, d, n, d_filtered, n_filtered,
           d_per_mb_shared,
           within_t: [ {accession, profile_hash, founder, d, n,
                        d_filtered, n_filtered, d_per_mb_shared}, ... ]},
         ... 8 levels, coarse to fine ],
anchors_snapshot_id,
anchors: [ {accession, profile_hash, d, n, d_filtered, n_filtered,
            d_per_mb_shared}, ... at most 3 ]
```

`d` and `n` are before the filter (section 3); `d_filtered` and `n_filtered` are
after it (section 4). `d_per_mb_shared` is unfiltered `d` per Mb of shared sites
with 3 decimals, or `null` when `n` is 0. At a level where the genome founds, the
founder is the genome itself, with its comparison to itself. The anchors are the
founders compared while naming (each candidate up to and including the chosen one
at each level, or all candidates where the genome founds), by filtered `d`, then
by order key. `mask` holds a fixed statement: `cast` does not check the mask
(SPEC 7.2).

**Mixture flag** (record 0017; issue 85; Ant, 2026-12-14). These keys are
written only when a genome is flagged `mixed`, so a record of a genome that is
not flagged has the same bytes as before issue 85:

- `flags` follows `read_platform` in a record of `cast name build` only when
  the genome has a flag: `"flags":["mixed"]`. The words are in the order
  `ont-only`, `mixed`.
- A flagged public record has all 8 levels. At each level below the last level
  that it joined, the genome has no cluster: `founder`, `founder_profile_hash`,
  `d`, `n`, `d_filtered`, `n_filtered` and `d_per_mb_shared` are `null`. Its
  `within_t` list is kept at these levels, with the same rule as at any level.
  Its label stops at the last level that it joined (SPEC 7.4). It is in no row
  of the founder table.
- In a `within_t` list, the entry of a flagged genome ends with
  `"mixed":true`, after `d_per_mb_shared`. The entry of a genome that is not
  flagged has no `mixed` key. The `founder` of an entry is `null` at a level
  where the listed genome has no cluster.

`within_t` (issue 64; Ant, 2026-12-09) lists, at each level, every genome
that comes before this genome in the order key, founder or not, that passes the
rule of SPEC 7.3 step 3 at `t`: filtered `d <= t`, and `n` before the filter at
least 90% of the site count of the smaller profile. The genomes are in
order-key order. Each entry has the keys of an anchor, plus `founder`: the
founder of the listed genome at that level, which names its cluster. With it,
the merged view needs no other record to place the link. For `cast name
build`, the earlier genomes are every genome before this one: those of this
run, and those of the records of the earlier runs (`--previous-records`). For
`cast name assign`, they are every public genome of the published records
(`--records`). Ant first chose earlier founders only, then every earlier genome
(2026-12-09): with founders only, a pair within `t` whose earlier genome is not
a founder is not listed, so the merged view can still split it. The founder
joined is always in the list. A genome is not in its own list. The key comes
last in each level object, so a record without it has the bytes of the layout
before issue 64. It changes no label and no founder.

Cost: to fill `within_t`, each new genome is compared with every earlier
genome of the species, not only with the candidates of the leader rule. Each
pair is computed once per genome; the comparisons of the leader rule are
reused. So a build over `N` genomes makes `N(N-1)/2` comparisons between
genomes. Since issue 71, the distances of a block of genomes come first and
the names after them, and `--max-profiles-in-memory` sets the most profiles
in memory at once (SPEC 7.9). A record lists up to
all earlier genomes at each level, so the size of one record grows with `N`,
and the size of all records together grows with `N^2`. This record gives no
measured time or size. A sketch (section 6) can shortlist the candidates later.
Issue 55 measures the search cost.

**Merged view** (`cast name merged`, TSV). It reads a founder table and one or
more records files, of `cast name build` or `cast name assign`. At each level,
it joins the cluster of each record's founder with the cluster (`founder`) of
every genome in its `within_t`, by union-find. A cluster is named by its
founder. A group is named by its earliest founder in the order key, which is
the one with the smallest number at that level, so the output does not depend
on the order of the records or of the files. It merges only and renames
nothing. With every record given, no pair within `t` that passes the 90% rule
is in two groups: the later genome of the pair lists the earlier one. This is
single linkage over the label clusters, so groups can chain. The table is an
input because the label has no number at t250 and t100. A private record lists
public genomes only, so the merged view never links two private isolates to
each other. Header lines, then the column line, then one row per founder per
level, coarse to fine, then by number:

```
#cast_merged_view	1
#spec_version	cast:1-dev.1
#species	TST
#snapshots	S1,S2
t	founder	number	group	group_number
```

**Chaining report** (Ant, 2026-12-09). With `--groups`, one row per group per
level (same header lines, magic `#cast_merged_groups	1`), sorted by level, then
group number:

```
t	group	group_number	clusters	genomes	longest_chain
```

`clusters` is the number of label clusters in the group. `genomes` is the
number of genomes that the records name (as a record or in a list) in the
group. `longest_chain` is the largest number of joins on a shortest path
between two clusters of the group, in the graph whose nodes are the clusters
and whose edges are the joins (0 for a group of one cluster). It counts joins,
not SNPs: the SNP span of a group is not given. This is the cluster-level
measure. The genome-level measure (link hops between two genomes) needs a
search from every genome, which is too costly at t250 on a whole species, so it
is not given.

With `--joins`, one row per pair of clusters that a link joins (magic
`#cast_merged_joins	1`), sorted by level, then by the two numbers:

```
t	cluster_a	number_a	cluster_b	number_b	links	genomes_a	genomes_b	bridge	group	group_number
```

`links` is the number of distinct pairs of genomes, one in each cluster, that
a record lists. `genomes_a` and `genomes_b` are the numbers of distinct genomes
of cluster a and of cluster b in those links. `bridge` is `bridge` if one side
has exactly one genome, else `-` (Ant, 2026-12-09). One genome can hold two or
more links, so `links` alone does not show a bridge.

A link with a flagged genome at either end joins nothing (record 0017). The
merged view knows that a link is flagged if the entry in the list says
`"mixed":true`, or the record that holds the list is flagged, or the record of
the listed genome is flagged. Thus a node that does not hold the record of the
flagged genome still does not join through it. A flagged genome is still
counted in the group of its own cluster. Where a pair of clusters is held
only by flagged links, the join is not made, and the joins report gives a row
with `bridge` = `mixed-not-joined` and `group` and `group_number` = `NA`. Where
one link joins the pair, the row is the usual row, and its counts include
only the links that join. The magic stays `#cast_merged_joins	1`: the
format is not released, a file without flagged genomes has the same bytes as
before, and a reader sees the new value in the `bridge` column, so it can
tell. A flagged genome at a level where its founder is `null` makes no link
from its own list.

`cast name merged` prints the number of clusters and groups summed over the
levels, and `listed_without_record`: the number of genomes in a `within_t`
list that have no record of their own in the records given. If it is above 0,
the records are not complete, and a pair within `t` can be split.

It skips blank lines, as every reader of records does. It refuses, with the
file and the line of the record: a record of another spec version or species;
a public record without exactly the 8 levels of the ladder, in order; a
private record whose levels are not the levels before `provisional_at` (all 8
if it is `null`); a record without `within_t` or with an entry without
`founder`; a `null` founder of a level in a record that is not flagged
`mixed`, or a level with a founder after a level with a `null` founder; an
entry `mixed` key with a value other than `true`; two records with one accession; a genome named with two profile
hashes, in two records or against the table (founder or not); a cluster that
is not a founder of that level in the table; and a genome that the records put
in two clusters at one level.

**Record of a private isolate** (`cast name assign`, issue 60). The same keys
in the same order, with these differences:

- `accession` is the profile file stem (`PRIV_K` for `PRIV_K.castp`). Two
  profiles with one stem are refused.
- Two keys follow `accession`: `"private":true`, then `provisional_at`, the
  level `t` at which the isolate would found a cluster (where its label has the
  provisional part), or `null` if it joined a founder at every level. Records
  made by `cast name build` do not carry these two keys, so their bytes do not
  change.
- `first_public_date` is `null`. `read_platform` is the value of
  `--read-platform`, or `null` without it.
- `flags` follows `read_platform`: a list of words, `["ont-only"]` with
  `--ont-only`, `["mixed"]` for an isolate flagged by its mask report,
  `["ont-only","mixed"]` with both, and `[]` with neither. SPEC 7.2 requires the
  flag `ont-only` on the record of a private isolate with ONT reads only.
  Records made by `cast name build` carry `flags` only when the genome is
  flagged `mixed` (no ONT-only genome is eligible), so the bytes of the other
  records do not change.
- `mask` holds a fixed statement that the mask is the lab's to apply and is not
  checked by `cast`.
- `levels` holds only the levels at which the isolate joined a founder, coarse
  to fine (8 if `provisional_at` is `null`). The level of the provisional part
  has no founder, so it has no entry. Thus it has no `within_t` there either: a
  genome within `t` at the level where the isolate would found is not
  recorded, and the merged view cannot use the isolate as a bridge there.
  A flagged private isolate follows the same rule: it keeps its provisional
  part (Ant, 2026-12-14), so it has no levels after `provisional_at`, and no
  lists there.
- `snapshot_id` and `anchors_snapshot_id` are the last snapshot of the founder
  table named against.

The provisional part of a label is `P-<LABCODE>-<counter>-<hash>`, where
`<hash>` is the first 4 hex digits of the isolate's profile hash (Ant,
2026-12-09; SPEC 7.5): `TST1-L1:3.3.P-LABX-1-78e7`. Nobody issues lab codes, so
two labs can pick one code, and a lab can restore its counter from an old backup.
The tag keeps two different isolates from getting one label in both cases. Label
of a private isolate that would found at t50 or coarser: `TST1-P-LABX-2-6e4c`,
with no `L` number (SPEC 7.5). Ant chose this form (card, 2026-12-09). Other forms considered:
`TST1-L0:P-LABX-2` (reads as a real cluster 0) and `TST1-LP-LABX-2` (looks like
an `L` number).

`cast name assign` reads the founder table, refuses it if its species code is
unknown or its spec version or ladder differs from this build's, and checks every
label against the founder columns. It reads the published records of the runs
that made the table (`--records`, issue 64), which name every public genome.
It refuses a record of another spec version or species, a private record, a
record whose snapshot is not in the table, an accession given twice, a founder
of the table without a record, and a record that differs from its row in the
table. It refuses a private isolate whose name (the profile file stem) is the
accession of a founder in the table or of any public genome in the records.
Before it compares anything, it checks that `<founders>/<accession>.castp`
exists for every public genome of the records (founders and genomes that found
nowhere), and that the output folder exists. It refuses a profile whose hash or
spec version differs from the table or the records when it reads it, and a
private profile of another spec version. It never writes a founder table (spec issue 57,
rule 10).

With a counter, `cast name assign` creates `<counter>.lock` (create-new, so it
fails if the file exists) before it reads the counter, and removes it after the
records are written, or when the run fails. A run that finds the lock refuses
and changes nothing: another run holds the counter, or a crashed run left a
stale lock, which the lab removes by hand. The counter is increased with an
overflow check.

`cast name assign` does not check that a private isolate passes the structural
gates or that its profile was made after the per-base mask (SPEC 7.2). These are
the lab's to apply, and the record says so in `mask`.

`cast name build` reads the previous founder table (optional) with the records
of the earlier runs (`--previous-records`, required with `--previous`; issue
64), and the snapshot lists. It checks the spec version and species of each,
the records as `cast name assign` does, and that no snapshot ID or accession is
given twice. Before it compares any genome, it checks that a profile file
`<profiles>/<accession>.castp` exists for every genome of the snapshots and of
the previous records, and that the output folders exist. It refuses a
profile whose hash or spec version differs from the list when it reads it. It
writes nothing until all checks pass. It writes the records, then the founder
table, each to a temporary name that it then renames. A failed run thus never
leaves a new table without its records.

`cast name build` does not check eligibility (SPEC 7.2): the structural gates
and the mask. The snapshot list is the statement that its genomes are eligible.

## Consequences

- A lab can check a published founder table: rerun `cast name build` on the same
  snapshot lists and profiles and compare bytes.
- Building snapshot `k` from the table of `k - 1` gives the same table as one run
  over snapshots 1 to `k`, and the records of the two runs together are the
  records of the one run (`tests/feedback_m4.rs`).
- The output does not depend on the row order of the lists or on `--threads`
  (`tests/feedback_m4.rs`).
- The founder table lists founders only. A genome that founds nowhere is not in
  it. Since issue 64, a run that starts from a table also reads the records of
  the earlier runs, so a later snapshot that lists such an accession again is
  refused, as in a full replay. But `cast` cannot see a missing record of a
  genome that founds nowhere: the records given must be complete.
- Since issue 64, a lab that names private isolates needs the table, all the
  published records and the profiles of every public genome, not only of the
  founders (this changes spec issue 57, rule 4).
- The snapshot list has no index or predecessor field, so `cast name build` cannot
  see a skipped snapshot (spec issue 57, rule 9). The order of the snapshots is the
  order of the command line. Who publishes snapshots, and how a lab knows the full
  sequence, is milestone 5.
- Issue 64 (Ant, 2026-12-09) added `within_t` to each level of the record, the
  merged view and its chaining report. The founder table did not change, and
  the records changed only by the new key. Building costs more distances per
  genome (see "Cost").
- On the 160 *S.* Enteritidis assemblies of the stable-labels study, the
  groups of `cast name merged` equal those of the study code
  (`founder_bridges`) at every level. This is a consistency check of the code,
  not a study result. Its records list every earlier genome within `t`, so 0
  split pairs holds by construction. The script uses the stored pair table,
  not `cast name build`, because the profiles are not in the repo. It does not
  apply the 90% `n` rule, so its lists hold more genomes than a build would
  give, and there are more links. Thus the chaining numbers below overstate
  the chaining. Per level, the script prints (largest group: clusters and
  genomes; longest chain over all groups, in joins):

  | t | Largest group: clusters | Largest group: genomes | Longest chain |
  | --- | --- | --- | --- |
  | 250 | 2 | 99 | 1 |
  | 100 | 4 | 58 | 2 |
  | 50 | 6 | 51 | 3 |
  | 25 | 4 | 13 | 2 |
  | 10 | 5 | 39 | 2 |
  | 5 | 8 | 24 | 3 |
  | 2 | 2 | 4 | 1 |
  | 0 | 1 | 2 | 0 |

  "Largest" is the group with the most clusters, then the most genomes.
  Reproduce with
  `python3 analysis/stable_labels/merged_view_check.py target/release/cast OUT`
  after `cargo build --release`.
- Every later genome is compared with every earlier genome, so a build reads
  the profile of every genome. Before issue 71, `cast name build` kept every
  profile in memory. Since issue 71, `--max-profiles-in-memory` limits the
  profiles in memory at once, and a profile is read again for each later
  block of genomes (SPEC 7.9). There is no default limit, so a large run
  must give the option (Ant, 2026-12-09). The number of comparisons does not
  change. A
  sketch shortlist, which compares fewer pairs, is follow-up work (issue 55).
