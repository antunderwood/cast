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

**Record** (JSON lines, one object per genome, in order-key order). Keys in this
order, with no space between tokens:

```
spec_version, species, snapshot_id, label, accession, profile_hash,
first_public_date, read_platform, mask,
levels: [ {t, founder, founder_profile_hash, d, n, d_filtered, n_filtered,
           d_per_mb_shared}, ... 8 levels, coarse to fine ],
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
  `--ont-only` and `[]` without it. SPEC 7.2 requires the flag `ont-only` on the
  record of a private isolate with ONT reads only. Records made by `cast name
  build` do not carry `flags` (no ONT-only genome is eligible), so their bytes do
  not change.
- `mask` holds a fixed statement that the mask is the lab's to apply and is not
  checked by `cast`.
- `levels` holds only the levels at which the isolate joined a founder, coarse
  to fine (8 if `provisional_at` is `null`). The level of the provisional part
  has no founder, so it has no entry.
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
label against the founder columns. It refuses a private isolate whose name (the
profile file stem) is the accession of a founder in the table. Before it compares
anything, it checks that `<founders>/<accession>.castp` exists for every founder
in the table, and that the output folder exists. It refuses a founder profile
whose hash or spec version differs from the table when it reads it, and a private
profile of another spec version. It never writes a founder table (spec issue 57,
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

`cast name build` reads the previous founder table (optional) and the snapshot
lists, and checks the spec version and species of each, and that no snapshot ID
or accession is given twice. Before it compares any genome, it checks that a
profile file `<profiles>/<accession>.castp` exists for every genome and every
founder of the previous table, and that the output folders exist. It refuses a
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
  it, so a later snapshot that lists that accession again is not refused when the
  run starts from the table (a full replay refuses it). The check for a repeated
  accession is thus partial. The records hold every genome.
- The snapshot list has no index or predecessor field, so `cast name build` cannot
  see a skipped snapshot (spec issue 57, rule 9). The order of the snapshots is the
  order of the command line. Who publishes snapshots, and how a lab knows the full
  sequence, is milestone 5.
- Issue 64 (Ant, 2026-12-09) will add, for each level, the list of every founder
  within `t` to the record, so that a merged view through bridges can be built
  without renaming. That adds keys to the record layout above; it changes no
  label.
- `cast name build` keeps the profile of every founder in memory, and drops the
  profile of a genome that founds nowhere. Almost every genome founds at t0, so
  this is enough for the test case and the simulated set, but not for a species
  with tens of thousands of founders. A bounded cache is follow-up work.
