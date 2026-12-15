# Migration test files: a hand-built pair of spec versions (issue 87)

These files are the input of the `migrate_*` tests in `tests/feedback_outbreak.rs`
(spec issue 81, rules 10, 11, 13 and 14; decision record 0014). The labels, the
founder table and the map below are worked out by hand from the distances that the
construction fixes. The code does not make them.

Make the genomes again with:

```
python3 tests/test-files/outbreak/migrate/make_migrate_genomes.py tests/test-files/outbreak/migrate
```

## What the test pretends

A new spec major version (v2) gives other distances than v1 for the same isolates
(for example, another k or another mask). The test cannot change the profile
method, so it makes the v2 profiles from other assemblies: each v2 assembly stands
for "what v2 sees in this isolate". The v1 profiles carry the spec version of this
build. The v2 profiles carry a test-only spec version, `cast:2-test.1`. Only
builds with the feature `test-versions` know it, and only the tests switch that
feature on. So a v2
label starts with `TST2`, and a v1 label with `TST1`.

## Construction

Every genome is the base sequence of the milestone 4 set (`tests/test-files/m4`)
with substitutions at slots (positions 100 + 40 i). One slot where two genomes
differ adds 1 to `d`, so `d` is the size of the symmetric difference of the two
slot sets. The slots of each genome are thousands of bases apart, so the
recombination filter removes none: filtered `d` = `d`. Every genome has 59,970
sites, and `n = 59,970 - 30 d` for every pair, so every pair of at most 199 SNPs
passes the 90% rule (10 n >= 9 x 59,970). `TEST_A` and `TEST_B` are the m4 files (`TEST_A`: no slot; `TEST_B`:
400 slots that no other genome here uses).

K7 is a list of 7 slots and M8 a list of 8 other slots (see the generator).

| Genome | v1 | v2 "up" | v2 "low" |
| --- | --- | --- | --- |
| A | none | none | none |
| K | K7[:4] (4 slots) | K7[:7] (7) | K7[:2] (2) |
| M | M8[:5] (5) | M8[:8] (8) | K7[:2] + M8[3:4] (3) |
| N | M8[:4] (4) | M8[:4] (4, same as v1) | K7[:2] + M8[3:4] (3, same as M) |
| B | 400 slots | 400 slots | 400 slots |

Files: `v1/`, `up/` and `low/` hold the assemblies of K, M and N for each version
(N of "up" is `v1/TEST_N.fa.gz`). A and B are `tests/test-files/m4/TEST_A.fa.gz`
and `TEST_B.fa.gz` in every version.

Distances:

| Pair | v1 | up | low |
| --- | --- | --- | --- |
| A-K | 4 | 7 | 2 |
| A-M | 5 | 8 | 3 |
| A-N | 4 | 4 | 3 |
| K-M | 9 | 15 | 1 |
| K-N | 8 | 11 | 1 |
| M-N | 1 | 4 | 0 |
| B-any | 400 + slots of the other | same rule | same rule |

Every pair in "low" is at most its v1 distance: "low" is a change that only lowers d.

Snapshot `S1.tsv` (accession, first-public date): A 2020-01-01, K 2020-02-01,
M 2020-03-01, N 2020-04-01, B 2020-05-01. The order key is this order. Its
profile hashes are those of the v1 profiles; the test checks them.

## v1 build (`cast name build`, strict t)

- A founds at t250: number 1 at every level.
- K joins A from t250 to t5 (d 4). At t2, A is 4 away: K founds at t2 and t0
  (number 2 at both).
- M joins A from t250 to t5 (d 5). At t2, A (5) and K (9) fail: M founds at t2
  and t0 (number 3).
- N joins A from t250 to t5 (d 4). At t2 it tries A (4), K (8), then M (1): it
  joins M. At t0, M is 1 away: N founds at t0 (number 4).
- B is 400 from A: it founds at t250 (number 2 at t250 to t5, 4 at t2, 5 at t0).

| Genome | v1 label |
| --- | --- |
| A | `TST1-L1:1.1.1.1.1` |
| K | `TST1-L1:1.1.1.2.2` |
| M | `TST1-L1:1.1.1.3.3` |
| N | `TST1-L1:1.1.1.3.4` |
| B | `TST1-L2:2.2.2.4.5` |

## Migration rule (record 0014, as built)

Genomes are taken in the v1 order. At each level, coarse to fine:

1. A genome that founded at this level under v1 founds here again, with its v1
   number (a founder is never demoted).
2. Otherwise it keeps its v1 founder F if F is a founder of this level inside the
   genome's v2 parent cluster, and the v2 filtered `d` to F is at most `t + h_t`
   (filtered `d` only, as record 0014 step 2).
3. Otherwise it looks again with strict `t` (and the 90% rule on `n`) among the
   founders of this level in its parent cluster, in order. If none passes, it founds a cluster here and at
   every finer level. At a level where it had a v1 number, it keeps it; at a new
   level it gets the next free number: one more than the largest number at that
   level so far.

## Case 1: v2 "up", band h_t = 2 at every level (`band_h2.tsv`), rule 10

- A: founder at every level, numbers 1.
- K: v2 d to A is 7 = t5 + h. It keeps A at t5 (rule 10, kept). At t2 it is a v1
  founder: number 2 at t2 and t0.
- M: v2 d to A is 8 = t5 + h + 1. It keeps A at t250 to t10 (8 <= 12), but not at
  t5 (rule 10, moved). Strict t5 among the t5 founders in A's t10 cluster: A only,
  8 > 5. So M founds at t5. The largest t5 number so far is 2 (B, a v1 founder), so
  M gets 3. At t2 and t0 it keeps its v1 number 3.
- N: keeps A down to t5 (4 <= 7). At t2 its v1 founder M is now in M's own t5
  cluster, not in A's, so N looks again among the t2 founders in A's t5 cluster:
  A (4) and K (11) fail. N founds at t2 with the next free number, 5 (v1 has 1 to
  4). At t0 it keeps its v1 number 4.
- B: founder at t250, all v1 numbers kept.

| Genome | v2 label | Changed |
| --- | --- | --- |
| A | `TST2-L1:1.1.1.1.1` | no |
| K | `TST2-L1:1.1.1.2.2` | no |
| M | `TST2-L1:1.1.3.3.3` | yes (t5) |
| N | `TST2-L1:1.1.1.5.4` | yes (t2) |
| B | `TST2-L2:2.2.2.4.5` | no |

v2 founder table (founds_at; founders at t250 ... t0; numbers at the levels where
it founds):

| Row | founds_at | f250 ... f0 | numbers |
| --- | --- | --- | --- |
| A | 250 | A A A A A A A A | 1 at every level |
| K | 2 | A A A A A A K K | t2 2, t0 2 |
| M | 5 | A A A A A M M M | t5 3, t2 3, t0 3 |
| N | 2 | A A A A A A N N | t2 5, t0 4 |
| B | 250 | B B B B B B B B | t250 to t5 2, t2 4, t0 5 |

The numbers are not in row order (at t5: A 1, M 3, B 2), so the table has the
number columns (layout 2, record 0013 amendment of issue 87).

The same labels follow with `band_t5_h2.tsv` (h_t = 2 at t5, 0 at every other
level): at t250 to t10 every kept d (at most 8) is within t, and the only level
where the band decides is t5.

Map (genomes whose numbers changed; the spec major in the label always changes
and is not counted). Its header also holds the band (`#band_h` 2,2,2,2,2,2,2,2):

| accession | old_label | new_label |
| --- | --- | --- |
| TEST_M.1 | `TST1-L1:1.1.1.3.3` | `TST2-L1:1.1.3.3.3` |
| TEST_N.1 | `TST1-L1:1.1.1.3.4` | `TST2-L1:1.1.1.5.4` |

## Case 2: v2 "up", band h_t = 1 at every level (`band_h1.tsv`), next free number

- K: 7 > 5 + 1, so K looks again at t5 among A's t10 cluster: A fails (7). K founds
  at t5 with number 3. It keeps 2 at t2 and t0.
- M: 8 > 6. Strict t5 among the t5 founders in A's t10 cluster: A (8) and K (15)
  fail. M founds at t5 with number 4. It keeps 3 at t2 and t0.
- N: keeps A at t5 (4 <= 6). At t2 the only t2 founder in A's t5 cluster is A (K
  and M now have their own t5 clusters): 4 > 2, so N founds at t2 with 5 and keeps
  4 at t0.

| Genome | v2 label |
| --- | --- |
| A | `TST2-L1:1.1.1.1.1` |
| K | `TST2-L1:1.1.3.2.2` |
| M | `TST2-L1:1.1.4.3.3` |
| N | `TST2-L1:1.1.1.5.4` |
| B | `TST2-L2:2.2.2.4.5` |

## Case 3: v2 "low", band h_t = 0 at every level (`band_h0.tsv`), rule 11

Every v2 d is at most its v1 d, so every kept founder stays within t:

- K keeps A to t5 (2), founds at t2 (v1 founder). M keeps A to t5 (3), founds at t2.
- N keeps A to t5 (3). At t2 its v1 founder M is a t2 founder in A's t5 cluster,
  and d(M, N) = 0: N keeps M. At t0 N founds (v1 founder).

Every v2 label has the v1 numbers (`TST2-L1:1.1.1.1.1`, `TST2-L1:1.1.1.2.2`,
`TST2-L1:1.1.1.3.3`, `TST2-L1:1.1.1.3.4`, `TST2-L2:2.2.2.4.5`). The map has no
row, and the founder table has the numbers in row order (layout 1): it is the v1
table with the v2 spec version and labels.

For contrast (not tested): a fresh build under "low" with strict t would put M and
N into K's t2 cluster (d(K, M) = d(K, N) = 1), so recompute would rename both.

## Case 4: the keep step reads the filtered d (`SJ.tsv`, `band_h2.tsv`)

Two genomes: A (2020-01-01) and J (2020-02-01). J under v1
(`v1/TEST_J.fa.gz`) is A plus the 2 slots 0 and 600: d = 2 to A. J under v2 is
the m4 `TEST_J`: slots 0, 600 and 900 plus the dense block of 20 substitutions
(m4 README), so d = 23 and filtered d = 3.

- v1: J joins A from t250 to t2 (2) and founds at t0 (number 2):
  `TST1-L1:1.1.1.1.2`.
- v2 with h_t = 2: filtered d to A is 3 <= 2 + 2, so J keeps A down to t2, and
  founds at t0 (v1 founder): `TST2-L1:1.1.1.1.2`. The map has no row.

A keep step that read the unfiltered d (23 > 4) would look again at t2 with
strict t; A fails (filtered d 3 > 2), so J would found at t2 with number 2:
`TST2-L1:1.1.1.2.2`.

## Calibration and churn (issue 88, rule 12)

Hand work for `calibrate_measures_the_band_by_hand` and `gate_counts_churn_exactly`.
The band of a level is the 99th percentile (nearest rank) of the absolute change in
filtered `d` between v1 and v2, at least 1 SNP, over the pairs of a genome and its
v1 founder at that level whose v1 `d` is above `t/2` (every pair at t0), a genome
never paired with itself.

### Band measured for v2 "up"

The v1 pairs (genome, founder, d), from the v1 build above:

| Level | Pairs and v1 d | Counts? |
| --- | --- | --- |
| t250 to t25 | K-A 4, M-A 5, N-A 4 | no: not above 125, 50, 25, 12.5 |
| t10 | K-A 4, M-A 5, N-A 4 | no: not above 5 (M-A is 5, the edge) |
| t5 | K-A 4, M-A 5, N-A 4 | yes: all above 2.5 |
| t2 | N-M 1 | no: not above 1 (the edge) |
| t0 | none | K, M and N found there |

B and A found at t250, so they have no pair. At t5 the v2 d to A are 7, 8 and 4
(table above), so the changes are 3, 3 and 0; sorted 0, 3, 3; rank
ceil(0.99 x 3) = 3, so h_5 = 3. Every other level has no pair and takes the floor
of 1. The band file:

| t | h_t | pairs | percentile |
| --- | --- | --- | --- |
| 250, 100, 50, 25, 10 | 1 | 0 | NA |
| 5 | 3 | 3 | 99 |
| 2, 0 | 1 | 0 | NA |

### Migration with this band

K (7 <= 5 + 3) and M (8 <= 8) keep A at t5. N keeps A at t5 (4). At t2 its v1
founder M is now inside A's t5 cluster, but d(M, N) = 4 under v2 is above 2 + 1:
N looks again among the t2 founders of A's t5 cluster: A (4), K (11) and M (4) all
fail strict t2. N founds at t2 with the next free number, 5, and keeps 4 at t0.
Labels: A `1.1.1.1.1`, K `1.1.1.2.2`, M `1.1.1.3.3`, N `1.1.1.5.4`, B
`2.2.2.4.5` (after `TST2-L1:` or `TST2-L2:` as in case 1).

### Churn counts

A number is kept or moved at each level; all 5 genomes have a founder at every
level, so 5 are eligible everywhere. "t250 to t5" counts a genome once when its
number moved at any of t250, t100, t50, t25, t10 or t5.

| Run | Moved per level | Moved t250 to t5 | Gate |
| --- | --- | --- | --- |
| case 1, h_t = 2 | t5: M; t2: N | 1 of 5 (0.2) | fail, exit 3 |
| case 2, h_t = 1 | t5: K, M; t2: N | 2 of 5 (0.4) | fail, exit 3 |
| case 3, "low", h_t = 0 | none | 0 of 5 | pass |
| measured band (above) | t2: N | 0 of 5 | pass |

N moves at t2 only, below t5, so it does not count for the gate. The gate edge
(1 of 100 passes, 2 of 100 fails, 1 of 99 fails) is checked on whole numbers by the
unit test `gate_edge_is_exact`, because this set has 5 genomes.
