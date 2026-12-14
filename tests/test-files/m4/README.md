# Milestone 4 test files: hand-built naming case (issues 58 and 60)

These 10 genomes and 2 snapshot lists are the input of `tests/feedback_m4.rs`.
The 7 private isolates `PRIV_K` to `PRIV_R` are the input of
`tests/assign_m4.rs` (issue 60, section "Private isolates" below). The
founder table and the labels below are worked out by hand from the distances that
the construction fixes. The code does not make them.

Make the genomes again with:

```
python3 tests/test-files/m4/make_name_genomes.py tests/test-files/m4
```

## Construction

All 10 genomes are the same random 60,000 base sequence (seed 20261209). A genome
differs from that base sequence only at chosen **slots**. A slot is one of the
positions 100 + 40i, for i = 0 to 1,197. Slots are 40 bases apart, so a 31-base
window never holds two of them. Each slot where two genomes differ therefore adds 1
to `d`. `d` between two genomes is the size of the symmetric difference of their slot
sets.

| Genome | Slot set | Number of slots |
| --- | --- | --- |
| A | none | 0 |
| B | every 3rd slot (disjoint from all other sets) | 400 |
| C | 30 slots | 30 |
| D | C plus 4 more slots, far apart | 34 |
| E | none, but bases 50,000 to 58,999 are a second random sequence | 0 |
| F | 60 slots, disjoint from B, C and D | 60 |
| G | the first 45 slots of F | 45 |
| H | C plus 1 more slot (not one of D's 4) | 31 |
| I | the same sequence as H (a second isolate of one clone) | 31 |
| J | 3 slots (0, 600 and 900; B also has them) plus a dense block of 20 substitutions, 20 bases apart, at 48,200 to 48,580 | 3 |

Every genome has 59,970 sites (60,000 - 30): every window of the random sequence
is single-copy. For E this is not fixed by hand; the feedback test checks it. A substitution does not
remove a site of the genome itself. It changes the identifier of the 30 sites that
have the slot in a flank, so those 30 sites are not shared with a genome that does
not carry it. For every pair without E or J, `n = 59,970 - 30 x d`. `n(A, E)` is
50,941 (from `cast dist`), so E shares about 85% of its sites with A.

Distances from the slot sets:

| Pair | d | Why |
| --- | --- | --- |
| A-B | 400 | B has 400 slots |
| A-C | 30 | C has 30 slots |
| A-D | 34 | C plus 4 |
| A-F | 60 | F has 60 slots |
| A-G | 45 | G has 45 slots |
| A-H | 31 | C plus 1 |
| C-D | 4 | D = C plus 4 |
| C-H | 1 | H = C plus 1 |
| D-H | 5 | 4 slots of D plus 1 slot of H |
| F-G | 15 | G is 45 of F's 60 |
| C-G | 75 | disjoint, 30 + 45 |
| D-G | 79 | disjoint, 34 + 45 |
| C-F | 90 | disjoint, 30 + 60 |
| A-E | 0 | same bases where both have sites; `n` = 50,941 |
| B-E | 400 | B's slots all lie below position 48,000; `n` = 38,941 |
| H-I | 0 | same sequence; same profile hash |
| A-J | 23 | 3 slots plus 20 block substitutions; `n` = 59,489 (block windows overlap, so fewer than 30 sites are lost for each) |

The substitutions of each genome except J are spread out, so the recombination
filter (F1) removes none of them: filtered `d` equals `d` for every pair above. The
feedback test checks this with `cast dist`.

J is the one case where the filter matters. Its 20 block substitutions lie inside
400 bases (50 per kb, against 3 in the other 59.6 kb), so F1 removes them. The 3
slots are at least 12 kb from the block (positions 100, 24,100 and 36,100), so F1
keeps them. Filtered `d(A, J)`
is therefore 3, while `d(A, J)` is 23. `cast dist` gives filtered `n` = 57,481 (F1
removes 2,008 shared sites); this value is from the code, not by hand.

## Snapshots

| Snapshot | Cut-off | Genomes (first-public date) |
| --- | --- | --- |
| S1 | 2020-12-31 | A (2020-01-01), B (2020-02-01), C (2020-03-01), D (2020-03-01), E (2020-04-01) |
| S2 | 2021-01-31 | F (2019-06-01), G (2019-07-01), H (2019-08-01), I (2019-08-01), J (2019-09-01) |

## Order (SPEC 7.3 step 1)

The order key is (snapshot, first-public date, accession bytes). The profile hash
is not in the key, because it changes with the spec version (Ant, 2026-12-09).

1. All of S1 comes before all of S2. F, G and H have earlier dates than every S1
   genome, but they come last. A late genome never changes a given label.
2. C and D have the same date. The accession breaks the tie: `TEST_C.1` comes
   before `TEST_D.1`.
3. H and I have the same date and the same profile. Two isolates of one clone
   often have the same profile, so this is not an error. `TEST_H.1` comes before
   `TEST_I.1`.

The order is A, B, C, D, E, F, G, H, I, J.

## Leader rule by hand

A genome passes a founder at level `t` if filtered `d <= t` and unfiltered `n` is at
least 90% of the smaller profile (59,970 x 0.9 = 53,973). In this small case the
90% rule fails for any pair without E above d = 199, because each slot removes 30
shared sites from a 60 kb genome. In a 5 Mb genome, 250 SNPs remove about 7,500 of
5,000,000 sites (0.15%), so the rule there tests gene content, not SNPs. Every
founder chosen below has `n` of 57,000 or more. The candidates at a level are
the founders of that level whose founder at the next coarser level is the genome's own
founder there. Candidates are taken in order. The first one that passes is chosen.

| Genome | 250 | 100 | 50 | 25 | 10 | 5 | 2 | 0 | Founds at |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A | A | A | A | A | A | A | A | A | 250 (first genome) |
| B | B | B | B | B | B | B | B | B | 250: d(A) = 400 |
| C | A (30) | A | A | C | C | C | C | C | 25: d(A) = 30 > 25 |
| D | A (34) | A | A | C (4) | C | C | D | D | 2: A fails at 25 (34), C passes (4); at 2, d(C) = 4 > 2 |
| E | E | E | E | E | E | E | E | E | 250: A has d = 0 but n = 50,941 < 53,973; B has d = 400 |
| F | A (60) | A | F | F | F | F | F | F | 50: d(A) = 60 > 50 |
| G | A (45) | A | A (45) | G | G | G | G | G | 25: see below |
| H | A (31) | A | A | C (1) | C | C | C (1) | H | 0: d(C) = 1 > 0 |
| I | A (31) | A | A | C (1) | C | C | C (1) | H (0) | nowhere: at 0, C fails (1 > 0) and H passes (0) |
| J | A (3) | A | A | A | A | A (3) | J | J | 2: at 2, A fails (filtered d 3 > 2) |

G is the case of a founder outside the parent cluster. At t50, the candidates are A
and F (both have t100 founder A). A comes first and passes (45 <= 50), so G joins A.
At t25, the candidates are the t25 founders inside A's t50 cluster: A and C. F is not
a candidate, because F founds its own t50 cluster. A fails (45 > 25) and C fails
(75 > 25), so G founds at t25. G must not join F, though d(F, G) = 15 <= 25.

H at t25: the candidates are A, C and G. A fails (31 > 25) and C passes (1). At t2,
the candidates inside C's t5 cluster are C, then D. C comes first and passes
(1 <= 2), so D is not compared.

J at t2: the candidates are the t2 founders inside A's t5 cluster: only A. With
unfiltered `d` (23), J would found at t10 and get `TST1-L1:1.7.7.8.9`. The test
thus fails if the code uses `d` before the filter.

I founds nowhere, so it has a record but no row in the founder table. The founder
table holds founders only (record 0013).

## Labels by hand (SPEC 7.5)

Each level numbers its founders across the whole species, in order (SnapperDB
style; Ant, 2026-12-09). A genome founds at its `founds_at` level and at every
finer level, so it takes the next number at each of them. The founders in order
are A, B, C, D, E, F, G, H, J (I founds nowhere).

| Level | Founders in order and their numbers |
| --- | --- |
| t50 | A 1, B 2, E 3, F 4 |
| t25, t10, t5 | A 1, B 2, C 3, E 4, F 5, G 6 |
| t2 | A 1, B 2, C 3, D 4, E 5, F 6, G 7, J 8 |
| t0 | A 1, B 2, C 3, D 4, E 5, F 6, G 7, H 8, J 9 |

The label gives the number of the genome's founder at t50 (`L`), then at t25, t10,
t5, t2 and t0.

| Genome | Founders t50 to t0 | Label |
| --- | --- | --- |
| A | A A A A A A | `TST1-L1:1.1.1.1.1` |
| B | B B B B B B | `TST1-L2:2.2.2.2.2` |
| C | A C C C C C | `TST1-L1:3.3.3.3.3` |
| D | A C C C D D | `TST1-L1:3.3.3.4.4` |
| E | E E E E E E | `TST1-L3:4.4.4.5.5` |
| F | F F F F F F | `TST1-L4:5.5.5.6.6` |
| G | A G G G G G | `TST1-L1:6.6.6.7.7` |
| H | A C C C C H | `TST1-L1:3.3.3.3.8` |
| I | A C C C C H | `TST1-L1:3.3.3.3.8` (the same as H) |
| J | A A A A J J | `TST1-L1:1.1.1.8.9` |

A number at a fine level names one cluster in the whole species. For example, t2
cluster 4 is D's cluster wherever it is written, so a change above it can never
change it.

## Anchors by hand (SPEC 7.4)

The anchors are the 3 nearest founders compared while naming the genome, by filtered
`d`, then by order. "Compared" means the candidates up to and including the chosen
one at each level, or all candidates at a level where the genome founds.

| Genome | Founders compared | Anchors (d) |
| --- | --- | --- |
| A | none | none |
| B | A | A (400) |
| C | A | A (30) |
| D | A, C | C (4), A (34) |
| E | A, B | A (0), B (400) |
| F | A | A (60) |
| G | A, C | A (45), C (75) |
| H | A, C | C (1), A (31) |
| I | A, C, H | H (0), C (1), A (31) |
| J | A | A (3) |

B is not compared for C, D, F, G, H, I or J: A comes first at t250 and passes. F is
not compared for G, H, I or J: A comes first at t50 and passes. D is not compared
for H or I: C comes first at t2 and passes.

## What this case covers (issue 58)

- A genome that founds at t25 and at every finer level: C and G.
- A date tie broken by accession: C and D.
- A candidate within `t` that fails the 90% rule: E against A.
- A genome that must not join a founder outside its parent cluster: G against F.
- A snapshot that comes later than a genome with an earlier date: S2.
- Two genomes with the same profile and the same date (H and I): the accession
  breaks the tie, and the second genome founds nowhere.
- A genome whose filtered `d` and `d` give different labels (J).

`tests/feedback_m4.rs` also gives the rows of each snapshot list in reverse order
(I before H, D before C) and checks that the output does not change.

## Genomes within t and the merged view (issue 64)

Worked out by hand from the distances above before the code was written.

**Genomes within t.** At each level, the record lists every genome that comes
before it in the order (step 1), founder or not, that passes the rule of step
3: filtered `d <= t` and `n` at least 53,973 (Ant, 2026-12-09). The list is in
order-key order. The genome itself is not in its own list. Each entry also
names the founder of the listed genome at that level (its cluster). The label
does not change.

B is 397 or more from every other genome, and every pair with E fails the 90%
rule, so B and E are in no list. The other distances, from the slot sets (J's 3
slots are B's, so they are disjoint from C, D, F, G and H; F1 removes J's block
in every pair, so filtered `d` is the slot count, with one exception below):

| | A | C | D | F | G | H | I |
| --- | --- | --- | --- | --- | --- | --- | --- |
| C | 30 | | | | | | |
| D | 34 | 4 | | | | | |
| F | 60 | 90 | 94 | | | | |
| G | 45 | 75 | 79 | 15 | | | |
| H | 31 | 1 | 5 | 91 | 76 | | |
| I | 31 | 1 | 5 | 91 | 76 | 0 | |
| J | 3 | 33 | 37 | 62 | 48 | 34 | 34 |

F-J is 62, not 63. The first hand value was 63; the code gave 62. The cause:
F has a slot at position 47,220, 980 bases before J's block (48,200 to
48,580), and F1 removes it with the block. (`cast dist` gives `d` 83 = 60 + 3
+ 20, filtered `d` 62.) No list changes: 62 and 63 are both above 50.

Lists, as genome (filtered d). t100 equals t250 for every genome (no pair is
between 101 and 250), so t100 is not shown:

| Genome | t250 and t100 | t50 | t25 | t10 | t5 | t2 | t0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| A, B, E | | | | | | | |
| C | A (30) | A (30) | | | | | |
| D | A (34), C (4) | A (34), C (4) | C (4) | C (4) | C (4) | | |
| F | A (60), C (90), D (94) | | | | | | |
| G | A (45), C (75), D (79), F (15) | A (45), F (15) | F (15) | | | | |
| H | A (31), C (1), D (5), F (91), G (76) | A (31), C (1), D (5) | C (1), D (5) | C (1), D (5) | C (1), D (5) | C (1) | |
| I | A (31), C (1), D (5), F (91), G (76), H (0) | A (31), C (1), D (5), H (0) | C (1), D (5), H (0) | C (1), D (5), H (0) | C (1), D (5), H (0) | C (1), H (0) | H (0) |
| J | A (3), C (33), D (37), F (62), G (48), H (34), I (34) | A (3), C (33), D (37), G (48), H (34), I (34) | A (3) | A (3) | A (3) | | |

The founder of each listed genome at each level is in "Leader rule by hand".
For example, in I's list at t2, H is not a founder: its cluster there is C.

**Merged view.** At each level, join the cluster of each genome with the
cluster of every genome in its list, by union-find. A cluster is named by its
founder. A group is named by its earliest founder in the order, which is the
one with the smallest number at that level. The view merges only and never
renames. Numbers: as in "Labels by hand", with t250 and t100 numbered as t50
is (A 1, B 2, E 3; F founds at t50 only).

A **link** joins two clusters when a genome lists a genome of another cluster.
The links at each level, from the lists and the founders:

- t250, t100: every genome except B and E is in cluster A. No link.
- t50: G (cluster A) lists F (cluster F). F lists nothing at t50. H, I and J
  list no genome of cluster F (F is 91, 91 and 63 away). One link: A and F.
- t25: G (cluster G) lists F (cluster F). D, H and I are in cluster C and list
  only genomes of cluster C (C, D and H). J (cluster A) lists A. One link: F
  and G.
- t10 to t0: every listed genome is in the cluster of the genome that lists
  it. For example D, H and I are all in cluster C down to t5, H's t2 cluster
  is C, and I's t0 cluster is H. No link.

| Level | Cluster (number) | Group (number) |
| --- | --- | --- |
| t250, t100 | A (1), B (2), E (3) | itself |
| t50 | A (1), F (4) | A (1) |
| t50 | B (2), E (3) | itself |
| t25 | F (5), G (6) | F (5) |
| t25 | A (1), B (2), C (3), E (4) | itself |
| t10, t5 | A (1), B (2), C (3), E (4), F (5), G (6) | itself |
| t2 | A (1), B (2), C (3), D (4), E (5), F (6), G (7), J (8) | itself |
| t0 | A (1), B (2), C (3), D (4), E (5), F (6), G (7), H (8), J (9) | itself |

This is the same view as with founders only: in this set, no pair within `t`
across two clusters has a non-founder on the earlier side.

**Chaining report.** For each group: the label clusters it joins, the genomes
in it (every genome named by a record or a list), and the longest chain. The
longest chain is the largest number of joins on a shortest path between two
clusters of the group, in the graph whose nodes are the clusters and whose
edges are the joins. A group of one cluster has 0. It counts joins, not SNPs.
For each join: the number of links that hold it (distinct pairs of genomes),
the number of distinct genomes on each side of those links, and `bridge` if
one side has exactly one genome. One genome can hold two links, so the count
of links alone does not show a bridge.

Genomes per cluster, from "Leader rule by hand":

| Level | Groups: clusters, genomes, longest chain |
| --- | --- |
| t250, t100 | A: 1, 8 (A, C, D, F, G, H, I, J), 0; B: 1, 1, 0; E: 1, 1, 0 |
| t50 | A: 2 (A, F), 8 (7 in A, F in F), 1; B: 1, 1, 0; E: 1, 1, 0 |
| t25 | A: 1, 2 (A, J), 0; B: 1, 1, 0; C: 1, 4 (C, D, H, I), 0; E: 1, 1, 0; F: 2 (F, G), 2, 1 |
| t10, t5 | A: 1, 2, 0; B: 1, 1, 0; C: 1, 4, 0; E: 1, 1, 0; F: 1, 1, 0; G: 1, 1, 0 |
| t2 | A 1; B 1; C 3 (C, H, I); D 1; E 1; F 1; G 1; J 1; each 1 cluster, chain 0 |
| t0 | A 1; B 1; C 1; D 1; E 1; F 1; G 1; H 2 (H, I); J 1; each 1 cluster, chain 0 |

| Level | Join | Links | Genomes of the first cluster | Genomes of the second cluster | Bridge |
| --- | --- | --- | --- | --- | --- |
| t50 | A (1) and F (4) | 1 (G-F) | 1 (G, in A's t50 cluster) | 1 (F) | yes |
| t25 | F (5) and G (6) | 1 (G-F) | 1 (F) | 1 (G) | yes |

No join in this set has two genomes on each side, so no join here is "not a
bridge". `src/name_merged.rs` (test `bridge_counts_genomes_per_side`) and
`tests/prop_name.rs` test that case.

**Private isolates.** `cast name assign` lists, at each level the isolate
joined, every public genome in the published records that passes. Its record
has no level where it would found, so it has no list there. R fails the 90%
rule against every genome, so it has no level and no list. Distances from the
slot sets (Q and J share the block, so Q-J is 30 also before the filter):

| | A | C | D | F | G | H | I | J |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K | 34 | 4 | 0 | 94 | 79 | 5 | 5 | 37 |
| L | 38 | 8 | 12 | 98 | 83 | 9 | 9 | 41 |
| M | 55 | 85 | 89 | 115 | 100 | 86 | 86 | 58 |
| N | 40 | 70 | 74 | 100 | 85 | 71 | 71 | 43 |
| O | 31 | 1 | 5 | 91 | 76 | 2 | 2 | 34 |
| Q | 33 | 3 | 7 | 92 | 78 | 4 | 4 | 30 |

Q-F is 92 for the same cause as F-J: Q has J's block, so F1 removes F's slot
at 47,220 too. (The first hand value was 93.)

| Isolate | t250 and t100 | t50 | t25 | t10 | t5 | t2 | t0 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| K | A, C, D, F, G, H, I, J | A, C, D, H, I, J | C, D, H, I | C, D, H, I | C, D, H, I | D | D |
| L | A, C, D, F, G, H, I, J | A, C, D, H, I, J | C, D, H, I | C, H, I | | | |
| M | t250: A, C, D, F, G, H, I, J; t100: A, C, D, G, H, I, J | | | | | | |
| N | A, C, D, F, G, H, I, J | A, J | | | | | |
| O | A, C, D, F, G, H, I, J | A, C, D, H, I, J | C, D, H, I | C, D, H, I | C, D, H, I | C, H, I | |
| Q | A, C, D, F, G, H, I, J | A, C, D, H, I, J | C, D, H, I | C, D, H, I | C, H, I | | |

Empty cells after the last list are levels the isolate did not join. M joins
t250 and t100 only; F (115) is within 250 but not within 100. Each listed
genome is in the cluster that the isolate joined at that level (for example,
at t2 H and I are in C's cluster, which O joined), so adding the private
records to the merged view joins no clusters.

## Private isolates (issue 60)

`PRIV_K`, `PRIV_L`, `PRIV_M`, `PRIV_N`, `PRIV_O`, `PRIV_Q` and `PRIV_R` are
private isolates: they are in no snapshot list, so `cast name assign` names them
against the founder table of S1 and S2 (the table above). Their accession in the
record is the profile file stem (`PRIV_K` for `PRIV_K.castp`). They are made by
the same script. They take no draws from the generator of the public genomes, so
the 10 public genomes keep their bytes (checked with `sha256sum` before and after
each change of the script). R takes its own region from a second generator (seed
20261210).

| Isolate | Construction | Number of slots |
| --- | --- | --- |
| K | the same sequence as D (C plus D's 4 slots) | 34 |
| L | C plus 8 slots that no public genome has | 38 |
| M | 55 slots that no public genome has (from F's half of the pool, not F's) | 55 |
| N | 40 slots that no public genome or other isolate has (from C's half of the pool) | 40 |
| O | C plus 1 slot that no public genome or other isolate has | 31 |
| Q | C plus J's 3 slots and J's dense block of 20 substitutions | 33 |
| R | A, with bases 50,000 to 56,999 replaced by 7,000 other random bases | 0 |

Distances from the slot sets (symmetric difference), and `n = 59,970 - 30 x d`
for each pair of slot sets only:

| Pair | d | n |
| --- | --- | --- |
| K-A | 34 | 58,950 |
| K-C | 4 | 59,850 |
| K-D | 0 | 59,970 |
| L-A | 38 | 58,830 |
| L-C | 8 | 59,730 |
| M-A | 55 | 58,320 |
| M-F | 115 (60 + 55, disjoint) | 56,520 |
| N-A | 40 | 58,770 |
| N-C | 70 (30 + 40, disjoint) | 57,870 |
| N-G | 85 (45 + 40, disjoint) | 57,420 |
| O-A | 31 | 59,040 |
| O-C | 1 | 59,940 |
| O-H | 2 (H's slot and O's slot) | 59,910 |

Every `n` above is above 53,973, so the 90% rule passes for every pair in this
table. The substitutions are spread out, so filtered `d` equals `d`
(`tests/assign_m4.rs` checks this with `cast dist`).

Q and R are not plain slot sets:

| Pair | filtered d | d | n | Why |
| --- | --- | --- | --- | --- |
| Q-A | 33 | 53 | about 58,600 | C's 30 slots, J's 3 slots, the block of 20; F1 removes the block, as for J against A |
| Q-C | 3 | 23 | about 59,500 | the same differences as J against A (3 slots and the block), so the same as A-J |
| Q-D | 7 | 27 | about 59,400 | D's 4 slots and J's 3; F1 removes the block |
| R-A | 0 | 0 | about 52,940, below 53,973 | 7,000 bases differ, about 7,030 windows lost; no slot |
| R-B | 400 | 400 | far below 53,973 | B's slots, all below 48,000 |
| R-E | 0 | 0 | about 50,940, below 53,973 | outside 50,000 to 58,999 both equal A; inside, both are random and differ |

The `n` values for Q and R are estimates by hand. Only their side of 53,973
matters here, and each is more than 1,000 sites from it. The test checks Q's
`d` and filtered `d` and R's `d` and its 90% rule failure with `cast dist`.

### Leader rule by hand, steps 2 and 3 only

The candidates come from the founder table: t250 founders A, B, E; t100 founders
in A's t250 cluster: A; t50 founders in A's t100 cluster: A, F; t25 founders in
A's t50 cluster: A, C, G; t10 and t5 founders in C's cluster above: C; t2
founders in C's t5 cluster: C, D; t0 founders in C's t2 cluster: C, H; t0
founders in D's t2 cluster: D.

| Isolate | 250 | 100 | 50 | 25 | 10 | 5 | 2 | 0 | Would found at |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| K | A (34) | A | A (34) | C (4): A fails (34) | C | C (4) | D (0): C fails (4 > 2) | D (0) | nowhere |
| L | A (38) | A | A (38) | C (8): A fails (38) | C (8) | none: C fails (8 > 5) | | | 5 |
| M | A (55) | A (55) | none: A fails (55), F fails (115) | | | | | | 50 |
| N | A (40) | A | A (40) | none: A (40), C (70), G (85) fail | | | | | 25 |
| O | A (31) | A | A (31) | C (1): A fails (31) | C | C | C (1) | none: C (1) and H (2) fail | 0 |
| Q | A (33) | A | A (33) | C (3): A fails (33) | C (3) | C (3) | none: C (3) and D (7) fail | | 2 |
| R | none: A (d 0) and E (d 0) fail the 90% rule, B fails both (400) | | | | | | | | 250 |

K joins an existing t0 cluster (D's), past an earlier candidate at t2 (C). L
would found at t5, inside C's t10 cluster. M would found at t50, inside A's t100
cluster. N would found at t25: it has the longest label that still has an `L`
number and no other. O would found at t0: it keeps the numbers of every other
level, the longest label a provisional part can follow. R fails the 90% rule
only: its `d` to A and to E is 0.

Q is the private case where the filter decides the label. With `d` before the
filter, Q would pass C at t25 (23), fail C at t10 (23 > 10), and would found at
t10, with label `TST1-L1:3.P-LABX-5-f8f1`. With filtered `d`, it founds at t2.
The test thus fails if `assign` uses `d` before the filter.

### Labels by hand

A private isolate never founds a cluster and never adds a row to the founder
table (spec issue 57, rule 10). Where it would found, its label keeps the
numbers of the levels it joined and ends with `P-<LABCODE>-<counter>-<hash>`.
`<hash>` is the first 4 hex digits of the isolate's profile hash (Ant,
2026-12-09): lab codes are not issued, so two labs can pick one code, and a
counter can be restored from an old backup; the tag keeps two different
isolates from getting one label. Where it would found at t50 or coarser, the
label has no `L` number, so the provisional part follows the species code and
version directly (SPEC 7.5): `TST1-P-LABX-2-6e4c`. The record holds its t250
and t100 founders.

The hash tag is the one value in this section that is not worked out by hand:
it is the `profile_hash` line that `cast profile` prints, for example

```
cast profile tests/test-files/m4/PRIV_L.fa.gz -o /tmp/PRIV_L.castp | grep profile_hash
```

| Isolate | profile hash, first 4 hex digits |
| --- | --- |
| L | `78e7` |
| M | `6e4c` |
| N | `f934` |
| O | `7f79` |
| Q | `f8f1` |
| R | `7831` |

The isolates are given in the order K, L, M, N, O, Q, R with `--lab LABX` and a
counter file that holds `1`. K needs no provisional part. L takes 1, M 2, N 3,
O 4, Q 5 and R 6. The counter file then holds `7`.

| Isolate | Founders t50 to t0 | Label |
| --- | --- | --- |
| K | A C C C D D | `TST1-L1:3.3.3.4.4` (the same as D) |
| L | A C C, then would found | `TST1-L1:3.3.P-LABX-1-78e7` |
| M | would found at t50 | `TST1-P-LABX-2-6e4c` |
| N | A, then would found | `TST1-L1:P-LABX-3-f934` |
| O | A C C C C, then would found | `TST1-L1:3.3.3.3.P-LABX-4-7f79` |
| Q | A C C C, then would found | `TST1-L1:3.3.3.P-LABX-5-f8f1` |
| R | would found at t250 | `TST1-P-LABX-6-7831` |

The numbers come from the table "Labels by hand" above: A is t50 founder 1; C is
founder 3 at t25, t10, t5 and t2; D is founder 4 at t2 and t0.

### Anchors by hand

| Isolate | Founders compared | Anchors (filtered d) |
| --- | --- | --- |
| K | A, C, D | D (0), C (4), A (34) |
| L | A, C | C (8), A (38) |
| M | A, F | A (55), F (115) |
| N | A, C, G | A (40), C (70), G (85) |
| O | A, C, H | C (1), H (2), A (31) |
| Q | A, C, D | C (3), D (7), A (33) |
| R | A, B, E | A (0), E (0), B (400) |

B and E are compared only for R: for every other isolate A comes first at
t250 and passes. R's anchors A and E tie at 0 and keep the order of step 1.

### A public genome named by `assign` (oracle)

`assign` and `build` share the leader rule. I is a public genome that founds
nowhere. `tests/assign_m4.rs` builds a table from S1 and a copy of S2 without I
and J (the founders before I), names `TEST_I.1.castp` with `assign`, and checks
that the label, the levels and the anchors equal I's record from `build`. Only
the keys that mark a private record (`private`, `provisional_at`, `flags`), the
first-public date and the mask statement may differ. J comes after I, so it is
not in that table, as it was not when `build` named I.

### ONT-only isolates (SPEC 7.2)

With `--ont-only`, every record of the run carries `"flags":["ont-only"]` after
`read_platform`. Without it, a private record carries `"flags":[]`. Records made
by `cast name build` have no `flags` key.

### Late start (spec issue 57, rule 4)

A lab that holds the founder table built from S1 and then S2 (`--previous`),
the records of the two runs and the profiles of the 10 public genomes gives the
private isolates the same records as a lab that built the table in one run over
S1 and S2. Since issue 64, a lab that names private isolates needs the founder
table, all the published records and the profile of every public genome (I
too), not only the founder profiles: each record lists every public genome
within `t`, so the isolate is compared with each of them. That the table built
in two runs equals the table of one run is shown by `tests/feedback_m4.rs`.

## Outbreak query (issue 86)

Worked out by hand from the tables above ("Leader rule by hand", "Genomes
within t and the merged view") by the implementer before the code was
written, and checked again against those tables by a separate reviewer. Ant
has not yet signed these values off. `tests/feedback_outbreak.rs` checks
these rows. The rows for a label query and for a private isolate below its
levels were changed after the review (see "By label" and "Private isolate
O").

A genome B is a candidate for A at level t when B has A's founder at t
(`same_cluster`), or B is in A's list at t or A in B's (`listed_within_t`), or
B is in A's merged group at t (`merged_group`). Each genome is given once per
level, with the first of these that holds. `d` and `n` come from the record
that lists the pair; `NA` where no record lists it. A `merged_group` row
gives the genomes that hold the joins on a shortest path from the query's
cluster, two per join: the genome on the query's side first. Rows are in
order of level, then relation, then the order key.

**I at t5 and t2 (the default levels).** I's founder is C at both levels.
At t5, C's cluster is C, D, H and I. At t2 it is C, H and I (D founds at
t2). I's lists (C, D and H at t5; C and H at t2) name only genomes of its own
cluster, no record lists I, and no join is made at t5 or t2. So every
candidate is `same_cluster`, with `d` from I's list and `n = 59,970 - 30 x d`:

| t | Genome | Relation | filtered d | d | n | filtered n |
| --- | --- | --- | --- | --- | --- | --- |
| 5 | I | query | | | | |
| 5 | C | same_cluster | 1 | 1 | 59,940 | 59,940 |
| 5 | D | same_cluster | 5 | 5 | 59,820 | 59,820 |
| 5 | H | same_cluster | 0 | 0 | 59,970 | 59,970 |
| 2 | I | query | | | | |
| 2 | C | same_cluster | 1 | 1 | 59,940 | 59,940 |
| 2 | H | same_cluster | 0 | 0 | 59,970 | 59,970 |

D is not a candidate for I at t2: `d(D, I)` is 5, D has its own t2 cluster,
and no join links C and D at t2.

**F at t50.** F's t50 cluster has F only. G lists F (15), so G is
`listed_within_t` (`n = 59,520`). The join of A and F at t50 (link G-F) puts
A's t50 cluster in F's merged group: A, C, D, H, I and J, each with path
`TEST_F.1,TEST_G.1` (F on F's side, G on A's side). G is in A's cluster too,
but it is given once, as `listed_within_t`. No record lists F with A, C, D,
H, I or J at t50 (F is 60 or more from each), so their `d` is `NA`.

**J at t50.** J's founder is A. Its cluster: A, C, D, G, H and I, with
filtered `d` from J's list: 3, 33, 37, 48, 34 and 34. F is `merged_group`
with path `TEST_G.1,TEST_F.1` (G on J's side). F-J is 62, so no record lists
it: `NA`.

J's row for A has every column: filtered `d` 3, `d` 23 (the filter removes
J's block), `n` 59,489, filtered `n` 57,481 (from `cast dist`; the filter
removes 2,008 shared sites).

**G at t50.** G's founder is A. Its cluster: A (45, G's list), C, D, H, I
and J (J lists G, 48). C, D, H and I are 75 to 79 SNPs from G: more than 50,
though each is within 50 of the founder A (two genomes of one cluster can be
up to 2t apart, SPEC 7.9). They are `same_cluster` with `d` `NA`: no record
lists the pair. F is `listed_within_t` (15).

**A at t0.** E is 0 SNPs from A, but the pair shares 50,941 sites, under 90%
of 59,970 (the n rule of SPEC 7.3 step 3). No list holds the pair, so E is not
returned. The header line `#not_searched` says that such pairs are not
searched.

**B at t250 and t0.** B is in no list and its cluster has no other genome
at any level: the output has B's query rows only. That says nothing about
any other genome: the output never rules a genome out.

**By label.** A label names one cluster at each level it numbers. A level
coarser than t50 takes the cluster of the label's finest founder in the
founder table. A level finer than the label is not answered. The query gives
the members of the cluster (`same_cluster`, `d` `NA`), then every genome
outside the cluster that a list pairs with a member (`listed_within_t`, with
`d` of that pair and the member in `path`; the closest member where several
are listed), then the merged group. The second part was added after the
review: record 0017 says that the outbreak query lists a flagged genome, and
a flagged genome below its cut has no cluster, so only a list finds it.

| Label | Levels | Cluster | Rows |
| --- | --- | --- | --- |
| `TST1-L1:3.3.3` | 5, 2 | C at t5; t2 not answered | C, D, H, I `same_cluster` |
| `TST1-L1:6` | 25 | G (t25 number 6, inside A at t50) | G `same_cluster`; F `listed_within_t` (15, path `TEST_G.1`) |
| `TST1-L4` | 100, 50 | t100: F's t100 founder, A; t50: F | t100: A, C, D, F, G, H, I, J `same_cluster`; t50: F `same_cluster`, G `listed_within_t` (15, path `TEST_F.1`), then A, C, D, H, I, J `merged_group`, path `TEST_F.1,TEST_G.1` |

Refused: `TST1-L2:3` (t25 cluster 3 is C, inside A at t50, not inside B);
`TST1-L9` (no t50 founder 9); a label with a provisional part; another spec
major version (`TST2`) or species (`SAL1`); the bare `TST1` (it names no
cluster).

**Private isolate O** (`cast name assign`, counter 4). O joins C at t2 and
would found at t0. At t2 its candidates are C, H and I (C's t2 cluster,
`d` 1, 2 and 2 from O's list). Its record has no t0 level, but its t2 list
holds every public genome that passes the n rule within 2, so the genomes
within 0 are those of that list with filtered `d` 0: none. So t0 is answered
with the query row only. (First version: t0 not answered. Changed after the
review.) No isolate of this set has a genome of its finest list within the
finer level, so this set does not test a row made this way.

**The mixed genome M** (tests/test-files/outbreak/mixed, M flagged). M's
cluster is A at t250 to t5; below t5 it has none. M at t5: A and J
(`same_cluster`, `d` 3 and 0), B (`listed_within_t`, `d` 0, from M's list).
At t2: B (M's list) and J (J lists M), both `listed_within_t`. B at t5: M is
`listed_within_t` with the flag `mixed`, but A's cluster is not in B's merged
group: the join A-B that only M holds is not made. By label: B's t5 cluster
(`TST1-L2:2.2.2`) gives B, then M (`listed_within_t`, 0, path `TEST_B.1`);
J's t2 cluster (`TST1-L1:1.1.1.8`) gives J, then M (0, path `TEST_J.1`).
