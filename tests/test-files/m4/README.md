# Milestone 4 test files: hand-built naming case (issue 58)

These 10 genomes and 2 snapshot lists are the input of `tests/feedback_m4.rs`. The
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
