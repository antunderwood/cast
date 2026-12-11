# Can exclusion be made safe? The geometry of the CAST distance

Research for Ant (2026-12-11). The M4 decision stands: public data only flags
candidates (record 0015). This folder asks whether a better rule exists.

## Result for outbreak calls

An exclusion rule that uses windows on the founder's own assembly gave **no
false exclusions** in five species: 3,199 ordered pairs within 100 SNPs, of
which 533 are within 5 SNPs. It kept a power of 0.90 to 0.99 at t5, which is
the same as or better than the current rule (0.87 to 0.97). The current rule missed true 0 to 5 SNP links in TB and
*Klebsiella*. The new rule has a proof for the unfiltered distance. Only the
recombination filter needs a cap that has no proof. The test used the same
data that chose the cap, so it needs a check on new data before any use.

## Why the current rule fails

`d(A, B)` counts differences on the sites that A and B share. The bound
`|d(A,F) - d(B,F)| <= d(A,B)` is exact only on one site set. In CAST, each
pair has its own site set. A site that A shares with F but B lacks can carry an
A-F difference, and that difference enters `d(A, F)` but has no match in B.

Example (TB): A and B are identical (filtered d = 0), d(A, F) = 37 and
d(B, F) = 48. The shared-site counts with F differ by only 0.3%, but the bound
is 8 after the filter correction, so the pair is excluded at t2 and t5.

A second effect is local. The site identifier holds the flanks. So each SNP of
X against F removes about 30 sites of F from X (the k-mers that cover the SNP).
A rule that keeps only windows that both genomes cover fully therefore drops
every window with a SNP, and has no power (column `lfull_win*`: 0 in the test
rows). The holes must be counted, not avoided.

## The windowed bound (new)

Cut F's own assembly into windows of W bases. F is a public genome, so its
coordinates are public, and no reference genome is needed. For each window w:

- `d_w(X, F)`: differences between X and F on the sites of F in w;
- `h_w(X)`: sites of F in w that X lacks (holes).

On the sites of w that A and B both hold, `d(A,F)` is at least
`d_w(A,F) - h_w(B)` and `d(B,F)` is at most `d_w(B,F)`. So

    L_w = max(0, d_w(A,F) - h_w(B) - d_w(B,F), d_w(B,F) - h_w(A) - d_w(A,F))

is a lower bound on the A-B differences in w, and `L = sum over w of L_w` is a
lower bound on unfiltered `d(A, B)`. The windows do not overlap, so the sum is
valid. The sum of per-window bounds is stronger than one bound on the whole
genome, because differences in two windows cannot cancel.

Check: on 15,460 triples in five species, `L` was never above unfiltered
`d(A, B)`, for every window size (`exclusion_geometry` output, see Commands).

Recombination: the truth for outbreak calls is filtered `d`. A recombinant
tract adds many differences to unfiltered `d`, so `L` can be above filtered
`d`. In *Salmonella*, 7 pairs at t100 had unfiltered d about 295 and filtered
d about 100. A cap of C differences per window (`capC_win*`) limits what one
tract can add. The cap has no proof.

## Results (ordered pairs; false exclusions / close pairs, power)

Power is the share of far pairs (filtered d > 2t + 10) that the rule excludes,
on all pairs with d <= 100 plus 2,000 seeded far pairs per species.

At t5:

| Rule | campy | tb | saur | salm | kleb |
|---|---|---|---|---|---|
| current (SPEC 7.7 before 0015) | 0/51, 0.89 | **4/66**, 0.93 | 0/286, 0.97 | 0/94, 0.90 | **2/36**, 0.87 |
| error model (idea 2) | 0/51, 0.89 | 0/66, 0.93 | 0/286, 0.97 | 0/94, 0.88 | **2/36**, 0.86 |
| median over founders (idea 3) | 0/51, 0.89 | **4/66**, 0.92 | 0/286, 0.97 | 0/94, 0.86 | **2/36**, 0.86 |
| hash buckets, 4,096 (idea 1) | 0/51, 0.99 | **10/66**, 1.00 | 0/286, 0.99 | **4/94**, 1.00 | **2/36**, 0.98 |
| landmark sites, 1 in 1,024 (idea 4) | 0/51, 0.66 | 0/66, 0.00 | 0/286, 0.84 | 0/94, 0.00 | 0/36, 0.77 |
| triple-shared sites (oracle) | 0/51, 0.93 | 0/66, 0.94 | 0/286, 0.97 | 0/94, 0.91 | 0/36, 0.90 |
| windows 1 kb | 0/51, 0.95 | 0/66, 1.00 | 0/286, 0.97 | 0/94, 0.98 | 0/36, 0.96 |
| windows 10 kb, cap 3 | 0/51, 0.90 | 0/66, 0.99 | 0/286, 0.97 | 0/94, 0.98 | 0/36, 0.90 |

At t2 the pattern is the same. TB has 4 of 32 false with the current rule and
0 with every window rule. Over all levels (t2, t5, t10, t25, t100):

- windows 10 kb, cap 3: 0 false exclusions in all five species;
- windows 1 kb, no cap: 1 at t10 in *S. aureus* and 7 at t100 in *Salmonella*,
  all from recombination;
- windows 10 kb, cap 2: 0 false, but power falls to 0.84 at t2 in *C. jejuni*.

Full tables: `results/<sp>.geometry_scores.tsv`.

## Each idea in short

1. **Hash buckets of site ids.** Unsafe (up to 10 of 66 false at t5 in TB).
   Hash buckets spread the missing sites over all buckets, so they do not
   align the site sets. Windows on F's coordinates do, because missing sites
   are local (indels, accessory DNA, the flanks of each SNP).
2. **Error model from the published n.** It removed the TB t5 errors but not
   TB t2 or *Klebsiella*. A difference in the count of shared sites does not
   say where the missing sites are.
3. **Median or vote over founders.** No gain at t2 and t5 (TB 4 of 66 and
   *Klebsiella* 2 of 36 stay false).
4. **Landmark sites.** Safe, but at 1 in 1,024 sites a pair 5 SNPs apart has
   about 0.005 landmark differences, so the power at outbreak levels is near 0
   inside a clone. It only separates far lineages.
5. **Exact d(A, B) without sharing genomes.** Private set intersection
   cardinality (PSI-CA) gives the size of an intersection and nothing else.
   `n(A,B)` = PSI-CA of the site ids, and the number of shared (site, allele)
   pairs = PSI-CA of site-and-allele keys, so unfiltered `d = n - shared`.
   Reported costs are seconds and a few hundred MB for sets of 2^20 elements
   (Meng et al., IACR ePrint 2024/1974, 16 parties); a profile holds about
   2^22 sites. Limits: both labs must run the protocol at the same time; the
   recombination filter needs the positions of the differences, which PSI-CA
   hides, so it gives unfiltered `d` only. Unfiltered `d <= t` confirms a
   link, but unfiltered `d > t` does not rule one out. A dishonest party can
   send a crafted set to probe single sites (Chandran et al., IACR ePrint
   2024/1494). This is a confirmation tool, not an exclusion tool.
6. **Windows on the founder's assembly (new).** Safe in this test, with proof
   for unfiltered `d`, and with more power than the current rule.

## What must be published, and the privacy cost

For the windowed rule, the record of B adds, for each founder F in it, the
list of windows where `h_w(B)` or `d_w(B, F)` is not 0. Most windows are 0, so
the list has about one entry for each difference or indel between B and F.
With 10 kb windows on a 4.4 Mb genome, there are at most 440 windows for each
founder.

Privacy: the list shows where on F's assembly B differs from F, to 10 kb (or 1
kb). It does not show the alleles. An attacker who holds F learns which
regions of B changed. A window that holds a known resistance gene can show
that B has a change there. Today the record shows only the total `d` to each
founder. The 10 kb window leaks less than the 1 kb window, and kept power of
0.90 or more at t5 here.

## Prior art (short check)

- The sum of per-block bounds is a known idea in metric search: a pivot gives
  a lower bound on an L1 or Hamming distance, and splitting the coordinates
  into blocks makes the bound stronger. I found no use of it for SNP distances
  with unequal site sets.
- The hole term `h_w`, which makes the bound exact when the site sets differ,
  and the use of a public founder's own assembly as the coordinate system, I
  did not find in the outbreak typing literature. A wider search is needed
  before any claim of novelty.
- Secure edit distance and PSI for genomes exist (Al Aziz et al. 2017, BMC Med
  Genomics 10:41; Gao et al., PoPETs 2025, SecurED), but they target human
  sequences, not bacterial SNP distance.

## Limits

1. **The cap was chosen on this data.** Test it on new genomes (the PHE
   replay set, other species) before use.
2. **No read mask.** Assembly errors add holes and differences. Holes make the
   bound weaker, not wrong. Differences that are assembly errors are counted as
   real, in the bound and in the truth alike.
3. **About 140 genomes per species.** 0 of 533 close pairs at t5 gives an upper
   95% limit of about 0.6% on the false-exclusion rate (rule of three).
4. **F = the founders of B.** Other choices of F were not tested.
5. **Recombination.** The cap limits one tract per window. A tract longer than
   a window or many tracts can still pass it.

## Commands

```
cargo build --release --example exclusion_geometry
analysis/m4_exclusion_species/reprofile.sh SPECIES WORK_DIR 4
python3 -I analysis/m4_exclusion_species/triples.py WORK_DIR/SPECIES
target/release/examples/exclusion_geometry WORK_DIR/SPECIES/list.tsv \
    WORK_DIR/SPECIES/triples.tsv WORK_DIR/SPECIES/geometry.tsv \
    WORK_DIR/SPECIES/landmark.tsv 4
python3 -I analysis/m4_exclusion_species/score_geometry.py WORK_DIR/SPECIES OUT.tsv
```

## Held-out validation (plan fixed before the run, 2026-12-11 13:50 UTC)

Ant chose (13:40) to validate the windowed bound on new data before any spec
change. The rule is fixed now and is not tuned again on the new data:
`cap3_win10000`, margin 0 (10 kb windows of F, each window's term capped at 3).

Data: a new draw for each of the five tuned species (`select_genomes.py` with the
old `genomes.tsv` as EXCLUDE.tsv: seed 20261212, no earlier genome and no earlier
PDS cluster), plus two species that the tuning never saw: *Listeria
monocytogenes* (a clonal outbreak pathogen) and *Streptococcus pneumoniae* (high
recombination, a hard test of the cap). Same sizes as before: 12 PDS clusters of
up to 8 genomes plus 54 background genomes.

Pass criterion, set before the run: 0 false exclusions of close pairs at t2, t5
and t10 in every species. Power at t5 is reported, not tested. Any false
exclusion is a fail and is reported with its triple. The masked PHE set is a
separate test in the replay thread.

Commands: `validate.sh SPECIES WORK_DIR` for each species.

### Held-out result (2026-12-11 15:15 UTC): pass

The fixed rule `cap3_win10000` excluded no close pair at any level in any of the
seven held-out sets. False exclusions / close ordered pairs, and power:

| species | t2 | t5 | t10 | t25 | t100 | power t5 |
|---|---|---|---|---|---|---|
| *L. monocytogenes* (new) | 0/56 | 0/116 | 0/161 | 0/231 | 0/615 | 0.981 |
| *S. pneumoniae* (new) | 0/8 | 0/50 | 0/112 | 0/158 | 0/370 | 0.953 |
| *M. tuberculosis* | 0/4 | 0/30 | 0/73 | 0/220 | 0/527 | 1.000 |
| *K. pneumoniae* | 0/23 | 0/49 | 0/81 | 0/211 | 0/428 | 0.946 |
| *S. aureus* | 0/132 | 0/160 | 0/223 | 0/342 | 0/463 | 0.996 |
| *C. jejuni* | 0/38 | 0/71 | 0/119 | 0/220 | 0/335 | 0.935 |
| *S.* Enteritidis | 0/40 | 0/70 | 0/108 | 0/343 | 0/1435 | 1.000 |

In total: 0 of 301 pairs within 2 SNPs, 0 of 546 within 5 and 0 of 877 within
10. The current rule on the same held-out pairs: Listeria t2 12/56 and t5 2/116,
S. aureus t2 2/132 and t10 1/223, Enteritidis t5 2/70 and t100 125/1435.

The proven bounds (l_win at all W, l_site, lfull) never exceeded unfiltered
d(A, B) in the 20,529 held-out triples.

What this does not show: the cap of 3 is still not proven. Pneumococcus (high
recombination) passed, but with only 8 pairs at t2. The masked PHE set is still
to come from the replay thread. Tables: `results/heldout_<sp>.*`.

### Masked PHE set (2026-12-11 15:30 UTC): pass

The replay thread ran the same code on the 146 PHE Enteritidis genomes, masked
with their own reads (SPEC 7.2 agreement mask), in sample-date order. The fixed
rule `cap3_win10000` excluded no close pair: 0/2,864 at t2, 0/7,114 at t5,
0/8,356 at t10, 0/13,110 at t25 and 0/13,336 at t100. Power: 0.983 at t2, 0.985
at t5, 0.961 at t10, falling to 0.763 at t100. The current rule on the same
pairs: 146, 86 and 206 false exclusions at t2, t5 and t10.

Caveat: most close pairs in this set come from one 2014 outbreak cluster, so the
pairs are not independent. Tables: `results/phe146_masked.*`.
