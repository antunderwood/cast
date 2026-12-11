# Exclusion and label rules across five species (issues 61 and 69)

This folder tests two things on public genomes of five species:

1. **Exclusion (#61).** Can a lab rule out a link between genomes A and B from
   their distances to a third genome F (a founder), without comparing A and B?
   A false exclusion rules out a pair that is truly within `t`. That is a
   missed outbreak link.
2. **Label rule (Ant, 2026-12-11).** How many pairs within `t` get different
   labels under the CAST leader rule (SPEC 7.3) and under the HierCC rule
   (nearest earlier genome within `t`; Zhou et al. 2021)? How wide do the
   clusters get?

Names and pairwise `d` are not changed by this study (Ant, 2026-12-09).

## Genomes

Source: NCBI Pathogen Detection (Ant, 2026-12-11). `pd_fetch.py` keeps a few
metadata columns. The cluster lists are
`latest_snps/Clusters/<PDG>.reference_target.cluster_list.tsv`. The release
and the retrieval time of each species are in `results/<sp>.pd_source.tsv`.

`select_genomes.py`, seed 20261211, for each species:

1. keep the GCA assemblies of the species;
2. draw 12 SNP clusters (PDS) with at least 5 kept assemblies, and up to 8
   assemblies from each;
3. draw 54 background assemblies that are not in a drawn cluster.

| Species | Code | Genomes | In clusters | Background |
|---|---|---|---|---|
| *Campylobacter jejuni* | campy | 139 | 85 | 54 |
| *Mycobacterium tuberculosis* | tb | 143 | 89 | 54 |
| *Staphylococcus aureus* | saur | 142 | 88 | 54 |
| *Salmonella* Enteritidis | salm | 146 | 92 | 54 |
| *Klebsiella pneumoniae* | kleb | 130 | 76 | 54 |

The order is the INSDC release date, then the accession
(`../m4_name_search/dates.py`). The old set of 160 Enteritidis genomes
(`../stable_labels`) is scored too, as `enteritidis160`.

## Method

`run.sh SPECIES WORK_DIR` downloads, dates and profiles the genomes (`cast
profile`, k 31). Then `examples/stable_labels_allpairs` gives `d` and `n` for
all pairs, with the recombination filter (1000:0.001) where unfiltered `d` is
at most 300. Then it deletes the assemblies and profiles. `analyse.py` scores
the rules from the pair table; its docstring defines each rule.

- F = the founders of B under the leader rule.
- Close at `t`: filtered `d(A, B) <= t`. Far: `d(A, B) > 2t + 10`.
- Counts are over ordered pairs (A, B), as in the 2026-12-09 check.
- Power = the fraction of far pairs that the rule excludes.

`analyse.py` gives the numbers of the 2026-12-09 check on the old 160 genomes
(t5 10 of 200, t100 112 of 6,310).

## Results

All numbers are in `results/<sp>.exclusion.tsv`, `results/<sp>.labels.tsv`
and `results/<sp>.culprits.tsv`.

### Exclusion: false exclusions of close pairs (current rule, L > t + 2)

| Species | t2 | t5 | t10 | t25 | t100 | Power at t5 |
|---|---|---|---|---|---|---|
| campy | 0/30 | 0/56 | 0/100 | 0/252 | 2/414 | 0.44 |
| tb | 4/34 | 4/70 | 0/146 | 0/410 | 0/650 | 0.78 |
| saur | 0/278 | 0/374 | 0/414 | 0/544 | 0/576 | 0.61 |
| salm | 0/82 | 0/110 | 0/158 | 0/404 | 45/1546 | 0.90 |
| kleb | 0/10 | 2/38 | 2/88 | 6/218 | 6/522 | 0.57 |
| enteritidis160 | 2/30 | 10/200 | 8/722 | 10/2240 | 112/6310 | 0.94 |

1. False exclusions occur in 4 of 6 sets. They occur at t2 and t5 in TB, and
   at t5 in *Klebsiella*. These are outbreak levels.
2. In each set, one or two founders cause all of them
   (`results/<sp>.culprits.tsv`).
3. The culprit F is not far from the pair at the outbreak levels: 37 to 48
   SNPs in TB and 34 to 47 in *Klebsiella* (t5). At coarser levels it is 230
   to 585 SNPs away. `d(A, F)` and `d(B, F)` are counted on different sets of
   shared sites, so they can differ by more than `t + 2` although A and B are
   close. Example (TB): d(A, B) = 0, d(A, F) = 37, d(B, F) = 48, L = 8 after
   the filter correction; the shared-site counts differ by only 0.3%.
4. The culprit founders are not outliers in one direction. Their median
   shared-site count is near the bottom of the set in TB (rank 139 of 143), but
   near the top in the old Enteritidis set (rank 2 of 160). So one cut-off on
   shared sites does not find them in every species (#69).

### Other exclusion rules

| Rule | False exclusions left | Power |
|---|---|---|
| distance slack 4% | campy t100 2; tb t2 4; kleb t5 2, t25 6, t100 6; salm t100 45; enteritidis160 t2 2, t10 2, t25 4, t100 112 | about as current |
| site gap 1% | tb t2 4, t5 4; kleb t5 2, t10 2, t25 1, t100 1; salm t100 7; enteritidis160 t5 2, t10 4, t25 10, t100 42 | 0.001 to 0.42 |
| near F only (max d <= 2t + 10) | enteritidis160 t10 2/722 only | 0.000 to 0.012 |

No rule tested removes every false exclusion and keeps useful power. The
power of exclusion comes from founders more than 2t + 10 SNPs from the pair, and such founders cause
the false exclusions.

### Label rules: splits of pairs within t (unordered pairs) and widest cluster

| Species | t5 leader | t5 HierCC | t10 leader | t10 HierCC | t5 width leader / HierCC | t10 width leader / HierCC |
|---|---|---|---|---|---|---|
| campy | 9/28 | 2/28 | 10/50 | 1/50 | 5 / 7 | 13 / 19 |
| tb | 6/35 | 1/35 | 10/73 | 2/73 | 12 / 12 | 13 / 14 |
| saur | 9/187 | 1/187 | 14/207 | 4/207 | 7 / 7 | 13 / 16 |
| salm | 1/55 | 0/55 | 3/79 | 2/79 | 6 / 6 | 10 / 18 |
| kleb | 5/19 | 0/19 | 9/44 | 0/44 | 5 / 11 | 13 / 13 |
| enteritidis160 | 38/100 | 7/100 | 57/361 | 0/361 | 11 / 17 | 19 / 25 |

The HierCC rule splits fewer close pairs in all six sets. Its widest cluster
is the same or wider, up to 18 SNPs at t10 in *Salmonella*.

## Limits

1. **No read mask (SPEC 7.2).** The genomes are raw NCBI assemblies. The PHE
   replay found that close pairs read about 2 SNPs high before the mask. Most
   false exclusions here have L far above `t` (up to 364), but the TB t2 case
   (L = 6 against a limit of 4) is within that noise.
2. **The 90% shared-site rule of SPEC 7.3 is not applied** to the labels or to
   the pairs within `t`.
3. **About 140 genomes per species.** The close-pair counts are small (10 to
   374), so a rate of 0 does not prove the rate is 0.
4. **Filter only where unfiltered `d <= 300`.** Beyond that, filtered `d`
   equals unfiltered `d`, and M = 0.
5. **Pathogen Detection clusters are chosen by NCBI's own SNP pipeline.** The
   truth here is the CAST distance of each pair, not the NCBI cluster.
