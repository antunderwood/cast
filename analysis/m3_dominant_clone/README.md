# Dominant-clone measurement (issue 52)

This folder measures the CAST site-keyed sketch (SPEC 5) inside one dominant
clone: *Salmonella enterica* serovar Enteritidis, from public assemblies.

## Question

Inside a dominant clone, does the sketch shortlist make the search smaller?
Does it keep every true neighbour?

- A *true neighbour* of a query is an assembly with filtered `d` <= 25
  (SPEC 4 F1 filter, w = 1000, alpha = 1e-3). Recall is also given at 5 and
  10. The value 25 is a conservative upper bound to test the shortlist. It is
  not an outbreak definition: an Enteritidis outbreak call usually uses a
  smaller threshold.
- A *candidate* is an assembly with `cast sketch-dist` mismatches <= 2. This
  cutoff is an analysis choice only. `cast` prints no cutoff (issue 48).
- *Recall* is the fraction of true neighbours that are candidates. A missed
  true neighbour is a false split: the outbreak member is never confirmed.
  The sketch cannot cause a false link. A link comes only from the exact `d`
  and the threshold that the user applies.

## Result

The sketch kept every true neighbour, with a margin. It did not make the
search smaller inside this clone.

| Measure | Value |
|---|---|
| Assemblies kept (SISTR Enteritidis, PASS or WARNING) | 2,963 of 3,000 |
| Queries kept | 98 of 100 |
| Sketch entries per genome | median 4,631 (min 4,371, max 4,900) |
| Candidate set per genome, of 2,962 others | median 2,960; mean 2,958.0 (99.9%) |
| Unfiltered `d`, query pairs | median 285 (5th pct 50, 95th pct 849) |
| Recall at filtered `d` <= 5, 10, 25 | 197 of 197; 991 of 991; 7,143 of 7,143 |
| Recall at 5, 10, 25, all 3,000 (SISTR FAIL included) | 197 of 197; 999 of 999; 7,284 of 7,284 |
| Largest sketch mismatch count of a true neighbour | 1 (116 of 7,143 pairs); the cutoff is 2 |
| `n` of true neighbours at 25 | 4,420,672 to 4,743,829 (median 4,580,564) |
| Query pairs the sketch rules out | 190; unfiltered `d` 1,714 to 13,385 |

What this means for outbreak calls:

1. **No false split was seen.** No true neighbour was dropped, at any of the
   3 thresholds. All 197 pairs at filtered `d` <= 5 had 0 mismatches. The
   largest count for any true neighbour was 1.
2. **No search saving.** For almost every genome, the shortlist holds the
   whole clone. In a federated query, each query still needs an exact `d`
   against about 2,960 profiles. The 100 query profiles here take 7.0 GB, so
   2,960 profiles are about 200 GB to fetch. Ant accepted this for milestone 3
   (2026-12-09). Issue #55 is the follow-up: narrow the search with the
   hierarchical name levels.
3. **The sketch reliably ruled out only one assembly.** It is 13,082 to
   13,385 SNPs from every query, and all 98 of its query pairs are ruled out.
   Six other assemblies are 1,199 to 2,336 SNPs from every query. The sketch
   ruled out most query pairs for one of them (88 of 98), and almost none for
   the other five. SISTR calls all seven Enteritidis. The 13,000 SNP assembly
   is not checked for contamination or a wrong serovar.

## Why: one fixed hash samples few variable sites

The sketch uses one fixed hash, so every pair is compared on the same sampled
sites. Across the 2,963 kept sketches, only 70 of 14,229 sketch sites have
2 or more alleles. Only 4 of these 70 sites have the minor allele in 10 or
more genomes. Thus the mismatch count of a pair inside the clone depends on a
few shared sites, and pairs are not independent Poisson draws.

The fraction of query pairs with 0 mismatches, against Poisson with mean
`d / n x shared`, is:

| Unfiltered `d` | Pairs | Observed 0 mismatches | Poisson | Observed <= 2 | Poisson |
|---|---|---|---|---|---|
| 0 to 500 | 184,470 | 0.967 | 0.801 | 1.000 | 0.996 |
| 501 to 1,000 | 100,702 | 0.959 | 0.550 | 1.000 | 0.974 |
| 1,001 to 1,500 | 4,505 | 0.272 | 0.282 | 1.000 | 0.861 |
| 1,501 to 2,500 | 501 | 0.000 | 0.155 | 0.816 | 0.711 |
| 2,501 or more | 98 | 0.000 | 0.000 | 0.000 | 0.000 |

Results:

1. Below 1,000 SNPs, this hash shows fewer mismatches than Poisson. Thus
   `est_substitutions` (mismatches x 1000) reads low inside this clone. It is
   not a within-clone distance. SPEC 5 already says this below about 1,000
   SNPs. Here the bias also shows between 1,501 and 2,500 SNPs, in the other
   direction.
2. The mean over all hashes is still Poisson. Another clone, or another
   choice of hash, can hit more of its variable sites. Then a true neighbour
   pair gets more mismatches than Poisson predicts. This data does not
   measure that risk. It shows only that this clone, with this hash, has a
   margin.
3. At s = 1000 and a cutoff of 2, Poisson rules out a pair with 95% or more
   probability only above about 6,330 SNPs (`score.py`). So the sketch is a screen between
   distant lineages (here, the 13,000 SNP assembly). It is not a screen
   between Enteritidis lineages 1,000 to 2,500 SNPs apart.

## Method

1. `select_genomes.py`: NCBI Pathogen Detection metadata
   `PDG000000002.4330.metadata.tsv`. Keep rows whose `computed_types` holds
   `serotype=Enteritidis`, with a `GCA_` assembly, 4.4 to 5.2 Mb, and 1 to 300
   contigs. Draw 3,000 with `random.Random(20261208)`, then 100 queries from
   those 3,000. The script prints the row counts.
2. `download.py`: assemblies from the NCBI FTP site, with an MD5 check.
3. `cast profile` and `cast sketch` for every assembly.
4. `examples/m3_exact_scan.rs`: exact `d` and `n` from each query to every
   other assembly. It profiles the targets in memory with the library code of
   `cast profile`. The F1 filter runs only where unfiltered `d` <= 50.
5. `cast sketch-dist` on all 3,000 sketches.
6. SISTR 1.1.3 (`--qc`, full run with cgMLST) gives the serovar. Kept:
   Enteritidis with `qc_status` PASS or WARNING. The 37 assemblies not kept
   (2 of them queries) are Enteritidis with FAIL. Recall with them included is
   in the table above.
7. `score.py`: all the numbers in this README.
8. A check that `m3_exact_scan` gives the same `d`, `n`, `d_filtered` and
   `n_filtered` as `cast dist` on one query pair where the filter removed
   differences (written to the end of `score.txt`).
9. `accessions.tsv` (in this folder): the 3,000 accessions, BioSamples, query
   flag and SISTR call. A rerun compares its own list with this file.

Commands (the metadata file is
`https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Salmonella/PDG000000002.4330/Metadata/PDG000000002.4330.metadata.tsv`):

```
SISTR=/path/to/sistr analysis/m3_dominant_clone/run.sh \
    PDG000000002.4330.metadata.tsv WORK_DIR 50
```

`run.sh` writes `WORK_DIR/score.txt`. It skips each step whose output exists,
so a stopped run can go on. Disk: about 11 GB (`du`: assemblies 4.0 GB,
100 query profiles 7.0 GB, sketches 126 MB). No genome data is in the
repository.

## Limits

1. **The filter runs only where unfiltered `d` <= 50.** It did not run on
   275,494 of 290,276 kept query pairs, because it is slow on whole Salmonella
   pairs. Such a pair counts as not a neighbour, so the neighbour counts are
   lower bounds. This gap does not change recall. Every pair that the sketch
   ruled out has unfiltered `d` >= 1,714, so a missed neighbour needs the
   filter to remove at least 1,689 differences. Among the 14,782 pairs where
   the filter ran, it removed at most 20.
2. **No recombination import case was seen.** The Poisson table in
   `tests/expected/m3/README.md` still applies: a true neighbour with an
   import of 2,000 SNPs has a 32% chance of 3 or more mismatches. This data
   does not test that failure.
3. **Assemblies only.** No reads profiles were used (decision deferred until
   reads profiles exist, issue 48). All assemblies come from public
   submissions with mixed pipelines.
4. **One serovar, one random draw, one hash.** The NCBI collection is mostly
   public-health surveillance from a few countries.
5. **The truth set is not checked against an independent clustering** (for
   example NCBI SNP clusters or cgMLST).
6. **Serovar from SISTR.** A wrong SISTR call puts a genome in or out of the
   kept set.
7. **Timing is for one 4-core, 15 GB container** (`run.log`): profiles and
   sketches 884 s; exact scan 7,841 s, most of it the F1 filter; sketch-dist
   106 s; SISTR about 1.5 h (a container restart split this step). The exact
   scan has no checkpoint, and each batch of queries profiles every target
   again.
