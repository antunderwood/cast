# Leader-rule search cost in Enteritidis (issue 55)

This folder measures the search cost of the leader rule (SPEC 7.3) inside one
dominant clone: *Salmonella enterica* serovar Enteritidis, from public
assemblies of issue 52 (`analysis/m3_dominant_clone/`).

The per-base mask (SPEC 7.2) is not applied, and the genomes are not checked
against the eligibility rules of SPEC 7.2. Thus the labels in this folder are a
measurement. They are not names.

## Questions

1. How many exact comparisons does the leader rule need for each genome, at
   each level? The full search compares each genome with all earlier genomes.
2. How many founders are there at each level?
3. How many pairs within `t` get different founders at `t` (boundary splits)?
   How many of these does the merged view (`cast name merged`) join again?
   For a split, how far is the later genome from the founder of the other
   genome? This shows the margin that a search of the other cluster needs
   (issue 55, question 2).
4. How long are the `within_t` lists of the records?
5. How long does each step take, and how much memory does it use?
6. How do these values grow with each yearly snapshot?

Since issue 64, `cast name build` computes the full search for each genome,
because it fills `within_t` with every earlier genome within `t`. The leader
rule count in this folder is the number of comparisons that a leader-first
search needs to give the label only. It is not the number of comparisons that
`cast name build` makes.

## Genomes

Rule (`select_genomes.py`, Ant, 2026-12-10):

1. Start from the 3,000 genomes of issue 52
   (`analysis/m3_dominant_clone/accessions.tsv`).
2. Keep the genomes that SISTR calls Enteritidis with QC PASS or WARNING, as
   issue 52 did: 2,963 genomes.
3. Take all issue 52 query genomes in this set: 98 of 100. (SISTR gives FAIL
   for 2 queries.) Their profiles exist from issue 52.
4. Draw 302 more genomes from the other 2,865 kept genomes, sorted by
   accession, with `random.Random(20261210).sample`.

The result is 400 genomes. The limit is the disk: one profile is about 72 MB.

## Dates and snapshots

The date of a genome is the release date of its INSDC assembly (GCA accession
with version), `assembly_info.release_date` from the NCBI Datasets v2 REST API
(`dates.py`). The run writes the URL pattern and the retrieval time (UTC) to
`WORK_DIR/dates.tsv.source`. For an accession with version 2 or higher, this
is the date of that version, not of version 1. Two of the 400 genomes have a
version above 1.

The genomes are in the order of SPEC 7.3 step 1: snapshot, then date, then
accession bytes. There is one snapshot for each calendar year of the date. The
cut-off date is 31 December of that year. The `read_platform` column is
`unknown`, because `cast` does not use it.

| Snapshot | 2016 | 2017 | 2018 | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Genomes | 1 | 2 | 2 | 126 | 92 | 44 | 36 | 33 | 40 | 6 | 18 |

These counts are from the retrieval of 2026-12-10. The 2026 snapshot has the
genomes released up to that day.

## Method

`run.sh` does these steps. It skips each step when its output exists, so a
stopped run can continue. A build that stops before its end starts again from
the beginning of that build.

1. `select_genomes.py`: the 400 genomes.
2. `dates.py`: the release dates.
3. `snapshots.py use`: the order of SPEC 7.3 step 1.
4. `cast profile` for each genome. If `REUSE_PROFILES` holds a profile from
   issue 52, the step makes the profile again and compares the two files. They
   must be byte-identical. Then the step uses a hard link to the old file.
5. `snapshots.py write`: one snapshot list (record 0013) for each year.
6. `cast name build`, one run for each snapshot, with `--previous` and
   `--previous-records` (year by year).
7. `cast name merged` on all records, with `--groups` and `--joins`.
8. `dist_check.py`: an independent check. The script collects every pair for
   which the records give `d` and `n` (the founder of each level, each
   `within_t` entry and each anchor). It checks that a pair has the same values
   each time. It draws 200 pairs with seed 20261210. For each pair, `cast dist`
   on the two profiles must give the same `d`, `n`, `d_filtered` and
   `n_filtered` as the records.
9. `report.py`: the report of the year-by-year build.
10. `cast name build`, one run over all snapshots.
11. The founder table and the records of steps 6 and 10 must be byte-identical.
12. `report.py` again. For the run on all 400 genomes, the step copies the
    summary tables into `results/`.

Each `cast` step runs under GNU `time -v`. The output is in
`WORK_DIR/time/<step>.time`.

`report.py` counts the leader rule comparisons from the founder table and the
records. At level `t`, the candidates of a genome are the earlier founders at
`t` in its cluster at the next coarser level (at t250, all earlier founders).
The leader rule compares them in order up to the founder that the genome
joins. Where the genome founds a cluster, it compares all of them. The report
checks this count against the distances in the records:

- the founder joined is a candidate, and it is in `within_t` at `t`;
- no earlier candidate is in `within_t` at `t`;
- each anchor is a genome that the count says was compared.

A boundary split at `t` is a pair in a `within_t` list at `t` whose two genomes
have different founders at `t`. A `within_t` list holds only pairs that pass
the 90% rule of SPEC 7.3 step 3. Thus a pair with filtered `d <= t` that fails
this rule is not counted.

Commands:

```
REUSE_PROFILES=/path/to/issue52/castp MAX_PROFILES=70 THREADS=4 \
    analysis/m4_name_search/run.sh analysis/m3_dominant_clone/accessions.tsv \
    /path/to/issue52/asm WORK_DIR
```

`ASM_DIR` holds the assemblies as `<accession>.fna.gz`. If an assembly is not
there, the step downloads it with `../m3_dominant_clone/download.py`. Add a
fourth argument `k` for a test run on `k` genomes, spread over the date order.
The snapshots stay yearly.

## Memory limit

The build uses `--max-profiles-in-memory 70 --threads 4`. This is for a
machine with 15 GB of memory and 4 cores, with a target of about 10 GB.

The limit comes from 3 builds of a 20-genome test run with 4 threads (run
`run.sh` with `k = 20`, then `cast name build` on its snapshots with each
limit). The peak resident memory was 1.62 GB with a limit of 6, 2.34 GB with
12, and 3.22 GB with 21. This is about 0.10 to 0.12 GB for each profile, plus
about 1 GB. With 70 profiles, the estimate is 8.0 to 9.4 GB. The records of
400 genomes are small (the test run wrote 82 kB of records for 20 genomes).

## Results

The run writes `WORK_DIR/report/report.txt`. For the run on all 400 genomes,
`run.sh` copies these files into `results/`:

- `report.txt`: all the numbers of the questions above;
- `per_genome.tsv`: for each genome, the earlier genomes (full search), the
  genomes that the leader rule compared at each level, and `founds_at`;
- `per_level.tsv`: founders, pairs within `t`, splits, joins of the merged
  view, margins and `within_t` sizes, for each level;
- `per_snapshot.tsv`: growth for each yearly snapshot, with the run time and
  peak memory of each year-by-year build;
- `genomes.tsv`: the 400 accessions with date, snapshot and issue 52 query
  flag;
- `dates_source.tsv`: the date source and the retrieval time.

No genome data is in the repository.

## Findings (run of 2026-12-10)

All numbers are in `results/report.txt` and `results/per_level.tsv`.

1. **Search cost.** The leader rule compares a genome with a median of 8
   earlier genomes (mean 10.7, maximum 39). The full search compares it with
   a median of 199.5. Over all genomes, the ratio is 0.0537.
2. **Boundary splits.** Many close pairs get different founders. At t5, 25 of
   52 pairs within 5 SNPs split. At t10, 136 of 265 split. At t25, 870 of
   1,980 split. The merged view joins every split pair again, at each level.
   Thus the label alone can split a close pair, but the merged view does not.
3. **Margin for a search of the other cluster.** For a split pair, the later
   genome is at most `t + 1` from the founder of the other genome at t5,
   `t + 8` at t10 and `t + 13` at t25 (column `margin_max`).
4. **Founders.** The run has 14 founders at t250, 50 at t100, 122 at t50, 221
   at t25, 329 at t10, 378 at t5, 391 at t2 and 398 at t0.
5. **Checks.** The single-run build and the year-by-year builds give a
   byte-identical founder table and byte-identical records. `cast dist` agrees
   with the records on 200 of 200 drawn pairs.
6. **Cost.** Each year-by-year build from 2019 used 8.2 to 8.4 GiB at peak,
   with a limit of 70 profiles and 4 threads (section 5 of the report).

Only 52 pairs are within 5 SNPs, so the split fraction at t5 has a wide
uncertainty. The container stopped twice during the 2020 build. Each time,
`run.sh` started that build again from its beginning. The 2020 time in the
report is that of the last, complete build.

## Limits

1. **No mask, no eligibility check.** The profiles are of the assemblies as
   submitted. Assembly errors enter `d`. Thus the founders and splits are
   those of unmasked profiles.
2. **One random draw of 400 genomes from one serovar.** In this sample, most
   genomes have dates from 2019 to 2024. The full collection of 2,963 genomes
   is not measured.
3. **The leader rule count is not the cost of `cast name build`.** The build
   compares each genome with all earlier genomes, to fill `within_t`.
4. **The 90% rule hides some pairs.** A pair within `t` that fails the rule is
   in no list, so the report does not see it as a split.
5. **Timing is for one 4-core, 15 GB container.** Other work on the machine
   changes the run time.
