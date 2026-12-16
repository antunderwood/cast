# Outbreak query check on the PHE 525 and UK 251 records (issue #93)

Date: 2026-12-16. Issue #93, follow-up of #86, part of spec #81.

Issue #86 could check rule 1 of spec #81 (the query returns every listed pair)
only on the PHE 146 set, because the PHE 525 and UK 251 records of PR 80 no
longer exist. This check rebuilds both sets from their reads and runs the query
on them.

## What this means for outbreak calls

1. **The query returns every pair the records hold, in both directions.** For
   every genome, at every one of the 8 levels, `cast name query` returned every
   genome that the records list within t, every genome of its cluster, and every
   genome that `cast dist` puts within t and that passes the 90% shared-site rule
   of SPEC 7.3. Missed: 0 of 421,458 PHE and 0 of 14,699 UK pair-level checks of
   the listed pairs, 0 of 434,009 and 13,516 same-cluster checks, and the same
   counts again for the `cast dist` arm. This is sensitivity within the set. It
   is not a claim about truth, and it is not a claim about a receiving lab that
   holds only part of the records (see Limits).
2. **The records carry the same distances as a fresh `cast dist` run.** The d
   and n stored in the records agree exactly with `cast dist` for all 89,125 PHE
   and 9,896 UK listed pairs. So the profiles are bound to the right accessions,
   and the pair search of `cast name build` lost no pair.
3. **A genome flagged as mixed is still offered as a candidate.** The UK set has
   3 such genomes (record 0017). A flagged genome never founds a cluster and
   never bridges two clusters, so it holds no label at the fine levels. It keeps
   its lists, and the query returns it: all 15 pairs within 25 SNPs that hold a
   flagged genome came back, at every level, as `listed_within_t`
   (`results/uk251_flagged_pairs.tsv`), among them the known mixed culture
   GCA_008879725.1 at d 0 and 5 from two other isolates. Flagging a mixed sample
   therefore does not hide a close case; it stops that sample joining two
   outbreaks into one. This rests on 3 genomes and 15 pairs.
4. **Nothing close was hidden by the 90% shared-site rule, with room to spare.**
   A pair that shares under 90% of the smaller profile's sites is in no list, so
   the query cannot see it (SPEC 7.3). Over all 168,925 pairs of the two sets,
   70 fail that rule (2 PHE, 68 UK), and none of them is within 25 SNPs. The
   closest pair that comes near the rule shares 94.9% (PHE, within 2 SNPs) and
   97.2% (UK, within 5 SNPs), so no outbreak-range pair sits at the edge. The
   one pair within 250 SNPs that the rule excludes is GCA_009328915.1 and
   GCA_019934395.1, 45 SNPs apart over 3,522,986 shared sites against a smaller
   profile of 4,146,590 (85.0%). Both are flagged mixed, and one has only 50% of
   its bases tested by the reads, so its mask rests on thin coverage. Mixture and
   thin coverage both shrink n, which is the quantity this rule keys on, so the
   genomes the flag is for are the genomes most likely to fall out of lists.
5. **A candidate list in a dominant clone is long.** In the PHE set, which is
   89% one outbreak year, a query returns on average 180 rows per genome at t5
   and 160 at t2, of 525 genomes. At t2, at least 10,686 of 26,973 same-cluster
   pairs (40%) are more than 2 SNPs apart, as SPEC 7.9 warns. The UK set, which
   is a spread of clusters, returns 1.7 and 1.5 rows per genome. So the query
   shortlists; it does not decide. Confirm a candidate by a direct d.
6. **The Salmonella mixture limit flags nothing in a clean national set.** None
   of the 525 PHE S. Enteritidis genomes passed 75 mixed positions per Mb
   (record 0017). The 3 flagged UK genomes are at 437.8, 105.4 and 69.5 per Mb;
   the last is flagged because fewer than half of its bases were tested, not by
   its count.

## Numbers

| Set | Genomes | Flagged mixed | `cast dist` pairs | Listed checks | Same-cluster checks | Within-t checks | Missed |
| --- | --- | --- | --- | --- | --- | --- | --- |
| PHE 525 | 525 | 0 | 137,550 | 421,458 | 434,009 | 421,458 | 0 |
| UK 251 | 251 | 3 | 31,375 | 14,699 | 13,516 | 14,699 | 0 |

A check is one pair at one level, tested in both directions, so the same pair is
counted once at each level it falls within. Within t means `d_filtered` at most t
by `cast dist` and at least 90% of the smaller profile's sites shared.

Pairs within t by `cast dist`, per level (PHE / UK): t250 89,125 / 9,896;
t100 75,549 / 3,629; t50 74,311 / 550; t25 74,307 / 295; t10 46,308 / 145;
t5 39,036 / 87; t2 16,287 / 62; t0 6,535 / 35.

Query rows: 979,082 over the 525 PHE genomes (868,018 same cluster, 96,688
merged group, 10,176 listed within t, 4,200 the query genome itself) and 41,412
over the 251 UK genomes (27,032, 8,606, 3,766, 2,008). Every query answered all
8 levels, and no query reported a listed genome without a record; `check.py`
stops if either fails.

The within-t counts of the PHE set are the same as those of the earlier, separate
run in `../phe_replay/PHE525.md` (t10 46,308; t5 39,036; t2 16,287; t0 6,535).
Two independent 10 hour runs from reads give the same numbers, which is the
determinism the specification asks for.

Tables: `results/` (`<set>_counts.tsv`, `<set>_missed.tsv` (empty),
`<set>_flagged_pairs.tsv`, `<set>_genomes.tsv`).

## Method

- Genomes: the 525 PHE S. Enteritidis of `analysis/phe_replay/results/phe525.tsv`
  and the 251 UKHSA returning-outbreak genomes of `results/uk/uk.tsv`. 5 are in
  both sets, so 771 genomes were masked, and the two sets were built and checked
  apart. The two results are therefore not two independent samples.
- Mask: each assembly masked with its own Illumina reads, as in issue #84
  (bwa 0.7.17, samtools 1.19.2, `cast mask --mixture-limit 75`). 771 of 771, no
  failure. The masked assemblies and the mask reports are kept in the project
  files at `data/phe525-uk251-masked/`, so this 10 hour step need not run again.
- Naming: monthly snapshots, 30 for the PHE set and 74 for the UK set;
  `cast name build --mask-reports` and `cast name merged`.
- Dates: the replay stands the sample date (PHE) or the collection month (UK) in
  for the INSDC first-public date, as `../phe_replay/snapshots.py` does. UKHSA
  BioSamples give the month only, so a UK genome takes the last day of its month,
  and genomes of one UK month are ordered by accession. This changes which genome
  founds a cluster, and so the labels, but it cannot change whether a pair is in
  a list: of any two genomes one comes first, and the later one lists the pair.
  Rule 1 is therefore not sensitive to the date convention.
- Check: `check.py` runs `cast name query --levels 250,100,50,25,10,5,2,0` for
  every genome and tests rule 1 three ways, in both directions.

## How strong this evidence is

`cast dist` and `cast name build` share one distance implementation, so the
`cast dist` arm does not give a second opinion on d. What it does check is that
the build searched every pair and that each record holds the distance a fresh run
gives (point 2 above). The query arm is the test of `cast name query` itself: it
asks whether a pair the records hold is surfaced to a lab asking at that level.

## Limits

- One species and one serovar. S. Enteritidis is a dominant clone, so the
  candidate lists here are wide; a diverse species would behave differently.
- CAST does not solve recombination (SPEC 4 filters, it does not resolve), and it
  is a within-species method.
- The query ran with every record of the set present. A receiving lab that holds
  only part of the records is the case SPEC 7.7 is written for, and this check
  cannot see it: a pair is listed in exactly one of the two records, so a lab
  missing that record loses the pair.
- The mixture claim rests on 3 flagged genomes and 15 pairs, all S. Enteritidis.
- Sensitivity only. Nothing here measures whether a returned candidate is a true
  epidemiological link.

## Reproduce

Work directory outside the repository; about 10 h for the masks on 4 cores, then
about 3 h for the PHE set and 1 h for the UK set.

```
python3 -I make_sets.py WORK                      # phe525.tsv, uk251.tsv, queue.tsv
python3 -I ../m3_dominant_clone/download.py WORK/queue.tsv WORK/asm 8
pixi run --manifest-path ../mixture_calibration/pixi.toml \
    bash mask_all.sh WORK/queue.tsv WORK/asm WORK/out 2
./run_set.sh WORK/phe525.tsv WORK/out WORK/phe525   # rebuild, dist, query check
./run_set.sh WORK/uk251.tsv WORK/out WORK/uk251
```

The pixi environment is `../mixture_calibration/pixi.toml` with its lock file.
`run_set.sh` exits 3 if any pair is missed, and writes them to
`WORK/<set>/check/missed.tsv`; it exits 2 if the inputs are not what they should
be (a genome without a record, a `cast dist` file that is not all the pairs, a
level not answered, a record whose d disagrees with `cast dist`). The files in
`results/` are `WORK/<set>/check/*.tsv` and `WORK/<set>/genomes.tsv`, renamed
with the set in front.

## Notes

- `cast name build` warns about every mask report whose genome is not in that
  month's snapshot. The run gives it one folder for the whole set, so each month
  warns about the other months' genomes. The warnings are noise, not errors.
- The profiles are about 75 MB each, so `cast dist` cannot hold a set at once.
  `dist_blocks.py` cuts the set into blocks of 20 and keeps each block's output,
  so a stopped run goes on from where it stopped.
