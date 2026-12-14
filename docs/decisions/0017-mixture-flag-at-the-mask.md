# 0017. Flag a mixed culture at the read mask; a flagged genome does not found or bridge, and keeps a label

- Status: accepted (Ant, 2026-12-14); the mixture limit is open until the calibration ticket
- Date: 2026-12-14
- Deciders: Ant
- Kind: scientific

## Context

In the UK returning-outbreak replay (`analysis/phe_replay/UK_RETURNS.md`, section 4),
one genome (GCA_008879725.1) had 495 assembly positions where 20% to 80% of reads
did not carry the assembly base (depth 20 or more, base quality 20 or more;
`mixcheck.sh`). Its two
neighbours had 161 and 76. The read mask (SPEC 7.2, record 0007) removed the mixed
positions, but the sites that were left matched both strains. The genome was 0 SNPs
from one lineage and 5 SNPs from another; the two lineages were 465 SNPs apart. The
merged view (issue 64) and the nearest-neighbour rule joined the two lineages through
this genome. The leader rule kept them apart.

Ant (2026-12-07): mixed samples are a lab problem; flag them at the mask step, not in
the profile. Ant (2026-12-14): keep the leader label, use the bridges view as the
outbreak tool at t2 and t5, and add a mixture flag at the mask.

The mask is a Python script in `analysis/` today, not part of `cast`.

## Options considered

Where the mask lives:

1. `cast mask` in Rust reads the `samtools mpileup` output of the isolate's own reads on
   its own assembly (chosen). bwa and samtools stay external standard tools.
2. Keep the mask as a script; conflicts with "do not ship Python".
3. The lab declares the flag; no common rule between labs.

What the flag does:

1. The genome does not found a cluster and does not bridge two clusters; it keeps a
   label (chosen).
2. Flag only, no effect on labels or the merged view.
3. Refuse to name the genome.

## Decision

`cast mask` applies the agreement mask of record 0007 and counts mixed positions: a
position with at least 20 reads of base quality 20 or more (deletions not counted),
where the fraction of those reads that do not carry the assembly base is from 0.20
to 0.80. This is the rule of `mixcheck.sh`, not the fraction of the second most
common base: the two agree at every two-allele position that includes the assembly
base; where no read carries the assembly base (an assembly error, or an IUPAC code
in the assembly) the position is not mixed (Ant, 2026-12-14, issue 83 review). It
reports mixed positions per Mb of tested positions.
Above the mixture limit, the genome carries the flag `mixed` in its record.

A genome with the flag `mixed` is not eligible to found a cluster. It follows SPEC 7.3
steps 2 and 3. Where it would found, its label stops at the last level it joined. The
merged view and the outbreak query list it, but never join two clusters through it.

The mixture limit is set per species by a calibration study and fixed by the spec
version. Until then, the count is reported and no genome is flagged.

### How `cast name` gets the flag (Ant, 2026-12-14, issue 85)

- `cast name build` and `cast name assign` take `--mask-reports DIR`. The report of a
  genome is `DIR/<accession>.mask.tsv`. For `cast name assign`, the accession of a
  private isolate is the file stem of its profile, so its report is
  `DIR/<stem>.mask.tsv`.
- `cast name` makes the flag again from the counts of the report
  (`mixed_positions` and `positions_tested`) and the mixture limit of the species.
  The limit is fixed in the code for each species code, as part of the spec version.
  `cast name` does not use the `flag` and `mixture_limit` columns of the report. If
  the `flag` column differs from the flag that `cast name` makes, it writes a
  warning, and uses its own flag. Thus two labs that use the same spec version give
  the same flag to the same report, whatever `--mixture-limit` they gave to
  `cast mask`.
- No real species has a limit yet. With `--mask-reports`, `cast name` refuses a
  species that has no limit. Thus no released binary flags a genome. The test
  species `TST` has a limit (1,000 mixed positions per Mb tested) only in a test
  build (the cargo feature `test-limits`), as spec issue 81 section 4 asks.
- With `--mask-reports`, every new genome of the run must have a report. If one or
  more have none, the run is refused, and the error lists them all. A genome that
  comes from earlier records (`--previous-records`, or the `--records` of
  `cast name assign`) keeps the flag of its record.
- A flagged genome keeps its list of genomes within t at all 8 levels. At a level
  below its cut, its founder is null. A link to or from a flagged genome joins
  nothing. Each entry of a flagged genome in a list says `"mixed":true`, so a node
  that does not hold the record of that genome still does not join through it
  (record 0013).
- A flagged private isolate that would found keeps its provisional part. Its label
  is not published, so the reason to cut a public label does not apply.

## Consequences

- A mixed culture can no longer join two lineages in the merged view.
- A mixed genome still has a type that a lab can report, at the levels it joined.
- A minor strain of 10% to 20% is masked but rarely counted. The mask removes the
  positions where the minor strain differs from the assembly base. This removes true
  differences to the minor lineage; it does not add SNPs. A minor strain under 10%
  is usually neither masked nor counted: the assembly base is then usually the base
  of the major strain.
- Until a species has a calibrated limit, `--mask-reports` cannot be used for it.
- Tests: a hand-written pileup with a known count; a hand-built 50:50 mixed genome
  that founds nothing and bridges nothing; byte-identical labels of every other genome.
