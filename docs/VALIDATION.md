# Validation plan

The simulation in `poc/` is a sanity check, not evidence. Five studies would settle
whether CAST works, ordered by how cheaply they could kill it.

## 1. Concordance with established SNP addresses

Take a *Salmonella* or STEC collection already addressed in SnapperDB. Compute CAST
distances on the same isolates.

Report: Spearman correlation of distances, and the adjusted Wallace coefficient in
both directions between SNP address clusters at t5, t10, t25 and CAST clusters at
matched thresholds. Repeat against EnteroBase HierCC and chewieSnake hashes.

Benchmark: Deneke et al. reported adjusted Wallace 0.922 and 0.968 for hashed cgMLST
against SNPs. Materially below that is a problem.

## 2. Reference-swap experiment on real data

Run one real outbreak collection through SnapperDB against three or four references
at varying distance. Count pairs that cross the operational threshold depending only
on the reference.

This needs no new method and is the most persuasive single figure available. Do it
first if only one study is possible.

## 3. Platform and pipeline ring trial

The same DNA extracts sequenced on Illumina, ONT super-accuracy and a hybrid,
processed by three laboratories under their own QC, each publishing a CAST profile.

Metrics and targets:

| Metric | Target |
| --- | --- |
| Self-distance between replicates | 0 to 2 SNPs |
| Shared site fraction between labs | over 99% |
| Max change in distance to a fixed reference panel | under 3 SNPs in the outbreak range |

This is where CAST either survives or does not. A split k-mer is destroyed by a single
flank error, so platform error rate affects site recovery more than allele accuracy,
and systematically different platforms will share systematically different site sets.
Hall et al. 2024 found Illumina and ONT fail in opposite ways, which makes this the
highest-risk untested assumption in the design.

This study also produces the conformance suite the spec needs.

## 4. Recombination stress test

Species: *Salmonella* Typhimurium, *E. coli* ST131, *Klebsiella pneumoniae*,
*S. pneumoniae*, *Campylobacter jejuni*.

Compare the pairwise filter with Gubbins on a whole-population alignment. Measure the
fraction of Gubbins-detected recombinant regions the pairwise test recovers, and the
fraction of genuine clonal SNPs it wrongly removes.

Expectation to be tested, not assumed: holds for *Salmonella* and *Listeria*, degrades
badly for *S. pneumoniae* and *Campylobacter*.

## 5. Federated simulation at scale

Partition 50,000 to 100,000 public genomes among ten simulated nodes with staggered
deposition.

Check: identical names from identical index unions; labels never change within a
spec version (SPEC 7.3); end-to-end
query latency; candidate set size in a dominant clone such as *Salmonella*
Enteritidis, where sketch filtering will be least selective.

## 6. Nomenclature checks (decision records 0004 to 0006, 0015)

- False-exclusion rate of a third-genome bound (former SPEC 7.7 exclusion). Done in
  `analysis/m4_exclusion_species` (issue 61): the bound gave false exclusions at t2
  and t5, so public data only flags candidates (record 0015).
- Effect of plasmid sites on `d` for outbreak pairs.
- Label stability across snapshots when INSDC records change after a cut-off (late
  read links, suppression).
- Provisional ONT mask: `d` between ONT-only and short-read records of the same
  isolates (part of study 3).

## Benchmark material

- FDA and NCBI benchmark datasets with curated truth.
- TreeToReads (McTavish et al. 2017) for simulation with controllable reference
  distance.
- Published outbreaks with epidemiological truth independent of sequencing.
- The 2026 *M. tuberculosis* reference-free clustering preprint as a comparator,
  noting it used only simulated reads.

## Abandonment criteria

Stop and reconsider the design if any of these hold:

- self-distance between platforms exceeds about 5 SNPs after QC;
- shared site fraction between labs falls below 95%;
- the recombination filter removes more than a few percent of genuine clonal SNPs;
- concordance with SnapperDB addresses falls below adjusted Wallace 0.85 in a
  well-behaved species.

## Results from the proof of concept, for reference

Simulated population: 60 isolates, three lineages, 40-isolate outbreak, IS repeats,
hypervariable loci, accessory gain and loss, indels, two 15 kb recombination imports,
fragmented assemblies, and a second "lab" assembly for ten isolates.

| Measure | Result |
| --- | --- |
| Exact distance, clonal pairs under 50 SNPs (n = 703) | 94.5%, never overcalling |
| Recombinant pairs, filter off then on | mean error 103 then 1.0 |
| Cross-lab self-distance | exactly 2, the injected errors |
| Cross-lab shared sites | 99.5 to 99.7% |
| Reference pipelines, exact vs shared-content truth | 14.5 to 27.7% |
| Pairwise ARI between three references at t10 | 0.58 to 0.81 |
| Clonal pairs crossing t10 differently by reference | 4.0% (45 of 1,128) |
| Nomenclature outcomes over 100 random orders | 1, versus 100 for greedy |

Caveat that must travel with these numbers: part of the gap between CAST and the
reference pipelines is definitional, because reference pipelines target core-only
differences and CAST targets shared-content differences. Against a core-only truth the
reference pipelines score 28 to 34%. The finding that survives that objection is the
disagreement *between* references.
