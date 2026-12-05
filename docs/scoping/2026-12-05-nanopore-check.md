# CAST Nanopore platform check: study plan

Date: 2026-12-05. Decisions by Ant in thread "Test CAST with Nanopore reads".

## Question

Does an ONT-only CAST profile give the same `d` and `n` as an Illumina profile of the
same DNA? This is a measurement, not a gate. Ant decides the status of ONT-only
records after the data (SPEC 7.2 keeps the `ont-only` flag and the founder ban until then).

## Data

Hall et al. 2024, eLife 98300. 14 isolates, 14 species. ONT and Illumina come from the
same DNA extract.

| Item | Source |
| --- | --- |
| ONT reads | Simplex, R10.4.1, Dorado sup v4.3.0 model (`*-simplex-dna_r10.4.1_e8.2_400bps_sup@v4.3.0`, or `*_2023-09_nanopore_sup_v4.3.0` for ATCC strains) |
| Illumina reads | MiSeq (`*-illumina`, or `*_2023-09_illumina` for ATCC strains) |
| Truth | The authors' curated hybrid assemblies, GCA_045287905, GCA_045287955, GCA_045288005, GCA_045288035, GCA_045288145, GCA_045345275, GCA_045345325, GCA_045345375, GCA_045345455, GCA_045345565, GCA_045345655, GCA_045689445, GCA_045689455, GCA_045689465 |
| BioProjects | PRJNA1087001, PRJNA1042815 |

The ATCC strains use the 2023-09 Illumina run because the ONT sup v4.3.0 run is also from 2023-09.

## Arms

1. **ONT 100x**: reads filtered (length 1000 bp or more, mean Q10 or more, as Hall 2024), Rasusa to 100x (seed 42), Flye `--nano-hq`, Medaka 1.11.3 with the `r1041_e82_400bps_sup_v4.3.0` model. Medaka 2.x cannot fetch this model here (GitHub is blocked by the network policy), so I use the 1.11.3 PyPI wheel, which ships the model. This matches the Medaka release current when these reads were basecalled.
2. **ONT 30x**: the same, Rasusa to 30x.
3. **Illumina**: Shovill (SPAdes) with default settings. Note: the Shovill default subsamples to 150x, not 100x.
4. **Truth**: hybrid assembly as deposited, no mask.

The large ONT files (up to 15 GB) are streamed and cut to about 300x before filtering. Read order in a run is roughly random over the genome, but this is a small departure from Hall's full-file subsampling.

## Data notes

- *S. aureus* BPH2947 has no public Illumina reads from the same extract. It gets ONT vs TRUTH only.
- *K. pneumoniae* KPC2 has about 76x of raw ONT sup reads. Its 100x arm uses all reads that pass the filter.

## Mask (SPEC 7.2)

Each assembly gets its own reads mapped back. Bases with depth under 10 or a major-allele fraction under 0.90 become N.

- Illumina: BWA-MEM.
- ONT (provisional ONT mask): minimap2 `-ax map-ont`.

The SPEC says the spec version pins the aligner but does not name one yet. These choices are mine.

## Profiles and comparisons

- Primary builder: `poc/cast.py` `profile()` and `compare()`, called from a study script. `poc/` stays unchanged.
- Independent check: SKA2 (`ska build -k 31`, `ska distance`). SKA2 keeps repeats that CAST drops, so small differences are expected. Large ones point to a bug.
- Per isolate, report `d` and `n` for: ILL vs TRUTH, ONT100 vs TRUTH, ONT30 vs TRUTH, ONT100 vs ILL, ONT30 vs ILL. Report each with and without the mask.
- Shared site fraction = `n` / size of the smaller profile (the same rule as the nomenclature `n` test).
- For each ONT error, record its sequence context. Check Dcm (CCWGG) and other methylation motifs, and homopolymer proximity.

## Grades (per isolate, after the mask)

| Grade | Rule |
| --- | --- |
| Good | `d` ≤ 2 |
| Grey | `d` 3 to 5 |
| Fail | `d` > 5 (the VALIDATION abandonment criterion) |

Shared site fraction must be 95% or more.

## Known limits

1. **Truth is not independent.** The hybrid truth used these same ONT reads for structure and these same Illumina reads for polishing. ILL vs TRUTH `d` is therefore biased low. ONT vs ILL is the fairer platform comparison.
2. One isolate per species, so no outbreak pairs. Errors of two isolates add in a real pair, so a pair `d` from two ONT records is roughly twice the per-genome error.
3. One basecaller version (sup v4.3.0). Newer models (v5) are likely better. No re-basecalling, because there is no GPU.
4. Lab quality is good here (ATCC strains, high depth). Routine labs will do worse.
5. Within-species method only. This study says nothing on recombination.

## Compute

Assembly and Medaka on CPU are the heavy steps. The run starts after the mapping study ends (about 16:30 UTC 2026-12-05). I time one isolate first and give an estimate before the full run.
