# Nanopore platform check for CAST

Date: 2026-12-05. Design decisions by Ant (thread "Test CAST with Nanopore reads"). Plan: `docs/scoping/2026-12-05-nanopore-check.md`. Lab log: `LOG.md`.

## Question

Can a lab that has only Oxford Nanopore (ONT) reads make a CAST profile that agrees with an Illumina profile of the same DNA? Two things matter for outbreak work:

1. **False SNPs.** A substitution error in an assembly enters `d` directly. At a 5 SNP threshold, the two genomes of a pair together can afford about 1 or 2 errors.
2. **Lost sites.** The SPEC 7.2 mask turns doubtful bases into N. Each N removes the 31 sites whose windows cover it. Fewer shared sites (`n`) means less resolution.

## Material

Hall et al. 2024 (eLife 98300). 14 isolates, 14 species, one isolate per species. ONT R10.4.1 and Illumina MiSeq reads come from the same DNA extract. The truth is the authors' curated hybrid assembly (Trycycler with ONT reads, then Polypolish and Pypolca with Illumina reads, with manual review).

- ONT: simplex reads, Dorado sup v4.3.0 model; reads of 1 kb or longer and mean Q10 or higher; Rasusa to 100x and 30x (seed 42); Flye 2.9.7; Medaka 1.11.3 with the `r1041_e82_400bps_sup_v4.3.0` model.
- Illumina: Shovill 1.4.2 (SPAdes 3.15.5), default settings.
- Mask: own reads mapped to own assembly (minimap2 for ONT, BWA-MEM for Illumina). The profile builder is `poc/cast.py`. SKA2 0.5.1 gives an independent check.

## Main findings

1. **After the mask, ONT profiles had no false SNPs in any of the 14 species, at 100x and at 30x.** Every shared site carried the truth allele (Table 1). Before the mask, ONT assemblies carried 0 to 22 substitution errors per genome at 100x and 0 to 49 at 30x. Errors concentrated in *E. coli*, *C. jejuni*, *C. lari* and *S. dysgalactiae*. The mask is therefore not optional for ONT. Without it, two ONT genomes of the same strain could differ by tens of SNPs.

2. **The ONT errors are partly systematic.** In *C. jejuni*, 33 of 38 distinct error sites lie in the motif TTCRGG (or its reverse complement CCYGAA). This pattern fits a methylation motif that the basecaller misreads, but the methyltransferase is not confirmed. In *E. coli*, 20 of 22 errors at 100x lie in one region of about 70 kb (2.91 to 2.98 Mb). The cause is not confirmed; a repeat or a prophage is possible. None of the *E. coli* errors is in the Dcm motif (CCWGG). Of 229 distinct error sites in all species, 14 are in CCWGG, and 13 of these are in *S. dysgalactiae*. Errors at 100x and at 30x overlap little (0 of 22 shared in *E. coli*, 11 of 20 in *C. jejuni*).

3. **Illumina assemblies also carry errors, and the mask as written does not remove all of them.** Shovill assemblies had 0 to 29 errors before the mask (*M. tuberculosis* 29, *S. dysgalactiae* 22, *S. pyogenes* 17). After the mask, 18 errors stayed in 5 isolates (*S. pyogenes* 10). In *S. pyogenes*, the Illumina reads carry the truth base at all 10 sites. At the 3 sites checked against the assembly, every read disagreed with the assembly base. The reads agree with each other, so the major-allele rule passes these bases. A rule that asks "do at least 90% of reads carry the assembly base?" removes all of them. It costs at most 344 sites per profile (0.02% or less). This is a property of the short-read assembler, not of the platform. It matters because the founders under record 0004 are short-read genomes.

4. **The ONT mask costs sites, and the cost depends on depth.** The fraction of truth sites kept after the mask was:

   | Arm | Median | Range |
   | --- | --- | --- |
   | ONT 100x | 93.6% | 72.5 to 96.5% |
   | ONT 30x | 81.9% | 56.6 to 88.7% |
   | Illumina | 98.8% | 95.0 to 99.7% |

   The lowest values are *K. pneumoniae* KPC2. Only 74x of ONT reads were available for this isolate, so its "100x" arm is 74x. The masked bases are where ONT reads disagree with each other, not where the consensus is wrong. In *K. variicola* AJ292 at 100x, 62% of masked bases failed because of deletions in the reads and 38% because of substitutions; 43% were next to a homopolymer of 4 or more. None failed for low depth (`scripts/mask_reasons.py`). Thus the lost sites are not random. They cluster in homopolymers and other noisy contexts. Two ONT labs will lose similar regions, and an ONT and an Illumina lab will share fewer sites than two Illumina labs.

5. **In a mixed pair, the ONT genome sets `n`.** ONT 100x against Illumina kept 95.2 to 99.7% of the smaller profile, so every pair passes the 90% `n` rule of record 0004. With the agreement rule, `d` was 0 in all 13 pairs at both depths (Table 2).

6. **The mask can create false SNPs.** If the mask hides one copy of a two-copy repeat, the other copy then passes the single-copy filter. Two labs can then compare different copies. This gave 5 false SNPs in AJ292, and 36 against 17 summed over 13 isolates (Table 3). Ant chose to run the single-copy filter on the unmasked assembly as the primary analysis. Record 0007 proposes this for the SPEC, together with the agreement rule.

## What this means for CAST

- An ONT-only lab with R10.4.1 sup reads, Flye and Medaka, and the corrected mask, produced the same alleles as Illumina in these 14 species. On this evidence, the `ont-only` flag marks a loss of sites, not a risk of false SNPs. It is Ant's decision whether to change the founder ban or the flag (SPEC 7.2).
- The price is resolution. At 30x an ONT profile loses about one site in five. A pair at `d` = 3 then rests on fewer shared sites, and the record must show that `n`. SPEC already requires `n` with `d`; this study shows that `n` differs by platform.
- The 0.90 threshold is strict for ONT read noise. A rule that ignores deletions in the reads, or a lower threshold for ONT, could recover sites. That needs a test against truth before any change. It is not tested here.
- This check does not replace VALIDATION study 3 (three labs, replicate runs). It removes the main reason to expect failure.

## Limits

1. **The truth is not independent of these reads.** The authors built it from the same ONT reads (structure) and the same Illumina reads (bases). Agreement with truth is therefore biased upwards for both platforms, most of all for structure. ONT against Illumina is the fairer comparison, and it gives the same answer here.
2. **One isolate per species, from well-grown reference strains with high-quality DNA.** There are no outbreak pairs. Routine lab DNA and lower read quality will do worse.
3. **One basecaller model (sup v4.3.0) and one Medaka model.** The Medaka bacterial methylation model was not available here (its download host is blocked), so the motif errors in finding 2 come from the general model. Newer models (Dorado v5) are likely better.
4. *S. aureus* BPH2947 has no public Illumina reads from the same extract, so it has ONT against truth only.
5. Reads for the ATCC strains were taken from the start of each run (about 300x streamed, then subsampled). Their read N50 is short (1.9 to 3.1 kb for *E. coli*, *Salmonella* and *Vibrio*).
6. The PoC is the profile builder, not the Rust implementation. SKA2 agreed with the PoC in 120 of 134 comparisons. In the other 14, SKA2 was 1 to 4 SNPs higher. This is expected, because SKA2 keeps repeat sites that CAST drops.
7. CAST is a within-species method. This check says nothing about recombination.

## Tables

`results/tables.md` holds Tables 1 to 4. `scripts/tables.py` makes them from `results/comparisons.tsv` and `results/errors.tsv`.

## Reproduce

Tools: `env/*.lock.txt` (micromamba explicit locks: `asm`, `shovill`, `medaka1`) and `env/medaka1.pip.txt`. The Medaka 1.11.3 wheel is `medaka-1.11.3-cp39-cp39-manylinux_2_28_x86_64.whl` from PyPI (SHA-256 d223ee994a1b9201910919aecd306ee40bd3486456c7c491f949e8fb75f3caef), installed with `numpy<1.24`.

```
export ONT_ROOT=/path/to/work TOOLS=/path/to/micromamba
mkdir -p $ONT_ROOT/{meta,reads,truth} && cp -r analysis/nanopore/scripts $ONT_ROOT/ && cp analysis/nanopore/meta/* $ONT_ROOT/meta/
# truth assemblies: the GCA accessions in meta/samples.tsv, from NCBI, into $ONT_ROOT/truth/<GCA>.fna.gz
$ONT_ROOT/scripts/fetch_all.sh          # download, verify, retry
$ONT_ROOT/scripts/run_all.sh            # assemble, mask, compare
$ONT_ROOT/scripts/ska_check.sh $(tail -n +2 $ONT_ROOT/meta/samples.tsv | cut -f1) > results/ska.tsv
python3 analysis/nanopore/scripts/tables.py   # from analysis/nanopore
```

Wall time on 4 CPUs: about 15 to 30 minutes per isolate, about 6 hours in total.
