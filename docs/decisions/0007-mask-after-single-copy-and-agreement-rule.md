# 0007. Apply the single-copy filter to the unmasked assembly, and mask bases that the reads do not support

- Status: accepted (Ant, 2026-12-05: part 1 at 17:48 UTC, part 2 at 23:20 UTC)
- Date: 2026-12-05
- Deciders: Ant
- Kind: scientific

## Context

SPEC 7.2 makes every published profile go through a per-base mask. The mask sets a base to N when read depth is under 10 or the major-allele fraction is under 0.90. Then SPEC 2.3 discards every window that holds an N. SPEC 2.3 also discards a site whose identifier occurs more than once "in that genome". The spec does not say if that count uses the masked or the unmasked sequence. `poc/cast.py` counts on the masked sequence.

The Nanopore platform check (`analysis/nanopore/`, 14 isolates from Hall et al. 2024) found two defects. Both add false SNPs that neither genome has.

1. **Mask order.** When the mask sets one copy of a two-copy repeat to N, the other copy passes the single-copy filter. Two labs can mask different copies and then compare paralogous loci. In *K. variicola* AJ292, 5 of 6 differences between the masked ONT and masked Illumina profiles were such paralog pairs (each flank occurs twice in the truth genome). Over 13 isolates, ONT 100x against Illumina gave a summed `d` of 36 in the literal order and 17 with the single-copy filter first (`analysis/nanopore/results/tables.md`, Table 3).
2. **Major-allele rule.** The rule tests if the reads agree with each other, not if they agree with the assembly. An assembly base that every read contradicts passes the mask. In *S. pyogenes* RDH275, 10 Shovill (SPAdes) assembly bases differed from truth after the mask. At all 10, the Illumina reads mapped to truth carry the truth base without exception. At the 3 sites checked against the assembly itself, every read (19 to 29 per site) disagreed with the assembly base, so the major-allele fraction was 1.0 and the mask kept the base.

## Options considered

1. Keep the literal order and the major-allele rule: no change, but false SNPs enter `d` on both platforms.
2. Single-copy filter on the unmasked assembly, then drop sites whose window holds a masked base: removes the paralog artefact. It drops only the sites that the mask made falsely single-copy.
3. Option 2, plus mask a base when fewer than 90% of reads carry the assembly base (the agreement rule): removes residual consensus errors too. It cost at most 344 sites per profile here (0.02% or less).

## Decision

Option 3.

- SPEC 2.3: "The single-copy filter counts site identifiers in the assembly before the per-base mask. The mask then removes sites; it never makes a site single-copy."
- SPEC 7.2: "every base with depth under 10, or where fewer than 90% of the reads that cover the base carry the assembly base, is set to N."

Part 2 (agreement rule) was added after the results were seen (see `analysis/nanopore/LOG.md`). A second dataset, such as VALIDATION study 3, should confirm it.

## Consequences

- With option 3, all 14 ONT assemblies (100x and 30x) and all 13 Illumina assemblies gave `d` = 0 against truth at every shared site.
- `poc/cast.py` stays as reference behaviour. The Rust implementation must count copies before the mask. A conformance test needs a two-copy repeat with one copy masked.
- The mask now needs the pileup and the assembly base. Both are already present in the mask step.
- It does not fix the cost of the ONT mask in sites (see the study report). That is a separate question.

## Note, 2026-12-19: implementation

The counting order is implemented: `profile_assembly_masked` counts identifiers on the
unmasked assembly and then drops the sites whose window holds a base the mask removed,
and `cast profile ASSEMBLY --masked-assembly MASKED.fa` takes the mask from the masked
FASTA that `cast mask` writes (the bases that became N and were not N in the assembly),
so `cast mask` is unchanged. Record 0011 counted a copy with one ambiguous base; this
counts a copy whatever number of bases the mask removed from it, which closes the case
of two or more masked bases in one window. Without `--masked-assembly` the profile is
byte for byte the same as before. Conformance test: `tests/mask_order.rs` (a 200 base
genome with a 61 base repeat, three masked bases in one copy; the literal order lets
the other copy in, the new order does not; masking either copy gives profiles that
agree at every shared site). A masked FASTA given as the assembly, without the unmasked
one, is still counted as it stands, which is the defect of the literal order; the
pipeline must pass both files. The 13-isolate K. variicola AJ292 regression (summed d at
100x of 17 or lower) was not run: the ONT and Illumina files are not in this repository
or the project folder.
