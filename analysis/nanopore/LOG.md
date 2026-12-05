# Lab log: Nanopore platform check

Plan: `docs/scoping/2026-12-05-nanopore-check.md`. Report: `README.md`. Record: `docs/decisions/0007-mask-after-single-copy-and-agreement-rule.md` (proposed).

## 2026-12-05: Design (Ant, one decision card per question)

1. ONT-only support: decide after the data. The check is a measurement, not a gate.
2. Dataset: Hall et al. 2024, all 14 species.
3. ONT pipeline: Flye plus Medaka, arms at 100x and 30x.
4. Illumina pipeline: Shovill (SPAdes).
5. Profile builder: `poc/cast.py` (unchanged), SKA2 as an independent check.
6. Grades per isolate after the mask: `d` of 2 or less good, 3 to 5 grey, over 5 fail; shared site fraction 95% or more.
7. Commit plan, scripts and results together when the run ends.

## 2026-12-05: Data

- Run accessions from ENA (BioProjects PRJNA1087001 and PRJNA1042815), `meta/runs.tsv`. Truth assemblies from NCBI, accessions in `meta/samples.tsv`.
- ATCC strains: simplex sup v4.3.0 and the 2023-09 Illumina run are in PRJNA1042815.
- *S. aureus* BPH2947: no public Illumina run from the same extract in ENA or SRA. ONT against truth only.
- *K. pneumoniae* KPC2: 74x of ONT reads after filters, so the "100x" arm is 74x.
- ONT reads were streamed and cut at about 300x. Proxy drops truncated some streams. `scripts/verify_reads.py` checks base counts and Illumina byte sizes, and `fetch_all.sh` retries. One file (ATCC-10708) had damaged records from a broken stream. `scripts/fq_resync.py` kept 1,874,555 well-formed records (1.44 Gb) and dropped 2 lines.

## 2026-12-05: Tools (deviations from the plan)

- Medaka 2.3.0 cannot download the sup v4.3.0 model (GitHub is blocked by the network policy). Medaka 1.11.3 from PyPI ships this model, so it was used instead (env `medaka1`, `numpy<1.24` for TensorFlow 2.10).
- SPAdes 3.15.5 fails under Python 3.13 (no `distutils`). Shovill runs in a separate env with Python 3.11.

## 2026-12-05: Pilot (K. variicola AJ292)

- About 30 minutes wall time on 4 CPUs.
- Finding: the literal mask order (mask, then single-copy filter) turned 2-copy repeats into false single-copy sites. That gave 5 false SNPs between ONT and Illumina. Ant chose (17:48 UTC) the single-copy filter on the unmasked assembly as the primary analysis (`uniqfirst` in `compare.py`). The literal order is still reported (`mask`).

## 2026-12-05: Full run and a post hoc mask rule

- All 14 isolates assembled by 22:00 UTC.
- After the first comparison, residual Illumina errors were inspected (*S. pyogenes* RDH275). Every read disagreed with the assembly base, but the major-allele rule passed the base. **Post hoc addition:** a second mask rule (`uniqfirst_ref`, "at least 90% of reads carry the assembly base") was added after this result was seen. All masks were recomputed from the same assemblies. Both rules are reported. Ant has not yet decided on the second rule.
- SKA2 check: 120 of 134 comparisons equal to the PoC. In the other 14, SKA2 is 1 to 4 higher (it keeps repeat sites).
- Mask causes in AJ292 ONT 100x (`scripts/mask_reasons.py`): 10,118 deletion-driven, 6,322 substitution-driven, 0 low depth; 7,029 within 5 bp of a homopolymer of 4 or more.
