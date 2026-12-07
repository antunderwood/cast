# Lab log: flank rescue design study

Question (Ant, 2026-12-05 23:22 UTC): find an algorithm that overcomes the SKA and CAST loss of sites when SNPs or indels fall in the flanking sequence.

Scope set by the thread: design options with trade-offs, prior art, a prototype of the strongest candidate against the PoC on simulated genomes with clustered SNPs and indels, recovered d against truth, modest compute, no commit without asking.

## 2026-12-05: Setup

- Repo state: main at cf700c6. Work in `analysis/flank_rescue/`, not in `poc/` (CLAUDE.md: port from the PoC, do not extend it).
- Environment: Python 3.13.18, numpy 2.5.3. No other packages. 4 CPUs; runs use 1 or 2 processes.
- Baseline check: `check_units.py` reproduces the 2026-12-04 review cluster examples with `poc/cast.py` site encoding: SNPs at [5000] d=1 n=19940; [5000, 5010] d=0 n=19929; [5000, 5016] d=2 n=19925; [5000, 5005, 5010] d=0 n=19929.

## 2026-12-05: Design choices fixed before the runs

- Anchors: exact CAST shared sites. A bracket is a pair of shared sites that are adjacent in A's order and in B's order, on one contig in each genome, with the same relative strand.
- Gap comparison (R2): equal length with at most 2 mismatches is counted directly. Otherwise a global alignment with affine gaps: cost 10 per mismatch, 12 per gap event, 3 per gap column (BWA-MEM scores rewritten as a global cost). Lowest cost, then fewest substitutions, then fewest gap events.
- Caps: gap at most 1,000 bases in either genome; length difference at most 50; at most 20% substitutions over aligned columns; a gap with N and unequal lengths is skipped.
- Comparators: R1 (andi-like, equal-length gaps only, no alignment) and R3 (tolerant names: flanks within Hamming distance 1 or 2, unique in both directions).
- Recombination filter: SPEC 4 with the union mask of decision record 0002, run on all compared positions (exact sites plus rescued columns).

## 2026-12-05: Runs

- `python3 check_units.py`: all pass (port check against `cast.profile`, alignment against a brute-force aligner on 300 random cases, symmetry and strand independence of the alignment, review examples, orientation and contig order).
- `python3 scenarios.py results/scenarios.tsv`: 68 scenarios x 3 seeds = 204 rows, 2 min 35 s. Every row symmetric.
- `python3 scenarios.py results/scenarios_asm5.tsv asm5`: cost sensitivity (minimap2 asm5-like costs 40, 78, 7), 35 scenarios x 3 seeds = 105 rows. Every row symmetric.
- `python3 ../../poc/sim.py DATA` then `python3 poc_population.py DATA results`: PoC population, lab A pairs with truth <= 2,000 plus 60 seeded far pairs, plus every lab B copy against every lab A isolate. 2 processes.
- `python3 check_invariants.py DATA results/invariants.json`: symmetry, self-distance, determinism and contig orientation on 20 PoC pairs and 32 isolates.

## Findings logged as they came

- Cost trade-off (post hoc, from the scenario tables): default costs recover 89.4% of adjacent 3-base changes and 70.4% of 4-base changes, because two 1-base gaps can cost the same as three mismatches. asm5-like costs recover 100% of both, but count 535 false SNPs for 240 insertion-plus-deletion pairs 2 bp apart (default costs: 238) and 587 at 4 bp (default: 41). Default kept: it adds fewer SNPs that did not happen.
- Side finding (post hoc, from `check_invariants.py`): the SPEC 4 filter as written depends on contig orientation and contig order. With B's contigs reverse-complemented and reordered, filtered (d, n) changed in 7 of 20 pairs (exact and R2). Raw d and n did not change. A variant that scans forward and backward windows inside each contig (`recomb_filter_free`) is in `rescue.py` for test.

## 2026-12-06: Filter follow-up (after the PoC run)

- Post hoc, from `results/poc_pairs.tsv`: R2 filtered `d` was worse than exact filtered `d` on pairs with a recombinant (85.7% vs 93.5% equal to truth; one pair over by 12). The lab B copy of OB05 moved exact filtered `d` by up to 16 (truth 11: 11 from lab A, 27 from lab B). `summarise.py` now prints these breakdowns.
- `python3 diagnose_filter.py DATA` (output in `results/diagnose_filter.txt`): three causes. (1) SPEC 4 step 5 drops windows that cross a contig end. (2) The scan runs forward in each genome's contig order (the side finding above). (3) The expected count per window counts the imports themselves: OB05 against OB17, 0.19 (exact) vs 0.90 (R2) per 1,000 sites, threshold 6 vs 9.
- Added `recomb_filter_iter` (F2: F1 plus a background rate estimated again from unmasked sites until the threshold stops falling). Chosen after the diagnosis above, so this is a post hoc design, tested on pair sets fixed before the run: `check_filter.py` sets R (all 77 recombinant pairs), X (OB05 lab B copy, 39 pairs), C and M (seeded samples of 60), F (the 60 far pairs of `poc_population.py`).
- `python3 check_filter.py DATA results` (7 min) and `... F` (3 min). F1 removed the cross-lab change of exact CAST (1 to 2, the injected errors). F2 removed the R2 over-count and made exact and R2 identical on all 77 recombinant pairs, at the cost of one true SNP masked next to the OB05 import in 6 pairs. No change on C or M. On F, filtered d / truth stayed 0.478 (exact) and 0.640 (R2); mean absolute error moved by at most 7.
- `python3 check_invariants.py DATA results/invariants.json` re-run with F2: symmetric, deterministic and orientation-free in 20 of 20 pairs. Earlier invariant numbers reproduced.
- `check_units.py` gained a synthetic filter check (F1 masks the dense cluster only; F2 masks both; both symmetric).

## 2026-12-07: Real genomes, first pass

- Ant chose "Check real genomes first" on the 2026-12-06 card: compare R2 with MUMmer dnadiff on public closed-genome pairs. The session permission check blocked the MUMmer install (apt, and a Bioconda package download). I asked Ant again on 2026-12-07.
- Pairs fixed before the run, chromosomes only: *M. tuberculosis* H37Rv (NC_000962.3) against H37Ra (NC_009525.1) and against CDC1551 (NC_002755.2); *E. coli* K-12 MG1655 (NC_000913.3) against W3110 (NC_007779.1); *S. aureus* N315 (NC_002745.2) against Mu50 (NC_002758.2). Downloaded from NCBI E-utilities on 2026-12-07. Checksums in `results/real_pairs_inputs.tsv`.
- `python3 -I real_pairs.py REAL results` (about 2 min): `results/real_pairs.md`. A second run gave the same values.
- Post hoc, descriptive only: after the first run I added the count and median gap of brackets with the same sequence in both genomes, to support one sentence in the README.
- `compare_dnadiff.py` is written before any dnadiff output exists. `check_units.py` section 6 tests it on a synthetic pair with known edits. It passes. With 2 truth SNPs removed from the truth file, it reports both (negative control, run once, not kept in the file).
- `rescue.py`: `bracket_rescue` and `compare_all` gained an optional per-bracket detail output. The default output does not change.

## 2026-12-07: R2 against MUMmer dnadiff

- Ant chose "Install MUMmer 4.0.1 from Bioconda here" on the 2026-12-07 card. I downloaded Bioconda `mummer4-4.0.1-pl5321h9948957_0.tar.bz2` into the session scratch folder (SHA-256 6fcd9dfd78487a2ffc9e5ade93c51115cf5ca62a5e1b64e7265606583cd5d05d, as in the channel index), extracted it, and replaced the install-prefix placeholder in `dnadiff` as conda does. No system change. nucmer 4.0.1, DNAdiff 1.3, run with the system perl 5.38.2 (the package asks for perl 5.32).
- dnadiff with default settings on the 4 pairs of `real_pairs.py` (about 5 s per pair). Reports in `results/dnadiff/`. Then `show-snps -rlTH` on each `.1delta` for the diagnosis.
- `python3 -I compare_dnadiff.py REAL DD results`: `results/dnadiff_compare.md`. The script and its unit check were written before any dnadiff output existed. After the first run I added the "same locus" and "agreement" summary tables (post hoc, descriptive; the per-pair TSV did not change), and split the code into a classify step and a summary step (same output).
- `python3 -I diagnose_dnadiff.py REAL DD`: `results/diagnose_dnadiff.txt`. Post hoc by design: the cause rule (not aligned, other B copy, repeat, alignment, in that order) was written after I saw the disagreements. Gene labels come from the NCBI feature tables of H37Rv and N315.
- Checked by hand: the N315 bracket with 35 R2 gap events holds 45 extra Mu50 bases in 40 small insertions (dnadiff agrees: indels only), so it is not a DP fault. The prophage at 2.01 to 2.05 Mb in N315 carries scn, sak, phage structural genes and an integrase (feature table).
- The first line of each saved report names the input files; I replaced the scratch folder path there with `REAL/`. Nothing else in the reports changed.
