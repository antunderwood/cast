# Test files

| Path | Kind | Source | Licence | Generator | What it tests |
| --- | --- | --- | --- | --- | --- |
| `m1/a.fa`, `m1/b.fa`, `m1/c.fa` | synthetic, hand-designed | none (seeded random sequence plus hand-placed features) | as repository | `python3 tests/test-files/m1/make_test_files.py` | milestone 1 site filters, strand, case, contig order, d and n, repeat copy with an ambiguous middle base (c.fa); see `m1/README.md` |
| `m2/import_a.fa`, `m2/import_b.fa` | synthetic, hand-designed | none (seeded random sequence, seed 40, plus hand-placed SNPs) | as repository | `python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2` | milestone 2 recombination filter: one 20-SNP import inside a contig and 2 background SNPs; see `m2/README.md` |
| `m4/TEST_A.fa.gz` to `m4/TEST_J.fa.gz`, `m4/S1.tsv`, `m4/S2.tsv` | synthetic, hand-designed | none (seeded random sequence, seed 20261209, plus substitutions at chosen slots) | as repository | `python3 tests/test-files/m4/make_name_genomes.py tests/test-files/m4` (the snapshot lists are written by hand) | milestone 4 leader rule, labels and anchors: 10 genomes in 2 snapshots; see `m4/README.md` |
| `outbreak/asm.fa`, `outbreak/asm.pileup`, `outbreak/asm.q20.pileup` | synthetic, hand-designed | none (hand-written assembly of 36 bases and read groups per position) | as repository | `python3 tests/test-files/outbreak/make_pileup.py tests/test-files/outbreak` | `cast mask`: agreement mask (SPEC 7.2) and mixed-position count (record 0017) on 36 hand-counted positions; see `outbreak/README.md` |
| `outbreak/mixed/TEST_M.fa.gz`, `outbreak/mixed/S1.tsv`, `outbreak/mixed/mask_reports/` | synthetic, hand-designed from `m4` | none (masked 50:50 mix of TEST_J and TEST_B; mask reports hand-written) | as repository | `python3 tests/test-files/outbreak/mixed/make_mixed_genome.py tests/test-files/outbreak/mixed` | mixture flag (record 0017, spec #81 rules 8 and 9): a flagged genome founds nothing and bridges nothing; hand-worked labels in `outbreak/mixed/README.md` |

## Simulated set (not stored)

The 70 simulated assemblies of `poc/sim.py` (seed 20261204, 1.23 to 1.38 Mb each) are
not committed. `scripts/record_poc.py` makes them in a temporary folder.
`tests/expected/m1/sim_profiles.tsv` holds the SHA-256 of each input file, so a run
can show that it used the same assemblies.
