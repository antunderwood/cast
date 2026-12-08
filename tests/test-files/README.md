# Test files

| Path | Kind | Source | Licence | Generator | What it tests |
| --- | --- | --- | --- | --- | --- |
| `m1/a.fa`, `m1/b.fa`, `m1/c.fa` | synthetic, hand-designed | none (seeded random sequence plus hand-placed features) | as repository | `python3 tests/test-files/m1/make_test_files.py` | milestone 1 site filters, strand, case, contig order, d and n, repeat copy with an ambiguous middle base (c.fa); see `m1/README.md` |
| `m2/import_a.fa`, `m2/import_b.fa` | synthetic, hand-designed | none (seeded random sequence, seed 40, plus hand-placed SNPs) | as repository | `python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2` | milestone 2 recombination filter: one 20-SNP import inside a contig and 2 background SNPs; see `m2/README.md` |

## Simulated set (not stored)

The 70 simulated assemblies of `poc/sim.py` (seed 20261204, 1.23 to 1.38 Mb each) are
not committed. `scripts/record_poc.py` makes them in a temporary folder.
`tests/expected/m1/sim_profiles.tsv` holds the SHA-256 of each input file, so a run
can show that it used the same assemblies.
