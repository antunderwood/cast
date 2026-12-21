# Build provenance check

`compare_builds.sh` runs `cast profile`, `cast dist` and `cast name build` with two or more builds on the same genomes and compares the outputs byte for byte. Build each commit with `cargo build --release` in its own worktree.

Genome lists: `salmonella_40.txt` (masked Salmonella enterica genomes from the PHE 525 set) and `campylobacter_11.txt` (NCBI assemblies). The FASTA files are not in the repository. The dates file gives the snapshot order; any dates in order work. Species code TST is the only code for non-SAL test data.
