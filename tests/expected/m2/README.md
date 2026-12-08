# Milestone 2 expected values (recombination filter, issue 42)

| File | Content |
| --- | --- |
| `sim_filtered.tsv` | d, n, d_filtered, n_filtered, masked_sites and masked_differences for every pair of the 60 lab A assemblies of `poc/sim.py` (seed 20261204), from the Python F1 filter |

## How it was made

    scripts/run_parity.sh SIM_DIR
    cp SIM_DIR/recomb_reference.tsv tests/expected/m2/sim_filtered.tsv

`scripts/run_parity.sh` profiles the 60 lab A assemblies with `cast profile` into
`SIM_DIR/castp`, and `scripts/recomb_reference.py` runs `recomb_filter_free` from
`analysis/flank_rescue/rescue.py` (F1, w = 1000, alpha = 1e-3) on every pair of
those profile files. Made with Python 3 and numpy 2.5.3 (the pin of the parity
workflow), with profiles of spec version `cast:1-dev.1`.

## How independent the check is

The values come from the Python F1 code, written before milestone 2 for the
flank-rescue study. It shares no code with `src/recomb.rs`. It reads the profile
files that the Rust tool wrote, so the two share the profiles (the sites, alleles
and positions); the profiles are checked against the PoC separately
(`tests/expected/m1/sim_profiles.tsv`, tests/parity_poc.rs). The threshold `T`
differs in method: Python uses the platform `exp`, Rust a fixed sum (SPEC 4
step 3). They agree on every pair here.

`tests/parity_recomb.rs` checks that the Python output of a run equals this
file byte for byte, and that the Rust values equal it with tolerance 0. The
accuracy gate in that test uses the simulation truth (`pan` in truth.json), not
this file.

## When to record again

A change that changes a profile (a new spec version, issue 31) changes these
values. Record them again with the commands above, in the same change.

## Limit of this check

The Python code reads the profile files that the Rust code writes. The PoC digest
check covers the site identifiers and alleles, not the contig index and offset of
each site. So on the simulated set, this check does not test that the positions are
right. The hand-built pairs in `tests/test-files/m2/` test the positions.
