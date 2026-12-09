# Milestone 4 expected values (hand-built naming case, issue 58)

| File | Content |
| --- | --- |
| `founder_table.tsv` | founder table (9 founders) of the 10 genomes of `tests/test-files/m4/` in snapshots S1 and S2 (record 0013) |
| `records.jsonl` | one record per genome (10), same run (record 0013) |

The labels, founders, `founds_at` values and anchors in these files are the ones
worked out by hand in `tests/test-files/m4/README.md`. `tests/feedback_m4.rs` checks
them against constants copied from that README, not against these files alone. The
files pin the bytes of the layout (key order, number format), which the README does
not fix.

## How it was made

    D=$(mktemp -d)
    for g in A B C D E F G H I J; do
        cast profile tests/test-files/m4/TEST_$g.fa.gz -o $D/TEST_$g.1.castp
    done
    cast name build --species TST \
        --snapshots tests/test-files/m4/S1.tsv tests/test-files/m4/S2.tsv \
        --profiles $D -o tests/expected/m4/founder_table.tsv \
        --records tests/expected/m4/records.jsonl

Profiles of spec version `cast:1-dev.1`. The output is the same with `--threads` 1, 3
and 8, and when S2 is added in a second run with `--previous` (the feedback test
checks both).
