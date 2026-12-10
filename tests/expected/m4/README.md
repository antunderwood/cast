# Milestone 4 expected values (hand-built naming case, issue 58)

| File | Content |
| --- | --- |
| `founder_table.tsv` | founder table (9 founders) of the 10 genomes of `tests/test-files/m4/` in snapshots S1 and S2 (record 0013) |
| `records.jsonl` | one record per genome (10), same run (record 0013), with the genomes within `t` of each level (issue 64) |
| `merged_view.tsv` | merged view through bridging genomes of the records above (issue 64, record 0013) |
| `merged_groups.tsv` | chaining report per group of the same view (`--groups`) |
| `merged_joins.tsv` | chaining report per join of two clusters (`--joins`) |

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

    cast name merged --table tests/expected/m4/founder_table.tsv \
        --records tests/expected/m4/records.jsonl -o tests/expected/m4/merged_view.tsv \
        --groups tests/expected/m4/merged_groups.tsv --joins tests/expected/m4/merged_joins.tsv

The genomes within `t`, the merged view and the chaining report are worked out
by hand in `tests/test-files/m4/README.md` ("Genomes within t and the merged
view"). Issue
64 changed `records.jsonl` only by the `within_t` key of each level. This prints
nothing: the file without that key has the bytes of the file before issue 64.

    sed -E 's/,"within_t":\[[^]]*\]//g' tests/expected/m4/records.jsonl |
        cmp - <(git show 172b17c:tests/expected/m4/records.jsonl)

The founder table did not change.

Profiles of spec version `cast:1-dev.1`. The output is the same with `--threads` 1, 3
and 8, and when S2 is added in a second run with `--previous` (the feedback test
checks both). It is also the same with each `--max-profiles-in-memory` from 2 up
(issue 71; `tests/name_memory.rs`).

## Simulated set: second implementation and report (issue 62)

`scripts/name_reference.py` is a second implementation of SPEC 7.3 and 7.5,
written from the spec, records 0004, 0005 and 0013 and spec issue 57 without
reading `src/name.rs`, `tests/feedback_m4.rs` or the expected files above. It reads
snapshot lists, `cast dist` output and site counts, and writes the founder table,
a labels TSV and a report. On the hand-built case it gives the founder table of
`cast name build` byte for byte and the labels of `tests/test-files/m4/README.md`.

`scripts/run_parity.sh SIM_DIR` puts the 60 lab A isolates of `poc/sim.py` (seed
20261204) into 3 snapshots of 20 in the publication order of `truth.json`
(`deposit_order`; the dates and the split are in the script), runs `cast dist` on
all 1,770 pairs, `cast name build` and the script, and then `tests/parity_name.rs`.
The gate: the two founder tables are byte-identical, and for each of the 60 genomes
the label and the founder at each of the 8 levels are the same (tolerance 0).

- `sim_founder_table.tsv`: the founder table of the simulated set (60 founders:
  every genome founds at t0 at least).
- `sim_name_report.tsv`: the report below. Both sides must also equal these files,
  so a change on both sides at once is seen.

### Report, not a gate

Per level, three rules on the same filtered `d`: the leader rule; single linkage
(`poc/cast.py` `priority_names`, priority = the order key); and single linkage
whose links also need the 90% `n` rule of SPEC 7.3 (own code in
`scripts/name_reference.py`, `components`). For each: clusters, **boundary
splits** (pairs with filtered `d <= t` in different clusters at `t`), the same
count among only the pairs that also pass the 90% `n` rule, and the **largest
filtered `d` between two genomes of one cluster**. Reproduce the whole table
from the simulated set with

    scripts/run_parity.sh SIM_DIR
    cat SIM_DIR/name/python_report.tsv

or, once `SIM_DIR/name` exists, in under 1 s with

    python3 scripts/name_reference.py --species TST --dist SIM_DIR/name/dist.tsv \
        --sites SIM_DIR/name/sites.tsv --table /tmp/t.tsv --labels /tmp/l.tsv \
        --report /tmp/r.tsv SIM_DIR/name/S1.tsv SIM_DIR/name/S2.tsv SIM_DIR/name/S3.tsv

The 60 genomes give 1,770 pairs.

Boundary splits, as a fraction of the pairs with filtered `d <= t`:

| t | pairs with d <= t | leader splits | single linkage splits | single linkage with n rule splits |
| --- | --- | --- | --- | --- |
| 250 | 954 | 44 of 954 | 0 of 954 | 0 of 954 |
| 100 | 780 | 39 of 780 | 0 of 780 | 0 of 780 |
| 50 | 780 | 39 of 780 | 0 of 780 | 0 of 780 |
| 25 | 682 | 39 of 682 | 0 of 682 | 0 of 682 |
| 10 | 107 | 47 of 107 | 0 of 107 | 0 of 107 |
| 5 | 37 | 18 of 37 | 0 of 37 | 0 of 37 |
| 2 | 10 | 6 of 10 | 0 of 10 | 0 of 10 |
| 0 | 0 | 0 of 0 | 0 of 0 | 0 of 0 |

The same, counted only among the pairs with filtered `d <= t` that also pass
the 90% `n` rule:

| t | pairs with d <= t passing the n rule | leader splits | single linkage splits | single linkage with n rule splits |
| --- | --- | --- | --- | --- |
| 250 | 948 | 41 of 948 | 0 of 948 | 0 of 948 |
| 100 | 780 | 39 of 780 | 0 of 780 | 0 of 780 |
| 50 | 780 | 39 of 780 | 0 of 780 | 0 of 780 |
| 25 | 682 | 39 of 682 | 0 of 682 | 0 of 682 |
| 10 | 107 | 47 of 107 | 0 of 107 | 0 of 107 |
| 5 | 37 | 18 of 37 | 0 of 37 | 0 of 37 |
| 2 | 10 | 6 of 10 | 0 of 10 | 0 of 10 |
| 0 | 0 | 0 of 0 | 0 of 0 | 0 of 0 |

Clusters and the largest filtered `d` inside one cluster:

| t | leader clusters | single linkage clusters | with n rule | leader max d | single linkage max d | with n rule max d |
| --- | --- | --- | --- | --- | --- | --- |
| 250 | 14 | 13 | 13 | 335 | 335 | 335 |
| 100 | 22 | 21 | 21 | 32 | 32 | 32 |
| 50 | 22 | 21 | 21 | 32 | 32 | 32 |
| 25 | 22 | 21 | 21 | 32 | 32 | 32 |
| 10 | 33 | 24 | 24 | 13 | 26 | 26 |
| 5 | 45 | 36 | 36 | 7 | 12 | 12 |
| 2 | 56 | 52 | 52 | 2 | 3 | 3 |
| 0 | 60 | 60 | 60 | 0 | 0 | 0 |

Reading it:

- Single linkage has no boundary split by construction: a pair within `t` is
  always in one component. With the `n` rule on its links, a pair within `t`
  that passes the rule is always in one component, so the second table is 0
  for it by construction too. Its cost is chaining and merging as data grow,
  which this one fixed set does not show.
- Only 6 of the 954 pairs within t250 fail the 90% `n` rule (list them with the
  second command below). They are bridged by other pairs, so the `n` rule on the
  links changes no single linkage cluster here.
- Every leader split at t250 to t25 comes from one genome. OB12 fails the 90% `n`
  rule against the t250 founder L1_bg1 (`n` = 1,084,105, 0.884 of the smaller
  profile of 1,226,310 sites; filtered `d` = 145), so it founds at t250 and every
  finer level, and no later genome joins it at any level. Every pair of OB12
  with a genome within `t` is then a split: 44 of the 44 leader splits at t250,
  39 of 39 at t100 to t25, 11 of the 47 at t10, 3 of the 18 at t5 and 2 of the
  6 at t2. 41 of OB12's 44 split pairs at t250 pass the `n` rule. So the splits
  come from the leader rule, which compares OB12 with its first candidate only:
  single linkage with the same `n` rule keeps OB12 in one cluster through those
  41 pairs.
- At t10 and t5, the leader rule cuts chaining: the largest `d` in one cluster is
  13 and 7 against 26 and 12, at the price of 47 of 107 and 18 of 37 split pairs.
- 60 genomes in one simulation with uniform clonal mutation say nothing about the
  rates in a real dominant clone (issue 55). The simulated accessory genome is
  large (40 segments of 3 to 30 kb on a 1 Mb backbone), so gene content alone
  can take a pair of one lineage below the 90% rule.

Commands for the numbers above that are not in the report file. Each runs on
`SIM_DIR/name` after `scripts/run_parity.sh SIM_DIR`; `h` gives the profile hash
of an accession.

    h() { awk -F'\t' -v x="$1" '$1==x{print $3}' SIM_DIR/name/S?.tsv; }

OB12 against L1_bg1 (`n`, filtered `d`, smaller site count, fraction):

    awk -F'\t' -v a=$(h TST_OB12.1) -v b=$(h TST_L1_bg1.1) \
        'FNR==NR{s[$1]=$2; next} ($2==a&&$3==b)||($2==b&&$3==a){m=s[a]<s[b]?s[a]:s[b]; printf "n %d, d_filtered %d, smaller %d, n/smaller %.3f\n",$5,$7,m,$5/m}' \
        SIM_DIR/name/sites.tsv SIM_DIR/name/dist.tsv

The pairs within t250 that fail the 90% `n` rule (prints 6 hash pairs):

    awk -F'\t' 'FNR==NR{s[$1]=$2; next} FNR>1 && $7<=250 {m=s[$2]<s[$3]?s[$2]:s[$3]; if (10*$5 < 9*m) print $2, $3, $5, $7}' \
        SIM_DIR/name/sites.tsv SIM_DIR/name/dist.tsv

Per level: pairs within `t`, leader splits, and leader splits that involve OB12
(`c` is the column of the founder at `t` in `python_labels.tsv`, 3 for t250 to
10 for t0):

    c=3; for t in 250 100 50 25 10 5 2 0; do
        awk -F'\t' -v t=$t -v c=$c 'FNR==NR{f[$2]=$c; a[$2]=$1; next} FNR>1 && $7<=t {w++; if (f[$2]!=f[$3]) {s++; if (a[$2]=="TST_OB12.1"||a[$3]=="TST_OB12.1") o++}} END{print t, w+0, s+0, o+0}' \
            SIM_DIR/name/python_labels.tsv SIM_DIR/name/dist.tsv
        c=$((c+1))
    done

OB12 is alone in its t250 cluster:

    awk -F'\t' '$3=="TST_OB12.1"' SIM_DIR/name/python_labels.tsv
