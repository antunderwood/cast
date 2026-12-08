# Recombination filter: sensitivity to w and alpha (issue 43)

A report, not a gate. Spec issue 39, independent check 4.

## How to reproduce

```
scripts/run_parity.sh SIM_DIR                    # simulated set, profiles, truth
scripts/sensitivity_recomb.sh SIM_DIR OUT_DIR    # this table: 1,603 s on 4 cores
```

`sensitivity_recomb.sh` runs `cast dist --window W --alpha ALPHA` on the 60 lab A
profiles of `poc/sim.py` (seed 20261204) for each cell. `score_sensitivity.py`
scores filtered `d` against the simulated truth (`pan`) and writes `table.tsv`
(copied here). As a spot check, the Python reference filter
(`scripts/recomb_reference.py`, F1) runs at w = 250 with alpha = 0.01 and at
w = 2,000 with alpha = 1e-4. It gives the same values as `cast dist` on all 1,770
pairs at both cells.

Pairs: lab A pairs with at most 50 true SNPs. Recombinant (77 pairs): either isolate
carries one of the 2 simulated imports, OB05 (15 kb) or OB17 (15 kb), both from
L3_bg0. One pair holds both. Clonal (703 pairs): neither does. Error = `d` minus
truth. Over means a SNP too many (a risk of a false split); under means a SNP too
few (a risk of a false link). "Pairs changed" counts pairs where filtered `d` is
not `d`.

## Recombinant pairs, all 77

| w | alpha | set | pairs | exact | mean abs error | max over | max under | pairs changed |
|---|---|---|---|---|---|---|---|---|
| NA | NA | unfiltered | 77 | 0.0% | 103.078 | 204 | 0 | 0 |
| 250 | 0.01 | recombinant | 77 | 37.7% | 16.909 | 35 | 1 | 77 |
| 250 | 0.001 | recombinant | 77 | 1.3% | 17.662 | 35 | 0 | 77 |
| 250 | 0.0001 | recombinant | 77 | 1.3% | 23.649 | 63 | 0 | 77 |
| 500 | 0.01 | recombinant | 77 | 46.8% | 1.532 | 3 | 1 | 77 |
| 500 | 0.001 | recombinant | 77 | 46.8% | 1.532 | 3 | 1 | 77 |
| 500 | 0.0001 | recombinant | 77 | 46.8% | 1.727 | 17 | 1 | 77 |
| 1000 | 0.01 | recombinant | 77 | 87.0% | 0.130 | 0 | 1 | 77 |
| 1000 | 0.001 | recombinant | 77 | 93.5% | 0.065 | 1 | 1 | 77 |
| 1000 | 0.0001 | recombinant | 77 | 53.2% | 0.468 | 1 | 1 | 77 |
| 2000 | 0.01 | recombinant | 77 | 87.0% | 0.130 | 0 | 1 | 77 |
| 2000 | 0.001 | recombinant | 77 | 87.0% | 0.130 | 0 | 1 | 77 |
| 2000 | 0.0001 | recombinant | 77 | 87.0% | 0.130 | 0 | 1 | 77 |

## Recombinant pairs, by the isolate with the import

The 77 pairs come from 2 import events, so the mean over 77 pairs hides which
import the filter finds.

| w | alpha | set | pairs | exact | mean abs error | max over | max under | pairs changed |
|---|---|---|---|---|---|---|---|---|
| NA | NA | OB05 (unfiltered) | 38 | 0.0% | 88.579 | 89 | 0 | 0 |
| NA | NA | OB05+OB17 (unfiltered) | 1 | 0.0% | 204.000 | 204 | 0 | 0 |
| NA | NA | OB17 (unfiltered) | 38 | 0.0% | 114.921 | 115 | 0 | 0 |
| 250 | 0.01 | OB05 | 38 | 76.3% | 0.421 | 2 | 1 | 38 |
| 250 | 0.01 | OB05+OB17 | 1 | 0.0% | 35.000 | 35 | 0 | 1 |
| 250 | 0.01 | OB17 | 38 | 0.0% | 32.921 | 33 | 0 | 38 |
| 250 | 0.001 | OB05 | 38 | 2.6% | 1.947 | 4 | 0 | 38 |
| 250 | 0.001 | OB05+OB17 | 1 | 0.0% | 35.000 | 35 | 0 | 1 |
| 250 | 0.001 | OB17 | 38 | 0.0% | 32.921 | 33 | 0 | 38 |
| 250 | 0.0001 | OB05 | 38 | 2.6% | 1.947 | 4 | 0 | 38 |
| 250 | 0.0001 | OB05+OB17 | 1 | 0.0% | 63.000 | 63 | 0 | 1 |
| 250 | 0.0001 | OB17 | 38 | 0.0% | 44.316 | 47 | 0 | 38 |
| 500 | 0.01 | OB05 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 500 | 0.01 | OB05+OB17 | 1 | 0.0% | 3.000 | 3 | 0 | 1 |
| 500 | 0.01 | OB17 | 38 | 0.0% | 2.974 | 3 | 0 | 38 |
| 500 | 0.001 | OB05 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 500 | 0.001 | OB05+OB17 | 1 | 0.0% | 3.000 | 3 | 0 | 1 |
| 500 | 0.001 | OB17 | 38 | 0.0% | 2.974 | 3 | 0 | 38 |
| 500 | 0.0001 | OB05 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 500 | 0.0001 | OB05+OB17 | 1 | 0.0% | 17.000 | 17 | 0 | 1 |
| 500 | 0.0001 | OB17 | 38 | 0.0% | 3.000 | 4 | 0 | 38 |
| 1000 | 0.01 | OB05 | 38 | 79.0% | 0.210 | 0 | 1 | 38 |
| 1000 | 0.01 | OB05+OB17 | 1 | 100.0% | 0.000 | 0 | 0 | 1 |
| 1000 | 0.01 | OB17 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 1000 | 0.001 | OB05 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 1000 | 0.001 | OB05+OB17 | 1 | 0.0% | 1.000 | 1 | 0 | 1 |
| 1000 | 0.001 | OB17 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 1000 | 0.0001 | OB05 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 1000 | 0.0001 | OB05+OB17 | 1 | 0.0% | 1.000 | 1 | 0 | 1 |
| 1000 | 0.0001 | OB17 | 38 | 13.2% | 0.868 | 1 | 1 | 38 |
| 2000 | 0.01 | OB05 | 38 | 79.0% | 0.210 | 0 | 1 | 38 |
| 2000 | 0.01 | OB05+OB17 | 1 | 100.0% | 0.000 | 0 | 0 | 1 |
| 2000 | 0.01 | OB17 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 2000 | 0.001 | OB05 | 38 | 79.0% | 0.210 | 0 | 1 | 38 |
| 2000 | 0.001 | OB05+OB17 | 1 | 100.0% | 0.000 | 0 | 0 | 1 |
| 2000 | 0.001 | OB17 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |
| 2000 | 0.0001 | OB05 | 38 | 79.0% | 0.210 | 0 | 1 | 38 |
| 2000 | 0.0001 | OB05+OB17 | 1 | 100.0% | 0.000 | 0 | 0 | 1 |
| 2000 | 0.0001 | OB17 | 38 | 94.7% | 0.053 | 0 | 1 | 38 |

## Clonal pairs, 703

| w | alpha | set | pairs | exact | mean abs error | max over | max under | pairs changed |
|---|---|---|---|---|---|---|---|---|
| NA | NA | clonal (unfiltered) | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 250 | 0.01 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 250 | 0.001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 250 | 0.0001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 500 | 0.01 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 500 | 0.001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 500 | 0.0001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 1000 | 0.01 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 1000 | 0.001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 1000 | 0.0001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |
| 2000 | 0.01 | clonal | 703 | 91.9% | 0.137 | 0 | 4 | 19 |
| 2000 | 0.001 | clonal | 703 | 94.2% | 0.064 | 0 | 3 | 2 |
| 2000 | 0.0001 | clonal | 703 | 94.5% | 0.056 | 0 | 1 | 0 |

## What it means for outbreak calls

1. **Defaults (w = 1,000, alpha = 1e-3).** 93.5% of the recombinant pairs are
   exact and none is more than 1 SNP away from the truth, for both imports. No
   clonal pair changes.
2. **w = 250.** The filter finds the OB05 import (every pair within 4 SNPs) but
   not the OB17 import: those 38 pairs stay 33 SNPs over, or 44 at alpha = 1e-4.
   Why only OB17 fails is not traced. An isolate with such an import stays far
   from its outbreak (a false split).
3. **w = 500.** OB05 pairs are almost all exact; OB17 pairs are 3 SNPs over.
4. **w = 1,000, alpha = 1e-4.** `T` is higher, and most OB17 pairs are 1 SNP away
   from the truth (13% exact).
5. **w = 2,000.** Both imports are found, but the filter also changes clonal
   pairs: 19 of 703 at alpha = 1e-2 (up to 4 SNPs under) and 2 at alpha = 1e-3
   (up to 3 under). A clonal SNP removed is a risk of a false link.
6. Before any filter, 5.5% of clonal pairs are already 1 SNP under the truth
   (the "clonal (unfiltered)" row). The filter does not cause those.

## Limits

- There are 2 import events, so the effective sample is 2, not 77. A difference
  of a few pairs between cells is not robust.
- The simulator places clonal SNPs uniformly. Real outbreak pairs (`n` about 1.2
  million, `T` = 3 at the defaults) can have clusters of clonal SNPs, which the
  filter masks (SPEC 4, issue 45). So the clonal rows understate the false-link
  risk.
- Both imports are 15 kb from a lineage about 1.7% divergent. This table says
  nothing about short imports or imports from near relatives (issue 45).
- The defaults were set before this table (SPEC 4) but were first checked on this
  simulator, so the table is not an independent test of them.
- Values of w and alpha other than the defaults are for study. Names and clusters
  (milestones 3 to 5) are to use the defaults.

