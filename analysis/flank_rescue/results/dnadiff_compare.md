# Exact CAST and R2 against MUMmer dnadiff

Written by `compare_dnadiff.py`. dnadiff substitutions are from the 1-to-1 alignment in uniquely aligned sequence. Counts in brackets are by count, not by position, because R2 has no traceback.

## Where each dnadiff substitution falls

| Pair | dnadiff subs | same locus as CAST (site or R2 bracket) | dnadiff pairs another B position | outside CAST compared space |
|---|---:|---:|---:|---:|
| M. tuberculosis H37Rv vs H37Ra | 160 | 147 | 0 | 13 |
| M. tuberculosis H37Rv vs CDC1551 | 1,630 | 1,182 | 128 | 320 |
| E. coli K-12 MG1655 vs W3110 | 7 | 7 | 0 | 0 |
| S. aureus N315 vs Mu50 | 1,168 | 900 | 14 | 254 |

## Agreement at the same locus

Found: dnadiff substitutions at the same locus that the method also counts. Extra: method calls that dnadiff does not report at that locus.

| Pair | same-locus dnadiff subs | exact found | R2 found | exact extra (of exact d) | R2 extra (of R2 d) | R2 brackets with equal count |
|---|---:|---|---|---|---|---|
| M. tuberculosis H37Rv vs H37Ra | 147 | 82 (55.8%) | 142 (96.6%) | 1 (83) | 12 (154) | 9 of 13 |
| M. tuberculosis H37Rv vs CDC1551 | 1,182 | 937 (79.3%) | 1,154 (97.6%) | 3 (940) | 16 (1,170) | 64 of 78 |
| E. coli K-12 MG1655 vs W3110 | 7 | 7 (100.0%) | 7 (100.0%) | 0 (7) | 0 (7) | 0 of 0 |
| S. aureus N315 vs Mu50 | 900 | 287 (31.9%) | 896 (99.6%) | 9 (296) | 74 (970) | 77 of 87 |

Causes of each disagreement: `results/diagnose_dnadiff.txt`.

