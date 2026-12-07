# Exact CAST and R2 on public closed genomes

Written by `real_pairs.py`. Chromosomes only. No truth: compare with MUMmer dnadiff before any claim about accuracy.

## Inputs

| Accession | Description | Length (bp) | Non-ACGT | Single-copy sites |
|---|---|---:|---:|---:|
| NC_000913.3 | Escherichia coli str. K-12 substr. MG1655, complete genome | 4,641,652 | 0 | 4,523,400 |
| NC_000962.3 | Mycobacterium tuberculosis H37Rv, complete genome | 4,411,532 | 0 | 4,312,179 |
| NC_002745.2 | Staphylococcus aureus subsp. aureus N315, complete sequence | 2,814,816 | 0 | 2,719,511 |
| NC_002755.2 | Mycobacterium tuberculosis CDC1551, complete sequence | 4,403,837 | 175 | 4,313,423 |
| NC_002758.2 | Staphylococcus aureus subsp. aureus Mu50, complete sequence | 2,878,529 | 0 | 2,793,789 |
| NC_007779.1 | Escherichia coli str. K-12 substr. W3110, complete sequence | 4,646,332 | 0 | 4,516,883 |
| NC_009525.1 | Mycobacterium tuberculosis H37Ra, complete sequence | 4,419,977 | 0 | 4,317,957 |

## Unfiltered values, (A, B) order

| Pair | exact n | exact d | R2 n | R2 d | added by R2 (ungapped, gapped) | indel events | unresolved brackets | unresolved bases |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| M. tuberculosis H37Rv vs H37Ra | 4,304,639 | 83 | 4,357,943 | 154 | 71 (39, 32) | 51 | 44 | 65,005 |
| M. tuberculosis H37Rv vs CDC1551 | 4,249,077 | 940 | 4,322,153 | 1,170 | 230 (133, 97) | 269 | 109 | 99,697 |
| E. coli K-12 MG1655 vs W3110 | 4,515,768 | 7 | 4,568,758 | 7 | 0 (0, 0) | 6 | 54 | 77,162 |
| S. aureus N315 vs Mu50 | 2,688,478 | 296 | 2,731,522 | 970 | 674 (427, 247) | 123 | 40 | 101,213 |

Unresolved brackets by reason (long: gap over 1,000 bp; sv: length difference over 50 bp; N: ambiguous base; divergent: over 20% substitutions):

| Pair | ungapped | gapped | long | sv | N | divergent | longest unresolved (bp) | same sequence in A and B (median gap, bp) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| M. tuberculosis H37Rv vs H37Ra | 1,870 | 37 | 38 | 6 | 0 | 0 | 9,523 | 1,863 (3) |
| M. tuberculosis H37Rv vs CDC1551 | 3,469 | 226 | 46 | 51 | 11 | 1 | 8,165 | 3,413 (15) |
| E. coli K-12 MG1655 vs W3110 | 1,504 | 5 | 50 | 4 | 0 | 0 | 6,812 | 1,504 (5) |
| S. aureus N315 vs Mu50 | 1,873 | 50 | 24 | 13 | 0 | 3 | 25,820 | 1,801 (15) |

## Filtered d (n), (A, B) order

| Pair | exact SPEC 4 (0002) | exact F1 | exact F2 | R2 SPEC 4 (0002) | R2 F1 | R2 F2 |
|---|---:|---:|---:|---:|---:|---:|
| M. tuberculosis H37Rv vs H37Ra | 72 (4,302,532) | 72 (4,301,039) | 72 (4,301,039) | 75 (4,348,297) | 75 (4,342,402) | 75 (4,342,402) |
| M. tuberculosis H37Rv vs CDC1551 | 923 (4,246,852) | 923 (4,245,225) | 923 (4,245,225) | 1,025 (4,309,618) | 1,025 (4,303,547) | 1,006 (4,298,083) |
| E. coli K-12 MG1655 vs W3110 | 7 (4,515,768) | 7 (4,515,768) | 7 (4,515,768) | 7 (4,568,758) | 7 (4,568,758) | 7 (4,568,758) |
| S. aureus N315 vs Mu50 | 188 (2,672,879) | 188 (2,670,660) | 188 (2,670,660) | 203 (2,703,938) | 203 (2,699,886) | 202 (2,698,713) |

## Checks: swapped pair and B reverse-complemented

Keys that differ from the (A, B) value (`none` = all of: exact_d, exact_n, R2_d, R2_n, R2_indel_events, R2_sub_ungapped, R2_sub_aligned, R2_unresolved_bases, exact_fd, exact_fn, R2_fd, R2_fn, exact_ffd, exact_ffn, R2_ffd, R2_ffn, exact_ifd, exact_ifn, R2_ifd, R2_ifn).

| Pair | (B, A) | (A, reverse complement of B) |
|---|---|---|
| M. tuberculosis H37Rv vs H37Ra | none | exact_fn,R2_fn |
| M. tuberculosis H37Rv vs CDC1551 | none | exact_fn,R2_fn |
| E. coli K-12 MG1655 vs W3110 | none | none |
| S. aureus N315 vs Mu50 | none | exact_fn,R2_fn |

Run time per comparison (s): M. tuberculosis H37Rv vs H37Ra AB 14.2, M. tuberculosis H37Rv vs H37Ra BA 14.7, M. tuberculosis H37Rv vs H37Ra A_rcB 12.3, M. tuberculosis H37Rv vs CDC1551 AB 14.1, M. tuberculosis H37Rv vs CDC1551 BA 12.7, M. tuberculosis H37Rv vs CDC1551 A_rcB 12.6, E. coli K-12 MG1655 vs W3110 AB 12.1, E. coli K-12 MG1655 vs W3110 BA 12.4, E. coli K-12 MG1655 vs W3110 A_rcB 11.8, S. aureus N315 vs Mu50 AB 8.0, S. aureus N315 vs Mu50 BA 9.5, S. aureus N315 vs Mu50 A_rcB 9.8
