
# Truth: MUMmer nucmer --maxmatch + delta-filter -1 + show-snps -C


## C. jejuni (cj300): 250 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 86 | 9 [5-11] | 240 [150-330] | 0.0142 | 107 [30-169] | 1328 [710-1972] |
| 6-25 | 82 | 13 [9-22] | 303 [240-420] | 0.0181 | 458 [299-1412] | 1857 [1279-2530] |
| 26-100 | 61 | 51 [33-72] | 781 [560-898] | 0.0482 | 14190 [8554-27914] | 1088 [835-1602] |
| 101+ | 21 | 159 [147-169] | 1594 [1431-1670] | 0.0954 | 66917 [66336-68121] | 2290 [1484-2718] |
| all | 250 | 14 [9-41] | 360 [240-664] | 0.0212 | 472 [150-10443] | 1510 [915-2285] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 220 | 198 (90.0%) | 5 (2.3%) | 4 (1.8%) | 2 (0.9%) | 11 (5.0%) | 119.9 [30.3, 258.2] |
| 6-25 | 864 | 770 (89.1%) | 14 (1.6%) | 48 (5.6%) | 12 (1.4%) | 20 (2.3%) | 131.6 [66.9, 211.1] |
| 26-100 | 3063 | 2599 (84.9%) | 4 (0.1%) | 418 (13.6%) | 19 (0.6%) | 23 (0.8%) | 8.4 [2.6, 17.5] |
| 101+ | 8830 | 6781 (76.8%) | 52 (0.6%) | 1951 (22.1%) | 21 (0.2%) | 25 (0.3%) | 4.6 [3.4, 6.6] |
| all | 12977 | 10348 (79.7%) | 75 (0.6%) | 2421 (18.7%) | 54 (0.4%) | 79 (0.6%) | 18.7 [13.4, 26.7] |

## E. coli (ec150): 250 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 82 | 0 [0-1] | 0 [0-30] | 0.0000 | 362 [157-628] | 6742 [5648-7572] |
| 6-25 | 108 | 1 [0-3] | 30 [0-60] | 0.0006 | 719 [430-1016] | 7768 [6072-9744] |
| 26-100 | 39 | 11 [8-16] | 276 [164-336] | 0.0053 | 2785 [1834-3437] | 8827 [6304-12684] |
| 101+ | 21 | 52 [19-157] | 917 [512-1999] | 0.0174 | 11431 [5159-42412] | 8098 [7444-9358] |
| all | 250 | 2 [0-8] | 30 [0-132] | 0.0006 | 738 [384-1818] | 7426 [5980-9101] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 255 | 217 (85.1%) | 3 (1.2%) | 14 (5.5%) | 0 (0.0%) | 21 (8.2%) | 2526.2 [0.0, 5555.4] |
| 6-25 | 1150 | 990 (86.1%) | 1 (0.1%) | 99 (8.6%) | 6 (0.5%) | 54 (4.7%) | 433.2 [60.7, 1010.1] |
| 26-100 | 2184 | 2003 (91.7%) | 3 (0.1%) | 133 (6.1%) | 9 (0.4%) | 36 (1.6%) | 86.2 [28.0, 174.0] |
| 101+ | 9566 | 8883 (92.9%) | 14 (0.1%) | 553 (5.8%) | 44 (0.5%) | 72 (0.8%) | 17.3 [11.6, 25.2] |
| all | 13155 | 12093 (91.9%) | 21 (0.2%) | 799 (6.1%) | 59 (0.4%) | 183 (1.4%) | 130.3 [87.6, 197.5] |

## E. coli (ec144): 250 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 90 | 0 [0-1] | 0 [0-25] | 0.0000 | 274 [120-471] | 7339 [6836-8050] |
| 6-25 | 98 | 1 [0-2] | 5 [0-42] | 0.0001 | 706 [442-1099] | 8426 [7006-10069] |
| 26-100 | 38 | 8 [4-13] | 126 [99-182] | 0.0025 | 2808 [2241-3828] | 7109 [6275-7742] |
| 101+ | 24 | 21 [16-57] | 510 [406-947] | 0.0099 | 6295 [4792-15286] | 7734 [6799-9437] |
| all | 250 | 1 [0-5] | 28 [0-90] | 0.0005 | 674 [317-2218] | 7602 [6594-9239] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 270 | 237 (87.8%) | 0 (0.0%) | 19 (7.0%) | 0 (0.0%) | 14 (5.2%) | 0.0 [0.0, 0.0] |
| 6-25 | 1014 | 902 (89.0%) | 0 (0.0%) | 77 (7.6%) | 0 (0.0%) | 35 (3.5%) | 0.0 [0.0, 0.0] |
| 26-100 | 2095 | 1945 (92.8%) | 2 (0.1%) | 105 (5.0%) | 6 (0.3%) | 37 (1.8%) | 88.4 [0.0, 207.3] |
| 101+ | 6788 | 6422 (94.6%) | 5 (0.1%) | 303 (4.5%) | 17 (0.3%) | 41 (0.6%) | 14.0 [6.4, 24.6] |
| all | 10167 | 9506 (93.5%) | 7 (0.1%) | 504 (5.0%) | 23 (0.2%) | 127 (1.2%) | 83.8 [44.1, 141.5] |

## Rulings: pairs whose call is changed by the lost SNPs (geometry of the surviving truth SNPs)

"visible" = surviving SNPs that exact CAST can see. A pair is called in when its count is at most t. "indel" restores only the SNPs with an indel in the flank (no SNP in the flank); "SNP" restores only SNPs with another SNP in the flank; "all lost" restores every lost SNP.

| set | t | pairs with visible <= t | still in with all lost SNPs restored | would flip, indel class alone | would flip, SNP class alone | would flip, only with all classes | truth d (filtered) <= t |
|---|---:|---:|---:|---:|---:|---:|---:|
| C. jejuni (cj300) | 2 | 47 | 42 | 2 | 1 | 3 | 42 |
| C. jejuni (cj300) | 5 | 93 | 86 | 3 | 3 | 2 | 86 |
| E. coli (ec150) | 2 | 35 | 29 | 0 | 1 | 5 | 29 |
| E. coli (ec150) | 5 | 104 | 82 | 1 | 12 | 9 | 82 |
| E. coli (ec144) | 2 | 43 | 34 | 0 | 5 | 4 | 34 |
| E. coli (ec144) | 5 | 106 | 90 | 0 | 11 | 5 | 90 |

# Truth: minimap2 -x asm5 --cs, primary alignments

Pairs with repo d at most 100 only.


## C. jejuni (cj300): 230 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 87 | 8 [5-12] | 240 [150-332] | 0.0144 | 90 [30-150] | 1410 [705-2085] |
| 6-25 | 86 | 13 [10-16] | 375 [286-461] | 0.0223 | 384 [270-2398] | 1898 [1298-2706] |
| 26-100 | 57 | 31 [22-37] | 793 [607-920] | 0.0491 | 13883 [8328-24037] | 1200 [946-1643] |
| all | 230 | 12 [8-20] | 360 [240-551] | 0.0216 | 330 [134-6513] | 1508 [965-2188] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 214 | 199 (93.0%) | 9 (4.2%) | 6 (2.8%) | 0 (0.0%) | 0 (0.0%) | 156.0 [67.9, 294.0] |
| 6-25 | 944 | 885 (93.8%) | 11 (1.2%) | 42 (4.4%) | 6 (0.6%) | 0 (0.0%) | 77.7 [36.6, 125.1] |
| 26-100 | 2713 | 2331 (85.9%) | 7 (0.3%) | 369 (13.6%) | 6 (0.2%) | 0 (0.0%) | 6.2 [1.9, 11.8] |
| all | 3871 | 3415 (88.2%) | 27 (0.7%) | 417 (10.8%) | 12 (0.3%) | 0 (0.0%) | 26.7 [16.3, 40.1] |

## E. coli (ec150): 230 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 73 | 3 [1-5] | 49 [13-90] | 0.0009 | 1831 [991-2582] | 7024 [5967-8922] |
| 6-25 | 111 | 4 [2-7] | 60 [32-98] | 0.0012 | 2542 [1814-3935] | 7377 [6118-8892] |
| 26-100 | 44 | 16 [13-20] | 360 [271-458] | 0.0067 | 6074 [4350-7609] | 9326 [6832-13118] |
| 101+ | 2 | 44 [37-50] | 1195 [1000-1390] | 0.0227 | 11386 [10127-12646] | 5503 [2930-8076] |
| all | 230 | 5 [2-9] | 71 [32-143] | 0.0013 | 2576 [1687-4330] | 7523 [6112-9442] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 214 | 182 (85.0%) | 3 (1.4%) | 29 (13.6%) | 0 (0.0%) | 0 (0.0%) | 794.5 [0.0, 1703.5] |
| 6-25 | 1176 | 1013 (86.1%) | 3 (0.3%) | 157 (13.4%) | 0 (0.0%) | 3 (0.3%) | 101.8 [0.0, 225.9] |
| 26-100 | 2519 | 2276 (90.4%) | 7 (0.3%) | 235 (9.3%) | 0 (0.0%) | 1 (0.0%) | 30.8 [12.1, 58.2] |
| 101+ | 296 | 254 (85.8%) | 3 (1.0%) | 38 (12.8%) | 0 (0.0%) | 1 (0.3%) | 41.4 [0.0, 52.0] |
| all | 4205 | 3725 (88.6%) | 16 (0.4%) | 459 (10.9%) | 0 (0.0%) | 5 (0.1%) | 102.6 [52.4, 158.3] |

## E. coli (ec144): 230 pairs

Strata are the truth d after the SPEC 4 filter (the clonal distance). Loss columns are conserved positions of the aligned genome per pair (median [IQR]); "n_exact" is the cast shared-site count.

| truth d (filtered) | pairs | indel events per pair | sites lost, indel only | % of n | sites lost, SNP only | sites lost, edge only |
|---|---:|---:|---:|---:|---:|---:|
| 0-5 | 90 | 1 [0-2] | 0 [0-30] | 0.0000 | 890 [572-1430] | 7596 [7184-8364] |
| 6-25 | 97 | 3 [1-5] | 41 [28-87] | 0.0008 | 2814 [2018-4251] | 8872 [6921-10076] |
| 26-100 | 42 | 13 [9-18] | 318 [236-402] | 0.0062 | 6102 [4534-8079] | 7556 [6618-8349] |
| 101+ | 1 | 20 [20-20] | 600 [600-600] | 0.0118 | 3830 [3830-3830] | 8912 [8912-8912] |
| all | 230 | 3 [1-7] | 34 [0-102] | 0.0007 | 2237 [1040-4298] | 7831 [6952-9436] |

Fate of the truth SNPs that survive the recombination filter (pooled over pairs):

| truth d (filtered) | surviving SNPs | visible to exact CAST | lost: indel in flank only | lost: SNP in flank only | lost: both | lost: block edge | E indel [95% CI] |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-5 | 227 | 202 (89.0%) | 2 (0.9%) | 23 (10.1%) | 0 (0.0%) | 0 (0.0%) | 707.8 [0.0, 2433.6] |
| 6-25 | 1109 | 920 (83.0%) | 5 (0.5%) | 184 (16.6%) | 0 (0.0%) | 0 (0.0%) | 217.6 [46.2, 431.1] |
| 26-100 | 2539 | 2427 (95.6%) | 0 (0.0%) | 112 (4.4%) | 0 (0.0%) | 0 (0.0%) | 0.0 [0.0, 0.0] |
| 101+ | 101 | 101 (100.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0.0 [0.0, 0.0] |
| all | 3976 | 3650 (91.8%) | 7 (0.2%) | 319 (8.0%) | 0 (0.0%) | 0 (0.0%) | 62.2 [19.5, 121.9] |

## Rulings: pairs whose call is changed by the lost SNPs (geometry of the surviving truth SNPs)

"visible" = surviving SNPs that exact CAST can see. A pair is called in when its count is at most t. "indel" restores only the SNPs with an indel in the flank (no SNP in the flank); "SNP" restores only SNPs with another SNP in the flank; "all lost" restores every lost SNP.

| set | t | pairs with visible <= t | still in with all lost SNPs restored | would flip, indel class alone | would flip, SNP class alone | would flip, only with all classes | truth d (filtered) <= t |
|---|---:|---:|---:|---:|---:|---:|---:|
| C. jejuni (cj300) | 2 | 48 | 45 | 3 | 1 | 0 | 45 |
| C. jejuni (cj300) | 5 | 93 | 87 | 3 | 2 | 1 | 87 |
| E. coli (ec150) | 2 | 41 | 30 | 1 | 10 | 0 | 30 |
| E. coli (ec150) | 5 | 88 | 73 | 0 | 15 | 0 | 73 |
| E. coli (ec144) | 2 | 53 | 46 | 0 | 7 | 0 | 46 |
| E. coli (ec144) | 5 | 111 | 90 | 1 | 20 | 0 | 90 |
