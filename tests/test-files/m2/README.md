# Milestone 2 test files: recombination filter (issue 40)

Written by `python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2`
(Python `random`, seed 40). Used by `cargo test --test feedback_m2`.

## import_a.fa and import_b.fa: one import inside a contig

A is one contig of 5,000 random bases. B is A with 22 substitutions, each to the
next base in ACGT order:

- 2 background SNPs at 0-based offsets 300 and 3,500;
- an import of 20 SNPs at offsets 1,500, 1,540, ..., 2,260 (40 bases apart).

### Expected values, by hand

Sites. With k = 31, the windows are centred at offsets 15 to 4,984: 4,970 sites in
each genome, all single-copy (`cast profile` prints `sites 4970` for both). A SNP at
offset p changes the flanks of the 30 sites centred at p - 15 to p + 15 other than
p, so those 30 sites are not shared. The site at p itself is shared, with
different alleles. The SNPs are more than 30 bases apart, so no site loses its
flanks to two SNPs.

- d = 22.
- n = 4,970 - 22 x 30 = 4,310.

Positions in shared-site order. Between two import SNPs 40 bases apart, 39 sites
lie, and 30 of them are lost, so 9 are shared: the import SNPs are 10 shared sites
apart. Shared sites are counted from 0. A SNP at offset p is shared site
(p - 15) - 30 x (SNPs before p) - 15: the sites centred at 15 to p - 1, less 30 for
each earlier SNP, less the 15 that p itself removes on its near side. So the
background SNP at 300 is shared site 270, the import SNPs are shared sites
s0 = 1,485 - 30 - 15 = 1,440, s1 = 1,450, ..., s19 = 1,630, and the background SNP
at 3,500 is shared site 3,485 - 21 x 30 - 15 = 2,840.

Threshold (SPEC 4 step 3, m = max(1, floor(n / w)), Ant 2026-12-07):

- lambda = 22 / 4,310 x 1,000 = 5.104.
- m = floor(4,310 / 1,000) = 4, so the limit is 1e-3 / 4 = 2.5e-4.
- Poisson(5.104): P(X >= 15) = 2.8e-4 and P(X >= 16) = 8.7e-5, so T = 16.

Windows (w = 1,000 shared sites; one contig, so contig order and strand do not
matter):

- The backward window that ends at import SNP j holds the import SNPs 0 to j
  (the background SNP at 270 is more than 999 sites before s0). It holds j + 1
  differences, so it hits for j >= 15. The union of these windows is
  [s15 - 999, s19].
- The forward window that starts at import SNP j holds the import SNPs j to 19
  (the background SNP at 2,840 is more than 999 sites after s19). It holds 20 - j
  differences, so it hits for j <= 4. The union is [s0, s4 + 999].
- The windows of the 2 background SNPs hold 1 difference each, and miss.
- The masked sites are [s15 - 999, s4 + 999] = [591, 2,479]: 1,889 sites
  (10 x (21 - 2T) + 1,999). They hold all 20 import SNPs and neither
  background SNP.

So d_filtered = 2, n_filtered = 4,310 - 1,889 = 2,421, masked_sites = 1,889,
masked_differences = 20.

### Second check

`python3 tests/test-files/m2/check_with_rescue.py A.castp B.castp` reads the two
profile files that `cast profile` writes and runs `recomb_filter_free` from
`analysis/flank_rescue/rescue.py` on their shared sites. It gives the same values,
in both argument orders. `--thresholds` prints the T table pinned in
`tests/feedback_m2.rs`.
