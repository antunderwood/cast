# Milestone 2 test files: recombination filter (issues 40 and 41)

Written by `python3 tests/test-files/m2/make_import_pair.py tests/test-files/m2`
(Python `random`, seed 40). Used by `cargo test --test feedback_m2`. Every file
of issue 41 is built from the same A (`import_a.fa`) and B (`import_b.fa`); only
the contig breaks, order and strand, or the SNPs, change.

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

## Issue 41: contig ends, strand, order, small d and the floor of T

All pairs below have A = `import_a.fa`, one contig of 5,000 bases. Offsets are
0-based, in import_b.fa coordinates. k = 31, so a site needs 15 bases on each side
inside its contig: a contig of L bases has L - 30 sites, centred at 15 to L - 16.
A break of B at offset x makes two contigs [0, x) and [x, 5,000) and loses the 30
sites centred at x - 15 to x + 14. `cast profile` prints the site count of each
file: 4,940 for cut_b.fa, 4,910 for reorder_b.fa, 4,970 for the others.

The shared-site index of a SNP at offset p (one contig in A, counted from 0) is
(p - 15) - 30 x (earlier SNPs) - 15 - (earlier shared sites lost to B's breaks).

Poisson tails below come from
`python3 tests/test-files/m2/check_with_rescue.py --tail D N W ALPHA`.

To check every case with rescue.py, profile the files and run the check in both
argument orders, for example:

    cast profile tests/test-files/m2/import_a.fa -o a.castp
    cast profile tests/test-files/m2/cut_b.fa -o b.castp
    python3 tests/test-files/m2/check_with_rescue.py a.castp b.castp
    python3 tests/test-files/m2/check_with_rescue.py b.castp a.castp

For case (e) add `100 0.1` after the two files. rescue.py gave the values below
for every case, in both orders.

### (a) cut_b.fa: an import cut by a contig end in B only

B is import_b split at x = 1,910, between import SNPs 1,900 and 1,940. A is not
split.

- B loses the sites centred at 1,895 to 1,924. The SNP at 1,900 is one of them:
  its window would end at 1,915, past B's first contig (it ends at 1,909). So it
  is not a shared site, and d = 21.
- Of those 30 sites, 1,895 to 1,915 other than 1,900 were already lost to that
  SNP. So the break removes 10 more shared sites: 1,900 and 1,916 to 1,924.
  n = 4,310 - 10 = 4,300.
- Threshold: lambda = 21 / 4,300 x 1,000 = 4.884, m = 4, alpha / m = 2.5e-4.
  P(X >= 14) = 5.6e-4 and P(X >= 15) = 1.8e-4, so T = 15.
- Shared-site indices: import SNPs at 1,500 to 1,860 keep 1,440 to 1,530. The SNPs
  at 1,940 to 2,260 lose 10, so they are 1,540 to 1,620. The 19 import
  differences in A's order are s_i = 1,440 + 10i for i = 0 to 18, 10 apart. The
  background SNPs are 270 and 2,840 - 10 = 2,830.
- Scan in A's order (one contig). The backward window that ends at s_i holds
  i + 1 differences: it hits for i >= 14, union [s_14 - 999, s_18] = [581, 1,620].
  The forward window from s_i holds 19 - i: it hits for i <= 4, union
  [s_0, s_4 + 999] = [1,440, 2,479]. 270 and 2,830 lie outside. Masked:
  [581, 2,479], 1,899 sites, 19 differences.
- Scan in B's order. B's first contig holds s_0 to s_9 (10 differences) and the
  SNP at 270. The second holds s_10 to s_18 (9) and 2,830. Windows stop at the
  contig end, so none holds 15. This scan masks nothing. Only the scan in A's
  order finds the import here.

d = 21, n = 4,300, d_filtered = 2, n_filtered = 2,401, masked_sites = 1,899,
masked_differences = 19.

### (b) rc_b.fa: B reverse-complemented

B is the reverse complement of import_b, one contig. Identifiers are canonical
over strands, so the sites and alleles are those of import_b, and so are d and n.
A site at offset o is at 4,999 - o in rc_b. B's order is A's order reversed, and
a forward window in one order is the backward window from the same SNP in the
other. The scan in B's order marks the same sites as before. The values equal
those of import_b.fa: d = 22, n = 4,310, d_filtered = 2, n_filtered = 2,421,
masked_sites = 1,889, masked_differences = 20.

### (c) reorder_b.fa: B's contigs reordered

B is import_b split at 1,480 (20 bases before the first import SNP) and at 3,300,
written in the order [3,300, 5,000), [1,480, 3,300), [0, 1,480).

- The break at 1,480 loses the sites centred at 1,465 to 1,494. 1,485 to 1,494
  were already lost to the SNP at 1,500, so 20 more go. The SNP at 1,500 keeps
  its window (1,485 to 1,515, inside the middle contig). The break at 3,300 loses
  30 sites, 3,285 to 3,314, far from any SNP. d = 22, n = 4,310 - 50 = 4,260.
- Threshold: lambda = 22 / 4,260 x 1,000 = 5.164, m = 4. P(X >= 15) = 3.2e-4 and
  P(X >= 16) = 1.0e-4, so T = 16.
- Indices: the 20 lost before the import move it down by 20, s_j = 1,420 + 10j
  for j = 0 to 19. Background: 270, and 3,485 - 630 - 15 - 50 = 2,790.
- Scan in A's order: backward windows hit for j >= 15, forward for j <= 4. Masked
  [s_15 - 999, s_4 + 999] = [571, 2,459], 1,889 sites, all 20 import SNPs.
- Scan in B's order. The middle contig is shared sites 1,420 to 2,619 (its last
  site, 3,284, is 3,269 - 630 - 20 = 2,619). It starts with s_0. Backward windows
  stop at its start, at s_0, and forward windows from s_0 to s_4 end at 2,459,
  inside it. So every hit window lies inside A's mask, and the union is A's mask.
- If windows ran on across contig ends (a wrong filter), B's first contig, shared
  sites 2,620 to 4,259 (1,640 sites), would come just before s_0. The backward
  window from s_15 would reach 999 - 150 = 849 sites into it, and the filter would
  mask 1,889 + 849 = 2,738 sites.

d = 22, n = 4,260, d_filtered = 2, n_filtered = 2,371, masked_sites = 1,889,
masked_differences = 20.

### (d) d2_b.fa and d3_b.fa: d of 2 and of 3

B is A with SNPs at 2,000 and 2,040 (d2_b) or at 2,000, 2,040 and 2,080 (d3_b),
one contig. They are shared sites 1,970, 1,980 and 1,990.

- d2_b: d = 2, n = 4,970 - 60 = 4,910. The filter is not run (SPEC 4 step 1):
  d_filtered = 2, n_filtered = 4,910, both masked counts 0. As T is never below 3,
  a pair with d < 3 could not be masked even if the filter ran.
- d3_b: d = 3, n = 4,970 - 90 = 4,880. lambda = 0.615, m = 4. P(X >= 5) = 4.4e-4
  and P(X >= 6) = 4.4e-5, so T = 6. No window holds 6 differences: d_filtered = 3,
  n_filtered = 4,880, both masked counts 0.

### (e) d3_b.fa with w = 100 and alpha = 0.1: T on its floor of 3

The test calls the library (it was written before `cast dist` had `--window` and
`--alpha`, issue 43). The pair is A with d3_b.fa: d = 3, n = 4,880.

- lambda = 3 / 4,880 x 100 = 0.0615, m = floor(4,880 / 100) = 48, alpha / m =
  2.08e-3. P(X >= 1) = 6.0e-2 and P(X >= 2) = 1.8e-3. The Poisson rule gives 2;
  the floor lifts T to 3.
- The forward window from 1,970 is [1,970, 2,069] and holds 3 differences. The
  backward window that ends at 1,990 is [1,891, 1,990] and holds 3. The other
  four windows hold 1 or 2. Masked: [1,891, 2,069], 179 sites, 3 differences.
- Without the floor (T = 2), the windows of 1,980 would hit too, and the mask
  would be [1,881, 2,079], 199 sites.

d = 3, n = 4,880, d_filtered = 0, n_filtered = 4,701, masked_sites = 179,
masked_differences = 3.

### (f) import_a.fa and import_b.fa with w = 500 (issue 43)

`cast dist --window 500` on the import pair. d = 22, n = 4,310, as in the first case.

- lambda = 22 / 4,310 x 500 = 2.552, m = floor(4,310 / 500) = 8, alpha / m =
  1.25e-4. P(X >= 10) = 3.3e-4 and P(X >= 11) = 7.4e-5, so T = 11
  (`python3 tests/test-files/m2/check_with_rescue.py --tail 22 4310 500 0.001`).
- The import spans shared sites s0 = 1,440 to s19 = 1,630, less than 500 sites,
  so the backward window from import SNP j holds j + 1 import SNPs and hits for
  j >= 10. The forward window from j holds 20 - j and hits for j <= 9.
- The mask is [s10 - 499, s9 + 499] = [1,041, 2,029]: 989 sites, with all 20
  import SNPs. The background SNPs at 270 and 2,840 lie outside it.

So d_filtered = 2, n_filtered = 4,310 - 989 = 3,321, masked_sites = 989,
masked_differences = 20. `check_with_rescue.py A.castp B.castp 500 0.001` gives
the same values.
