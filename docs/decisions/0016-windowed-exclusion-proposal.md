# 0016. Windowed founder record for exclusion from public data (proposal)

- Status: proposed (draft for Ant's review; record 0015 stays in force until this is accepted)
- Date: 2026-12-11
- Deciders: Ant
- Kind: scientific
- Would change: 0015 (public data could exclude, with this record and rule only)

## Context

Record 0015 stopped all exclusion from public data. The bound
`|d(A,F) - d(B,F)|` failed because A and B do not hold the same sites of F: a site
that A shares with F but B lacks can carry an A-F difference with no partner in B.
Also, each SNP of X against F removes about 30 sites of F from X (the k-mers that
cover it), so missing sites cluster round every difference.

`analysis/m4_exclusion_species/GEOMETRY.md` tested ten other rules. One rule works:
count the differences and the missing sites per window of F's own assembly.

## The rule

For founder F, cut F's assembly into windows of W bases (contig, then
`offset div W`; positions from F's profile). For isolate X and window w:

- `d_w(X,F)`: sites of F in w that X holds with a different allele;
- `h_w(X)`: sites of F in w that X does not hold.

Per window, `L_w = max(0, d_w(A,F) - h_w(B) - d_w(B,F), d_w(B,F) - h_w(A) - d_w(A,F))`.

**Proven:** `sum_w L_w <= unfiltered d(A,B)`, for any W. Proof: on the sites of w
that A, B and F all hold, A differs from F on at least `d_w(A,F) - h_w(B)` sites
and B on at most `d_w(B,F)`, so A and B differ on at least the difference.
Windows do not overlap, so the sums add.

**Proposed rule:** W = 10,000 and a cap of C = 3 per window:
`L = sum_w min(C, L_w)`. B is *excluded from public data* at level t when, for
some F in B's record, `L - M(A,F) - M(B,F) > t`, with M = unfiltered d minus
filtered d (SPEC 6). The cap limits what one recombinant tract can add. The cap
and the M step have no proof; they are tested only.

## Evidence

False exclusions of close ordered pairs; power = share of far pairs excluded.

| set | within 2 SNPs | within 5 | within 10 | power t5 |
|---|---|---|---|---|
| tuning, 5 species | 0 | 0 of 533 | 0 | 0.90 to 0.99 |
| held-out, 7 species (incl. *Listeria*, pneumococcus) | 0 of 301 | 0 of 546 | 0 of 877 | 0.935 to 1.000 |
| PHE 146, read-masked (one 2014 outbreak dominates) | 0 of 2,864 | 0 of 7,114 | 0 of 8,356 | 0.985 |

The rule and its constants were fixed before the held-out and PHE runs. The
proven bound never exceeded unfiltered d in 35,989 triples. The old rule, on the
same held-out pairs, excluded 12 of 56 true *Listeria* links within 2 SNPs, and
146 of 2,864 in the PHE set.

## What must be published, and its cost

B's record would add, for each founder F that it names: `M(B,F)` and the list of
windows of F with `d_w(B,F) > 0` or `h_w(B) > 0`, each with those two counts.
No allele is published. This shows where B differs from or lacks F's genome, to
10 kb. Today the record shows only the totals `d` and `n`. A lab that must not
show this can leave the windows out; its isolates then stay *candidates* only.

## Options

1. Accept: add the windowed record and *excluded from public data* to SPEC 7.7.
2. Keep record 0015 (flag only); keep this as a research result.
3. Accept with a larger cap or margin for species with high recombination.

## Consequences if accepted

- A receiving lab can drop most unrelated public genomes before any exchange.
  Direct comparison still confirms, and still decides for every candidate.
- An exclusion is an evidence level of its own, not *ruled out* (7.7). A lab
  SHOULD still compare directly where the case matters (for example a single
  isolate that defines an outbreak).
- The cap is a tested constant, not a proof. A species not yet tested, or a
  large recombinant import within 10 kb windows, could break it. New species
  need the held-out test of `GEOMETRY.md` before use.
- Records become larger (one entry per window with a difference or a gap).
