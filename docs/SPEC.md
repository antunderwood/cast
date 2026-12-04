# CAST specification, draft version 1

Normative. Keywords MUST, SHOULD, MAY are used in the RFC 2119 sense.

Status: draft. Sections marked OPEN are unresolved and listed in `OPEN_QUESTIONS.md`;
implement the stated default behind a flag and do not harden it.

---

## 1. Spec version

Every artefact MUST carry a spec version string, `cast:<major>`. Artefacts with
different major versions MUST NOT be compared; an implementation encountering a
mismatch MUST return an error naming both versions.

The spec version pins, at minimum: `k`, the canonicalisation rule, the site filters,
the sketch hash and scale, the profile serialisation, and the threshold ladder. Any
change to any of these is a major version bump. This is the only shared object in
CAST and it is deliberately small, testable and versioned.

---

## 2. Sites

### 2.1 Definition

Let `k` be odd. A **site occurrence** in a sequence is a window of length `k`. Its
**flanks** are the `F = (k - 1) / 2` bases on each side; its **allele** is the middle
base.

Default `k = 31`, so `F = 15` and the flank pair packs into exactly 60 bits.
OPEN: `k = 19` may be better for transmission detection from reads.

### 2.2 Encoding

Bases encode as `A=0, C=1, G=2, T=3`, two bits each, most significant base first.

The **forward key** is `(left << 2F) | right`, where `left` and `right` are the
2-bit packed left and right flanks in reading order.

The **reverse key** is computed from the reverse complement of the same window:
`(revcomp(right) << 2F) | revcomp(left)`.

The **site identifier** is the numerically smaller of the forward and reverse keys.
If the forward key is the smaller, the **canonical allele** is the middle base; else
it is the complement of the middle base.

A window whose forward and reverse keys are equal is palindromic: its strand is
undecidable, and it MUST be discarded.

### 2.3 Filters

A site occurrence MUST be discarded if:

- the window contains any base that is not A, C, G or T, including N and IUPAC
  ambiguity codes;
- it is palindromic as above;
- its site identifier occurs more than once in that genome, in either orientation.
  This is the **single-copy filter**, and it removes IS elements, rRNA operons and
  recent duplications. The filter is per genome, not per dataset.

### 2.4 Profiles

A **profile** is the set of `(site identifier, canonical allele)` pairs surviving the
filters, with no duplicates by construction.

An implementation MUST also retain, per site, the contig index and offset within the
isolate's own assembly. This is used only by the recombination filter in section 4
and MUST NOT affect the site identifier or the allele.

The canonical serialisation MUST be deterministic: sites sorted ascending by
identifier, alleles in that order, plus a header carrying the spec version, the input
type (reads or assembly) and the site count. The **profile hash** is the SHA-256 of
that canonical serialisation.

---

## 3. Distance

For profiles A and B:

- `shared(A, B)` is the set of site identifiers present in both.
- `n(A, B) = |shared(A, B)|`.
- `d(A, B)` is the number of sites in `shared(A, B)` whose alleles differ.

`d` and `n` MUST always be reported together. An implementation MUST NOT expose a
distance API that returns `d` alone.

`d(A, B)` depends only on A, B and the spec version. Nothing in the implementation
may make it depend on any third isolate, on insertion order, or on the contents of a
database.

### 3.1 Known accuracy characteristics

Established on simulated data, to be confirmed on real data:

- Within a lineage, `d` never overcounts relative to the true number of substitutions
  in shared sequence.
- `d` undercounts by one when two substitutions fall within `F` bases of each other,
  because both sites are destroyed. Undercounting rises with divergence.
- Across species boundaries only a fraction of sites are shared and recall roughly
  halves. CAST is a within-species method.

---

## 4. Recombination filter

The filter is pairwise, reference-free, and operates in isolate A's own contig
coordinates. It MUST NOT be applied by a population-wide method, which would break
the pairwise intrinsic property.

Algorithm, given A, B and the shared sites:

1. If `d(A, B) < 3`, return unmodified. Dense substitution cannot be distinguished
   from noise at that level.
2. Order shared sites by A's contig index, then by offset.
3. Let `w` be the window size in sites (default 1000) and `lambda = d / n * w` be the
   expected mismatches per window under clonal descent.
4. Let `alpha` be the family-wise error rate (default 1e-3) and `m = max(1, n / w)` be
   the number of windows. Let `T` be the smallest integer such that the Poisson upper
   tail `P(X >= T | lambda) < alpha / m`, with a floor of 3.
5. For every window of `w` consecutive sites starting at a mismatch and lying within
   a single contig, if it contains at least `T` mismatches, mark all its sites.
6. Remove every marked site from both `d` and `n`, and report the masked count
   alongside.

Both filtered and unfiltered values SHOULD be available to the caller. The filtered
value is the default for clustering.

Known behaviour: on simulated 15 kb imports this reduced mean error from 103 SNPs to
1.0 and did not alter clonal pairs. It is expected to perform poorly on short, mosaic
imports from near relatives, as in *Streptococcus pneumoniae* and *Helicobacter
pylori*.

---

## 5. Site-keyed sketch

Purpose: find candidate relatives without transferring profiles. It is a filter, not
a distance.

Let `H` be a fixed, public, seedless 64-bit mixing function of the site identifier.
Default is the SplitMix64 finaliser. A site is kept in the sketch if
`H(identifier) < 2^64 / s`, with default scale `s = 1000`.

Critically, the **allele is not hashed**. Every genome that possesses a site keeps it
regardless of which allele it carries, so two sketches compare alleles at the same
pseudorandom positions. This is what distinguishes the site-keyed sketch from Mash
and FracMinHash, where a single substitution removes up to `k` sampled k-mers and
substitution divergence is confounded with gene content.

From two sketches:

- **shared-site Jaccard** estimates gene content similarity;
- **allele mismatch rate** over shared sketch sites estimates substitution divergence;
- the estimated substitution count is the mismatch count multiplied by `s`.

Known behaviour at `s = 1000`: about 1,200 entries and 10 kB per 1.6 Mb genome;
100% recall of true neighbours within 25 SNPs in a small test population; the
substitution estimate is usable above roughly 1,000 SNPs and returns zero below that,
as expected from the sampling rate. Do not present it as an outbreak-level distance.

---

## 6. Index entries and federation

Each laboratory publishes, per isolate, an index entry containing at least:

- the spec version;
- the profile hash;
- the site-keyed sketch;
- a publication timestamp, in UTC;
- a reference to where the underlying data can be fetched, normally an INSDC
  accession;
- metadata the lab chooses to share;
- a signature over all of the above.

Entries are append-only and never mutated. An index is the set of entries a node
holds. Merging indexes is set union, so it is conflict free and order independent.
Nodes mirror each other's indexes by gossip; there is no authoritative node.

A query proceeds: compare sketches to shortlist candidates, fetch profiles or masked
assemblies for the shortlist only, recompute exact distances locally. Any third party
holding the same inputs can verify any published distance.

---

## 7. Nomenclature

### 7.1 Thresholds

Default ladder, in SNPs: 0, 2, 5, 10, 25, 50, 100, 250. Fixed by the spec version.

OPEN: whether thresholds are raw counts or normalised per megabase of shared sites.
Raw matches existing practice and existing thresholds; normalised is more defensible
when gene content varies. Implement raw, compute both, do not harden.

### 7.2 Cluster formation

At each threshold, clusters are the connected components of the graph whose edges are
pairs with filtered `d <= t`. Single linkage. Because `d` is pairwise intrinsic, the
components are a pure function of the isolate set, and growth can only merge
components, never split them.

### 7.3 Founder and name

Each component is named after its **founder**: the member with the earliest
publication timestamp, ties broken by the lexicographically smallest profile hash.
This is the priority rule of biological nomenclature.

The founder identifier is the first 64 bits of the founder's profile hash. It MAY be
abbreviated to the shortest unique prefix for display, as git abbreviates commits, but
the full value is canonical.

OPEN: the display encoding. Base32 gives `K7F2QX...`, which converges but is not
sayable or memorable. A proquint-style pronounceable rendering of the same bits, 16
bits per five-letter word, gives `lusab-babad`, costs nothing in convergence, and can
be spoken. Neither is ordered, which is a real loss against integer SNP addresses.
A third option is to name founders by INSDC accession, which is human-tractable but
makes the name depend on a database rather than on the genome. Implement the bits
once and the rendering behind a trait, so this decision is cheap to change.

### 7.4 Address format

One field per threshold, coarse to fine. Canonical short form omits repeated
founders, since the ladder is fixed by the spec version:

```
cast:1/t250.K7F2QX/t25.R9TD4X/t5.B2NW8H
```

Read as: in the lineage founded by K7F2QX, in the sublineage founded by R9TD4X, in
the 5 SNP cluster founded by B2NW8H.

### 7.5 Merging

When a new isolate bridges two components at threshold `t`, the merged component takes
the older founder's name. The younger name MUST be recorded in the index as a synonym
of the older from that date, and MUST remain resolvable forever.

Consequences that implementations and documentation must state plainly:

- An isolate's address changes when its cluster is absorbed. Unlike LIN codes, a CAST
  address is not immutable once assigned. Consumers MUST resolve addresses through the
  synonym record rather than string-matching them.
- Chaining under single linkage is permanent: once two clusters merge through an
  intermediate, nothing in the scheme separates them again.
- Convergence is eventual and conditional on nodes holding the same isolates. A node
  that has not yet mirrored a bridging isolate will legitimately show two clusters
  where a better-informed node shows one. A quoted name SHOULD carry the index state
  it was computed against.

---

## 8. Conformance

An implementation claiming CAST conformance MUST pass a published test suite covering
at least:

- canonicalisation against hand-computed vectors, including palindromes and
  reverse-complement pairs;
- identical profile hashes from the same assembly processed on different platforms and
  operating systems;
- `d(A, A) = 0`, symmetry, and invariance of `d(A, B)` under insertion of unrelated
  isolates;
- recombination filter behaviour on a fixture with a known import;
- sketch reproducibility, bit for bit, from the same profile;
- name convergence: the same isolate set in any order yields the same names, and
  growth produces only merges.

This suite is the real deliverable of the spec. Without it, two implementations will
diverge silently and the whole premise fails.
