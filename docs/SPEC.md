# CAST specification, draft version 1

Normative. Keywords MUST, SHOULD, MAY are used in the RFC 2119 sense.

Status: draft. Sections marked OPEN are unresolved and listed in `OPEN_QUESTIONS.md`;
implement the stated default behind a flag and do not harden it.

---

## 1. Spec version

Every artefact MUST carry a spec version string, `cast:<major>` from the first
release on (before it, `cast:1-dev.N`; see below). Artefacts with
different major versions MUST NOT be compared; an implementation encountering a
mismatch MUST return an error naming both versions.

The spec version pins, at minimum: `k`, the canonicalisation rule, the site filters,
the sketch hash and scale, the profile serialisation, the recombination filter
variant and defaults (F1, `w` = 1000, `alpha` = 1e-3; section 4), and the threshold ladder. Any
change to any of these is a major version bump. A major version bump also needs a
migration band `h_t` for each level and a pass of the release gate (7.8): labels
are carried over, and the release is refused when more than 1% of the genomes
with a label down to t5 would change number. This is the only shared object in
CAST and it is deliberately small, testable and versioned.

Until the first release, `cast:1` is a draft and MAY still change any of these
without a new major version (decision of 2026-12-07, record 0011). Artefacts made
before the first release are for testing only. From the first release on, the
rule above applies.

Before the first release, the version string is `cast:1-dev.N`, with N a whole
number from 1 (issue 31). N goes up by 1 with every change to anything that the
spec version pins (the list above), for example a change to a profile's sites,
alleles, hash or serialisation. The person who makes that change raises N in the
same change; the reviewer checks it, and CI refuses a change to a pinned profile
hash without it. Artefacts from a build that is not merged are not shared. An implementation
MUST read and compare only its own `cast:1-dev.N` and MUST refuse any other
string, including plain `cast:1` and other values of N. There is no conversion
between dev versions: profile the assembly again. The first release writes plain
`cast:1`. The current value is `cast:1-dev.1`.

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
  recent duplications. The filter is per genome, not per dataset. It counts site
  identifiers in the assembly before the per-base mask (7.2). The mask then removes
  sites; it never makes a site single-copy (record 0007; see also record 0011).

  Bases are read without regard to case: a lowercase base is the same base. A
  window with at most one ambiguous base in its flanks still counts as a copy of
  every identifier it could have, even though it is discarded (record 0011):
  - flanks all A, C, G or T and any middle base: its one identifier;
  - exactly one flank character that is not A, C, G or T (N, any IUPAC code, a
    gap, U or anything else): one identifier for each of the 4 bases at that
    position. The character is not trusted, so R also gives 4: an assembler code
    that excludes the true base must not let a paralog in. A palindromic spelling
    is left out; it can only match a palindromic window, which is removed anyway.
  A window with two or more non-ACGT flank characters counts as no copy. This is a
  known limit:
  such a window can still let the other copy of a repeat look single-copy. Scaffold
  gaps are runs of N, so the rule protects against isolated ambiguous bases only.
  One ambiguous base can also remove a different single-copy site, when one of
  its spellings matches that site's identifier.

Masked and unsupported positions are absent, never imputed. A profile holds only
bases that the isolate's own data support. An implementation MUST NOT fill a base
that lacks support (N, an IUPAC code, or a base the per-base mask in 7.2 removed)
with a base from a reference, another isolate or a consensus. Each window that holds
such a base is discarded, so the site is absent from the profile and from `n` for
every comparison with that isolate. An absent site MUST NOT count as a match.
An implementation MUST NOT read an ambiguity code as a definite base, whether one
of the bases it names or any other. An ambiguous base is never an allele and never
a match; it is spelled out only to count copies for the single-copy filter above.
Reason: a filled base hides a real difference as a match, so it can join two
isolates that differ (reference-swap study, `analysis/LOG.md`). A base read from
an ambiguity code can also add a SNP that is not there, and so split a true case
off (issue 26, `analysis/m1_ska2/README.md`: ska 0.5.1 reads R as C, and 20 codes
gave it 18 false SNPs).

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
- `d` undercounts by two when two substitutions fall within `F` bases of each other:
  each lies in the other's flank, so both sites are destroyed and neither
  substitution is counted (`tests/bracket_conformance.rs`, exact `d` 0 for two SNPs
  1 to 15 bases apart; corrected from "one", 2026-12-19). Undercounting rises with
  divergence. Bracket alignment (record 0009, draft) counts them in the direct
  confirming comparison; names, sketches and indexes stay on exact sites.
- An insertion or a deletion inside a flank removes the site in both genomes, with no flag. Measured on
  public assemblies (record 0009, evidence of 2026-12-29): in close *C. jejuni* pairs about 240 sites per pair
  (0.014% of sites) and 2 to 4% of the true SNPs that survive the filter; in *E. coli* 0 to 30 sites per pair
  and 0 to 1% of those SNPs. The min-n guard (3.2) cannot see this loss. Not measured: other species.
- Across species boundaries only a fraction of sites are shared and recall roughly
  halves. CAST is a within-species method.

### 3.2 Minimum shared-site guard (record 0018, draft)

A pair with a small `n` can show a small `d` only because few sites were compared.
Two unrelated isolates can then look close. This happens when one genome lost many
sites, for example from a low-yield platform or a poor assembly. The guard marks such
a pair. It is a flag. It never changes `d` or `n`, and it never hides them.

1. **Rule.** A pair is `low_n` when `n * 2 < median_n` of the species. All values are
   whole numbers. A pair at exactly half the median is not flagged.
2. **Frozen constants.** `median_n` is a constant of the spec version, one value per
   species, listed in the table below and in `data/min_n.tsv`. An implementation MUST
   NOT compute it from the data it holds, from a database, or from the genomes of the
   run. A run-time median would make the flag depend on other isolates and would
   break the pairwise-intrinsic rule (section 3). The fraction 1/2 is also a constant
   of the spec version. A change to a median or to the fraction is a major version
   change (section 1).
3. **A species with no value has no guard.** An implementation MUST refuse the guard
   for it and MUST NOT use a value from another species.
4. **What a flag does.** A `low_n` result still prints `d` and `n` and carries the word
   `low_n`. A genome whose best `n` with the genomes named before it is `low_n` gets
   the record flag `low-n`. It keeps a label. It does not found a cluster, and the
   merged view (7.4) does not join two clusters through it. This is the rule for a
   `mixed` genome (7.2).
5. **What the flag means for cases.** `low_n` does not say that two isolates are
   unrelated. It says that a small `d` is weak evidence of a link. A lab MUST NOT call
   an isolate in an outbreak from a `low_n` pair without a direct comparison on a
   better sequencing run. The flag can also mark a true link. In the Ion Torrent pilot,
   27 of 28 pairs from one outbreak, linked at 0 to 3 SNPs, fell under a floor of half
   the median `n` of the Illumina pairs of the same study (not under the panel
   constant, which was not run on them). The guard costs these calls on purpose.
6. **The floor is weak, and this section says so.** The panel median comes from
   diverse complete genomes. The `n` of two isolates from one outbreak is larger. The
   floor is 0.38 of the typical outbreak `n` in `SAL`, 0.25 in `ECO` and 0.32 in
   `CJE`. A genome must lose about 60 to 75% of its sites to be flagged. The guard
   catches a gross loss only. It does not catch a milder loss inside a lineage. On the
   Illumina outbreak pairs of the C18 study the study floor flagged 0 of 732 linked
   pairs in four species. The panel floors of `ECO` and `CJE` flagged 0 linked pairs
   and 0 hard negatives. It flagged the Ion Torrent pairs
   and a Salmonella control with 74% of bases masked. The floor was set from the 5 to
   10 times `n` deficit of Ion Torrent and ONT genomes. It was not tuned on outcome data
   and it is not tested on fresh data.

| Code | Species | Median n | Status | Panel |
| --- | --- | --- | --- | --- |
| `SAL` | S. enterica | 3,236,389 | measured, in `data/min_n.tsv` | 23 complete genomes, 2026-12-19 |
| `KPN` | K. pneumoniae | 4,094,532 | measured, in `data/min_n.tsv`, proposed code | 24 complete genomes, 2026-12-19 |
| `MTB` | M. tuberculosis | 4,239,335 | measured, in `data/min_n.tsv`, proposed code | 24 complete genomes, 2026-12-19 |
| `SPN` | S. pneumoniae | 1,477,196 | measured, in `data/min_n.tsv`, proposed code | 24 complete genomes, 2026-12-19 |
| `ECO` | E. coli | 2,433,842.5 | measured, NOT frozen (see below) | 24 complete genomes, 2026-12-21 |
| `CJE` | C. jejuni | 965,850 | measured, NOT frozen (see below) | 24 complete genomes, 2026-12-21 |
| `SAU` | S. aureus | none | no measurement, no guard | none |
| `LMO` | L. monocytogenes | none | no measurement, no guard | none |

`ECO` and `CJE` are not frozen for three reasons. The accession list of each panel is
not yet fixed in the repository, and a new search returns other genomes. The `ECO`
median is not a whole number, so the rounding rule must be set first. The panel median
moves with the panel: over 2,000 random subsets of 16 of the 24 genomes, the `ECO`
median ranged from 2.37 to 3.09 million. Until the three points are closed, `ECO` and
`CJE` have no guard in `data/min_n.tsv`.

All medians come from panels of complete genomes. A draft assembly of the same species
has a lower `n` and is flagged more often than the table suggests. No draft panel was
run. The guard is not set per platform.

---

## 4. Recombination filter

The filter is pairwise, reference-free, and operates in the two isolates' own contig
coordinates. It MUST NOT be applied by a population-wide method, which would break
the pairwise intrinsic property.

Algorithm, given A, B and the shared sites:

1. If `d(A, B) < 3`, return unmodified. Dense substitution cannot be distinguished
   from noise at that level.
2. Let `w` be the window size in sites (default 1000) and `lambda = d / n * w` be the
   expected mismatches per window under clonal descent.
3. Let `alpha` be the family-wise error rate (default 1e-3) and
   `m = max(1, floor(n / w))` be the number of whole windows. Let `T` be the smallest
   integer such that the Poisson upper tail `P(X >= T | lambda) < alpha / m`, with a
   floor of 3. An implementation MUST compute `T` with basic arithmetic in a fixed
   order, not with a platform `exp`, so that every platform gives the same `T`: add
   the Poisson terms `P(X = 0)`, `P(X = 1)`, ... and stop at the first `t` where
   `1 - P(X <= t) < alpha / m`; then `T = t + 1`. A `T` above `w` masks nothing, so
   the sum MAY stop at `T = w + 1`.
4. Order shared sites by A's contig index, then by offset. Inside each contig, for
   every mismatch, take the window of up to `w` consecutive sites that starts at the
   mismatch and the window of up to `w` consecutive sites that ends at it. A window
   stops at the contig end; it never spans two contigs and is never dropped for being
   short. If a window contains at least `T` mismatches, mark all its sites.
5. Repeat step 4 in B's contig order, with the same `lambda`, `T` and `w`.
6. Remove the union of the sites marked in steps 4 and 5 from both `d` and `n`, and
   report the masked count alongside.

Steps 4 to 6 make the filtered values independent of argument order (record 0002) and
of contig order and orientation (record 0008).

Both filtered and unfiltered values SHOULD be available to the caller. The filtered
value is the default for clustering.

Known behaviour: on 2 simulated 15 kb imports (`poc/sim.py`), the F1 filter reduced
the mean error of `d` on the 77 recombinant pairs from 103.1 SNPs to 0.065, and did
not change `d` on the 703 clonal pairs (`scripts/run_parity.sh`, issue 42). The
simulator places clonal SNPs uniformly. For a typical outbreak pair (`n` about 1.2
million, `d` under 30), `T` is 3, so any 3 clonal SNPs within `w` shared sites of
each other are masked. Real clusters of clonal SNPs (selection on one gene, mutator
lineages, clustered assembly errors) can therefore be removed, and a removed clonal
SNP can cause a false link. It is expected to perform poorly on short, mosaic
imports from near relatives, as in *Streptococcus pneumoniae* and *Helicobacter
pylori*. `lambda` comes from the unfiltered `d`, so a large import raises `T` and can
let a second, weaker import through (review 2026-12-04, section 2.2; F2 in
`analysis/flank_rescue/README.md`). A fix is not yet decided.

---

## 5. Site-keyed sketch

Purpose: find candidate relatives without transferring profiles. It is a filter, not
a distance.

Let `H` be a fixed, public, seedless 64-bit mixing function of the site identifier.
Default is the SplitMix64 finaliser. A site is kept in the sketch if
`H(identifier) < 2^64 / s`, with default scale `s = 1000`.
In whole numbers this is exactly `H <= floor((2^64 - 1) / s)`, one integer
division. Implementations MUST give the same result as this integer form and
MUST NOT compute `2^64 / s` in floating point (issue 48). The sketch file layout
is in record 0012.

Critically, the **allele is not hashed**. Every genome that possesses a site keeps it
regardless of which allele it carries, so two sketches compare alleles at the same
pseudorandom positions. This is what distinguishes the site-keyed sketch from Mash
and FracMinHash, where a single substitution removes up to `k` sampled k-mers and
substitution divergence is confounded with gene content.

From two sketches:

- **shared-site Jaccard** estimates gene content similarity; it also falls with
  divergence (a substitution in a flank removes the site), repeats and assembly
  quality;
- **allele mismatch rate** over shared sketch sites estimates substitution divergence;
- the estimated substitution count is the mismatch count multiplied by `s`.

Known behaviour at `s = 1000`: about 1,200 entries and 10 kB per 1.6 Mb genome;
100% recall of true neighbours within 25 SNPs in a small test population; the
substitution estimate is usable above roughly 1,000 SNPs and returns zero below that,
as expected from the sampling rate. Do not present it as an outbreak-level distance.
The recombination filter (section 4) does not act on sketches: a close relative
with a large import can get enough mismatches to leave the shortlist.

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

### 6.1 Minimum federation object (proposed, record 0025, not in force)

A proof of concept of this section. It has no index, no gossip and no sketch.

1. **Entry.** A lab signs one entry for each of its public genomes. The entry is
   one line of JSON with these keys, in this order: `cast_fed` (layout, 1),
   `spec_version`, `species`, `snapshot_id`, `cutoff_date`, `accession`,
   `first_public_date`, `profile_hash`, `read_platform`, `flags` (empty, or
   `["mixed"]`), `published` (UTC), `lab_key`, `seq`, `previous`, `signature`.
   An entry holds no label.
2. **Signature.** Ed25519 (RFC 8032), over the bytes `cast-fed-v1`, a line end,
   and the line without its `signature` key. The entry carries the public key of
   the lab. A node accepts only the keys in its own trust list. There is no
   issuer and no registry.
3. **Record file.** JSON lines, named `*.fed.jsonl`, of one lab, or a merge of
   many. `seq` counts the entries of one lab from 1. `previous` is the SHA-256
   of the line of entry `seq - 1` (null for entry 1). A lab appends only.
4. **Merge.** Set union. A node refuses the whole merge if any line is not a
   valid signed entry, a key is not trusted, the chain of a lab has a gap or two
   entries at one place, two entries of one accession differ in any field from
   `spec_version` to `flags`, or two snapshots have one cut-off date.
5. **Names.** A node derives the founder table and the records from the union
   with the leader rule of 7.3. Snapshots come in cut-off date order. A profile
   is used only if its hash is the signed hash. With the records of an earlier
   derivation, a node refuses a union that changes a label given there.
6. **Completeness.** A signature cannot show that an entry is missing from the
   end of a chain, or that a lab is missing. Two nodes compare the head of each
   chain and the SHA-256 of the genome set, which `cast fed verify` prints.

---

## 7. Nomenclature

Decision records 0004, 0005, 0006, 0013 and 0015 (status proposed) set this section.
Record 0013 holds the layouts of the snapshot list, the founder table and the
record. The goal
is a label that labs can share in public and say aloud, and a record that lets a
receiving lab flag an isolate as a candidate with no private data. Public data never
rules an isolate out (7.7, record 0015).
Full genomes move only by private exchange between labs.

### 7.1 Thresholds

Ladder, in SNPs: 250, 100, 50, 25, 10, 5, 2, 0. Fixed by the spec version. In this
section, `t` is one level of this ladder. It is not the `T` of section 4.

OPEN: whether thresholds are raw counts or normalised per megabase of shared sites.
Implement raw, compute both, do not harden.

### 7.2 Eligible genomes and founder QC

Only an **eligible genome** can become a founder. A genome is eligible if all of
these hold:

- it has a public INSDC assembly, cited by accession with version;
- it has linked public short reads (a hybrid with short reads is eligible);
- it passes the structural gates: default, depth at least 20x, contig N50 at least
  10 kb, at most 500 contigs, genome size in the species range;
- its profile is computed after the **per-base mask**;
- it is not flagged `mixed`.

The per-base mask maps the genome's own short reads to its own assembly and sets to N
every base with depth under 10, or where fewer than 90% of the reads that cover the
base carry the assembly base (record 0007). The spec version
pins the aligner and its version. Section 2.3 then discards every window that holds an
N.

Genomes with ONT reads only are not eligible in this version. This is to be revisited
after validation study 3.

Private isolates MUST apply the same mask before a record is published. A private
isolate with ONT reads only uses a provisional ONT mask: its own long reads mapped to
its own assembly, with the same limits (depth 10, 90% of reads carry the assembly base). Its
record MUST carry the flag `ont-only`, because ONT consensus errors that pass the mask
enter `d`. Validation study 3 reviews this rule.

The mask step also counts **mixed positions** (record 0017): positions with at
least 20 reads of base quality 20 or more, where 20% to 80% of those reads do not
carry the assembly base. A genome is flagged `mixed` if its mixed positions per Mb
of tested positions are above the **mixture limit** of its species, or if fewer than
half of its assembly bases are tested positions (**low read support**: a count from a
small part of the genome does not rule a mixture out). The flag is made from the
counts of the mask report and the limit; the limit is fixed for each species by the
spec version (record 0017, issue 84):

| Code | Mixture limit (mixed positions per Mb tested) |
| --- | --- |
| `SAL` | 75 |

A species with no limit has no flag: its count is reported, and `cast name` refuses
mask reports for it. A flagged genome is not eligible to found (7.3), but it is
still named and has a record (7.4). The flag goes in its record, also for a private
isolate.

### 7.3 Leader rule

1. Sort the eligible genomes of one species by the snapshot in which each first
   became eligible (7.6), then by INSDC first-public date, then by the smaller
   accession (compared as bytes). The profile hash is not in the key, because it
   changes with the spec version (Ant, 2026-12-09). Two isolates of one clone can
   have the same profile.
2. Take each genome in turn. For each level from 250 down to 0, look only at the
   founders inside the genome's cluster at the next coarser level (at 250, all
   founders of the species).
3. Among those founders, take the earliest one with filtered `d <= t`, `n` before
   the filter at least 0.90 of the site count of the smaller profile, and with the
   genome passing the structural gates. That
   founder is the genome's cluster at level `t`.
4. If there is none, the genome founds a cluster at level `t` and at every finer
   level.

Filtered `d` (section 4) assigns founders. Unfiltered `d` is reported as well.

A private isolate follows steps 2 and 3 with the current snapshot (7.6). It never
founds a cluster. Where it would, it gets a provisional name (7.5).

A genome flagged `mixed` (7.2) follows steps 2 and 3, but step 4 does not apply to
it: it never founds a cluster. At the first level where it would found, its label is
cut: the label stops at the last level that it joined, with no provisional part, and
it has no cluster at that level or at any finer level. It is not in the founder
table, so it is never a founder for a later genome. A flagged private isolate keeps
its provisional part (7.5), as any private isolate does, because its label is not
published.

Within one spec version, a founder never changes and a label never merges or splits.
A founder that INSDC suppresses stays a founder, with a flag. Only a new spec major
version can retire it.

### 7.4 Record

Each published isolate has a machine-readable **record**. It MUST carry:

- the spec version and the snapshot ID;
- the label (7.5);
- for each level: the founder accession, filtered and unfiltered `d`, and `n`;
- for each level: every **genome within `t`**, with its accession, its founder
  at that level, filtered and unfiltered `d`, and `n` before and after the
  filter. These are the genomes, founder or not, that come before the genome in
  the order of 7.3 step 1, across the whole species, that pass the rule of 7.3
  step 3 at `t`, in that order (issue 64; Ant, 2026-12-09). The founder joined
  is one of them. The list changes no label. For a private isolate, they are
  the public genomes of the published records, and the list is only at the
  levels it joined. For a public genome flagged `mixed` (7.3), the list is at
  all 8 levels, also at the levels below its cut, where its founder is null.
  The entry of a flagged genome in a list carries the flag `mixed`;
- an **anchor block**, dated: the accession, `d` and `n` for the 3 nearest
  founders compared while naming the genome (the candidates of step 3 up to and
  including the chosen one at each level, or all candidates at a level where the
  genome founds), by filtered `d`, then by the order of step 1;
- the read platform and a statement that the mask was applied;
- the flags of the genome (`ont-only`, `mixed`), if any;
- the profile hash.

A link to or from a genome flagged `mixed` joins no clusters in the merged view
(7.9). The merged view knows the flag from the entry in the list, so a lab that
does not hold the record of the flagged genome still does not join through it. A
pair of clusters held only by such links is not joined; the joins report gives it
the value `mixed-not-joined` in the `bridge` column.

### 7.5 Label

The **label** is the short form for people. Example:

```
SAL1-L12045:33012.91233.140022.201113.320998
```

- `SAL`: species code, from the table below.
- `1`: spec major version.
- `L12045`: the t50 founder, numbered in date order across the species. The record
  holds the t250 and t100 founders above it.
- `33012.91233.140022.201113.320998`: the founders at t25, t10, t5, t2 and t0.
  Each level numbers its founders across the whole species in the order of 7.3
  step 1 (SnapperDB style; Ant, 2026-12-09). So one number at one level names one
  cluster in the species, and it does not depend on the levels above it.

Species codes:

| Code | Species |
| --- | --- |
| `SAL` | *Salmonella enterica* |
| `TST` | test data only; never for real isolates |

A new code needs a new spec version.

A label MAY be cut at any level: `SAL1-L12045:33012.91233` is a t10 cluster. A lab MAY add
free text such as `(Enteritidis)`. Matching MUST NOT use it.

Where a private isolate would found a cluster, the label ends with a provisional part
`P-<LABCODE>-<counter>-<hash>`, for example `SAL1-L12045:33012.P-LABX-7-3f7b`. `<hash>`
is the first 4 hex digits of the isolate's profile hash (Ant, 2026-12-09). Nobody
issues lab codes, so two labs can pick the same code, and a counter can be restored
from an old backup. The tag stops two different isolates from getting one label in
both cases, unless their hashes share the first 4 digits (1 in 65,536 for two
isolates). Provisional parts do not converge between labs. After deposit, the
provisional name stays as a synonym of the public label.

The label keeps the numbers of the levels the isolate joined and has no finer
levels. Where it would found at t50 or coarser, there is no `L` number, and the
provisional part follows the species code and major version: `SAL1-P-LABX-7-3f7b`.
The record holds its t250 and t100 founders, where it has them. (Ant, 2026-12-09;
record 0013.)

`LABCODE` is 1 or more ASCII letters or digits, so the `-` separators stay
unambiguous. The counter is a text file kept by the lab, holding the next
number (1 or more). `cast name assign` holds the lock file `<counter>.lock` from
the read of the counter to the write of the records, and refuses to start while
that file exists. It takes one number for each isolate that needs a provisional
part, in the order the profiles are given, and writes the counter back before the
records, so a failed run can skip numbers but never gives one twice. A missing
counter file is refused, not taken as 1. Without a lab code and counter, an
isolate that needs a provisional part is refused.

**Spoken form.** For use by phone or in a meeting, a label MAY be read one level at
a time: species code and spec major version, the level, then the species-wide number
of the cluster at that level, a `-`, and a Damm check digit (Damm 2004; issue 65).
Example: `SAL1 t5 140022-4`. Because each level numbers its clusters across the
species, this names one cluster without the levels above it. Only numbered levels
(t50, t25, t10, t5, t2, t0) have a spoken form; a provisional part has none. The
number has no leading zero.

The check digit is computed over the place of the level (t50 = 0, t25 = 1, t10 = 2,
t5 = 3, t2 = 4, t0 = 5) followed by the digits of the number: for the example, over
`3140022`. One isolate often has the same number at several levels, so the level
must be covered: a misheard level then counts as one wrong digit. A reader MUST
refuse a spoken form whose check digit is wrong, and MUST refuse a spec major version
other than its own. The Damm digit catches every single wrong digit (level or
number) and every swap of two neighbouring digits. It does not catch every other
error: a dropped or added digit, or two wrong digits, can pass. So a spoken form is
a pointer for a conversation, not proof: before any outbreak decision, the full
label MUST be checked in writing against the record. The digit does not cover the
species code, which is checked against the table above.

The check digit is for display only: the founder table and the records hold the
plain numbers. `cast name assign`, and `cast name build` with `--spoken`, print,
after their summary lines, one line `spoken<TAB><accession><TAB><spoken form>` for each numbered level
of each label they give, in record order. `cast name spoken` reads spoken forms.

### 7.6 Snapshots

Label integers depend on the list of eligible genomes. INSDC changes after the fact,
so the list is frozen by a monthly **snapshot**: a published list of eligible
accessions with a cut-off date. Anyone can recompute it from INSDC and the spec. A
genome that becomes eligible late (for example, reads linked after the cut-off) enters
the next snapshot. It is processed after every genome of earlier snapshots, so it
never changes a label already given.

### 7.7 Candidates and confirmation

A receiving lab that holds isolate A reads the record of isolate B. It can compute
`d(A, F)` for any genome F named in that record.

- **Candidate**: B may be within `t` of A. Public data can only give this flag.
- **Confirmed**: `d(A, B) <= t`, computed directly after a private exchange.
- **Ruled out**: `d(A, B) > t`, computed directly after a private exchange.

Public records MUST NOT be used to confirm a match, and MUST NOT be used to rule an
isolate out.

Reason (record 0015): a bound from a third genome, `L = |d(A,F) - d(B,F)|`, is exact only
if A, B and F share the same sites. On public genomes of five species (issue 61,
`analysis/m4_exclusion_species`), this bound ruled out pairs within 2 and 5 SNPs in
*M. tuberculosis* and within 5 SNPs in *K. pneumoniae*. One or two founders, 34 to 48 SNPs from the
pair at t5, caused each of these errors. No tested margin or founder choice removed the
errors and kept the power to rule out.

For a new clone with no close eligible genome, labs SHOULD deposit one sentinel isolate
early, so that it founds the clone for all labs. Where a lab cannot deposit, two labs
MAY exchange one isolate privately.

#### 7.7.1 Proposed: exclusion with a windowed record (record 0016, not in force)

This subsection is a proposal for review. Until record 0016 is accepted, the rule
above (no exclusion from public data) holds.

The proposal adds a fourth state, **excluded from public data**. For each founder F
named in B's record, the record lists the windows of 10,000 bases of F's own
assembly in which B differs from F (`d_w`) or lacks sites of F (`h_w`), plus
`M(B,F)`. Lab A computes its own `d_w(A,F)` and `h_w(A)`. Per window,
`L_w = max(0, d_w(A,F) - h_w(B) - d_w(B,F), d_w(B,F) - h_w(A) - d_w(A,F))`. The
sum over windows of `L_w` is a proven lower bound on unfiltered `d(A,B)`. B is
excluded at level `t` when `sum_w min(3, L_w) - M(A,F) - M(B,F) > t` for some F. The
cap of 3 per window and the M step are tested, not proven. In the tests of
`analysis/m4_exclusion_species/GEOMETRY.md` (seven held-out species and 146
read-masked PHE genomes) no pair within 10 SNPs was excluded.

### 7.8 Version change

When spec major version v2 replaces v1, labels are carried over, not recomputed
(record 0014). A change of `k`, of a site filter, of the mask or of the
recombination filter changes `d`, and a rule that reads only the new `d` would
rename every genome that lies at exactly `t` from its founder. The migration
follows `cast name migrate`:

1. The order key of v1 MUST be kept. It does not depend on the spec version
   (snapshot, INSDC first-public date, accession).
2. Genomes are taken in that order. A founder MUST stay a founder at every level
   where it founded under v1, with the same number: a founder is never demoted.
   An isolate MUST keep its v1 founder at level `t` while that founder is inside
   its v2 parent cluster and the v2 filtered `d` to it is at most `t + h_t`.
   This check reads the filtered `d` only.
3. Where the check fails, the isolate looks again at that level under v2, with
   strict `t` and the 90% rule of 7.3, among the founders inside its parent
   cluster. If none passes, it founds a cluster.
4. A genome named for the first time is named under v2 with strict `t`.
5. A new founder MUST get the next free number at its level.
6. The **band** `h_t` of each level is the 99th percentile (nearest rank) of the
   change in filtered `d` between v1 and v2, at least 1 SNP. The change is the
   absolute difference between the v1 filtered `d` in the record and the v2
   filtered `d`, for the pairs of a genome and its v1 founder at that level
   whose v1 `d` is above `t/2` (every pair at t0). A genome is not paired with
   itself. Only a pair near `t` can cross `t + h_t`, and the many close pairs
   would make the band too narrow. The band MUST be published with the release.
   `cast name migrate --calibrate --band-out` measures it.
7. The **release gate**: before release, the maintainer MUST run steps 1 to 6 on
   the public founder table. **Churn** is the number of genomes whose number
   changed at any level from t250 down to t5, divided by the genomes whose v1
   record has a founder at t5. If churn is above 1%, the version MUST be
   fixed, or the release note MUST justify the change and publish the old-to-new
   label map for the genomes that changed. `cast name migrate --churn` writes the
   report (per level: kept, moved, fraction) and exits with code 3 when the gate
   fails, after every output is written.

A label then depends on the public sequence of spec versions, not on the
current version alone, so the founder table of every version MUST stay
published. A genome flagged `mixed` in v1 keeps that flag in v2 and founds
nowhere (7.2); no v2 mask report is read. Where a v1 label differs from the v2
label only in its spec major version, the genome is not in the map. A change that
only lowers `d` changes no label, even with `h_t` = 0. A change that adds false
SNPs (a distant reference) can fail the gate; that is the intended result.

### 7.9 Known limits

- The leader rule takes the earliest founder that passes, not the nearest, and the
  levels are nested. So a split at a coarse level carries down to every finer level.
  Two isolates 1 SNP apart can have labels that differ from the t250 level on, if
  they fall under two founders at a coarse boundary. In the test case of milestone
  4, two genomes 15 SNPs apart get `L1` and `L4`. Single linkage (as in SnapperDB)
  does not have this split, but its clusters merge as data grow, which 7.3 forbids.
- Thus a label alone cannot rule an isolate in or out of an outbreak:
  - a different label at level `t` does not mean `d > t`;
  - the same label at level `t` does not mean `d <= t`. Two members of one cluster
    can be up to `2t` apart, or more where their shared sites differ from the
    founder's.
  Only a direct comparison can rule in or out (7.7). The
  `d` values in the record show how near the founders are.
- The **merged view** (`cast name merged`, issue 64) joins, at each level, the
  cluster of each genome with the cluster of every genome within `t` in its
  record (7.4). It only merges: no label changes, and a group is named by its
  earliest founder. It finds clusters that a bridging genome links, as a
  SnapperDB address does. With every record given, no pair within `t` that
  passes the 90% rule is in two groups. But this is single linkage over the
  clusters: groups can chain, so two genomes of one group can be far more
  than `t` apart. The chaining report of `cast name merged` gives, per group,
  the clusters, the genomes and the longest chain, and per join, the links
  that hold it and the genomes on each side. A join is a **bridge** when one
  side has exactly one genome, because one genome can hold two or more links.
  The longest chain counts joins between clusters, not SNPs. The report does
  not give the SNP span of a group. The mark is carried to every output that
  shows a link through the merged view: the joins file has `bridge_genomes`
  (the genome that holds the bridge; both if both sides have one), the merged
  view has `bridge_joins` (bridge joins of each cluster), and `cast name
  query` has `confirm` (`bridge` or `-`: a bridge join on the path of a
  `merged_group` row, or the genome of the row, or the genome asked about,
  holds a bridge at that level; a query by label has no genome asked about).
  The same rule applies at every level of the ladder, so coarse levels can
  mark many bridges. Distances, labels, joins and groups do not change. A group can grow and merge as records are
  added, so a group name is not a stable label.
- A pair is in the record of the later genome only (7.4). A lab that holds the
  record of an earlier genome and not the record of a later genome that is within
  `t` of it loses the pair, and `cast name query` shows no row and no count for
  it. A pair is never lost when the lab holds the later genome's record. In 5
  partial sets of PHE 525 and of UK 251 (issue 100, `analysis/name_query_check`),
  0 pairs were lost where the lab held the later genome, and up to 45% of the
  pairs at t250 to t25 and all 513 pairs at t0 (PHE 525) where it held the
  earlier genome only (a window of dates in the middle of the set). The founder table, which is complete, keeps many pairs
  visible at coarse levels. A lab MUST read every record published after the
  genomes it holds, and SHOULD compare the `#records_read` line of the query with
  the number of published records.
- A private isolate has no list at the level where it would found, so it is
  no bridge there. A genome flagged `mixed` (7.2) is never a bridge: a mixed
  culture can match two lineages, because the mask removes the positions where
  they differ. The list of a private record holds public genomes only.
  Thus the merged view never links two private isolates to each other.
- The mixture flag does not catch a mixed culture of two **close** strains.
  In known-truth read mixtures of strains 3 to 33 SNPs apart (issue 84), the count
  of mixed positions never rose above that of a clean genome, at any minor share
  from 5% to 50% or depth from 30x to 120x, yet from a minor share of 20% to 30% the
  mix was 0 to 2 SNPs from both strains. Such a genome can bridge two clusters up to
  about 33 SNPs apart at t2 or t5 in the merged view. A bridge (one genome on one
  side) needs a direct comparison of reads before it is used for an outbreak call.
  The `bridge_genomes`, `bridge_joins` and `confirm` columns show where a
  single genome carries a link; they do not detect a close mixed culture.
- Each new genome is compared with every earlier genome to fill its lists
  (7.4). For `N` genomes, a build makes `N(N-1)/2` comparisons between
  genomes. A record lists up to all earlier genomes at each level, so the size
  of one record grows with `N`, and the size of all records together grows
  with `N^2`. `cast name build` and `cast name assign` keep all their records
  in memory until they write them. No measured run time or size is given here.
  A sketch can shortlist the candidates later; issue 55 measures the cost.
- Memory and time of a build (issue 71). With `--max-profiles-in-memory L`
  (2 or more), `cast name build` keeps at most `L` profiles in memory at once.
  First, it reads each new profile once and checks its spec version and
  hash, so that a bad profile stops the run before the first distance (as
  many at a time as there are threads, never more than `L`). Then it names the new genomes in blocks of `b = L - 1`, in the
  order of 7.3. For each block, it reads the profiles of the block. Then it
  reads the earlier genomes in windows of the places that the block leaves
  free (`L` minus the genomes of the block, 1 or more), and compares each
  genome of the window with each genome of the block. Then it compares the
  genomes of the block with each other and with themselves, and removes their
  profiles from memory. Last, it applies the leader rule and makes the lists
  of 7.4 from these distances and the site counts. Each `d` depends on its two
  genomes only, so the output is the same for each `L` and each thread count.
  `tests/name_memory.rs` and `tests/prop_name.rs` check this, and
  `tests/parity_name.rs` checks it on the simulated set.
  - Without the option, there is no limit: the run keeps all `M` new profiles
    in memory at once, and a window of one earlier profile for each thread. A
    large run MUST give the option (Ant, 2026-12-09: no default limit).
  - Memory: `L` profiles, at 32 bytes for each site: 24 for the site and its
    position, and 8 for the position order (the sites in position order, and
    the place of each site in that order), which the filter of section 4
    makes once for each profile and keeps with it.
    Add to this the working memory of the profile that is read, the working
    memory of each comparison that runs (one for each thread), the distances
    of one block (`b` times the number of genomes) and all records. One
    comparison needs less working memory than one profile: lists of the
    sites that only one genome has and of the differences, and the sites of
    the windows that the filter masks. To see the measured ratio on the
    hand-built set, run
    `cargo test --release --test name_memory memory_and_reads -- --nocapture`.
  - Threads: the comparisons of one step are the genomes of the block times
    the genomes of the window, or the pairs inside the block. Threads above
    that number do not help. With `L = 2` the run compares one pair at a time.
    The profiles of a block and of a window are read on the threads too; each
    read is independent, and the results are used in order, so the threads
    cannot change the output.
  - Time: a build compares each pair of genomes once, `G(G-1)/2` comparisons
    for `G` genomes, and each new genome with itself once. The limit does not
    change this. It changes the number of profile reads. For `M` new genomes
    after `P` earlier genomes, there are `B = ceil(M / b)` blocks, and a build
    reads `2 M + B P + b B (B - 1) / 2` profiles. For `P = 0` and a large `M`,
    this is approximately `M^2 / (2 b)`. Each read calculates the profile hash
    again and checks it. Without the option, `b = M`: the run reads each new
    profile twice and each earlier profile once.
  - `cast name assign` names the private isolates in blocks of `b` in the same
    way, against every public genome, with the same windows. For `K` isolates
    and `P` public genomes, it reads `2 K + ceil(K / b) P` profiles: it reads
    each isolate once for the checks before the first distance, and again in
    its block. Without the option, `b = K`. With few isolates and a large `L`,
    the window holds many public genomes, so the threads have work.
  `tests/name_memory.rs` counts the reads and the bytes in memory on the
  hand-built set of milestone 4.
- The anchors are the founders compared while naming, not the nearest founders.
  A later founder nearer than the chosen one is not compared, so it is not an
  anchor.
- A new clone has only coarse levels until a genome of it becomes eligible.
- The snapshot list is a small shared object. Someone must publish it. Anyone can
  check it.
- Lineage numbers can be large in diverse species. This is not measured.

### 7.10 Triangle check of a group (proposed, record 0024, not in force)

A merged group (7.4, 7.9) is single linkage. Two genomes A and C can be in one group
through a chain A, B1, ..., Bk, C of links of at most `t` SNPs, while the direct
`d(A, C)` is above `t`. The triangle check says how much of that gap comes from
differences that no genome of the chain can see. It changes no label and no `d`. It is
a report. It does not rule a genome in or out (7.7 stays flag-only).

1. **Kept differences.** For a pair X, Y, `K(X, Y)` is the set of shared sites with
   different alleles that the recombination filter (4) does not remove. Then
   `|K(X, Y)|` is the filtered `d`. The check uses exact-site `d` only. Bracket
   alignment (record 0009) is not covered, because its markers are chosen for each pair.
2. **Chain.** For A and C in one group with `d(A, C) > t`, the chain is the path over
   the links of the records (a pair in a `within_t` list, no genome held as `mixed` or
   `low-n`) with the smallest sum of link `d`, then the fewest links, then the smaller
   accession at the first difference. This chain is the largest break that any chain
   gives for the pair. It is a worst case, not the chain that made the cluster.
3. **Cap.** `W` is the union of `K` over the links. The cap is `U = |K(A, C) minus W|`:
   the A to C differences that no link reports. A site is in `U` only if a chain genome
   lacks it, or the filter removed it from every link that differs there. The break is
   `v = d(A, C) - (sum of the link d)`. Then `v <= U` for any three or more genomes and
   any filter setting: `d(A, C) = |K(A, C) and W| + U` and `|W| <= sum of the link d`.
   The slack is `U - v`. For a chain of two links, `b_lacks` is the part of `U` at sites
   the middle genome lacks, and `filter_term = U - b_lacks`.
4. **Verdict.** `seen = d(A, C) - U`. The pair is `hidden` when `seen <= t`: the A to C
   differences that the chain can see are within `t`, and only sites it cannot see put
   the pair above `t`. The pair is `drift` when `seen > t`: the visible differences
   alone are above `t`, so the group grew by chaining. A group carries the flag of its
   worst pair: `break` (some `v > 0`), `hidden`, `drift`, `none`, or `unchecked`.
5. **Evidence.** The cap needs the identifiers of `K(A, C)` and of `K` of every link.
   With them the row is `exact`. Without them the cap is `NA`, the verdict is
   `unchecked`, and `est_hidden = q * d(A, C)` is printed if a hole rate `q` is given.
   The estimate is not a bound. `q` depends on species and lineage, and the hidden
   differences are more frequent at difference sites than the Poisson model with
   `q` from the shared sites gives.
6. **What a lab shares.** For each pair of the chain and for the end pair, the output of
   `cast name diffs`: the spec version, both accessions with profile hashes, `d`, `n`, and
   one identifier per kept difference. An identifier is the two 15-base flanks of the
   site, so the file shows the sequence around each difference and nothing else of the
   genome. A file is a few hundred bytes. A lab that holds the middle genome's profile
   can add `b_lacks`. A receiving lab refuses a file of another spec version, a hash that
   differs from the record, or filter parameters that are not the defaults.
7. **Not covered.** Per-Mb `d` (each of the three distances has its own `n`).
   Held genomes (they bridge nothing, 7.4). A pair within `t` but not listed (the 90%
   rule, 7.3) is not a row.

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
- recombination filter behaviour on a fixture with a known import, with identical
  filtered `(d, n)` for (A, B), for (B, A), and for B with every contig
  reverse-complemented and the contig order reversed;
- sketch reproducibility, bit for bit, from the same profile;
- name convergence: the same snapshot in any input order yields the same labels, and
  a later snapshot never changes a label already given;
- bracket alignment (record 0009, draft): two SNPs 1 to 15 bases apart, a SNP beside
  an indel, an insertion plus a deletion, reversed contigs, and an ambiguity code
  between anchors, with the figures fixed (`tests/bracket_conformance.rs`);
  `d(A, B) = d(B, A)`, determinism, `d(A, A) = 0` and invariance under contig order,
  orientation and case (`tests/bracket_props.rs`); the spike-in acceptance tests F1 to
  F5 (`tests/flank_spike.rs`);
- the minimum shared-site guard (record 0018, draft): the boundary at half the
  species median, no change to `d` or `n`, a flagged genome never founds or bridges,
  and a species with no value is refused (`tests/min_n_guard.rs`);
- single-copy before the mask (record 0007): a genome with a two-copy repeat, three
  bases of one copy masked, has no site of the other copy, and masking the other
  copy instead gives profiles that agree at every shared site
  (`tests/mask_order.rs`);

- cover addresses (record 0020, draft): no false split, bounded width, stable registered
  addresses, convergence, merge-only aliases and the Python golden cross-check
  (`tests/cover_props.rs`); table order, refusal, provisional queries, append merges and
  the table file (`tests/cover_rules.rs`, `tests/cover_cli.rs`); and the counts of
  unlinked close pairs measured on real filtered d, pinned as measured and not as a
  proof (`tests/cover_real.rs`); and the table id chain (with profile hashes), verify and tail rebuild with golden files including a fault case and a replaced assembly (`tests/cover_chain.rs`); single-linkage cluster names, the alias log and the chain head over table and log, checked on real matrices (`tests/cluster_names.rs`, record 0022 draft); release bundles, made and checked from real profiles and broken six ways (`tests/cover_bundle.rs`, record 0021 draft);

This suite is the real deliverable of the spec. Without it, two implementations will
diverge silently and the whole premise fails.
