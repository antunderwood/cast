# Stable labels: what is possible, what is not, and a proposed rule

- Date: 2026-12-09
- Asked by: Ant ("will names change between specs"; "a holy grail is to have a stable
  label system")
- Status: research result and proposal. Nothing here changes SPEC 7 or the M4 build.
  The rule for spec major versions is record 0014 (accepted 2026-12-09; SPEC 7.8 text
  follows after milestone 4).
  Ant kept the top-down leader rule for M4 and the accession as the last order-key tie
  (2026-12-09, M4 build). The proposals below are for a later spec change.
- Data: the PHE *S.* Enteritidis outbreak set of the M6 study (146 isolates); 160 public
  *S.* Enteritidis assemblies profiled with `cast` at k 31 and k 25; a simulated species
  (5 seeds, about 3,500 isolates each).

## 1. Summary for outbreak use

A CAST label can change for three reasons: new genomes arrive, the spec version changes,
or an isolate sits near a cluster boundary. The answers differ for each.

1. **New genomes: solved, and already in SPEC 7.** A leader rule over a public order
   never changes a label. Single linkage (SnapperDB) changed the label of about half of
   all simulated isolates at least once as genomes arrived.
2. **Spec versions: solvable, with a new rule.** SPEC 7.8 now recomputes labels and
   publishes a map. On the PHE outbreak set, a small honest change of d renamed 4% to
   11% of isolates that way, and an edge mask (which only lowers d) renamed 88% to 99%.
   The proposed **founder-anchored migration** renamed none in both cases. It keeps each
   isolate with its founder while the new d stays within a tolerance band. In the
   simulation, with the band set from the measured change in d, it renamed 0.2% to 0.6%
   of isolates and 0% to 0.75% of outbreaks (means over 5 seeds), where recompute renamed
   20% to 49% of isolates and 37% to 67% of outbreaks. A proof (result 3) says when no
   label can change. On real CAST distances of 160 public *S.* Enteritidis genomes, a
   change of k from 31 to 25 moved pairs within 5 SNPs by at most 3 SNPs, yet recompute
   renamed 15.6% of isolates; the migration renamed none.
3. **A large error in d still renames, and should.** The far reference of the M6 study
   adds about 22 false SNPs to every pair; it renamed about 82% of isolates under every
   rule. A release gate on label churn stops such a version.
4. **Boundaries: false splits cannot be removed, only exposed.** A proof (result 1)
   shows that no stable label can keep every pair within t SNPs together: a later
   bridging isolate forces a split. Thus a label difference at t5 never rules a case
   out; SPEC 7.7 and a direct comparison decide. If each record lists every founder
   within t, a merged, single-linkage view (the SnapperDB behaviour) can be rebuilt
   without renaming anything. On the PHE set, that view had no t5 false split left.
   On 160 public genomes, which are sparse surveillance samples and not one outbreak,
   the founder rules split 37 to 38 of the 100 pairs within 5 SNPs at t5; the bridges
   view split none.
5. **Coarse boundaries leak into fine labels under the top-down rule.** In the
   simulation, 9.9% of isolate pairs within 5 SNPs got different t25 labels under SPEC
   7.3; a bottom-up rule cut this to 0.8%. On the real PHE set, no such pair was split
   at t25 under either rule. The M4 build found the same effect (ticket 58).

Novelty, honestly: labels that stay fixed as genomes are added are prior art (LIN codes,
HierCC, PHAC GAS, BacTaxID). I found no scheme that carries hierarchical labels across a
change of the distance definition by a stated, checkable rule; Palma et al. (2026) call
it an open risk for LIN codes. The parts are borrowed (type strains, hysteresis, leader
clustering); the join is new as far as I can find.

## 2. What no label rule can do

These three results are short. They set the limits that any design must accept.
Terms: a **false split** at level t is two isolates within t SNPs that get two different
labels at t. A **false link** is two isolates with one label at t that are more than t
SNPs apart. **Churn** is the fraction of isolates whose label changes.

### 2.1 A later bridging isolate forces a false split (result 1)

Claim: no rule can give all three of these at one level t:

1. **Stable:** a label, once given, never changes.
2. **No false split:** two isolates within t SNPs always share the label at t.
3. **Bounded spread:** two isolates that share the label at t are at most some fixed
   number D SNPs apart.

Proof. Isolates A and B are named first, with d(A, B) > D. Property 3 gives them two
different labels. Later, isolates C1 to Ck are sampled along the path between A and B,
each within t SNPs of the one before (k = ceil(d(A, B) / t) - 1). Property 2 gives C1 the
label of A, C2 the label of C1, and so on, and B the label of Ck. So A and B share a
label. That contradicts property 3, unless the label of A or of B changes, which
contradicts property 1.

In a bacterial population, C1 to Ck are the relatives of A and B that nobody sampled
yet. They always exist in principle. Thus every stable scheme gives false splits:
LIN codes, HierCC in production, PHAC GAS `call`, BacTaxID, SPEC 7.3 and every rule
in this report. Single linkage (SnapperDB) has no false split only because it merges
clusters, so it breaks property 1, and its spread has no limit, so it breaks property 3.
The choice is only how rare the false splits are, and whether they are visible.

### 2.2 A label that survives a spec change must remember the old labels (result 2)

Claim: a rule that computes labels from the new version's d alone (a memoryless rule,
which is SPEC 7.8 now) changes a label for some 1 SNP change in d, if every member of a
cluster at t must be within t of its founder.

Proof. Take an isolate g that joined founder f at level t with d(g, f) = t. Let the new
version change only this one distance, to t + 1. Under the new d, g cannot join f, so a
memoryless rule must move g. For single linkage, take one bridging pair at exactly t:
at t + 1 the component splits.

Thus "names never change between spec versions" needs a rule that reads the old
labels. The price: under version 3, a label depends on the sequence of versions 1, 2
and 3, not only on version 3. That sequence is public and short, so every lab still
computes the same label, wherever it starts.

### 2.3 What memory buys: a guarantee (result 3)

The **founder-anchored migration** (section 4.2) keeps an old attachment while the new
d to its founder is at most t + h_t, where h_t is a tolerance band per level.

Claim: if every isolate's new d to each of its own founders is at most t + h_t at that
founder's level, then no label changes. This holds in particular when the change in d on
each of these pairs is at most h_t, because the old d was at most t. The claim holds for
the top-down rule of SPEC 7.3 and for the bottom-up rule of section 4.1.

Proof, by induction over the public order. The founders of g come earlier, so their
labels do not change (induction). g keeps each attachment, so it takes the same labels
from those founders. g stays the founder of every level it founded before, because a
founder is never demoted. So the label of g does not change.

Two consequences matter in practice:

- Only the pairs of an isolate and its own founders count: at most one per level under
  the top-down rule, and exactly one under the bottom-up rule. A spec maintainer can
  thus measure the churn of a proposed version on the whole public set with a few d per
  genome, not one per pair of genomes. This makes a **release gate** cheap (section 4.4).
- The cost is honest and bounded: under the new version a kept member is at most
  t + h_t from its founder; a new member is at most t. The record shows the new d.
  The band never adds up over versions, because each check is against t, not against
  the old d.

### 2.4 Top-down nesting passes coarse noise to fine levels (observation)

In the SPEC 7.3 rule, an isolate looks for its t5 founder only inside its t10 cluster,
which it found inside its t25 cluster, and so on up to t250. If a boundary at t250 or
t100 puts the isolate under another founder, every finer label changes, even when the
isolate is 1 SNP from its t5 founder. Two members of one outbreak can thus get two
different t5 labels because of a boundary 100 SNPs away. A bottom-up rule (section 4.1)
removes this path: an isolate takes all its coarse labels from the founder it joined at
the finest level.

## 3. Prior art: who solved which part

I searched for schemes that keep cluster labels when genomes are added, when the
scheme itself changes, and at cluster boundaries. Ant's belief that this was never
achieved holds for one part only. Labels that stay fixed as genomes are added exist
already. But I found no scheme that migrates hierarchical SNP or cgMLST labels across a
change of the distance definition by a stated, checkable rule. Each part on its own
has precedent, so the novelty claim must be about the joins, not the parts.

| Scheme | Stable as genomes are added? | Stable across scheme versions? | Boundaries |
| --- | --- | --- | --- |
| SnapperDB SNP address (Dallman 2018) | No: single linkage merges clusters. snapper3 refuses a merging sample by default and needs `--force-merge` | One database per reference; no migration | No false split (merges); chaining |
| HierCC, EnteroBase (Zhou 2021) | Yes in production ("incremental, static"); ties go to the oldest cluster | "Static unless major modification of HierCC algorithm" | Not stated |
| LIN codes (Hennart 2022; Palma 2026) | Yes: a new genome copies the code prefix of its nearest earlier genome; codes "never affect preexisting LIN codes" | No: Palma 2026 says removal of loci "would result in potential inconsistencies"; no procedure. Campylobacter keeps the old cgMLST v1 beside v2 | Order dependent; bridging genome joins one side |
| PHAC genomic address service (`gas call`) | Yes: "preserves existing cluster addresses"; checks the new genome against every member with the original linkage (complete linkage in its example), else moves up a level | Not addressed | Complete linkage limits spread, so more false splits |
| BacTaxID (2025 preprint) | Yes: classifier genomes, top-down by parent code, like SPEC 7.3 | "Iterative re-clustering" mentioned, not specified | First-found clique: order dependent |
| PopPUNK | Clusters merge, never split; merged names such as `23_38` | Reference database per version | Merges |
| Pango (SARS-CoV-2) | Names kept; membership changes as the tree changes; committee decides | Assignments change between data versions | Human curation |
| GTDB species | Species representative genomes kept across releases; replaced only if a score is at least 10 higher | This is a hysteresis rule for representatives | ANI radius per species |
| ReporTree | Re-names clusters from the previous run's partitions; logs changes | Only with the same method and thresholds | Merges and splits logged |
| gemsparcl (von Wachsmann 2026) | Connected components at 98% ANI; can merge or split | Not addressed | Single linkage |

Theory. Single linkage is the only hierarchical method that meets the axioms of
Carlsson and Memoli (2010), and it is stable under small changes in d, but it merges.
Work on "consistent clustering" (Lattanzi and Vassilvitskii 2017) prices stability as
the number of changes ("recourse"). Result 1 in section 2 is the same trade-off in its
simplest form. I expect that it is known informally; I do not claim it as new.

What I could not find anywhere:

1. A rule that carries hierarchical labels from one distance definition to the next
   with a stated guarantee (result 3), founders that are public genomes, and a band set
   from measured version noise.
2. A release gate on label churn for a typing scheme.
3. A design that keeps names fixed and still gives the single-linkage view, through
   published bridges.

Sources:
[HierCC](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8545296/),
[EnteroBase HierCC docs](https://enterobase.readthedocs.io/en/latest/features/clustering.html),
[LIN codes, Hennart 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9254007),
[LIN codes, Palma 2026](https://journals.plos.org/plosbiology/article?id=10.1371%2Fjournal.pbio.3003781),
[Campylobacter LIN codes 2026](https://www.biorxiv.org/content/10.64898/2026.02.10.705007v1.full.pdf),
[SnapperDB](https://www.biorxiv.org/content/10.1101/189118v1.full-text),
[snapper3](https://github.com/connor-lab/snapper3),
[PHAC GAS](https://github.com/phac-nml/genomic_address_service),
[BacTaxID](https://www.biorxiv.org/content/10.64898/2025.12.09.693184v2.full.pdf),
[PopPUNK query assignment](https://poppunk.readthedocs.io/en/stable/query_assignment.html),
[Pango rules](https://cov-lineages.github.io/pango-designation/pango_rules.html),
[GTDB methods](https://gtdb.ecogenomic.org/methods),
[ReporTree](https://github.com/insapathogenomics/ReporTree),
[gemsparcl](https://www.biorxiv.org/content/10.64898/2025.12.30.695181v2.full.pdf),
[Carlsson and Memoli 2010](https://jmlr.org/papers/v11/carlsson10a.html),
[Lattanzi and Vassilvitskii 2017](https://proceedings.mlr.press/v70/lattanzi17a.html).

## 4. The proposed rule: founder-anchored labels

The rule has four parts. Each part answers one way a label can change. Words:

- **Founder:** as in SPEC 7: an eligible public genome that starts a cluster at a
  level. A founder plays the part of a type strain: the cluster name belongs to the
  founder, and the cluster's members can change around it.
- **Attachment:** the level and the founder that an isolate joined when it was named.
- **Tolerance band h_t:** the extra SNPs allowed when an old attachment is checked
  under a new spec version.

### 4.1 Within a version: bottom-up inheritance

Take the eligible genomes in public order: snapshot, then INSDC first-public date,
then accession. For each genome g:

1. Start at the finest level (t0) and go up to t250. At each level, look at all
   founders of that level. Take the earliest founder f with d(g, f) at most t and with
   the 90% `n` rule.
2. At the first level where such an f exists, g **attaches** to f. g takes the label
   of f at that level and at every coarser level. g founds a new cluster at every finer
   level.
3. If no level has such an f, g founds a cluster at every level.

This is SPEC 7.3 with one change: the coarse labels come from the founder that g is
closest to at the fine levels, not from a fresh search at each coarse level. An outbreak
that sits within 5 SNPs of one founder thus keeps one t10, t25, t50, t100 and t250
label, whatever boundaries lie 100 SNPs away. It is near to LIN codes (Hennart 2022),
which copy the prefix of the nearest earlier genome. The difference: CAST attaches to a
founder, not to any genome, so the record and the exclusion rule of SPEC 7.7 keep
working on founders.

Search cost (issue 55): step 1 needs d to the founders of fine levels. A triangle
bound prunes them: a t5 founder can be within 5 SNPs of g only if its t50 founder is
within 5 + 10 + 25 + 50 = 90 SNPs of g. CAST d is not an exact metric, because each
pair has its own shared sites, so the bound needs a margin. I did not measure the cost.

### 4.2 Across spec versions: founder-anchored migration

When spec version 2 replaces version 1:

1. Keep the order of version 1. The order key must not depend on the spec version.
   A profile hash changes with k, so it cannot break ties; the accession can. Ant
   confirmed the accession as the last tie for M4 (2026-12-09).
2. Take every genome in that order. If it was a founder at the coarsest level, it stays
   one. If not, keep its attachment if the version 2 d to its founder is at most
   t + h_t.
3. If the check fails, the genome attaches again at the finest level that is not finer
   than its old level, to the earliest founder within t (strict) under version 2. It
   stays the founder of every finer level. A founder is never demoted.
4. New genomes follow 4.1 under version 2, with strict t.
5. Founders keep their integers. A new founder gets the next free integer.
6. Set h_t from the measured change in d between the two versions: the 99th
   percentile of the change over the pairs of an isolate and its own founder at that
   level, at least 1 SNP. Use only the pairs whose old d is above t/2 (all pairs at
   t0). Only a pair near t can cross t + h_t, and the change in d grows with d, so the
   many close pairs would make the band too narrow. Under the top-down rule, the pairs
   are each isolate and its founder at each level; under the bottom-up rule, each
   isolate and the founder it attached to. The maintainer measures the band on the
   public set before release. A fixed band, h_t = 1 + ceil(0.02 t) (1 SNP at t0, 2 at
   t2 to t50, 3 at t100, 6 at t250), was enough for small changes but not for larger
   ones (section 5.3).

The same steps work for the top-down rule that M4 keeps. There, an isolate has one
founder per level; it keeps each one while that founder is still inside its parent
cluster and the new d is at most t + h_t.

Result 3 (section 2.3) gives the guarantee: no label changes if no isolate moves more
than h_t SNPs away from its own founder. Where one does, its label changes, the change
is published in the old-to-new map of SPEC 7.8, and the old label stays as a synonym.

### 4.3 Boundaries: fixed names plus published bridges

Result 1 says false splits cannot be removed from a stable label. They can be made
visible and undone in a derived view:

- A **bridge** at level t is an isolate within t SNPs of the founders of two clusters
  at t. The record lists, per level, every founder within t, not only the one the
  isolate joined.
- The **merged view** at t joins clusters through bridges. It only ever grows, so it
  gives the single-linkage behaviour of a SnapperDB address (merge only), while no label
  ever changes. A lab can ask "which t5 clusters are linked to SAL1-...:3.1.1.2?" and get
  a list of stable names.

### 4.4 A release gate on label churn

Before a new spec major version is released, the maintainer runs the migration on the
public set. That costs a few d per genome (result 3). The version passes only if the
churn at t5 is under a set limit, for example 1%. A version that fails must either be
fixed or be justified in its release note, with the old-to-new map. A change that adds
false SNPs, such as a far reference in the M6 study, fails this gate, as it should.

### 4.5 Label integers: per parent or per level

Record 0005 numbers each level inside its parent: `SAL1-L12045:3.1.1.2.1`. If a t25
cluster moves to a new t50 parent, every finer integer of its members changes. SnapperDB
numbers each level across the whole database: the PHE address `1.1.105.178.254.254.254`
keeps 254 as the t5 cluster number, whatever happens above it, so a team can name an
outbreak by its t5 number alone. With per-level integers, a moved cluster keeps its fine numbers, and
only the coarse part of the label changes. The cost is length: numbers at fine levels
become large in a big species. Ant chose per-level integers (section 7).

## 5. Evidence

### 5.1 Real outbreak data: 146 PHE *S.* Enteritidis isolates

Data: the Enteritidis arm of the M6 reference-swap study (`analysis/explore/results/arms/enteritidis_sent14b/pairs.tsv`),
146 isolates that pass QC, ordered by sample date (the public order stand-in). Version 1 is
`d_T0_own` (Snippy against an own-lineage reference). Three version 2 distances stand in
for a spec change, from small to large:

| Version 2 | What it changes | Mean shift in d, pairs within 5 SNPs | 99th percentile shift, pairs within 5 / 11 to 25 / 101 to 250 SNPs |
| --- | --- | --- | --- |
| Near reference (`d_T1_near`) | A small, honest change | 0.07 | 1 / 2 / 10 |
| Edge mask (`dmask_T0_own`) | Removes SNPs next to no-call regions; d only goes down | 0.56 | 3 / 10 / 90 |
| Far reference (`d_T2_mid`) | Adds false SNPs (M6 result) | 22.2 | 58 / 56 / 53 |

Isolates whose label changes, down to t5 (down to t0 in brackets):

| Rule | Near reference | Edge mask | Far reference |
| --- | --- | --- | --- |
| Top-down (SPEC 7.3), recompute (SPEC 7.8) | 4.1% (8.9%) | 87.7% (87.7%) | 82.9% |
| Bottom-up, recompute | 4.1% (6.8%) | 87.7% (87.7%) | 82.9% |
| LIN-style, recompute | 8.2% (9.6%) | 95.9% (95.9%) | 84.2% |
| Single linkage, recompute | 9.6% (11.0%) | 98.6% (98.6%) | 86.3% |
| Top-down, founder-anchored migration, h_t = 1 + ceil(0.02 t) | 0% (0%) | 0% (0%) | 82.2% |
| Bottom-up, founder-anchored migration, h_t = 0 | 1.4% (2.1%) | 0% (0%) | 82.9% |
| Bottom-up, founder-anchored migration, h_t = 1 + ceil(0.02 t) | 0% (0%) | 0% (0%) | 82.2% |
| LIN-style, founder-anchored migration, same h_t | 0% (0%) | 0% (0%) | 84.2% |

What this means:

1. A small honest change renames 4% to 11% of isolates under recompute, and none under
   the migration.
2. The edge mask only removes SNPs, so d goes down. Recompute then merges clusters and
   renames almost every isolate (88% to 99%). The migration renames none, even with
   h_t = 0, because no isolate moved away from its founder. Any change that only lowers
   d (a new mask, a stricter filter) keeps every label under the migration. The cost:
   some founders end up closer than t to each other, so new isolates near both join the
   earlier one.
3. The far reference adds about 22 false SNPs to every pair. No rule keeps the labels,
   and none should. The release gate (section 4.4) would refuse this version.

Within version 1, at t5 (3,580 pairs within 5 SNPs):

| Rule | False splits at t5 | False links at t5 | Largest d inside one t5 label | Within-5 pairs split at t10 / t25 |
| --- | --- | --- | --- | --- |
| Top-down (SPEC 7.3) | 32 (0.9%) | 203 | 9 | 11 / 0 |
| Bottom-up | 64 (1.8%) | 165 | 10 | 3 / 0 |
| LIN-style | 66 (1.8%) | 165 | 10 | 0 / 0 |
| Single linkage | 0 | 641 | 17 | 0 / 0 |

With founder bridges (every founder within t listed in the record), the merged view of
each of the three stable rules has 0 false splits at t5, and equals single linkage
(641 false links, largest d 17). At t5, 8 of 146 isolates are within 5 SNPs of two
bottom-up founders (17 for top-down); these are the isolates whose record carries a
bridge.

### 5.2 Real CAST distances: 160 public *S.* Enteritidis assemblies

Data: 160 public *S.* Enteritidis assemblies from the issue 52 set: every member of three
NCBI SNP clusters (33 to 49 genomes each), and 35 more drawn at random (list in
`results/cast_enteritidis_160_genomes.tsv`). `cast` (commit
`1935aba`) profiled each assembly at k 31 and at k 25 and gave d and n for all 12,720
pairs. The public order is the GenBank assembly accession, which rises with the
submission date. To save time, the recombination filter (F1, w = 1000, alpha = 0.001)
ran only on pairs with unfiltered d of at most 60. For the other pairs, the filtered d
is the unfiltered d.

Two changes stand in for a new spec major version:

1. **k 31 to k 25**, with the filter. k 25 kept nearly the same shared sites (median n
   at k 25 is 0.9995 of n at k 31).
2. **The recombination filter on against off**, at k 31. The filter only removes SNPs,
   so d only goes down.

Change in filtered d from k 31 to k 25, by the k 31 d of the pair:

| d at k 31 | Pairs | Mean change | 99th percentile | Largest |
| --- | --- | --- | --- | --- |
| 0 to 5 | 100 | 0.34 | 3 | 3 |
| 6 to 10 | 261 | 0.29 | 2 | 2 |
| 11 to 25 | 759 | 0.24 | 2 | 3 |
| 26 to 50 | 712 | 0.42 | 4 | 7 |
| 51 to 100 | 1,323 | 0.82 | 8 | 12 |
| 101 to 250 | 2,988 | 1.04 | 8 | 87 |
| 251 to 400 | 360 | 1.61 | 20.4 | 65 |

The filter did not change d for any pair within 5 SNPs. It lowered d by up to 5 SNPs
for pairs 6 to 10 apart, 16 for pairs 11 to 25 apart, and 20 for pairs 26 to 50 apart.

Isolates whose label down to t5 changes (down to t0 in brackets), 160 isolates:

| Rule | k 31 to k 25 | Filter on |
| --- | --- | --- |
| Top-down (SPEC 7.3), recompute (SPEC 7.8) | 15.6% (17.5%) | 2.5% (2.5%) |
| Bottom-up, recompute | 15.6% (17.5%) | 2.5% (2.5%) |
| Single linkage, recompute | 5.6% (6.9%) | 1.9% (1.9%) |
| Top-down, migration, h_t = 0 | 7.5% (9.4%) | 0% (0%) |
| Top-down, migration, fixed band 1 + ceil(0.02 t) | 0.6% (0.6%) | 0% (0%) |
| Top-down, migration, calibrated band | 0% (0%) | 0% (0%) |
| Bottom-up, migration, fixed band | 0.6% (0.6%) | 0% (0%) |
| Bottom-up, migration, calibrated band | 0% (0%) | 0% (0%) |

The calibrated band for k 31 to k 25, top-down rule, t250 to t0: 16, 10, 6, 3, 2, 3, 1,
1 SNPs. Without the filter (unfiltered d at both k), recompute renamed 23.8% (top-down)
and 21.9% (bottom-up), and the calibrated migration renamed none.

What this means:

1. A change of k moves close pairs by at most 3 SNPs, but recompute renames about 1 in
   6 isolates (25 of 160). The migration with the calibrated band renames none. A
   release gate at 1% (section 4.4) passes this change under the migration and refuses
   it under recompute.
2. The filter only lowers d. As with the PHE edge mask, recompute renames some isolates
   and the migration renames none, even with h_t = 0.
3. Single linkage renames fewer isolates under recompute here, but it is not stable as
   genomes are added (section 5.3), so this is not a gain.

Within one version (k 31, filtered), at t5 (100 pairs within 5 SNPs):

| Rule | False splits at t5 | False links at t5 | Largest d inside one t5 label |
| --- | --- | --- | --- |
| Top-down (SPEC 7.3) | 38 | 34 | 11 |
| Bottom-up | 37 | 36 | 11 |
| LIN-style | 7 | 197 | 17 |
| Single linkage | 0 | 235 | 17 |
| Top-down or bottom-up, merged view through bridges | 0 | 235 | 17 |

This is the clearest real case of result 1. These genomes are surveillance samples
spread over years, not one dense outbreak. 68 of the 100 close pairs are 4 or 5 SNPs
apart, and 24 genomes form one single-linkage group at t5. A founder keeps every member
within 5 SNPs of itself, so a long group splits into several t5 labels. On the dense PHE
outbreak set, the same rules split only 0.9% to 1.8% of close pairs (section 5.1). Thus
two different t5 labels never rule an isolate out of an outbreak. The merged view
through bridges, the exclusion of SPEC 7.7, or a direct comparison decides.

### 5.3 Simulation: a stress test with known outbreaks

Model (`sim_pop.py`): 5 lineages, 300 to 1,500 SNPs apart; inside each lineage a random
tree of 300 background isolates (about 14 SNPs per branch); 25 mid-scale clonal
expansions (2.5 SNPs per branch, 15 to 60 isolates); 80 point-source outbreaks (0.5 SNPs
per branch, 3 to 60 isolates). About 3,500 isolates per run, in a public order of
sampling time plus a publication delay. 3% of background branches carry a recombination
import. d adds up along the tree; each isolate has a few private errors. Five seeds.

A spec change is modelled as: a fraction rho of sites changes visibility (as a change of
k or of the site filters does), imports of a middle size escape the new filter, and
private errors change. Three sizes: rho = 1%, 3% and 8%.

Within one version, at t5 (mean over 5 seeds, range in brackets):

| Rule | False splits at t5 | Same-label pairs more than 5 apart | Largest d inside one t5 label | Within-5 pairs split at t10 | at t25 |
| --- | --- | --- | --- | --- | --- |
| Top-down (SPEC 7.3) | 28.9% (25.3 to 35.3) | 7.9% | 9 to 10 | 12.4% | 9.9% |
| Bottom-up | 21.5% (19.4 to 23.3) | 10.2% | 10 to 13 | 2.8% | 0.8% |
| LIN-style | 8.2% (7.0 to 10.2) | 18.2% | 13 to 17 | 0.1% | 0.0% |
| Single linkage | 0% | 31.1% | 15 to 20 | 0% | 0% |

Single linkage changed the label of 47.9% of isolates (43.7 to 51.7) at least once over
10 snapshots, by merges. The three stable rules changed none, by construction.

Across a spec change: isolates whose label down to t5 changes / outbreaks renamed (an
outbreak is renamed when more than 10% of its members change):

| Rule | rho = 1% | rho = 3% | rho = 8% |
| --- | --- | --- | --- |
| Top-down, recompute (SPEC 7.8) | 19.7% / 36.5% | 38.0% / 53.5% | 48.9% / 67.0% |
| Bottom-up, recompute | 15.2% / 24.0% | 31.0% / 43.5% | 40.2% / 57.0% |
| Single linkage, recompute | 17.3% / 14.8% | 25.7% / 25.2% | 38.5% / 37.5% |
| Top-down, migration, fixed band 1 + ceil(0.02 t) | 0.8% / 1.0% | 5.8% / 7.0% | 8.2% / 9.8% |
| Bottom-up, migration, fixed band | 0.6% / 0.5% | 5.2% / 5.5% | 7.6% / 8.0% |
| Top-down, migration, band from all founder pairs | 0.39% / 0.25% | 0.99% / 0.75% | 0.86% / 0.50% |
| Top-down, migration, calibrated band (pairs above t/2) | 0.23% / 0% | 0.47% / 0.25% | 0.44% / 0.25% |
| Bottom-up, migration, band from all attachment pairs | 0.39% / 0.50% | 0.37% / 0.50% | 0.64% / 0.75% |
| Bottom-up, migration, calibrated band (pairs above t/2) | 0.27% / 0.50% | 0.37% / 0.50% | 0.64% / 0.75% |

The **calibrated band** (section 4.2, step 6) is the 99th percentile of the change in d
over the pairs of an isolate and its own founder at each level, where the old d is above
t/2, at least 1 SNP. A maintainer measures it with a few d per genome. Its values for
the top-down rule, t250 to t0: rho 1%: 5 to 18, 4 to 17, 3 to 4, 2 to 3, 2, 2, 1 to 2,
1; rho 8%: 28 to 58, 28 to 34, 20 to 29, 5, 3, 3, 3, 2 to 3.

The values above are means over 5 seeds. Single seeds vary: with the calibrated band,
the top-down rule renamed 0.03% to 0.58% of isolates, and the bottom-up rule 0.08% to
2.25%. So a release gate at 1% (section 4.4) would have refused 2 of 15 simulated bottom-up
migrations (1.1% and 2.25%), and none of the 15 top-down ones.

A band set from all founder pairs is too narrow for the top-down rule at t50: at rho 3%
and 8% it was 4 to 21 SNPs, against 6 to 29 from the pairs above t/2. Most isolates sit
close to their t50 founder, where d changes little. Under the top-down rule a failed check at
t50 also renames every finer level, so this error about doubled the churn at rho 3% and
8%.

The fixed band fails at medium and large changes because d moves more at coarse levels
(99th percentile 28 to 47 SNPs near t250) than the band allows (6). The calibrated band
follows the measured noise, level by level.

The cost, at t5: under the new version, 3.6% to 5.4% (rho 1%), 7.3% to 10.9% (rho 3%)
and 12% to 18% (rho 8%) of kept t5 members are more than 5 SNPs from their founder, by
at most 1 to 2, 2 to 3 and 3 SNPs. The record shows these d values.

What this means: the migration, not the attach rule, removes version churn. It works
equally for the top-down rule that M4 keeps. The bottom-up rule matters within a
version: it stops a coarse boundary from splitting close pairs at t10 and t25.

### 5.4 Tried and not kept

- **Dense isolates first inside a snapshot.** Ordering each snapshot by the number of
  snapshot mates within 5 SNPs, so that central isolates become founders, did little
  with monthly snapshots: t5 false splits fell by 0% to 7% and false links rose by 0% to
  12% (5 seeds, both rules). With yearly snapshots, false splits fell by 1% to 48% and
  false links rose by 26% to 151%. It moves along the same trade-off; it is not a gain.


## 6. What this does not solve

- **False splits stay.** Result 1 is a proof, not a weak point of this design. A label
  difference at t never rules an isolate out of an outbreak at t. SPEC 7.7 exclusion
  and a direct comparison stay the only ways to decide.
- **Large changes in d still rename.** The band hides nothing larger than h_t. When a
  new version changes d by more than the band (as a far reference did in M6), labels
  change and the map of SPEC 7.8 is needed. The release gate makes that a visible,
  deliberate choice.
- **History enters the label.** Under the migration, a label depends on the sequence of
  spec versions, not on the current version alone (result 2 says this is the price).
  Each version's founder table must stay published.
- **Spread grows by up to h_t.** A kept member can be t + h_t from its founder under the
  new version. The record shows the real d.
- **Coarse levels are looser under the bottom-up rule.** An isolate inherits its t50
  label from its fine founder, so it can sit up to about t50 + t25 + t10 + t5 from the
  t50 founder. Outbreak work uses fine levels; lineage work should read d in the record.
- **Recombination.** Imports that the filter misses enter d at every level, as before.
  CAST is a within-species method.
- **Not yet measured:** search cost of the bottom-up rule (issue 55); behaviour on a
  whole species at the scale of EnteroBase; TB, where the M6 study did not run.
- **The simulated d adds up exactly along the tree.** Real CAST d does not, because
  each pair has its own shared sites. The real data sets (5.1, 5.2) carry that effect.
- **The real CAST set is small.** 160 genomes give 100 pairs within 5 SNPs. The
  recombination filter ran only on pairs within 60 SNPs, so the filter test says
  nothing about t100 and t250. The order is the GenBank accession, a stand-in for the
  INSDC first-public date. No other species was tested with real CAST d.
- **The simulation is a stress test, not a calibration.** Its outbreaks are wider (up
  to about 10 SNPs) than most real Enteritidis outbreaks, so its false-split rates are
  higher than the real set's.

## 7. Decisions (2026-12-09)

Ant chose on 2026-12-09:

1. Labels cross a spec major version by founder-anchored migration with a calibrated
   band and a release gate, not by the recompute of SPEC 7.8. This is record
   `docs/decisions/0014-founder-anchored-migration.md`, accepted on 2026-12-09. SPEC 7.8
   stays as it is until a spec PR after milestone 4 rewrites it.
2. Label integers are numbered per level across the species (SnapperDB style), not per
   parent as in record 0005. The M4 build (ticket 58) takes this up.
3. This study and record 0014 go into the repo on a pull request.

Decided before this study, in the M4 build: M4 keeps the top-down rule and documents its
limit (SPEC 7.9); the accession is the last order-key tie. The bottom-up rule and the
bridges in the record stay proposals for a later spec change.

## 8. Reproduce

The code, outputs and run script are in this folder, with the all-pairs tool
`examples/stable_labels_allpairs.rs`.

Python 3 with numpy 2.5.3, and openpyxl 3.1.5 for the PHE sample dates. Part B also
needs the Rust toolchain of the repo and access to the NCBI FTP site.

```
analysis/stable_labels/run.sh            # Part A: about 10 min
analysis/stable_labels/run.sh WORK_DIR   # Part A, then Part B: about 1.5 h on 4 cores
```

Part A reruns sections 5.1, 5.3 and 5.4, and the label analysis of section 5.2 from the
stored CAST pair tables (`results/pairs_k31.tsv.gz`, `results/pairs_k25.tsv.gz`).
Part B makes those tables from scratch: it downloads the 160 assemblies (about 220 MB),
profiles them at k 31 and k 25 with `cast` (about 24 GB of profiles), computes all
12,720 pairs at each k with `examples/stable_labels_allpairs.rs` (about 25 min per k on
4 cores), and checks that the genome list and both tables equal the stored ones. The
tables in this folder came from a copy of that tool outside the repo; the repo tool gave
the same rows on 40 of the genomes (780 pairs).

| File | What it does | Output in `results/` |
| --- | --- | --- |
| `schemes.py` | The label rules: top-down (SPEC 7.3), bottom-up, LIN-style, single linkage; the migration; founder bridges; the calibrated band | |
| `sent14b_order.py` | Orders the 146 QC-pass PHE isolates by sample date (year-only dates sort as 1 July) | `sent14b_order.txt` |
| `run_real_table.py` | Section 5.1: label rules under two distance columns of the M6 pairs table | `sent_d_T1_near.json`, `sent_dmask_T0_own.json`, `sent_d_T2_mid.json` |
| `select_genomes.py` | Section 5.2: chooses the 160 assemblies | `cast_enteritidis_160_genomes.tsv` |
| `analyse_cast.py` | Section 5.2: change in d and label churn on the CAST pairs, in accession order | `cast_enteritidis.json` (inputs `pairs_k31.tsv.gz`, `pairs_k25.tsv.gz`, `cast_enteritidis_order.txt`) |
| `migrate_check.sh` | Issue 88: `cast name migrate --calibrate --churn` on the 160 real genomes, v1 at k 31 and v2 at k 25 (about 12 min on 4 cores, needs `WORK_DIR`): band h_t = 4, 3, 7, 3, 2, 3, 1, 1 from t250 to t0; 0 of 160 genomes change number at any level, so the gate passes. The stored study (section 5.2) gives the same 3, 2, 3, 1, 1 from t25 to t0 and 0% renamed; it differs at t250 to t50 because it used the unfiltered d where d is above 60 (the filter ran only up to there), and the tool uses the filtered d of every pair | `migrate_k31_k25_band.tsv`, `migrate_k31_k25_churn.tsv` |
| `sim_pop.py`, `run_sim.py` | Section 5.3: the simulated species and the experiments | |
| `multi.py`, `summarise_multi.py` | Section 5.3: 5 seeds, 3 sizes of change, recompute and fixed band | `multi.json`, `multi_summary.txt` |
| `multi_calibrated.py` | Section 5.3: the calibrated band | `multi_calibrated.json` |
| `test_density.py` | Section 5.4: density order inside a snapshot | `density.json` |
| `merged_view_check.py` | Issue 64: a consistency check of `cast name merged` against `founder_bridges` on the section 5.2 pair table (0 split pairs holds by construction), and the chaining per level (prints a table). Without the 90% `n` rule, so it overstates the chaining | |
