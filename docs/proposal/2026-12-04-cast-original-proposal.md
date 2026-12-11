# CAST: a reference-free, federated SNP typing scheme for bacteria

Dec 4, 2026 · @guv'nor

## Summary

I propose CAST, context-addressed site typing: name every variable position by the 30 bases flanking it rather than by a coordinate on a reference, and a pairwise SNP distance becomes a property of two genomes alone, computable anywhere, by anyone, with no shared reference, no allele registry and no central database. On a simulated population with known truth it reproduced the exact true distance on 94.5% of outbreak pairs and never overcounted, while three reference-based pipelines on the same assemblies disagreed with each other enough that 4.0% of pairs fell on different sides of a 10 SNP threshold depending only on the reference chosen. Two further pieces make it federable: a site-keyed sketch of about 10 kB per genome that separates substitution divergence from gene content, so candidate relatives can be found without moving data; and a nomenclature built on the priority rule, which over 100 random arrival orders gave one outcome where a greedy incremental scheme gave 100.

The honest verdict: the core distance idea is sound and largely SKA2's, promoted from an analysis tool to a naming system. The genuinely new parts are the site-keyed sketch, the site identifier as a citable object, and the convergent nomenclature. CAST does not solve recombination, it replaces a fixed denominator with a variable one, and the cross-platform question is untested. The cheapest decisive next step is not building CAST at all, it is measuring how much reference choice already moves real cluster assignments.

## The problem, stated precisely

The goal is a distance between two isolates that is a property of the two genomes alone. Today it also depends on the reference, the core alignment, the database contents and the order isolates arrived. A usable scheme needs five properties:

1. **Pairwise intrinsic.** d(A, B) is computable from A and B only. Adding isolate C never changes it. Core SNP alignments fail this, because the core shrinks as a dataset grows.
2. **Coordinate free.** No foundation reference, no allele registry, no curator assigning numbers. Two labs that have never spoken produce identical identifiers for the same variant.
3. **Single nucleotide resolution** within lineages, where 0 to 20 SNP decisions drive public health action.
4. **Federable.** Labs keep data where it is, publish small indexes, and fetch full data only for close candidates.
5. **Stable names.** Any human-readable cluster label must be convergent across nodes and must never split, only merge.

No existing scheme has all five. The closest, SKA2, has the first three but was not designed as a nomenclature or a federation protocol.

## Prior art and where each stops

Every current approach gives up at least one of the five properties. The pattern is that reference-free distance (SKA2) and decentralised identifiers (hashed cgMLST) both exist, but nobody has joined them into a nucleotide-level, federated nomenclature.

| Approach | What it does well | Where it stops |
| --- | --- | --- |
| [SnapperDB](https://doi.org/10.1093/bioinformatics/bty212) (Dallman et al. 2018) | SNP address to single-nucleotide resolution; scalable routine storage | One database per foundation reference; distances and addresses are not portable between references or databases |
| [SKA / SKA2](https://doi.org/10.1101/gr.279449.124) (Derelle et al. 2024) | Split k-mers give reference-free SNP calling; 0 false positives against distant references where Snippy averaged 89.1 in *S. pneumoniae* | Built as an analysis tool, not a nomenclature or protocol; SKF files are 16 MB per 3 Mb assembly; recall falls to 10 to 50% across a species |
| [Optimised SKA for MDRO transmission](https://doi.org/10.1099/mgen.0.001347) (Connor et al. 2025) | k = 19 from reads is best for transmission calls; concordant with cgMLST | Undercalls SNPs relative to Snippy when run on reads |
| [Hashed cgMLST, chewieSnake](https://doi.org/10.3389/fmicb.2021.649517) (Deneke et al. 2021) | Allele hashes remove the central allele registry | Needs an agreed scheme; about 1.73 SNPs per allele difference; 2% of close pairs shifted by 1 AD between reruns |
| [EnteroBase HierCC](https://doi.org/10.1098/rstb.2021.0240) (Achtman et al. 2022) | Hierarchical cgMLST clusters from species to transmission chains | Central database, curated scheme, allele not SNP resolution |
| [LIN codes](https://bigsdb.pasteur.fr/klebsiella/cgmlst-lincodes/) (Klebsiella, Institut Pasteur) | Prefix codes that never change once assigned | Assignment is order dependent and needs a single authority |
| [PopPUNK](https://poppunk.readthedocs.io) and Mash-style sketches | Fast lineage assignment, core and accessory distances | k-mer distances mix SNPs with gene content; no SNP resolution |
| [FracMinHash / sourmash](https://genome.cshlp.org/content/33/7/1061) (Hera et al. 2023) | Scaled sketches that are comparable across any two datasets without coordination | Sketches k-mers, so one SNP removes k sampled items; no allele-level comparison |
| [BacTaxID](https://www.biorxiv.org/content/10.64898/2025.12.09.693184v1.full) (Fernandez-de-Bobadilla and Lanza, preprint 2025) | Sketch-based ANI codes for 2.3 million genomes, L0 to L5 | Finest level 99.99% ANI, about 6 to 27 SNPs per Mb; per-genus schemes; periodic re-clustering |
| [Pandora](https://doi.org/10.1186/s13059-021-02473-1) (Colquhoun et al. 2021) | Pangenome reference graph removes single-reference bias | The graph is itself a shared foundation that must be versioned and distributed |
| [UShER-TB](https://www.medrxiv.org/content/10.1101/2025.07.22.25331806.full.pdf) (preprint 2025) | Placement onto a global tree at pandemic scale | Needs a reference coordinate system; works best in near-clonal species like *M. tuberculosis* |
| [KmerAperture](https://doi.org/10.1371/journal.pgen.1011184) (Moore et al. 2024) | Uses k-mer synteny to split core SNPs from accessory differences | Pairwise analysis tool; no federated identifiers |

Two 2026 preprints confirm the direction: SKA2 matched DNAdiff for [*M. tuberculosis* lineage clustering](https://www.biorxiv.org/content/10.64898/2026.02.05.703994v1.full) across reads, assemblies and closed genomes, while PopPUNK and Mash degraded on reads. On sequencing technology, [Hall et al. 2024](https://doi.org/10.7554/eLife.98300) showed ONT super-accuracy data with Clair3 or DeepVariant now matches or beats Illumina for bacterial SNP calling, which makes a technology-agnostic scheme realistic.

## The CAST design

CAST (context-addressed site typing) makes the genome sequence its own coordinate system. A site is addressed by the context around it, not by its own content: the variable base is deliberately excluded from the identifier, which is exactly why every allele at that position shares one name. Content addressing applies one level up, to profiles and cluster founders, which are named by the hash of what they contain. A variable position is named by the exact sequence that surrounds it, so any lab derives the same name from its own data, and distance is just a count of disagreements at names two isolates share.

&#91;embedded content: CAST federation tiers · 5 steps\]

Only tier 2 crosses a lab boundary by default. Tiers 3 to 5 can run on any node, and every result can be re-derived by a third party.

### 1. Sites named by their flanks

A site is the middle base of a 31-mer. Its identifier is the two 15-base flanks, 2-bit packed into 60 bits and canonicalised over strands. That fits in one 64-bit integer exactly, so identifiers are lossless and collision free; no hash and no registry are involved. This is the SKA split k-mer, promoted from an internal data structure to a public, permanent name for a nucleotide position.

A profile is the set of (site, base) pairs whose flanks occur once in that genome. Repeats, palindromes and windows containing an N are dropped. Each site also keeps its contig and offset in the isolate's own assembly, used only for the recombination filter below.

### 2. A pairwise intrinsic distance

d(A, B) is the number of shared sites with different bases, reported with n(A, B), the number of shared sites. It depends on A and B and the frozen spec (k, filters) and nothing else. Two consequences matter for federation: a new isolate never changes an existing distance, and single-linkage clusters can only ever merge, never split.

### 3. A pairwise recombination filter, without a reference

Mismatches between clonal relatives are roughly uniform along the genome. CAST orders the shared sites by A's own contig coordinates and flags any 1,000-site window whose mismatch count exceeds a Poisson tail bound (Bonferroni over windows, alpha = 0.001). Flagged windows are removed from both d and n. This is Gubbins-like density reasoning done per pair in the isolate's own coordinates, so it needs no reference and no alignment of the whole population.

### 4. A site-keyed sketch for federated search

The sketch keeps a site if a public hash of its flanks falls below 2^64 / s, with s = 1000. The middle base is not hashed. Every isolate that has a site therefore keeps it whatever allele it carries, so two sketches compare alleles at the same random positions. Ordinary MinHash and FracMinHash hash whole k-mers, so one SNP removes up to k sampled items and divergence is confounded with gene content. The site-keyed sketch separates the two axes: shared-site Jaccard measures gene content, allele mismatch rate measures substitution divergence. Size is about 1,500 entries, roughly 12 kB, for a 1.6 Mb genome.

### 5. The federation protocol

1. Each lab computes the profile and sketch locally from reads or an assembly, under a versioned spec.
2. It publishes the sketch, a content hash of the profile, and metadata to an append-only, signed index it hosts itself. Indexes are mirrored by gossip; the union of indexes is the global state, so merging is conflict free.
3. A query sketch is compared against any set of mirrored sketches to find candidate relatives.
4. Exact distances are computed only for candidates, by fetching the QC-masked assembly (already deposited in INSDC) or the profile, and recomputing locally. Any party can verify any published distance.

### 6. Names that converge without a curator

At each threshold (0, 2, 5, 10, 25, 50, 100, 250 SNPs) CAST takes single-linkage components, which are a pure function of the isolate set. Each component is named after its member with the earliest publication time, ties broken by content hash. This is the priority rule of biological nomenclature applied to clusters. Any two nodes holding the same isolates derive identical names with no coordination. When a bridging isolate joins two components, the older name wins and the younger becomes a recorded synonym. Because d is pairwise intrinsic, a cluster can never split.

**What a name looks like.** A cluster founder is identified by the first 64 bits of the SHA-256 of its canonical profile, written in base32 as 13 characters, abbreviable to the shortest unique prefix the way git abbreviates commits. Sixty-four bits keeps the chance of any collision across ten million genomes near one in 400,000, and the full identifier always resolves; the abbreviation is display only.

An isolate's address has one field per threshold, coarse to fine. Written out in full it repeats the founder wherever a level did not subdivide:

```text
threshold  250     100     50      25      10      5       2       0
founder    K7F2QX  K7F2QX  K7F2QX  R9TD4X  R9TD4X  B2NW8H  B2NW8H  B2NW8H
```

The canonical short form drops the repeats, since the level list is fixed by the spec version:

```text
cast:1/t250.K7F2QX/t25.R9TD4X/t5.B2NW8H
```

Read as: this isolate is in the lineage founded by K7F2QX, in the sublineage founded by R9TD4X, in the 5 SNP cluster founded by B2NW8H. It is the SNP address with integers replaced by founder identifiers, and that substitution is what removes the central counter.

**What a merge looks like.** Suppose a new isolate bridges the 5 SNP clusters founded by B2NW8H and by F4LQ2S, and B2NW8H was published first. The merged cluster is B2NW8H. Isolates previously addressed under F4LQ2S now resolve to B2NW8H, and F4LQ2S is recorded in the index as a synonym of B2NW8H from that date. The old name never dangles and never comes to mean something else: an address printed last year stays interpretable, it just acquires a successor.

### Does CAST meet the five requirements?

Three are met outright, two are met with a qualification I would not want glossed over.

| Requirement | Met | The qualification |
| --- | --- | --- |
| 1. Pairwise intrinsic | Yes | d(A, B) depends only on A, B and the spec version. Demonstrated: adding isolates never changed an existing distance, and clusters only merged. |
| 2. Coordinate free | Yes, with one shared artefact | There is no reference, no registry and no curator, but there is still a frozen spec: k, the strand canonicalisation, the single-copy and ambiguity filters, the sketch scale, the threshold ladder. Profiles built under different spec versions are not comparable. That is a far smaller shared object than a reference genome, and it can be versioned and tested, but it is not nothing, and claiming zero shared state would be false. |
| 3. SNP resolution | Yes, within species | 94.5% exact on outbreak pairs, never overcalling. Across species boundaries recall halves, so this is a within-species method, as SKA2 is. |
| 4. Federable | By design, untested at scale | The protocol is sound: append-only signed indexes, conflict-free union, 10 kB published per genome, exact distances recomputed by anyone. Not yet shown is sublinear candidate search in a database with a dominant clone, where the sketch tier will return large candidate sets. |
| 5. Stable names | Partly | Convergent and merge-only are both demonstrated: one outcome over 100 random arrival orders against 100 for a greedy scheme, and every change under growth was a merge. Human-readable is not met, and convergence holds only between nodes that hold the same isolates. See below. |

The weakest two are requirements 2 and 5. On requirement 2, the weakness is the frozen spec. Honest framing: CAST replaces a shared biological object, which drifts and is chosen by whoever set the database up, with a shared technical object, which can be pinned, tested and version-checked in software. That is the real claim, and it is smaller than "no shared foundation at all".

On requirement 5 there are three problems, and the first is the one I glossed over.

**The names are not human-readable.** `cast:1/t250.K7F2QX/t25.R9TD4X/t5.B2NW8H` converges and only merges, but nobody says it on a phone call, remembers it, or spots that two of them are related. That matters more than it sounds. ST131 and the 5.11.3 style SNP address are used daily because they are short, sayable and ordered; a base32 digest is none of those. The requirement as written is not met.

There is a fix that does not reintroduce an authority. Encode the founder identifier as pronounceable syllables rather than base32, in the manner of proquint, where 16 bits become one five-letter sayable word. Sixty-four bits is four words, and within a species 32 bits is usually enough for display, so a cluster becomes `lusab-babad` rather than `K7F2QX`. It is a pure function of the same bits, so it costs nothing in convergence, and it can be spoken. It still is not ordered, and it still carries no information about relatedness, which an integer ladder does. I think that is an acceptable price for removing the counter, but it is a price, and an epidemiologist who has worked with SNP addresses for a decade may disagree.

The alternative is to name a founder by its INSDC accession rather than its hash, giving human-tractable, provenance-bearing names with no new registry. The costs are that an isolate must be deposited before it can found a cluster, the name then depends on a database rather than on the genome, and a withdrawn accession breaks the name. I lean towards the hash with a pronounceable rendering, but this is a genuine fork in the design and it is yours to call.

**Convergence is conditional on holding the same isolates.** The proof is that two nodes with the same isolate set derive the same names. In a real federation nodes mirror different subsets, so a node that has not yet seen a bridging isolate will show two clusters where a better-informed node shows one. Names are convergent in the eventual-consistency sense and monotone under growth, not convergent at every instant. Practically, any name should be quoted with the index state it was computed against, in the way a git describe is quoted against a commit.

**An isolate's address does change on merge.** Cluster labels only merge, but the address printed on an isolate changes when its cluster is absorbed, because the older founder wins. LIN codes deliberately avoid this: once assigned, a LIN code never changes. CAST trades that for never needing a curator to assign the code in the first place. Old addresses stay resolvable through the synonym record, so nothing is lost, but anyone who has written a CAST address into a report has a name with a successor, and systems quoting them need to resolve rather than string-match.

## Proof of concept

I simulated a population where the answer is known and ran CAST against a conventional reference-based pipeline on it. CAST reproduced the true pairwise distance on 94.5% of outbreak pairs and never overcounted; the three reference pipelines, run on the same assemblies, agreed with the truth on 15 to 28% and disagreed with each other.

### Setup

60 isolates in three lineages. The pangenome is a 1 Mb backbone plus 40 accessory segments; mutations fall across the whole pangenome, so accessory SNPs are real inherited differences. A 40-isolate outbreak sits inside lineage 1 at 0 to 20 SNPs. Confounders: ten identical 1.3 kb IS copies, ten hypervariable 5 kb loci, accessory gain and loss on every branch, small indels, and two 15 kb recombination imports from a lineage 3 donor into two outbreak isolates. Assemblies are fragmented at repeats and at random breakpoints. Ten outbreak isolates were also assembled a second time under a different fragmentation with two base errors, standing in for a second lab. Code is in the project files.

Two truths are available: the **shared-content truth**, meaning differences over sequence both isolates have, which is what CAST targets; and the **core-only truth**, meaning backbone differences only, which is what a reference pipeline targets. They are not the same, and the difference matters below.

&#91;embedded content: simulation, 60 isolates · 703 clonal outbreak pairs\]

### Distance accuracy

| Pair class | n | Exact | Within 1 | Max overcall | Recall |
| --- | --- | --- | --- | --- | --- |
| Clonal, 0 to 50 SNPs | 703 | 94.5% | 100% | 0 | 99.7% |
| Recombinant pair, filter off | 77 | 0% | 0% | 204 | 666% |
| Recombinant pair, filter on | 77 | 61.0% | 68.8% | 5 | 105% |
| Divergent, over 2,000 SNPs | 525 | 0% | 0% | none | 50.8% |

CAST never overcalls within lineages; it undercalls by one where a second SNP falls within 15 bases. The pairwise recombination filter cut the error on imported segments from a mean of 103 SNPs to 1.0 and left clonal pairs untouched. Across species boundaries only 64% of sites are shared and recall halves, so CAST is a within-species method, as SKA2 is.

### Reference choice versus no reference

On the same 48 clonally related assemblies, with recombinants removed:

| Method | Exact vs shared-content truth | Mean error | ARI at 10 SNPs vs shared truth | Callable genome |
| --- | --- | --- | --- | --- |
| CAST, filtered | 94.5% | -0.06 | 1.00 | n/a |
| Reference, same lineage | 27.7% | -1.47 | 0.55 | 92.0% |
| Reference, 0.8% divergent | 14.5% | -1.54 | 0.34 | 85.7% |
| Reference, 1.8% divergent | 24.8% | -1.13 | 0.26 | 82.4% |

The honest reading: most of the reference pipelines' error is not noise, it is definitional. They only see the backbone, so they systematically miss accessory SNPs, and against the core-only truth they score 28 to 34%, which is much better. The real finding is **disagreement between references**: pairwise ARI between the three reference pipelines at a 10 SNP threshold was 0.58 to 0.81, and 45 of 1,128 pairs (4.0%) fell on different sides of the 10 SNP line depending only on which reference was used. That is the reproducibility problem stated as a number. CAST has no such knob.

### Cross-lab reproducibility

Ten isolates reassembled under different fragmentation with two injected base errors gave a self-distance of exactly 2, the injected errors, and shared 99.5 to 99.7% of sites with their lab A profile. Distances from the lab B copy to other outbreak isolates shifted by 0 to 3 SNPs, 82% of them by 1 or less. Against distant isolates the shift reached 91, because fragmentation changes which sites survive the single-copy filter. So CAST is reproducible across labs where it matters, in the outbreak range, and the residual error is assembly quality, not the method.

### Sketch and nomenclature

The site-keyed sketch at s = 1000 is about 1,200 entries, roughly 10 kB per genome. It retrieved 100% of true neighbours within 25 SNPs, with a mean candidate set of 49 of 59 isolates in this small, dense population. It estimates substitution counts well only above about 1,000 SNPs (ratio to exact 0.92, IQR 0.77 to 1.23); below that it returns zero, as expected when 1 site in 1,000 is kept. It is a lineage filter, not a distance.

Nomenclature behaved as designed: over 100 random arrival orders the priority rule produced 1 distinct outcome and a greedy incremental scheme produced 100. Growing the set from 5 to 48 isolates, every name change was a merge; none was a split or an arbitrary rename.

## Critical assessment

### What is actually new

Be clear about the boundary. The split k-mer is Harris's and Derelle's. Content-addressed identifiers are chewieSnake's idea at the allele level. FracMinHash is Irber's and Hera's. Priority is Linnaean. CAST's novelty is in four joins, not in a new primitive:

1. **Promoting the split k-mer from a data structure to a public name for a nucleotide position.** SKA treats split k-mers as internal; CAST makes the 60-bit flank-pair the permanent, registry-free identifier of a variable site. That is what lets a SNP be cited, not just counted.
2. **The site-keyed sketch.** Hashing the flanks and keeping the allele separates substitution divergence from gene content. Standard sketches conflate them. I have not found this in the literature, and it is the piece I would most want someone to tell me already exists.
3. **A pairwise, reference-free recombination filter** in the query isolate's own contig coordinates, rather than a population-wide Gubbins run that breaks pairwise intrinsicness.
4. **A nomenclature whose convergence is proved rather than coordinated**, by making names a pure function of the isolate set plus publication order, with merge-only semantics.

### Where it could fail

**Recombination is the hardest case, not a solved one.** My filter rescued the simulated 15 kb imports because they were long, divergent and clean. Real imports in *Streptococcus pneumoniae* or *Helicobacter pylori* are often short, mosaic and from near relatives, where no density test can separate them from clonal variation. In highly recombinogenic species CAST will behave like any SNP method and overestimate relatedness distance. The filter also removes sites from the denominator, which means two isolates can end up compared on different numbers of sites depending on who else is in the pair. The distance stays pairwise intrinsic; the interpretation gets harder.

**Gene content silently changes the denominator.** CAST compares shared sites, so an isolate that loses a 40 kb prophage is compared to its sibling over less sequence. It cannot report a SNP in sequence one of them lacks, which is correct, but it means n(A, B) must always be reported with d(A, B), and thresholds must be defined per unit of shared sequence, not as raw counts. SnapperDB users are used to a fixed denominator. This is a real change in practice.

**Single-copy filtering loses the hardest regions.** Dropping repeated split k-mers removes IS elements, rRNA operons and recent duplications. This is the same tradeoff as the core genome, imposed per pair rather than per dataset, and in species where mobile elements carry the epidemiologically important variation it loses that variation.

**Sequencing technology.** My simulation injected base errors but did not model ONT indel behaviour or Illumina's trouble in variant-dense regions. Hall et al. 2024 found that these two platforms disagree in opposite directions, and that ONT super-accuracy with Clair3 now beats Illumina. A split k-mer is destroyed by a single flank error, so error rate hits site recovery more than it hits allele accuracy, and systematically different platforms will share systematically different site sets. This is the most likely place for CAST to break in the real world and it is the first thing I would test with real data.

**Assembly or read provenance.** Cross-lab self-distance was exactly 2, the injected errors, but shared sites moved by 0.5%. If one lab submits reads and another submits a polished hybrid assembly, the shared site set shifts further. A frozen spec has to pin not just k but the QC and the input type, and a conformance test suite has to exist, or the whole premise fails quietly.

**Scalability past a point.** A profile is about 1.2 million sites, so exact pairwise comparison is cheap for hundreds but not for millions. The sketch tier handles that, but my sketch only separated lineages, not outbreaks, and in a real database it would return large candidate sets for dominant clones. Making the candidate step sublinear with an inverted index on sampled sites is unsolved work, not a detail.

**Nomenclature depends on publication time, which is a social fact.** Two labs that disagree about which isolate was published first derive different names. The timestamps must be in the signed index entries, and clock disputes must have a tiebreak, which I set to the content hash. That works technically. Whether public health agencies will accept a name assigned by a hash tiebreak is a governance question, not a computational one.

**Single linkage chains.** This is inherited from SNP addresses and not fixed here. Merge-only naming makes chaining permanent: once two clusters merge through an intermediate, nothing in the scheme ever separates them again. That is a deliberate tradeoff for stability and it will annoy epidemiologists.

### The honest verdict

CAST is a plausible and, I think, implementable scheme that solves the reference-dependence problem properly and the federation problem credibly. It does not solve recombination, and it trades a fixed denominator for a variable one. Its advantage over simply standardising on SKA2 plus an agreed sketch exchange format is real but narrower than the framing suggests: the genuine additions are the site-keyed sketch, the identifier as a citable object, and the convergent nomenclature. If someone shows me the site-keyed sketch already exists, what remains is mostly protocol and governance design, which is still worth doing but is not a methods paper.

## Validation plan

The simulation above is a sanity check, not evidence. Five studies would settle whether CAST works, roughly in order of how cheaply they could kill it.

**1. Concordance with established SNP addresses.** Take a *Salmonella* or STEC collection already addressed in SnapperDB and compute CAST distances on the same isolates. Report Spearman correlation and, more importantly, the adjusted Wallace coefficient in both directions between SNP address clusters at t5, t10, t25 and CAST clusters at matched thresholds. Deneke et al. used exactly this framing for hashed cgMLST against SNPs and reported 0.922 and 0.968; anything much below that is a problem. Do the same against EnteroBase HierCC and against chewieSnake hashes.

**2. Reference-swap experiment, with real data.** Repeat my simulation finding on a real outbreak: run the same isolates through SnapperDB against three or four references at different distances and count how many pairs cross the operational threshold depending on the reference. Publish that number. It is the single most persuasive figure for why any of this matters, and it needs no new method.

**3. Platform and pipeline ring trial.** The same DNA extracts sequenced on Illumina, ONT super-accuracy and a hybrid, processed by three laboratories with their own QC, each publishing a CAST profile. Metrics: self-distance between replicates (target 0 to 2), shared site fraction (target over 99%), and the maximum change in distance to a fixed panel of reference isolates. This is where CAST either survives or does not, and it also produces the conformance suite the spec needs.

**4. Recombination stress test.** Species with rising recombination: *Salmonella* Typhimurium, *E. coli* ST131, *Klebsiella pneumoniae*, *S. pneumoniae*, *Campylobacter jejuni*. Compare CAST's pairwise filter with Gubbins run on a whole-population alignment, measuring how many Gubbins-detected recombinant regions the pairwise test recovers, and how much clonal signal it wrongly removes. My guess is that it holds for *Salmonella* and *Listeria* and degrades badly for *S. pneumoniae* and *Campylobacter*, and I would rather know than assume.

**5. Federated simulation at scale.** Partition 50,000 to 100,000 public genomes among ten simulated nodes with staggered deposition. Check: that every node derives identical names from the same union of indexes; that names only ever merge; the end-to-end latency of a query against mirrored sketches; and the candidate set size in a dominant clone such as *Salmonella* Enteritidis, where sketch filtering will be least selective.

**Benchmark material.** Use the FDA and NCBI benchmark datasets that already have curated truth, TreeToReads (McTavish et al. 2017) for simulation with controllable reference distance, and published outbreaks with epidemiological truth independent of sequencing. The 2026 *M. tuberculosis* reference-free clustering preprint is a good comparator, with the caveat that it used only simulated reads.

**What would make me abandon the design.** Any of: self-distance between platforms exceeding about 5 SNPs after QC; shared site fraction between labs below 95%; the pairwise recombination filter removing more than a few percent of genuine clonal SNPs; or concordance with SnapperDB addresses below adjusted Wallace 0.85 in a well-behaved species.

## Open decisions

Four things I could not settle without you.

**k.** I used 31 so the site ID packs into exactly 64 bits, which is elegant. Connor et al. 2025 found k = 19 optimal for MDRO transmission detection from reads. Nineteen packs into 36 bits with room for a version tag, but shorter flanks mean more repeat collisions and more sites dropped. This needs a per-species empirical answer, which argues for k in the spec version rather than a single global value, at the cost of making profiles with different k incomparable.

**Whether sites or masked assemblies are the exchange unit.** Publishing profiles is more private and bandwidth-light; publishing QC-masked assemblies is simpler, already happens via INSDC, and lets anyone recompute under a future spec. I lean towards assemblies as the archival object and profiles as a cache, but that weakens the privacy argument for federation.

**Denominator policy.** Raw d, or d normalised per megabase of shared sites? Raw matches current practice and existing thresholds; normalised is more defensible when gene content varies. Both must be reported, but only one can drive the cluster thresholds.

**Whether this becomes a proposal or software.** The cheapest next step is study 2, the reference-swap experiment, which uses existing tools and makes the case independently of CAST. The next cheapest is a Rust implementation of the profile and sketch, which is a few hundred lines on top of ska.rust's primitives. Writing the spec and the governance model is the slowest and least fun, and is the part that actually decides whether anyone adopts it.

## References

Literature retrieved from PubMed, bioRxiv, medRxiv and the web on 4 December 2026. Preprints are flagged and have not been peer reviewed.

- Dallman T, Ashton P, Schafer U, Jironkin A, Painset A, Shaaban S, Hartman H, Myers R, Underwood A, Jenkins C, Grant K. SnapperDB: a database solution for routine sequencing analysis of bacterial isolates. *Bioinformatics* 2018;34(17):3028-3029. [10.1093/bioinformatics/bty212](https://doi.org/10.1093/bioinformatics/bty212)
- Derelle R, von Wachsmann J, Maklin T, Hellewell J, Russell T, Lalvani A, Chindelevitch L, Croucher NJ, Harris SR, Lees JA. Seamless, rapid, and accurate analyses of outbreak genomic data using split k-mer analysis. *Genome Research* 2024;34(10):1661-1673. [10.1101/gr.279449.124](https://doi.org/10.1101/gr.279449.124)
- Connor CH, Higgs CK, Horan K, Kwong JC, Grayson ML, Howden BP, Seemann T, Gorrie CL, Sherry NL. Rapid, reference-free identification of bacterial pathogen transmission using optimized split k-mer analysis. *Microbial Genomics* 2025;11(3). [10.1099/mgen.0.001347](https://doi.org/10.1099/mgen.0.001347)
- Deneke C, Uelze L, Brendebach H, Tausch SH, Malorny B. Decentralized investigation of bacterial outbreaks based on hashed cgMLST. *Frontiers in Microbiology* 2021;12:649517. [10.3389/fmicb.2021.649517](https://doi.org/10.3389/fmicb.2021.649517)
- Achtman M, Zhou Z, Charlesworth J, Baxter L. EnteroBase: hierarchical clustering of 100 000s of bacterial genomes into species/subspecies and populations. *Philos Trans R Soc Lond B* 2022;377(1861):20210240. [10.1098/rstb.2021.0240](https://doi.org/10.1098/rstb.2021.0240)
- Colquhoun RM, Hall MB, Lima L, Roberts LW, Malone KM, Hunt M, Letcher B, Hawkey J, George S, Pankhurst L, Iqbal Z. Pandora: nucleotide-resolution bacterial pan-genomics with reference graphs. *Genome Biology* 2021;22(1):267. [10.1186/s13059-021-02473-1](https://doi.org/10.1186/s13059-021-02473-1)
- Moore MP, Laager M, Ribeca P, Didelot X. KmerAperture: retaining k-mer synteny for alignment-free extraction of core and accessory differences between bacterial genomes. *PLoS Genetics* 2024;20(4):e1011184. [10.1371/journal.pgen.1011184](https://doi.org/10.1371/journal.pgen.1011184)
- Hall MB, Wick RR, Judd LM, Nguyen AN, Steinig EJ, Xie O, Davies M, Seemann T, Stinear TP, Coin L. Benchmarking reveals superiority of deep learning variant callers on bacterial nanopore sequence data. *eLife* 2024;13:e98300. [10.7554/eLife.98300](https://doi.org/10.7554/eLife.98300)
- Hera MR, Pierce-Ward NT, Koslicki D. Deriving confidence intervals for mutation rates across a wide range of evolutionary distances using FracMinHash. *Genome Research* 2023;33(7):1061-1068. [genome.cshlp.org/content/33/7/1061](https://genome.cshlp.org/content/33/7/1061)
- McTavish EJ, Pettengill J, Davis S, Rand H, Strain E, Allard M, Timme RE. TreeToReads: a pipeline for simulating raw reads from phylogenies. *BMC Bioinformatics* 2017;18(1):178. [10.1186/s12859-017-1592-1](https://doi.org/10.1186/s12859-017-1592-1)
- Valiente-Mullor C et al. One is not enough: on the effects of reference genome for the mapping and subsequent analyses of short-reads. *PLoS Computational Biology* 2021;17(1):e1008678. [10.1371/journal.pcbi.1008678](https://doi.org/10.1371/journal.pcbi.1008678)
- Fernandez-de-Bobadilla MD, Lanza VF. BacTaxID: a universal framework for standardized bacterial classification. bioRxiv preprint, December 2025. [biorxiv.org/content/10.64898/2025.12.09.693184v1.full](https://www.biorxiv.org/content/10.64898/2025.12.09.693184v1.full)
- Chilengue AFC, Whiley DJ, Cox K, Domingo-Sananes MR, Meehan CJ. Reference-free clustering as an epidemiological tool for *Mycobacterium tuberculosis* lineage typing. bioRxiv preprint, February 2026. [biorxiv.org/content/10.64898/2026.02.05.703994v1.full](https://www.biorxiv.org/content/10.64898/2026.02.05.703994v1.full)
- UShER-TB: scalable, comprehensive, accessible phylogenomic analysis of *Mycobacterium tuberculosis*. medRxiv preprint, July 2025. [medrxiv.org/content/10.1101/2025.07.22.25331806](https://www.medrxiv.org/content/10.1101/2025.07.22.25331806.full.pdf)
- Institut Pasteur BIGSdb Klebsiella cgMLST LIN codes. [bigsdb.pasteur.fr/klebsiella/cgmlst-lincodes](https://bigsdb.pasteur.fr/klebsiella/cgmlst-lincodes/)
- PopPUNK documentation, query assignment. [poppunk.readthedocs.io](https://poppunk.readthedocs.io)
- SKA2 source. [github.com/bacpop/ska.rust](https://github.com/bacpop/ska.rust)
