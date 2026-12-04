# Prior art

Read this before claiming anything in CAST is novel. Most of it is not.

## The problem

A universal typing scheme needs five properties. No existing scheme has all five.

1. **Pairwise intrinsic.** `d(A, B)` computable from A and B alone; adding C never
   changes it. Core SNP alignments fail this because the core shrinks as data grows.
2. **Coordinate free.** No foundation reference, no allele registry, no curator.
3. **SNP resolution** within lineages, where 0 to 20 SNP decisions drive action.
4. **Federable.** Data stays put, small indexes are published, full data is fetched
   only for close candidates.
5. **Stable names.** Convergent across nodes, merge-only, and human-readable.

## Where each approach stops

| Approach | Does well | Stops at |
| --- | --- | --- |
| SnapperDB (Dallman 2018, 10.1093/bioinformatics/bty212) | SNP address at single-nucleotide resolution, scalable routine storage | One database per foundation reference; addresses not portable between references |
| SKA / SKA2 (Derelle 2024, 10.1101/gr.279449.124) | Reference-free SNP calling; 0 false positives against distant references where Snippy averaged 89.1 in *S. pneumoniae* | An analysis tool, not a nomenclature or protocol; recall 10 to 50% across a species |
| Optimised SKA (Connor 2025, 10.1099/mgen.0.001347) | k = 19 from reads best for transmission; concordant with cgMLST | Undercalls SNPs relative to Snippy on reads |
| chewieSnake hashed cgMLST (Deneke 2021, 10.3389/fmicb.2021.649517) | Allele hashes remove the central registry | Needs an agreed scheme; ~1.73 SNPs per allele difference; 2% of close pairs shifted 1 AD between reruns |
| EnteroBase HierCC (Achtman 2022, 10.1098/rstb.2021.0240) | Hierarchical clusters from species to transmission chain | Central database, curated scheme, allele not SNP resolution |
| LIN codes (Institut Pasteur, Klebsiella BIGSdb) | Prefix codes that never change once assigned | Order-dependent assignment, single authority |
| PopPUNK, Mash | Fast lineage assignment, core and accessory distances | k-mer distances mix SNPs with gene content; no SNP resolution |
| FracMinHash / sourmash (Hera 2023) | Scaled sketches comparable without coordination | Sketches whole k-mers, so one SNP removes up to k items; no allele-level comparison |
| BacTaxID (preprint 2025) | Sketch-based ANI codes over 2.3M genomes | Finest level 99.99% ANI, roughly 6 to 27 SNPs/Mb; per-genus schemes; periodic re-clustering |
| Pandora (Colquhoun 2021, 10.1186/s13059-021-02473-1) | Pangenome graph removes single-reference bias | The graph is itself a shared foundation to version and distribute |
| UShER-TB (preprint 2025) | Placement on a global tree at scale | Needs a reference coordinate system |
| KmerAperture (Moore 2024, 10.1371/journal.pgen.1011184) | k-mer synteny separates core from accessory | Pairwise tool, no federated identifiers |

## Two 2026 preprints worth tracking

- Reference-free clustering for *M. tuberculosis* lineage typing (Chilengue et al.,
  bioRxiv 10.64898/2026.02.05.703994): SKA2 matched DNAdiff across reads, assemblies
  and closed genomes; PopPUNK and Mash degraded on reads. Simulated reads only.
- Hall et al. 2024 (10.7554/eLife.98300): ONT super-accuracy with Clair3 or
  DeepVariant now matches or beats Illumina for bacterial SNP calling, and the two
  platforms fail in opposite ways. This is what makes a platform-agnostic scheme
  plausible, and also what makes the ring trial essential.

## What is actually new in CAST

Four joins, not new primitives:

1. Promoting the split k-mer from an internal data structure to a **public, permanent
   name for a nucleotide position**, so a SNP can be cited rather than only counted.
2. The **site-keyed sketch**: hash the flanks, keep the allele, which separates
   substitution divergence from gene content. Standard sketches conflate them. I have
   not found this in the literature; verify before claiming it.
3. A **pairwise, reference-free recombination filter** in the query isolate's own
   coordinates, rather than a population-wide run that breaks pairwise intrinsicness.
4. A **nomenclature whose convergence is proved rather than coordinated**, by making
   names a pure function of the isolate set plus publication order, merge-only.

Everything else is borrowed: the split k-mer is Harris's and Derelle's, content
addressing of alleles is chewieSnake's, FracMinHash is Irber's and Hera's, priority is
Linnaean.

## Honest verdict on novelty

If SKA2 already exposes the site identifier as a stable public object, what remains is
mostly protocol and governance design. That is still worth doing, but it is not a
methods paper. Milestone 0 exists to settle this before anyone writes an abstract.
