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
| EnteroBase HierCC (Zhou 2021, 10.1093/bioinformatics/btab234; Achtman 2022, 10.1098/rstb.2021.0240) | Hierarchical clusters from species to transmission chain; codes static once assigned | Central database, curated scheme, allele not SNP resolution; ties go to the oldest cluster, so names depend on arrival order |
| LIN codes (Hennart 2022, 10.1093/molbev/msac135; Palma, 10.1371/journal.pbio.3003781) | Prefix codes that never change once assigned; schemes for *Klebsiella*, *Listeria*, *N. gonorrhoeae* | Order-dependent assignment, single authority (BIGSdb-Pasteur, PubMLST), frozen locus scheme |
| kSNP (Gardner and Hall 2013, 10.1371/journal.pone.0081760, PMID 24349125) | Reference-free SNPs from k-mers; a SNP locus is an odd-length k-mer with a variable middle base, the same as the CAST site; used on the 2011 *E. coli* O104:H4 outbreak | Population tool: the SNP set depends on the target set, so no pairwise-intrinsic names |
| EFSA-ECDC One Health WGS system, PulseNet 2.0 | Hashed cgMLST (chewBBACA CRC32, MD5) removes the allele registry; routine cross-border cluster codes | Fixed locus scheme; cluster codes issued centrally |
| PopPUNK, Mash | Fast lineage assignment, core and accessory distances | k-mer distances mix SNPs with gene content; no SNP resolution |
| FracMinHash / sourmash (Hera 2023) | Scaled sketches comparable without coordination | Sketches whole k-mers, so one SNP removes up to k items; no allele-level comparison |
| BacTaxID (preprint 2025) | Sketch-based ANI codes over 2.3M genomes | Finest level 99.99% ANI, roughly 6 to 27 SNPs/Mb; per-genus schemes; periodic re-clustering |
| Pandora (Colquhoun 2021, 10.1186/s13059-021-02473-1) | Pangenome graph removes single-reference bias | The graph is itself a shared foundation to version and distribute |
| UShER-TB (preprint 2025) | Placement on a global tree at scale | Needs a reference coordinate system |
| KmerAperture (Moore 2024, 10.1371/journal.pgen.1011184) | k-mer synteny separates core from accessory | Pairwise tool, no federated identifiers |
| TRACS (2026, 10.1038/s41564-026-02339-x, PMID 42032281) | Masks high-SNP-density regions for each pair; the filter improved transmission calls on simulated pneumococcal pairs | Reference alignment; thresholds fitted per dataset |
| Verticall (preprint 2026, 10.64898/2026.04.21.719734) | Aligns two assemblies with minimap2 and masks horizontal windows for each pair, with no reference | No truth set; authors report poor masking on *E. coli*; symmetry for (A, B) and (B, A) not stated |

## Two 2026 preprints worth tracking

- Reference-free clustering for *M. tuberculosis* lineage typing (Chilengue et al.,
  bioRxiv 10.64898/2026.02.05.703994): SKA2 matched DNAdiff across reads, assemblies
  and closed genomes; PopPUNK and Mash degraded on reads. Simulated reads only.
- Hall et al. 2024 (10.7554/eLife.98300): ONT super-accuracy with Clair3 or
  DeepVariant now matches or beats Illumina for bacterial SNP calling, and the two
  platforms fail in opposite ways. This is what makes a platform-agnostic scheme
  plausible, and also what makes the ring trial essential.

## Cross-lab agreement on outbreak calls

- Mixão et al. 2025 (10.1038/s41467-025-59246-8) ran the pipelines of institutes from 7 European
  countries on the same 2,307 to 3,686 genomes per species. For each outbreak-level cluster, the
  median gap between allele pipelines in the threshold needed to detect it was 2 AD (allele
  differences: loci with different allele numbers). An allowance of up to 2 AD above the
  threshold raised exact cluster overlap from 84.5% to 93.0% (*L. monocytogenes*, 7 AD,
  MentaLiST excluded) and from 79.0% to 89.8% (*S. enterica*, 14 AD).
- The ECDC EQA-8 *Listeria* round (2020) found the cluster in 14 of 14 WGS labs. Labs reported
  within-cluster ranges of 0-2 to 0-5 AD and 0-3 to 0-12 SNPs. Only 7 of 14 labs flagged a genome
  spiked with about 15% same-species contamination.
- No published ring trial tests a reference-free, pairwise SNP distance across labs. CAST's
  exclusion margin is a guess until one does.

## What is actually new in CAST

Four joins, not new primitives:

1. Promoting the split k-mer from an internal data structure to a **public, permanent
   name for a nucleotide position**, so a SNP can be cited rather than only counted.
2. The **site-keyed sketch**: hash the flanks, keep the allele, which separates
   substitution divergence from gene content. Standard sketches conflate them. A
   literature search on 2026-12-05 checked 8 sketch methods (MinHash, FracMinHash,
   MaxGeomHash and others) and found none that keeps the allele at a hashed site. The
   search was narrow, so this is not refuted, not proven.
3. ~~A pairwise, reference-free recombination filter~~. **Not new.** TRACS and Verticall
   (table above) already mask recombination one pair at a time, and Verticall needs no
   reference. CAST can claim only a narrower point: a filter that gives the same result
   for (A, B) and (B, A) and that the spec version fixes. The SPEC 4 filter does not
   yet have that symmetry (milestone 0 review).
4. A **nomenclature whose convergence is proved rather than coordinated**, by making
   names a pure function of the isolate set plus publication order, merge-only. HierCC,
   LIN codes, BacTaxID and NCBI Pathogen Detection all keep names stable through one
   database and its arrival order. The 2026-12-05 search found no scheme whose names a
   node can compute from public INSDC data alone. This is the strongest novelty claim.

Everything else is borrowed: the site definition is kSNP's, the split k-mer is Harris's and Derelle's, content
addressing of alleles is chewieSnake's, FracMinHash is Irber's and Hera's, priority is
Linnaean, and the threshold ladder is SnapperDB's.

## Honest verdict on novelty

If SKA2 already exposes the site identifier as a stable public object, what remains is
mostly protocol and governance design. That is still worth doing, but it is not a
methods paper. Milestone 0 exists to settle this before anyone writes an abstract.
