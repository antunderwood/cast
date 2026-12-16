# GLOSSARY

Project glossary. Agents and humans use these words with exactly these meanings. docs/SPEC.md is normative; where this file and the spec disagree, the spec wins.

## Project

- **Project goal:** Reference-free, federated SNP typing for bacteria, with distances that depend only on the two genomes compared.
- **Reference:** none (see .bio-skills.yaml).

## CAST

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| k | Odd k-mer length; the middle base is the variable base. Default 31 pending OPEN_QUESTIONS Q1 | Flank length (k-1)/2 each side |
| Site | The middle base of an odd-length k-mer, named by its two flanks | A reference coordinate |
| Flanks | The (k-1)/2 bases either side of the variable base | The k-mer |
| Site identifier | Two flanks, 2-bit packed and canonicalised over strands; excludes the variable base | Allele |
| Allele | The base at the site; all alleles at one site share one identifier | Variant (no reference defines REF) |
| Single-copy | A site whose flanks occur once in that genome; only these enter a profile | Core genome |
| Canonical allele | The middle base read on the strand whose key is the site identifier; the complement of the middle base when the reverse key is smaller | Reference allele |
| Palindromic window | A window whose forward and reverse keys are equal; its strand is undecidable, so it is discarded | Palindromic k-mer in general |
| Profile hash | SHA-256 of the canonical profile serialisation (sites and alleles, plus header) | Sketch, file checksum |
| Profile | The set of (site, allele) pairs with single-copy flanks in one genome | Sketch |
| Shared sites (n) | Sites present in both profiles being compared | Core-genome length |
| Distance (d) | Number of shared sites carrying different alleles; always reported with n | SNP distance from a reference pipeline |
| Sketch | Compact per-genome summary for neighbour search (spec section 5) | Profile |
| Spec version | Version of docs/SPEC.md stamped on every artefact; cross-version comparison is refused | Software version |
| Founder / cluster name | See Founder and Label below (spec section 7) | Registry identifier |
| Expected output | Reference/comparison test data (never "golden") | Observed output |

## Sequencing (if applicable)

| Term | Meaning in this project | Not to be confused with |
| --- | --- | --- |
| Isolate | One bacterial genome assembly (or reads) from one culture | Sample |
| Assembly | Contigs for one isolate, the input to `cast profile` | Reference genome |

## Nomenclature (decision records 0004 to 0006, proposed)

| Term | Meaning in this project | Avoid |
| --- | --- | --- |
| --- | --- | --- |
| Threshold t | One level of the ladder 250, 100, 50, 25, 10, 5, 2, 0 SNPs | T (the recombination window count in SPEC 4), cutoff |
| Founder | An eligible public genome that starts a cluster at a level under the leader rule | Reference, representative |
| Eligible genome | A pinned INSDC assembly with linked public reads that passes the founder QC | Public genome (too broad) |
| Leader rule | Assign each genome to the earliest founder within t inside its parent cluster, in INSDC first-public date order | Clustering, single linkage |
| Anchor | A public genome named in a record with its d and n, used for bounds | Reference |
| Record | The machine-readable published form: label, founders, d and n per level, anchors, snapshot ID | Profile, entry |
| Label | The short form for people, for example SAL1-L12045:33012.91233.140022.201113.320998 (SPEC 7.5) | Address (ambiguous), name |
| Spoken form | One level of a label read aloud, with a Damm check digit over the level's place and the number, for example SAL1 t5 140022-4 (SPEC 7.5, issue 65) | Label (all levels) |
| Snapshot | A dated, published list of eligible accessions that fixes label integers | Release, version |
| Provisional name | P-LABCODE-counter, for a private isolate where it would found a cluster | Private name |
| Excluded | Lower bound above t plus margin, from public records | Ruled out (informal) |
| Candidate | Not excluded; needs direct comparison | Match |
| Confirmed | d(A,B) at most t from a direct comparison of the two genomes | Ruled in |
| Sentinel | One isolate of a new clone deposited early so that it becomes a public founder | Index case |
| Mixed position | An assembly position with at least 20 reads of base quality 20 or more, of which 20% to 80% do not carry the assembly base (record 0017) | Heterozygous site |
| Mixed flag | The record flag `mixed`: mixed positions per Mb above the species limit; the genome does not found or bridge (record 0017) | Contamination (not tested) |
| Bridge | A join between two clusters at a level where one side of the links has exactly one genome (the bridge genome). The link hangs on that genome; confirm by a direct comparison of reads before an outbreak call. Marked in `bridge_genomes`, `bridge_joins` and the `confirm` column of `cast name query` (SPEC 7.9) | Link, chain |
| Outbreak query | `cast name query`: every candidate genome at a level, by same cluster, listing within t, or merged group; never rules out | Search, match |
| Band h_t | The extra SNPs a founder link may take after a spec major change before the isolate is named again (record 0014) | Margin (exclusion) |
| Release gate | The check that refuses a spec major version when more than 1% of eligible genomes change label down to t5 (record 0014) | CI check |
