# 0005. Publish a machine record and a short spoken label for each isolate

- Status: proposed
- Date: 2026-12-04
- Deciders: Ant
- Kind: scientific

## Context

Ant requires a label that a person can share by phone or at a conference, in SNP address style, plus enough public data for a receiving lab to rule an isolate out (decision 0006). SPEC 7.3 leaves the rendering open (OPEN_QUESTIONS 4). Decision 0004 makes founders a deterministic, date-ordered list, so integers can be assigned with no central counter. CAST is a within-species method (SPEC 3.1), so the founder list is per species.

## Options considered

1. Record content: founder, d and n per level (chosen); founder and d; names only.
2. Anchor block: d and n to the 3 nearest public genomes, dated (chosen); 10 nearest; none.
3. Label: integers with the accession in the record (chosen); founder accession per level; pronounceable hash words.
4. Prefix: to t100; to t50 (chosen); no prefix.
5. Code: species (canonical) plus a free serovar tag (chosen); serovar from a pinned caller; species only.
6. Provisional names: lab code plus counter with P prefix (chosen); profile hash; none.
7. Version change: map plus 12 months of dual labels (chosen); map only; no map.

## Decision

Each isolate has two published forms.

The **record** carries: the label; the spec version; the snapshot ID; for each level, the founder accession, d (filtered and unfiltered) and n; and a dated anchor block with the accession, d and n for the 3 nearest eligible public genomes. (Changed by Ant, 2026-12-09, spec issue 57: the 3 nearest founders compared while naming; record 0013.)

The **label** has the form `SAL1-L12045:3.1.1.2.1`. `SAL` is the species code from a fixed table in the spec. `1` is the spec major version. `L12045` is the t50 founder, numbered in date order across the species. The suffix gives t25, t10, t5, t2 and t0, each numbered in date order inside its parent. (Changed by Ant, 2026-12-09: each level is numbered across the whole species, SnapperDB style, for example `SAL1-L12045:33012.91233.140022.201113.320998`; SPEC 7.5.) A lab may add a serovar or other tag as free text, for example `(Enteritidis)`; matching does not use it. A label may be cut at any level. Integers are frozen by a monthly snapshot: a published list of eligible accessions up to a cut-off date, which anyone can recompute from INSDC.

Where a private isolate would found a cluster, its label ends with a provisional part `P-<LABCODE>-<counter>`, for example `SAL1-L12045:3.P-LABX-7`. After deposit, the provisional name stays as a synonym of the public label. (Changed by Ant, 2026-12-09: the part is `P-<LABCODE>-<counter>-<hash>`, where `<hash>` is the first 4 hex digits of the profile hash, for example `SAL1-L12045:3.P-LABX-7-3f7b`. Nobody issues lab codes, so two labs can pick one code; the tag stops two different isolates from getting one label, and catches a counter restored from an old backup. SPEC 7.5, record 0013.)

A label may also be read one level at a time with a Damm check digit, for example `SAL1 t5 140022-4`. (Added 2026-12-09, issue 65; SPEC 7.5. The digit covers the level and the number; it is for display only.)

When the spec major version changes, the new version publishes an old-to-new label map, and labs publish both labels for 12 months.

## Consequences

- Labels are short and ordered like SnapperDB addresses, and each lab computes the same label from the same snapshot.
- The snapshot list is a small shared object. Someone must publish it monthly; anyone can verify it.
- Lineage numbers can be large in diverse species (not measured).
- The anchor block changes as public data grow, so it carries a date and is not part of the label. (Since 2026-12-09 the anchors are founders compared while naming, so they do not change; the snapshot ID dates them. Record 0013.)
- Tests: label stable across snapshots for all already numbered founders; snapshot numbering recomputed from INSDC matches the published list; behaviour when INSDC records change after a snapshot.
