# 0023: Masked derived-set signature for the candidate screen (draft, open item)

- Status: draft, open item. Not implemented. Untested at scale. Nothing here is accepted.
- Date: 2026-12-19
- Kind: scientific, specification of a screen
- Related: 0022 (cluster names take their candidate edges from exact distances; this record is about a cheaper way to choose which pairs to compare), SPEC section 4 (the window rule, here with fixed parameters).

## What is proposed

A screen, never an arbiter. Exact filtered d on every candidate stays the only thing that decides a link.

For a genome g and a founder f in the t250 ball of g (and the primary of g):

1. Take the sites shared by g and f. The derived set is the shared sites where g and f carry different alleles.
2. **Mask dense windows.** Order the shared sites by g's own contig order (profile site positions: contig, then position). A window is up to W = 500 consecutive shared sites, within one contig (a window never crosses contigs), that starts at or ends at a derived site. Drop every derived site that lies in any window holding at least T = 3 derived sites. The reference implementation is `mark` in `shortlist2/py/derive2.py` of the project folder.
3. Hash the surviving derived (site, allele) pairs into a 256-bit signature by XOR.
4. **Candidate rule:** a pair is a candidate if popcount of the XOR of the two signatures is at most t + 12 (margin 12), for the named level t.

W = 500, T = 3 and margin 12 are fixed, not per species.

## Needs

- **Site positions in the profile.** The Rust profile does not carry contig order. The window rule needs a positions part (contig index and offset per site) in the profile format. This is a format change and needs its own spec version decision.
- One 256-bit signature (32 bytes) per founder in the genome's t250 ball plus its primary, mean 2.2 to 4.9 entries, so about 70 to 160 bytes per genome (inferred from measured ball sizes). No pairwise work beyond comparing against 2 to 5 founder profiles.

## Evidence so far (from the shortlist study, all real assemblies, truth from `cast dist`)

- Raw signature at margin 8, recall at d at most 10: 0.917 to 0.932 on C. jejuni and E. coli sets.
- Masked, W 500, T 3, margin 12: 0.984 to 1.000 at d at most 10 on four real sets. **These sets were used to choose the parameters, so this is tuning data.**
- Round 1 (different rule, W 1000, margin 8) on held-out data: C. jejuni 1.000, Enteritidis 16 of 16, E. coli 144 blind 0.983, E. coli 150 held clades 0.758. **The pre-registered bar of 0.99 on untouched data was not met.**
- One fresh blind E. coli set: 21 of 21 at d at most 10 (lower 95% bound 0.839), underpowered (needs at least 300 pairs), truth within BioProject only. There is no blind C. jejuni set.
- Candidates per query rise by about 1.3 to 2 times over the raw signature.

## Limits

- Recall below 1 means a few close pairs stay unlinked: 10 of 1,159 at d at most 10 on E. coli 144 with this configuration, on the tuning data. A skipped true edge delays a merge; it never makes a false link.
- The cause of the round 1 misses was not tested on its own (hypothesis: the pairwise filter judges the union of both genomes' windows, a per-genome mask cannot).
- Not implemented in Rust, not tested at scale, not run inside the naming pipeline. Until a blind, adequately powered test passes, keep it labelled a screen and do not state a recall guarantee.
- Until then the default in `cast cover names` stays exact distances to the t250 region candidates (record 0022).
