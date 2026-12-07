# CAST against SKA2 on the simulated set (milestone 1, ticket 7)

Date: 2026-12-07. Ticket: #17. This is a report, not a gate.

## Question

SKA2 (ska.rust) and CAST both use split k-mers. A split k-mer is a k-mer with its
middle base taken out. The two flanks are the key, and the middle base is the
allele. The main rule that CAST adds is the single-copy filter (SPEC 2.3): a site
enters the profile only if its flanks occur once in that assembly. CAST also
drops windows with non-ACGT bases (record 0011) and sites with palindromic flanks;
SKA2 handles those differently (see "Limits").

So the two tools should give the same SNP distance `d` for a pair, except at sites
where the flanks occur two or more times in one of the two assemblies. The
question for this ticket: is that true on the simulated assemblies, and can every
difference be traced to such a multi-copy site?

## Tools and versions

- SKA2: `ska` 0.5.1, installed with `cargo install ska --version 0.5.1 --locked`
  on 2026-12-07. On that day this was the current release on crates.io
  (`cargo search ska`). Repository: https://github.com/bacpop/ska.rust
  (Apache-2.0). The script refuses to run with any other version.
- CAST: this repository, `cast profile` and `cast dist`, spec version `cast:1`, k = 31.
- Data: the 70 simulated assemblies from `poc/sim.py` (seed 20261204), 60 from
  lab A and 10 from lab B, 2,415 pairs. Spec #7 names the 1,770 pairs of the 60
  lab A assemblies; those are a subset, and the script reports them apart.
- SKA2 commands: `ska build -k 31`, then `ska distance --min-freq 0`. The
  `--min-freq` option is a filter on the fraction of samples that carry a split
  k-mer. CAST has no such population filter (it would break the pairwise rule).
  In 0.5.1 the default is already 0, so the option is only written out to make it
  explicit. Without `--allow-ambiguous`, SKA2 does not count a site where a middle
  base is ambiguous.

## How to reproduce

```
cargo install ska --version 0.5.1 --locked
scripts/compare_ska2.sh SIM_DIR OUT_DIR
```

The script writes the simulated set into `SIM_DIR` if it is not there, runs both
tools, and prints the summary below. It keeps `pairs.tsv` (one row per pair),
`isolates.tsv` (one row per assembly), both distance tables and the SKA2 log in
`OUT_DIR`, and removes the large intermediate files. It needs about 2 GB of
memory. On a 4-core cloud machine it took about 3 minutes (171 s and 179 s; the
script prints its run time) with the simulated set already
written.

The trace in the script does not use CAST code for the copy counts. It reads each
assembly with numpy, computes the canonical flank identifier of every 31 bp
window, and counts how often each identifier occurs.

## Result

```
ska 0.5.1, k 31, 70 assemblies, 2415 pairs
SKA2 rows (split k-mers): 2556994; palindromic flanks: 0
SKA2 ambiguous middle bases (all samples): {}
ska_d - cast_d over pairs: {0: 2415}
ska_n - cast_n over pairs: min 1270, median 1271, max 1276
ska_d - cast_d over the 1770 lab A pairs: {0: 1770}
cast_n over pairs: min 659244, max 1327333
(ska_n - cast_n) / cast_n: min 0.096%, max 0.193%
largest cast_d / cast_n: 1.28%
extra multi-copy SKA2 sites per assembly (sites: assemblies): {1270: 12, 1271: 50, 1272: 1, 1273: 2, 1276: 5}
extra palindromic SKA2 sites (all assemblies): 0
```

1. **Raw `d` is the same in all 2,415 pairs**, and so in the 1,770 lab A pairs.
   For an outbreak call on raw `d`, CAST and SKA2 link and split the same pairs
   at every SNP threshold on these genomes. This is not true for a rate such as
   `d_per_mb_shared`, because `n` differs.
2. **SKA2 counts 1,270 to 1,276 more shared sites (`n`) per pair**, which is
   0.096% to 0.193% of CAST's `n`. These are the sites that CAST drops because
   their flanks occur more than once.
3. **Every difference is traced.** The script checks these points and stops if
   one fails:
   - Every CAST site is also an SKA2 split k-mer, with the same allele.
   - CAST keeps no site whose flanks are multi-copy in that assembly.
   - Every SKA2 site that CAST does not have is multi-copy in that assembly (or
     has palindromic flanks; there were none).
   - Every SKA2 ambiguous middle base is at a multi-copy site. There were none,
     so this check was not exercised.
   - For each pair, the difference in `n` and in `d` is equal to the count of
     shared multi-copy sites, and of those that differ, in that pair.

   No pair is free of multi-copy sites, so the ticket's "same `d` where no
   multi-copy site is involved" is shown site by site, not pair by pair.

## Where the 1,270 sites come from

`poc/sim.py` puts one 1,300 bp IS element at 10 places in the backbone. Its
`assemble()` step cuts out every copy that still matches the IS exactly and adds
the IS once as its own contig, as a short-read assembler collapses a repeat. A
copy that carries an inherited indel does not match exactly. It stays inside a
backbone contig, so the IS flanks then occur more than once. The number of such
copies depends on the lineage. 1,270 is the number of 31 bp windows in 1,300 bp
(1,300 - 31 + 1). The script does not characterise the few extra sites above
1,270; it shows only that they are multi-copy. The science review saw them next
to IS ends in two assemblies, but this is not checked here.

## Limits

1. **Agreement is not accuracy.** Both tools count the same recombination SNPs
   and the same lab B assembly errors. This report does not compare `d` with the
   simulated truth; ticket 5 (`scripts/run_parity.sh`) does. CAST does not solve
   recombination.
2. **No multi-copy site carries a SNP in this data.** `poc/sim.py` keeps the IS
   copies free of substitutions. Lab B base errors or indels could still land in
   an IS copy, but none gave an ambiguous base here. So the multi-copy sites add
   to SKA2's `n` but never to its `d`. In real genomes, IS elements, rRNA operons
   and prophages often differ between copies, and then:
   - If the copies in one assembly differ at the middle base, SKA2 writes an
     ambiguity code and does not count the site. CAST drops it. Neither tool
     counts it, by different rules.
   - If each assembly has two identical copies, but the two assemblies differ
     from each other, SKA2 counts a SNP and CAST does not.
3. **Collapsed repeats look single-copy to both tools.** The single-copy filter
   sees copy number in the assembly only. If the assembler collapses
   near-identical copies into one contig, as `poc/sim.py` does, CAST keeps the
   site and SKA2 counts it. A difference between copies then shows as the
   assembler's consensus base, and both tools can count a paralogous difference
   as a SNP. If one assembly resolves the copies and the other collapses them,
   CAST drops the site for that pair and SKA2 may count it. On real short-read
   data this is probably the main way the two tools differ, and this data set
   does not test it.
4. **Non-ACGT bases are not tested.** The simulated assemblies hold only A, C, G
   and T. CAST drops every window with a non-ACGT base, and spells one non-ACGT
   flank base 4 ways for the single-copy count only (record 0011). In the ska
   0.5.1 source, only N stops a k-mer (`valid_base` in
   `src/ska_dict/bit_encoding.rs`); other IUPAC codes are read as A, C, G or T
   (`encode_base` uses bits 1 and 2 of the ASCII code, so R reads as C and Y as
   A). On assemblies with IUPAC codes, SKA2 can therefore count a SNP at a base
   that the assembly marks as uncertain, where CAST counts nothing.
5. **Within one species, at low divergence.** The largest simulated `d` is
   1.28% of `n`. At higher divergence, `n` falls quickly at k = 31, and repeats make
   up a larger share of the difference. CAST is a within-species method.

A test with diverged and collapsed repeat copies, and one with IUPAC bases, are
possible follow-ups. They are not part of this ticket.
