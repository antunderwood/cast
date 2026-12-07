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

Limits 2 to 4 are measured against a known truth in the next section (issue 26).

## Repeats and IUPAC codes against the truth (issue 26)

Date: 2026-12-07. Ticket: #26. This is a report, not a gate.

### What it means for outbreak calls

- **Both tools count false SNPs from paralogous repeat copies.** When one lab's
  assembly collapses a diverged repeat family and the other lab's resolves it
  (`collapsed_diverged`), CAST and SKA2 each count 12 SNPs that are not there
  (truth 20, both `d` 32). The collapsed copy carries the majority base, and each
  resolved copy that differs from it at a single-copy site looks like a SNP. A
  run of 2 N in a different copy of a 2-copy repeat in each lab
  (`n_run_in_repeat`) gives each tool 1 false SNP the same way: each lab keeps
  the other copy. A higher `d` than the truth can split a true outbreak case off.
  The single-copy filter does not prevent this, because it sees copy number in
  one assembly only.
- **SKA2 counts false SNPs from IUPAC codes; CAST does not.** 20 IUPAC codes in
  one assembly gave SKA2 18 false SNPs (`iupac_noise`: truth 20, SKA2 `d` 38,
  CAST `d` 20). ska 0.5.1 reads most IUPAC codes as a base that the code does
  not include. CAST drops windows with a non-ACGT base.
- **Both tools lose true SNPs in identical repeat copies,** and CAST also at or
  next to IUPAC codes. A lower `d` than the truth can link isolates that are not
  close. In two repeat cases SKA2 loses fewer than CAST (`between_all_copies`,
  `collapsed_both`), and at IUPAC codes on true SNPs it loses none
  (`iupac_at_snp`). Those gains come from the same misreading of IUPAC codes, or
  from one split k-mer standing for all copies; they are not a resolution of
  the mixture.

Rule (Ant, 2026-12-07): never assign a base with confidence where the data are
ambiguous. CAST follows it: a window with an IUPAC code or N is discarded, and an
ambiguous flank base is spelled all 4 ways only to count copies (record 0011),
never as an allele. ska 0.5.1 breaks it: it reads each IUPAC code other than N
as one definite base, often one the code does not name. The paralog cases show a
limit of the rule inside CAST: when an assembler writes the majority base of a
collapsed repeat, the ambiguity is already gone from the assembly, and no
assembly-only tool can see it.

### Data and truth

`scripts/sim_repeats.py` (Python standard library only, seed 20261207) writes 11
pairs of assemblies from one 300 kb chromosome with three repeat families: ISI
(1,300 bp, 6 identical copies), ISD (1,300 bp, 6 copies, each 3% different from
a master copy) and IS2 (800 bp, 2 identical copies). There are no indels, so a
genome position is the same locus in every isolate. Each isolate has 10
background SNPs in single-copy sequence, so every pair has 20 true SNPs plus
what its case adds. The script docstring lists the cases.

A true SNP is a locus where the two genomes differ, also in a repeat: a copy is
compared with the copy at the same locus (Ant, 2026-12-07). An IUPAC code in an
assembly does not change the truth. A collapsed repeat is written once, as its
own contig, with the majority base of its copies; a tie gives the IUPAC code of
the two bases.

### How it is scored

`scripts/score_repeats.py` places every SNP that a tool calls on the genome:
CAST by the position in the profile, SKA2 by finding the split k-mer's flanks
in the assembly (read as ska 0.5.1 reads IUPAC codes). A call is true if one of
its loci is a true SNP, false if none is. Lost SNPs are the truth minus the true
calls: a call counts as one SNP, also when it stands for several repeat copies.
The script stops if a tool's call count differs from its `d`, or if a CAST site
position does not hold its allele. The rule "true if one of its loci is a true
SNP" is lenient for calls from a collapsed copy: such a call is scored true even
if the base it reports is not the base of the copy that changed.

### How to reproduce

```
scripts/compare_ska2.sh --cases SIM_DIR OUT_DIR
```

It takes about 20 s, and writes `cases.tsv` (the table below) and `calls.tsv`
(one row per call, with its loci) into `OUT_DIR`.

### Result

```
ska 0.5.1, cast:1-dev.1, k 31, 11 pairs (scripts/sim_repeats.py)
case	truth	cast_d	cast_n	cast_false	cast_lost	ska_d	ska_match	ska_false	ska_unplaced	ska_lost
within_same	20	20	287598	0	0	20	290478	0	0	0
between_all_copies	32	20	287508	0	12	22	290331	0	0	10
snp_in_identical	24	20	287508	0	4	20	290387	0	0	4
snp_in_diverged	23	23	287437	0	0	23	290320	0	0	0
collapsed_one	24	20	287077	0	4	20	289918	0	0	4
collapsed_both	24	20	289056	0	4	21	289892	0	0	3
iupac_noise	20	20	286888	0	0	38	289851	18	0	0
iupac_at_snp	25	20	287353	0	5	25	290241	0	0	0
iupac_in_flank	25	20	287318	0	5	20	290201	0	0	5
collapsed_diverged	20	32	282475	12	0	32	285343	12	0	0
n_run_in_repeat	20	21	287524	1	0	21	290371	1	0	0
```

1. **Copies that differ inside each isolate, the same in both** (`within_same`):
   neither tool counts them, which is right. SKA2 sees an ambiguous middle base
   and skips it; CAST drops the site as multi-copy.
2. **Diverged copies** (`snp_in_diverged`): both tools find all 3 SNPs in this
   pair. At 3% divergence some windows in a copy are still shared with other
   copies, so a SNP there would be lost by both tools; this draw of 3 SNPs did
   not hit one. The share of such windows is not measured here.
3. **A SNP in one identical copy** (`snp_in_identical`, `collapsed_one`): both
   tools lose it. CAST drops the multi-copy site; SKA2 sees an ambiguous middle
   base in one isolate and does not count it.
4. **The same change in all 6 copies** (`between_all_copies`, 12 true SNPs by
   locus): CAST counts none; SKA2 counts 2, one per position, because the 6
   copies give one split k-mer. As mutation events (one change, then copied to
   the other copies) 2 is arguably the better count; the locus rule counts 12.
5. **Both assemblies collapsed** (`collapsed_both`): the IS2 SNP gives a tie, so
   B's collapsed copy holds an IUPAC code. SKA2 reads it as a base that differs
   from A's and counts the SNP; it is right here by chance of the code. The 3
   ISI SNPs are hidden by the majority base, so both tools lose them. CAST's `n`
   is about 2,000 higher than in `collapsed_one`, because the collapsed copies
   of ISI and IS2 are now single-copy in both assemblies and enter the profiles
   (paralogous sites that the single-copy filter cannot see).
6. **IUPAC at random places** (`iupac_noise`): 18 of 20 codes give SKA2 a false
   SNP. A 2-base code that covers the true base gives no false SNP only when
   ska 0.5.1 reads it as the true base: that is S (read as C) at a true C. With
   the other base drawn at random, this happens 1 time in 12, so about 18 of 20
   is what to expect. CAST drops the windows with the code: `n` falls, `d` does
   not change.
7. **IUPAC at a true SNP** (`iupac_at_snp`, a mixed sample): SKA2 counts all 5,
   because the base it reads differs from A's base. That base is often not one
   of the two that the code names (R is read as C). CAST drops all 5. This case
   measures what each tool does with a mixed sample; it is not a CAST defect to
   fix. A mixed sample is a lab problem (Ant, 2026-12-07): the answer is to
   find it and sequence a single colony again, not to call a base. CAST keeps no
   mixture flag in the profile; flagging belongs to the per-base read mask
   (SPEC 7.2), later.
8. **IUPAC 7 bp from a true SNP** (`iupac_in_flank`): both tools lose all 5.
   CAST drops windows with the code; for SKA2 the flank no longer matches.
9. **Collapsed diverged copies against resolved ones** (`collapsed_diverged`):
   12 false SNPs for each tool, all placed on the 6 ISD copies (`calls.tsv`).
   A's collapsed copy is single-copy in A; in B, the copy that differs from the
   majority at that site is single-copy too, so the two are compared as one
   site.
10. **A run of 2 N in a repeat copy** (`n_run_in_repeat`): 1 false SNP for each
    tool. CAST does not spell out a run of 2 or more ambiguous bases when it
    counts copies (record 0011), so in each lab the other copy looks
    single-copy. SKA2 breaks the k-mer at N, with the same effect.

### Limits

1. The counts per case are set by design (for example 20 IUPAC codes, 3 SNPs).
   The table shows what each tool does in each case, not how often the cases
   occur in real assemblies. How often polished assemblies hold IUPAC codes or
   collapse diverged repeats is not measured here.
2. One pair per case, one seed. `snp_in_diverged` and `iupac_noise` depend on
   where the SNPs and codes were drawn.
3. There are no indels, no recombination and no assembly errors other than
   collapse, IUPAC codes and N runs. Within one species only.
4. A different truth rule, such as "repeats are not counted", would make CAST's
   lost SNPs in repeats disappear by definition. Ant chose the locus rule.
