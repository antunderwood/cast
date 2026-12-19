# 0021: Release bundle per table version (draft, format and signer not fixed)

- Status: draft, for Margus and Ant to review. Nothing here is accepted.
- Date: 2026-12-19
- Kind: engineering, with one open governance choice (the signer)
- Depends on: 0020 (cover addresses, table file and chain id), 0010 (profile hash).

## Context

A table is derived from public data, but rebuilding a table needs the founder profiles, which need the assemblies and a profiling run. A lab that only wants to check or use a table version should not have to do that. The labs work chose "a low cost signed release bundle per table version, with voluntary mirrors as backup". Nothing in the specification fixes a bundle format, a signature scheme or a signer.

## Proposal (draft, not fixed)

**Bundle.** A directory (or an archive of it) per table version:

```
manifest.tsv            #cast_cover_bundle<TAB>1; spec_version, species, table_version,
                        chain_version, table_id, table_sha256; one row per founder
                        (accession, profile_hash, file)
table.tsv               the founder table file of 0020
profiles/<acc>.castp    the profile of each founder (any level), in the format of record 0010
manifest.sig            optional detached signature over manifest.tsv
```

Only founders are included, because a table is a function of the public order and the founders decide every later address; the other genomes are recoverable from INSDC by accession.

**Checks (implemented, `cast cover verify DIR`).** The table file against `table_sha256` and its own chain id; the manifest header against the table; every founder has a row and no other row exists; each profile file reads under the spec version, its hash equals the manifest hash and the table's hash; no unlisted file in `profiles/`. Two bundles can be compared by their chains, which names the first differing snapshot. A bundle is written once, and only from profiles whose hash the table names.

**What this does and does not show.** A bundle that passes shows that its parts agree with each other. It does not show who made it, or that the table is the right one; the chain id still only detects a difference. A bundle that differs from a lab's own rebuild is a prompt to look, not a verdict.

**Signature (open).** `manifest.sig` is reserved. `cast cover verify` reports it as present or absent and never verifies it. Options, none chosen:

1. A detached signature by a named signer over `manifest.tsv` (for example minisign or an SSH signature, with the public key published with the specification). Low cost, one signer, and a single point of trust to name.
2. Several independent cosignatures of the same manifest (witnesses, as for transparency logs): more trust, more coordination, each witness must rebuild before signing.
3. No signature, only voluntary mirrors that publish the table id (backup): cheapest, detects divergence but not forgery.

Recommendation for review: option 1 for the release, with option 3 as the backup the labs work asked for, and option 2 only if there is a second lab willing to rebuild. The signer is a governance choice that belongs to the maintainers, not to the code.

**Mirrors.** A mirror is any host that serves the same bundle bytes. `cast cover verify` on a mirrored copy gives the same answer as on the original. Which mirrors, and where table ids are published, is not decided.

## Not done

No archive format (a directory only), no signature verification, no download or mirror logic, no bundle for a merged table, no reading of the manifest by `cast name`. Profiles of non-founders are not bundled. The profile files are large (72.5 MB each for a synthetic 4.7 Mb genome in an earlier measurement of this project), so a bundle with many founders is large; the cost of a bundle at scale is not measured.

## Tests

`tests/cover_bundle.rs`: a bundle made from real cast profiles verifies; each of six kinds of damage is seen (a changed profile byte, a missing profile, an unlisted profile, an edited table, an edited manifest hash, a replaced assembly under the same accession); a signature file is reported and not verified; a profile the table does not name is refused; two bundles with a replaced assembly differ first at the snapshot that holds it.

## Review fixes (2026-12-19)

`verify` now refuses accessions outside `[A-Za-z0-9._-]+`, requires each manifest path to be exactly `profiles/<accession>.castp`, rejects symbolic links, duplicate manifest keys and rows, files in the root that are not part of a bundle, and a `log.tsv` that cannot be read (only absence counts as missing). The report separates `integrity_ok` (the parts agree) from `authenticated`, which is always false: no signature scheme is fixed, so a present `manifest.sig`, valid or not, is reported as present and never verified. The CLI prints `bundle_result integrity_ok` and `authenticated no`.
