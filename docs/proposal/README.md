# Original CAST proposal (historical record)

`2026-12-04-cast-original-proposal.md` is the original CAST proposal, dated
4 December 2026. It is kept here as a historical record of where the design
started. It is not normative.

The file is a verbatim copy of the proposal as written. It was not changed when
it was added to this repository. Its SHA-256 checksum is:

```text
f71dda91d71b42920f24856694df8d6ba79f84b6a30183be93a3f669fef0ced4  2026-12-04-cast-original-proposal.md
```

To check the copy, run `sha256sum docs/proposal/2026-12-04-cast-original-proposal.md`.

In the section "The CAST design", one line marks embedded content (the CAST
federation tiers figure). That line is a placeholder from the export of the
source document. The figure itself is not part of this copy.

## Later documents take precedence

`docs/SPEC.md` and the records in `docs/decisions/` supersede parts of this
proposal. Where they differ, the spec and the decision records apply. Examples:

- Cluster founders do not get names from a hash of the profile. Founders are
  public INSDC genomes. A level label is an integer under a nested leader
  rule. See records 0004, 0005 and 0013, and SPEC section 7.
- Public data does not confirm a link. Public data only flags a candidate.
  A direct comparison confirms or rules out a link. See records 0006 and 0015.
- The recombination filter changed after the proposal. See records 0002
  and 0008.
- Labels carry across spec major versions by founder-anchored migration.
  See record 0014.

Read the decision records for the current status of each change.
