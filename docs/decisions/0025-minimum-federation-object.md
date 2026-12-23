# 0025. Federate signed genome entries, and derive the names

- Status: proposed (proof of concept)
- Date: 2026-12-22
- Deciders: not yet decided (proposed)
- Kind: engineering

## Context

SPEC 6 names index entries, signatures and gossip. None of them existed. An
independent review (2026-12-22, finding 6) recommended the minimum that shows
federation: a signed append-only record file, a verifier, and set-union merge,
with distribution left to existing channels.

## Options considered

What a lab signs:

1. The genome entry, a signed row of a snapshot list; names are derived
   (chosen).
2. The finished name record. Two labs that name separately can give one founder
   number to two clusters, so a set union of their records is not consistent.

How a signature names the lab:

1. An Ed25519 key in each entry, and a local trust list (chosen).
2. SSH signatures: needs OpenSSH beside `cast`.
3. A key ID only: an entry cannot be checked until the key arrives.

## Decision

Option 1 for both (SPEC 6.1). `cast fed keygen`, `publish`, `verify`, `merge`
and `derive`. A conflict refuses the merge and is never resolved by a rule, so
that no entry silently wins.

## Consequences

- Two nodes that hold the same genome set get the same founder table and labels,
  whatever the order of the files.
- A node needs the profile of every genome of the union to derive names (SPEC
  7.9). The signed hash lets it take a profile, or a masked assembly to profile,
  from any web server.
- Not covered: private isolates (`cast name assign` names them against the
  derived table, but no entry publishes them), sketches, metadata, key rotation
  and revocation. An entry cannot be withdrawn. A wrong entry blocks the merge
  until the labs remove that key from their trust lists, which removes all the
  entries of that lab. This must be solved before real use.
- A signature shows who made a claim, not that the claim is true. A trusted lab
  can publish a wrong date or a wrong hash.
- Tests: `tests/federation.rs`. Two node directories merge in both orders to the
  bytes of one build, with the hand-derived labels of `tests/test-files/m4`; a
  changed field, an untrusted key, a removed entry, a conflicting claim and a
  late entry for a frozen month are refused.
