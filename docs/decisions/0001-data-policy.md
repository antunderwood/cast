# 0001. Treat all data in this repo as open

- Status: accepted
- Date: 2026-12-04
- Deciders: project owner
- Kind: data-policy

## Context

The repo holds a Python proof of concept with simulated, known-truth data only (poc/). Later milestones (M3, M5, M6 in docs/IMPLEMENTATION_PLAN.md) plan to use real *Salmonella* and other bacterial collections, some possibly held in SnapperDB and not public. The isolates are bacterial, not human-subject. No access agreement is in force. The agent recommended restricted with `tests/: open`; the owner chose open for all data.

## Options considered

1. Restricted, tests/ open: safest default, clearance needed per real dataset
2. Open, all data: no per-dataset clearance, valid only while every dataset is public or cleared
3. Restricted, no override: even test files need clearance

## Decision

All data in this repository, now and later, is public or cleared for the agent by its owner or custodian. `data_policy: open`, `controlled_access: false`.

## Consequences

The agent may read, print and commit data files. This holds only while the assumption is true. Before any non-public collection (for example outbreak isolates from a SnapperDB instance) enters the repo, change the policy to restricted (with `tests/: open` if wanted) in a new decision record that supersedes this one. Public data must still carry provenance (accession, release) per bio-repro.
