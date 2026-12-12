# Two-lab pilot: exact CAST d and n by private set intersection (PSI-CA)

Research code (Ant chose a two-lab pilot, 2026-12-11 13:40). Not part of cast.

## What it does

Two labs get the unfiltered CAST distance d and the shared-site count n of their
two isolates without sending a profile. Each lab only sends blinded points.
The protocol is Diffie-Hellman PSI cardinality (semi-honest model; after De
Cristofaro, Gasti and Tsudik 2012), run on two sets per lab:

1. site ids: |ids_A ∩ ids_B| = n;
2. (site id, allele) keys: |keys_A ∩ keys_B| = n - d.

Lab A learns n and d. Lab B learns only the sizes of A's sets. The spec version
goes into the hash and into each message, and a mismatch is refused.

```
cargo build --release
psi_pilot round1 A.castp A.key A2B.msg      # lab A
psi_pilot round2 B.castp A2B.msg B2A.msg    # lab B (its key is not kept)
psi_pilot finish A.key B2A.msg              # lab A: prints spec, n, d
psi_pilot plain A.castp B.castp             # check only: plaintext d and n
```

## Pilot result (2026-12-11)

Three *Listeria monocytogenes* genomes from the held-out draw
(GCA_003871035.1 and GCA_007462075.1 from one PDS cluster; GCA_001710905.1
background). THREADS=2, on a 4-core cloud machine that also ran other jobs.

| pair | plaintext n, d | PSI n, d | round1 | round2 | finish | A to B | B to A |
|---|---|---|---|---|---|---|---|
| same cluster | 2,961,240, 51 | 2,961,240, 51 | 176 s | 310 s | 152 s | 196 MB | 292 MB |
| background | 2,594,996, 4,438 | 2,594,996, 4,438 | 169 s | 303 s | 154 s | 196 MB | 288 MB |

PSI gave the exact plaintext n and d for both pairs. The cost is about 10 CPU
minutes per lab per pair on this machine, and about 0.5 GB of traffic per pair.

## Cached mode (2026-12-12)

Each lab blinds its own sets once per isolate (`prepare`) and reuses them, so a
query costs one re-blinding of the partner's sets per lab. Same pair, THREADS=4,
4-core cloud machine: three-step run 339 s wall per query (89.8 + 171.3 + 78.2);
cached run about 150 s per query (0.3 + 74.6 + 73.0, and 0.3 + 76.8 + 74.8 on a
second query), with one-off `prepare` of 92.0 s and 84.5 s. Same n 2,961,240 and
d 51. Cost: partners see the same blinded points, so they can link queries that
use the same isolate. Rotate the key by running `prepare` again.

```
psi_pilot prepare A.castp A.cache         # once per isolate and key period
psi_pilot query A.cache A2B.msg           # lab A
psi_pilot answer B.cache A2B.msg B2A.msg LABX runs.tsv 1  # lab B
psi_pilot finish-cached A.cache B2A.msg   # lab A: prints spec, n, d
```

## Run limit (2026-12-12)

`answer` takes the asking lab's name, a log file and a limit. It refuses a
query once that lab has had LIMIT answers against the same cached isolate, and
the check runs before any curve work. Each answer adds one line to the log:
partner, isolate fingerprint, query fingerprint, the asking lab's set sizes and
the Unix time. Test on the same pair with LIMIT 1: the first query gave n
2,961,240 and d 51; the second was refused. Gaps: the partner name is not
authenticated, and a new `prepare` gives a new fingerprint, so the count starts
again. Rotate the key only on a fixed schedule, and keep the log with the
data-sharing agreement for audit. The default for the TB pilot should be 1
answer per isolate pair, because a probe needs many runs (see the design note).

## Limits (read before use)

- **Unfiltered d only.** The F1 recombination filter needs the positions of the
  differences, which PSI-CA hides. So PSI can confirm a close link, but a large
  d does not rule a link out where recombination is possible.
- **Probing.** Lab A can put chosen items in its sets (for example one allele at
  a site of interest) and learn from the counts whether B holds them. Repeated
  runs with changed sets leak more (set membership inference; Jiang, Du and
  Yan, AnonPSI, NDSS 2024). A real service needs
  a limit on runs and on set changes, or a malicious-secure protocol.
- **Semi-honest only.** No proof is given here that a cheating lab is caught.
- **Cost.** Linear in profile size. Faster PSI-CA protocols (OPRF or
  circuit-based) exist; this pilot uses the simplest one, to show that the
  arithmetic is exact.
