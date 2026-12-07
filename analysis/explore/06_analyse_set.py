"""Per-set analysis of the reference-swap study (plan frozen in analysis/LOG.md).

For one set and each reference (real tiers T0 to T3, plus R0_rot):
  1. snippy-core over all isolates; d = snp-dists -q -m on core.full.aln
     (pairwise, sites called in both). d is also recomputed here as a check.
  2. n per pair: positions where both isolates have A, C, G or T.
  3. One-sided coverage bound per pair: positions where one isolate has a
     non-reference A/C/G/T and the other has no call ('-' or 'N').
  4. No-call length: positions where every isolate has no call; mean no-call
     length per isolate.
  5. Post hoc edge mask (decided 2026-12-05): d and n over sites with no no-call
     in either isolate within EDGE bp on either side.
  6. Robustness (2): snippy-core over QC-passing isolates; snp-dists on core.aln.
Per isolate: QC (depth, T0 fraction called, mash screen identity) and, per
reference, fraction of reference called and SNP count.

Because d on core.full.aln is pairwise, one alignment of all isolates serves
both the QC-passing headline and the all-isolate rerun.

Usage: python -I 06_analyse_set.py SET WORKDIR OUTDIR
Writes OUTDIR/SET/{pairs.tsv,isolates.tsv,references.tsv}.
"""

import csv
import itertools
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

REAL = ["T0_own", "T1_near", "T2_mid", "T3_far"]
CTRL = "R0_rot"
ACGT = np.frombuffer(b"ACGT", dtype=np.uint8)
QC_DEPTH, QC_T0_CALLED, QC_SCREEN = 30.0, 0.90, 0.95
EDGE = 100


def read_fasta(p: Path) -> dict[str, bytes]:
    out, name, seq = {}, None, []
    for line in open(p, "rb"):
        if line.startswith(b">"):
            if name is not None:
                out[name] = b"".join(seq)
            name, seq = line[1:].split()[0].decode(), []
        else:
            seq.append(line.strip())
    if name is not None:
        out[name] = b"".join(seq)
    return out


def as_array(s: bytes) -> np.ndarray:
    return np.frombuffer(s.upper(), dtype=np.uint8)


def pairwise(aln: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return d, n and the one-sided coverage bound, each an isolate x isolate matrix.

    Works in column chunks so that arm 2 (150 isolates x 4.7 Mb) fits in memory.
    float64 sums of 0/1 products are exact far beyond genome length.
    """
    k = aln.shape[0]
    n, same, one = np.zeros((k, k)), np.zeros((k, k)), np.zeros((k, k))
    for s in range(0, aln.shape[1], 200_000):
        a, r = aln[:, s : s + 200_000], ref[s : s + 200_000]
        called = np.isin(a, ACGT)
        cf = called.astype(np.float64)
        n += cf @ cf.T
        for b in ACGT:
            m = (a == b).astype(np.float64)
            same += m @ m.T
        alt = (called & (a != r[None, :])).astype(np.float64)
        one += alt @ (~called).astype(np.float64).T
    d = n - same
    bound = one + one.T
    return d.round().astype(np.int64), n.round().astype(np.int64), bound.round().astype(np.int64)


def edge_masked(aln: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Masked d and n: drop a site if either isolate has a no-call within EDGE bp.

    The union of two dilated no-call masks equals the dilation of their union, so
    a per-isolate dilated mask gives the pairwise rule exactly.
    """
    k = aln.shape[0]
    usable = np.empty(aln.shape, dtype=bool)
    kernel = np.ones(2 * EDGE + 1, dtype=np.int32)
    for i in range(k):
        nc = (~np.isin(aln[i], ACGT)).astype(np.int32)
        usable[i] = np.convolve(nc, kernel, mode="same") == 0
    n, same = np.zeros((k, k)), np.zeros((k, k))
    for s in range(0, aln.shape[1], 200_000):
        u = usable[:, s : s + 200_000]
        a = aln[:, s : s + 200_000]
        uf = u.astype(np.float64)
        n += uf @ uf.T
        for b in ACGT:
            m = ((a == b) & u).astype(np.float64)
            same += m @ m.T
    return (n - same).round().astype(np.int64), n.round().astype(np.int64)


def snp_dists(aln: Path) -> dict[tuple[str, str], int]:
    out = subprocess.run(["snp-dists", "-q", "-m", str(aln)], check=True, capture_output=True, text=True).stdout
    return {(a, b): int(v) for a, b, v in (l.split("\t") for l in out.splitlines())}


def snippy_core(ref: Path, dirs: list[Path], prefix: Path) -> None:
    subprocess.run(["snippy-core", "--ref", str(ref), "--prefix", str(prefix), *map(str, dirs)],
                   check=True, capture_output=True)


def main(set_name: str, work: Path, outdir: Path) -> None:
    runs = work / "runs" / set_name
    man = json.load(open(runs / "manifest.json"))
    refs = {k: Path(v) for k, v in man["references"].items()}
    tiers = [t for t in REAL if t in refs] + [CTRL]
    out = outdir / set_name
    out.mkdir(parents=True, exist_ok=True)
    # An isolate counts if every reference has a finished run. skipped.txt lists failed
    # downloads; a later restart can retry them, so it is not used to exclude.
    iso = [(n, r) for n, r in man["isolates"] if all((runs / t / r / "snps.aligned.fa").exists() for t in tiers)]
    runs_ = [r for _, r in iso]
    name = dict((r, n) for n, r in iso)

    # Per isolate diagnostics: fraction of each reference called, and SNP count.
    diag: dict[str, dict] = {r: {"isolate": name[r], "run": r} for r in runs_}
    for r in runs_:
        q = (runs / "qc" / f"{r}.tsv").read_text().split("\t")
        diag[r]["depth"] = float(q[2])
        diag[r]["screen_identity"] = float(q[3])
    for t in tiers:
        refseq = b"".join(read_fasta(refs[t]).values())
        for r in runs_:
            a = read_fasta(runs / t / r / "snps.aligned.fa")
            x = as_array(b"".join(a[k] for k in read_fasta(refs[t])))  # reference record order
            y = as_array(refseq)
            called = np.isin(x, ACGT)
            diag[r][f"called_{t}"] = round(float(called.mean()), 5)
            diag[r][f"snps_{t}"] = int((called & (x != y)).sum())
    for r in runs_:
        reasons = []
        if diag[r]["depth"] < QC_DEPTH:
            reasons.append("depth")
        if diag[r]["called_T0_own"] < QC_T0_CALLED:
            reasons.append("T0_called")
        if diag[r]["screen_identity"] < QC_SCREEN:
            reasons.append("screen_identity")
        diag[r]["qc_pass"] = not reasons
        diag[r]["qc_fail"] = ",".join(reasons)
    passing = [r for r in runs_ if diag[r]["qc_pass"]]

    # Per reference: alignment, d, n, bound, no-call, core.aln distances.
    D, N, B, Dcore, DM, NM, refrows = {}, {}, {}, {}, {}, {}, []
    for t in tiers:
        core = work / "core" / set_name / t
        core.parent.mkdir(parents=True, exist_ok=True)
        if not Path(f"{core}.full.aln").exists():
            snippy_core(refs[t], [runs / t / r for r in runs_], core)
        fa = read_fasta(Path(f"{core}.full.aln"))
        assert sorted(k for k in fa if k != "Reference") == sorted(runs_), t
        ref = as_array(fa["Reference"])
        aln = np.vstack([as_array(fa[r]) for r in runs_])
        d, n, b = pairwise(aln, ref)
        sd = snp_dists(Path(f"{core}.full.aln"))
        for (i, a), (j, c) in itertools.combinations(enumerate(runs_), 2):
            assert sd[(a, c)] == d[i, j], (t, a, c, sd[(a, c)], d[i, j])
        D[t], N[t], B[t] = d, n, b
        DM[t], NM[t] = edge_masked(aln)
        called = np.isin(aln, ACGT)
        refrows.append({"tier": t, "length": int(aln.shape[1]),
                        "nocall_all": int((~called).all(axis=0).sum()),
                        "nocall_mean_isolate": round(float((~called).sum(axis=1).mean()), 1)})
        # Robustness (2): core-only alignment of QC-passing isolates.
        cp = work / "core" / set_name / f"{t}.pass"
        if not Path(f"{cp}.aln").exists():
            snippy_core(refs[t], [runs / t / r for r in passing], cp)
        Dcore[t] = snp_dists(Path(f"{cp}.aln"))
        for ext in ("full.aln", "vcf"):  # disk space: only core.aln is used here
            Path(f"{cp}.{ext}").unlink(missing_ok=True)

    real = [t for t in tiers if t != CTRL]
    rows = []
    for (i, a), (j, c) in itertools.combinations(enumerate(runs_), 2):
        row = {"a": a, "b": c, "qc_pass": diag[a]["qc_pass"] and diag[c]["qc_pass"]}
        for t in tiers:
            row[f"d_{t}"] = int(D[t][i, j])
            row[f"n_{t}"] = int(N[t][i, j])
            row[f"bound_{t}"] = int(B[t][i, j])
            row[f"dmask_{t}"] = int(DM[t][i, j])
            row[f"nmask_{t}"] = int(NM[t][i, j])
            k = (a, c) if (a, c) in Dcore[t] else (c, a)
            row[f"dcore_{t}"] = Dcore[t].get(k, "")
        ns = [row[f"n_{t}"] for t in real]
        row["n_spread_frac"] = round((max(ns) - min(ns)) / float(np.median(ns)), 5)
        row["n_flag"] = row["n_spread_frac"] > 0.05
        rows.append(row)
    with open(out / "pairs.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    with open(out / "isolates.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(diag[runs_[0]]), delimiter="\t")
        w.writeheader()
        w.writerows(diag[r] for r in runs_)
    with open(out / "references.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(refrows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(refrows)
    print(set_name, len(runs_), "isolates,", len(passing), "pass QC,", len(rows), "pairs")


if __name__ == "__main__":
    main(sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]))
