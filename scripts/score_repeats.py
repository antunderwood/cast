"""Score CAST and SKA2 against the truth of scripts/sim_repeats.py (issue 26).

Usage: python3 -I scripts/score_repeats.py SIM_DIR OUT_DIR SPEC_VERSION
Run by scripts/compare_ska2.sh --cases; it reads, in OUT_DIR:
  profiles/<name>.castp  CAST profiles (record 0010 layout, read here directly)
  cast_pairs.tsv         `cast dist` rows, one per pair
  ska_dist.tsv           `ska distance` table, ska_kmers.txt  `ska nk --full-info`
Writes OUT_DIR/cases.tsv (one row per pair) and OUT_DIR/calls.tsv (one row per
SNP that a tool calls), and prints the table. Standard library only; no CAST code.

A call is a site that both assemblies carry with different bases: for CAST a
shared site with different alleles, for SKA2 a split k-mer with an A, C, G or T
in both samples that differ. Each call is placed on the genome: CAST by the
position stored in A's profile, SKA2 by finding its flanks in A's assembly (else
in B's). SKA2 reads an IUPAC code other than N as a base ((code >> 1) & 3 in
ska 0.5.1: R as C, Y as A, S as C, W as G, K as C, M as T), so the search reads
the assembly the same way. A placed call can stand for several loci (a repeat,
or a collapsed copy). Then:
  true call   at least one of its loci is a true SNP
  false SNP   none of its loci is a true SNP
  lost SNPs   the truth minus the true calls. A call counts as one SNP, so a
              call that covers a true SNP in each of 6 repeat copies still
              leaves 5 lost
  unplaced    a SKA2 call whose flanks are in neither assembly
"""
import json
import struct
import sys
from pathlib import Path

K, F = 31, 15
COMP = str.maketrans("ACGT", "TGCA")
SKA_READ = {c: "ACTG"[(ord(c) >> 1) & 3] for c in "ACGTRYSWKMBDHV"}


def check(ok, what):
    if not ok:
        raise SystemExit(f"score_repeats.py: check failed: {what}")


def read_fasta(path):
    seqs, cur = [], None
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            cur = []
            seqs.append(cur)
        else:
            cur.append(line.strip())
    return ["".join(s) for s in seqs]


def canonical(left, right):
    fwd = left + right
    rev = right.translate(COMP)[::-1] + left.translate(COMP)[::-1]
    return min(fwd, rev)


def loci_of(layout, contig, offset):
    entry = layout[contig]
    if entry[0] == "seg":
        check(entry[1] + offset < entry[2], "offset outside its segment")
        return [entry[1] + offset]
    return [s + offset for s in entry[2]]


def window_index(seqs, layout):
    """Canonical flank pair -> genome loci, reading bases as ska 0.5.1 does."""
    index = {}
    for ci, s in enumerate(seqs):
        r = "".join(SKA_READ.get(c, "N") for c in s)
        for i in range(len(r) - K + 1):
            w = r[i:i + K]
            if "N" in w:
                continue
            index.setdefault(canonical(w[:F], w[F + 1:]), []).extend(loci_of(layout, ci, i + F))
    return index


def read_castp(path, version):
    raw = path.read_bytes()
    check(raw[:8] == b"CASTPROF", f"{path.name}: magic")
    ln = raw[8]
    check(raw[9:9 + ln].decode() == version, f"{path.name}: spec version")
    pos = 9 + ln
    check(raw[pos] == K, f"{path.name}: k")
    count = struct.unpack_from("<Q", raw, pos + 2)[0]
    vals = struct.unpack_from(f"<{count}Q", raw, pos + 10)
    p = pos + 10 + 8 * count
    check(raw[p:p + 8] == b"CASTPOS1", f"{path.name}: positions magic")
    check(struct.unpack_from("<Q", raw, p + 8)[0] == count, f"{path.name}: positions count")
    places = struct.unpack_from(f"<{2 * count}I", raw, p + 16)
    return {v >> 2: (v & 3, places[2 * i], places[2 * i + 1]) for i, v in enumerate(vals)}


def score(calls, truth):
    """calls: list of loci lists. Returns true calls, false SNPs, lost SNPs."""
    t = set(truth)
    covered, n_true, n_false = set(), 0, 0
    for loci in calls:
        hit = t.intersection(loci)
        if hit:
            check(not hit & covered, "two calls cover one true SNP")
            n_true += 1
            covered |= hit
        else:
            n_false += 1
    return n_true, n_false, len(t) - n_true


def main(sim, out, version):
    truth = json.loads((sim / "truth.json").read_text())
    cast_rows = []
    for line in (out / "cast_pairs.tsv").read_text().splitlines():
        v, _ha, _hb, d, n, _ = line.split("\t")[:6]
        check(v == version, f"cast dist spec version {v}")
        cast_rows.append((int(d), int(n)))
    check(len(cast_rows) == len(truth["pairs"]), "one cast dist row per pair, in truth.json order")
    ska = {}
    for line in (out / "ska_dist.tsv").read_text().splitlines()[1:]:
        a, b, d, _prop, match, _mm = line.split("\t")
        ska[frozenset((a, b))] = (float(d), int(match))

    lines = (out / "ska_kmers.txt").read_text().splitlines()
    header, body = {}, []
    for i, line in enumerate(lines):
        if not line:
            body = [x for x in lines[i + 1:] if x]
            break
        key, _, value = line.partition("=")
        header[key] = value
    check(header["k"] == str(K), "SKA2 k")
    check(len(body) == int(header["k-mers"]), "SKA2 dump is not complete")
    names = [s.strip().strip('"') for s in header["sample_names"].strip("[]").split(",")]
    col = {n: i for i, n in enumerate(names)}
    rows = [(x[:F], x[F + 1:2 * F + 1], x[2 * F + 2:].split(",")) for x in body]

    out_rows, call_rows = [], []
    for pi, pair in enumerate(truth["pairs"]):
        a, b, case = pair["a"], pair["b"], pair["case"]
        loci_true = pair["true_snp_loci"]
        lay_a, lay_b = pair["layout"][a], pair["layout"][b]

        # CAST
        pa = read_castp(out / "profiles" / f"{a}.castp", version)
        pb = read_castp(out / "profiles" / f"{b}.castp", version)
        shared = pa.keys() & pb.keys()
        cast_calls = [loci_of(lay_a, pa[i][1], pa[i][2]) for i in sorted(shared)
                      if pa[i][0] != pb[i][0]]
        # Placement check: the stored position holds the allele, on one strand.
        seqs_a = read_fasta(sim / f"{a}.fa")
        for i in shared:
            allele, contig, offset = pa[i]
            base = seqs_a[contig][offset]
            check(base in ("ACGT"[allele], "TGCA"[allele]), f"{a}: site at {contig}:{offset}")
        check((len(cast_calls), len(shared)) == cast_rows[pi], f"{case}: CAST d, n against cast dist")

        # SKA2
        ia, ib = col[a], col[b]
        idx_a = window_index(seqs_a, lay_a)
        idx_b = window_index(read_fasta(sim / f"{b}.fa"), lay_b)
        ska_calls, unplaced = [], 0
        for left, right, bases in rows:
            x, y = bases[ia], bases[ib]
            if x in ("A", "C", "G", "T") and y in ("A", "C", "G", "T") and x != y:
                key = canonical(left, right)
                loci = idx_a.get(key) or idx_b.get(key)
                if loci is None:
                    unplaced += 1
                    loci = []
                ska_calls.append(sorted(set(loci)))
        ska_calls.sort()  # ska nk rows come in a different order on each run
        ska_d, ska_match = ska[frozenset((a, b))]
        check(len(ska_calls) == ska_d, f"{case}: SKA2 calls {len(ska_calls)} against distance {ska_d}")

        ct, cf, cl = score(cast_calls, loci_true)
        st, sf, sl = score(ska_calls, loci_true)
        out_rows.append([case, len(loci_true), len(cast_calls), len(shared), cf, cl,
                         len(ska_calls), ska_match, sf - unplaced, unplaced, sl])
        for tool, calls in (("cast", cast_calls), ("ska2", ska_calls)):
            for loci in calls:
                hit = bool(set(loci) & set(loci_true))
                call_rows.append([case, tool, "true" if hit else "false",
                                  ",".join(map(str, loci)) or "unplaced"])

    head = ["case", "truth", "cast_d", "cast_n", "cast_false", "cast_lost",
            "ska_d", "ska_match", "ska_false", "ska_unplaced", "ska_lost"]
    table = "\n".join("\t".join(map(str, r)) for r in [head] + out_rows) + "\n"
    (out / "cases.tsv").write_text(table)
    (out / "calls.tsv").write_text(
        "\n".join("\t".join(r) for r in [["case", "tool", "call", "loci"]] + call_rows) + "\n")
    print(table, end="")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3])
