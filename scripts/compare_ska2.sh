#!/usr/bin/env bash
# Compare CAST d and n with SKA2 on the simulated set (milestone 1 ticket 7, #17).
#
# Usage: scripts/compare_ska2.sh [SIM_DIR [OUT_DIR]]
#        scripts/compare_ska2.sh --cases [SIM_DIR [OUT_DIR]]
#
# With --cases, the input is the known-truth pairs of scripts/sim_repeats.py
# (repeats and IUPAC codes, issue 26) and the scoring is
# scripts/score_repeats.py; see the --cases block below. The rest of this
# header is about the PoC set (ticket 7).
#
# This is a report, not a gate. It needs ska 0.5.1 on PATH
# (cargo install ska --version 0.5.1 --locked), python3 with numpy, and cargo.
# SIM_DIR is filled by poc/sim.py (seed 20261204) unless it already holds the 70
# assemblies. OUT_DIR keeps the two distance tables (cast_dist.tsv, ska_dist.tsv),
# the trace (pairs.tsv, isolates.tsv), profile_stats.tsv and ska.log. The large
# intermediate files (70 profiles, the SKA2 index and its text dump, about 1.9 GB)
# are removed at the end. With no OUT_DIR a temporary folder is used and removed.
# Needs about 2 GB of memory. Prints its run time.
#
# Steps:
#   1. cast profile on each of the 70 assemblies, then cast dist on all of them.
#   2. ska build -k 31, then ska distance --min-freq 0, on the same 70 assemblies.
#   3. Join the two tables by pair, and trace every difference in d or n to
#      single sites. The trace reads the SKA2 split k-mers (ska nk --full-info),
#      the CAST profile files, and the flank copy counts of each assembly, which
#      it computes again with numpy (no CAST code).
set -euo pipefail

SKA_VERSION="0.5.1"
root="$(cd "$(dirname "$0")/.." && pwd)"

have="$(ska --version 2>/dev/null || true)"
if [[ "$have" != "ska $SKA_VERSION" ]]; then
    echo "need ska $SKA_VERSION on PATH, found '${have:-nothing}'." >&2
    echo "install: cargo install ska --version $SKA_VERSION --locked" >&2
    exit 1
fi

tmp=()
trap 'rm -rf "${tmp[@]}"' EXIT

# --cases: the known-truth pairs of scripts/sim_repeats.py (issue 26) in place of
# the PoC set. Usage: scripts/compare_ska2.sh --cases [SIM_DIR [OUT_DIR]].
# Writes cases.tsv and calls.tsv (scripts/score_repeats.py) and the tool outputs
# into OUT_DIR. Takes under a minute.
if [[ "${1:-}" == "--cases" ]]; then
    shift
    start=$SECONDS
    if [[ $# -ge 1 ]]; then
        mkdir -p "$1"
        sim="$(cd "$1" && pwd)"
    else
        sim="$(mktemp -d)"
        tmp+=("$sim")
    fi
    if [[ $# -ge 2 ]]; then
        mkdir -p "$2"
        out="$(cd "$2" && pwd)"
    else
        out="$(mktemp -d)"
        tmp+=("$out")
    fi
    python3 -I "$root/scripts/sim_repeats.py" "$sim"
    cd "$root"
    cargo build --release --quiet
    cast="$root/target/release/cast"
    spec_version=$(sed -nE 's/^pub const SPEC_VERSION: &str = "(.*)";$/\1/p' "$root/src/lib.rs")
    mkdir -p "$out/profiles"
    mapfile -t pairs < <(python3 -I -c 'import json, sys
for p in json.load(open(sys.argv[1]))["pairs"]: print(p["a"], p["b"])' "$sim/truth.json")
    : > "$out/cast_pairs.tsv"
    fasta=()
    for pair in "${pairs[@]}"; do
        read -r a b <<< "$pair"
        for n in "$a" "$b"; do
            "$cast" profile -o "$out/profiles/$n.castp" "$sim/$n.fa" > /dev/null
            fasta+=("$sim/$n.fa")
        done
        "$cast" dist "$out/profiles/$a.castp" "$out/profiles/$b.castp" | tail -n +2 >> "$out/cast_pairs.tsv"
    done
    skalog="$out/ska.log"
    : > "$skalog"
    fail() { echo "failed: $1" >&2; cat "$skalog" >&2; exit 1; }
    ska build -k 31 -o "$out/ska" "${fasta[@]}" >> "$skalog" 2>&1 || fail "ska build"
    ska distance --min-freq 0 -o "$out/ska_dist.tsv" "$out/ska.skf" >> "$skalog" 2>&1 \
        || fail "ska distance"
    ska nk --full-info "$out/ska.skf" 2>> "$skalog" > "$out/ska_kmers.txt" || fail "ska nk"
    echo "ska $SKA_VERSION, $spec_version, k 31, ${#pairs[@]} pairs (scripts/sim_repeats.py)"
    python3 -I "$root/scripts/score_repeats.py" "$sim" "$out" "$spec_version"
    echo "run time: $((SECONDS - start)) s"
    exit 0
fi
if [[ $# -ge 1 ]]; then
    mkdir -p "$1"
    sim="$(cd "$1" && pwd)"
else
    sim="$(mktemp -d)"
    tmp+=("$sim")
fi
if [[ $# -ge 2 ]]; then
    mkdir -p "$2"
    out="$(cd "$2" && pwd)"
else
    out="$(mktemp -d)"
    tmp+=("$out")
fi

complete() {
    python3 -c 'import json, sys; json.load(open(sys.argv[1]))' "$sim/truth.json" 2>/dev/null \
        && [[ "$(find "$sim" -maxdepth 1 -name '*@lab?.fa' | wc -l)" -eq 70 ]]
}
if ! complete; then
    echo "writing simulated assemblies to $sim" >&2
    python3 "$root/poc/sim.py" "$sim" >&2
    complete || { echo "poc/sim.py did not write a complete set in $sim" >&2; exit 1; }
fi

cd "$root"
cargo build --release --quiet
cast="$root/target/release/cast"

# Sorted file names fix the row order of both tables.
mapfile -t fasta < <(find "$sim" -maxdepth 1 -name '*@lab?.fa' | LC_ALL=C sort)
mkdir -p "$out/profiles"
: > "$out/profile_stats.tsv"
for f in "${fasta[@]}"; do
    name="$(basename "$f" .fa)"
    "$cast" profile -o "$out/profiles/$name.castp" "$f" \
        | awk -v n="$name" '{print n "\t" $1 "\t" $2}' >> "$out/profile_stats.tsv"
done
mapfile -t profiles < <(for f in "${fasta[@]}"; do echo "$out/profiles/$(basename "$f" .fa).castp"; done)
"$cast" dist "${profiles[@]}" > "$out/cast_dist.tsv"

# SKA2 messages go to ska.log; on a failure the log is printed.
skalog="$out/ska.log"
: > "$skalog"
run_ska() {
    "$@" >> "$skalog" 2>&1 || { echo "failed: $*" >&2; cat "$skalog" >&2; exit 1; }
}
run_ska ska build -k 31 -o "$out/ska" "${fasta[@]}"
# --min-freq 0 is the default in 0.5.1; it is written here to make it explicit.
run_ska ska distance --min-freq 0 -o "$out/ska_dist.tsv" "$out/ska.skf"
ska nk --full-info "$out/ska.skf" 2>> "$skalog" > "$out/ska_kmers.txt" \
    || { echo "failed: ska nk" >&2; cat "$skalog" >&2; exit 1; }

# -I: no PYTHON* variables (so no -O that would drop checks), no local modules.
# The spec version this build writes (src/lib.rs, issue 31).
spec_version=$(sed -nE 's/^pub const SPEC_VERSION: &str = "(.*)";$/\1/p' "$root/src/lib.rs")
python3 -I - "$sim" "$out" "$SKA_VERSION" "$spec_version" <<'PY'
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sim, out, ska_version, spec_version = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
K, F = 31, 15


def check(ok, message):
    # Not assert: an assert is removed when Python runs with -O.
    if not ok:
        raise SystemExit(f"compare_ska2: check failed: {message}")


# ---- CAST side ------------------------------------------------------------
stats = {}
for line in (out / "profile_stats.tsv").read_text().splitlines():
    name, key, value = line.split("\t")
    stats.setdefault(name, {})[key] = value
names = sorted(stats)
for n in names:
    check(stats[n]["removed_non_acgt"] == "0", f"{n}: the trace assumes ACGT-only assemblies")

# cast dist writes rows in a fixed order (record 0010): 1 with 2, 1 with 3, ...,
# 2 with 3, ... The profiles were given in sorted name order, so rows map to
# pairs by position. The hashes confirm the map.
cast = {}
cast_rows = (out / "cast_dist.tsv").read_text().splitlines()[1:]
expected = [(a, b) for i, a in enumerate(names) for b in names[i + 1 :]]
check(len(cast_rows) == len(expected), "cast dist row count")
for line, (a, b) in zip(cast_rows, expected):
    version, ha, hb, d, n, _ = line.split("\t")[:6]
    check(version == spec_version, f"spec version {version}, this build writes {spec_version}")
    check((ha, hb) == (stats[a]["profile_hash"], stats[b]["profile_hash"]), f"row order at {a} {b}")
    cast[frozenset((a, b))] = (int(d), int(n))


def read_castp(path):
    raw = path.read_bytes()
    check(raw[:8] == b"CASTPROF", "raw[:8] == b'CASTPROF'")
    ln = raw[8]
    pos = 9 + ln
    k, _input_type = raw[pos], raw[pos + 1]
    check(k == K, "k == K")
    count = int.from_bytes(raw[pos + 2 : pos + 10], "little")
    v = np.frombuffer(raw, dtype="<u8", count=count, offset=pos + 10)
    return v >> np.uint64(2), (v & np.uint64(3)).astype(np.uint8)


# ---- SKA2 side ------------------------------------------------------------
ska = {}
for line in (out / "ska_dist.tsv").read_text().splitlines()[1:]:
    a, b, d, _prop, match, _mismatch = line.split("\t")
    ska[frozenset((a, b))] = (float(d), int(match))
check(set(ska) == set(cast), "the two tables do not hold the same pairs")

lines = (out / "ska_kmers.txt").read_text().splitlines()
header = {}
for i, line in enumerate(lines):
    if not line:
        body = [l for l in lines[i + 1 :] if l]
        break
    key, _, value = line.partition("=")
    header[key] = value
check(header["ska_version"] == ska_version and header["k"] == str(K), "header['ska_version'] == ska_version and header['k'] == str(K)")
check(len(body) == int(header["k-mers"]), "SKA2 dump is not complete")
ska_names = [s.strip().strip('"') for s in header["sample_names"].strip("[]").split(",")]
check(sorted(ska_names) == names, "sorted(ska_names) == names")
col = {n: ska_names.index(n) for n in names}

LUT = np.full(256, 255, dtype=np.uint8)
for i, b in enumerate(b"ACGT"):
    LUT[b] = i


def pack(codes):  # codes: (rows, 15) uint8 -> uint64
    v = np.zeros(codes.shape[0], dtype=np.uint64)
    for t in range(codes.shape[1]):
        v = (v << np.uint64(2)) | codes[:, t].astype(np.uint64)
    return v


left = np.frombuffer("".join(l[:F] for l in body).encode(), dtype=np.uint8).reshape(-1, F)
right = np.frombuffer("".join(l[F + 1 : 2 * F + 1] for l in body).encode(), dtype=np.uint8).reshape(-1, F)
mid = np.frombuffer(
    "".join(l[2 * F + 2 :].replace(",", "") for l in body).encode(), dtype=np.uint8
).reshape(len(body), len(ska_names))
lc, rc = LUT[left], LUT[right]
check((lc < 4).all() and (rc < 4).all(), "(lc < 4).all() and (rc < 4).all()")
fwd = (pack(lc) << np.uint64(2 * F)) | pack(rc)
rev = (pack(3 - rc[:, ::-1]) << np.uint64(2 * F)) | pack(3 - lc[:, ::-1])
flip = rev < fwd
ska_id = np.where(flip, rev, fwd)
palindromic = fwd == rev
palindromic_rows = int(palindromic.sum())
mc = LUT[mid]  # 255 = '-' (absent) or an ambiguity code
mc = np.where((mc < 4) & flip[:, None], 3 - mc, mc)
check(len(np.unique(ska_id)) == len(ska_id), "two SKA2 rows give one CAST id")
ambiguous_codes = Counter(chr(c) for c in mid[(LUT[mid] == 255) & (mid != ord("-"))].ravel())


# ---- copy counts from the assemblies, numpy only -------------------------
def multi_copy_ids(path):
    ids = []
    seqs, cur = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
    for s in seqs:
        c = LUT[np.frombuffer(s.encode(), dtype=np.uint8)]
        check((c < 4).all(), f"{path.name}: non-ACGT base")
        if len(c) < K:
            continue
        w = np.lib.stride_tricks.sliding_window_view(c, K)
        f = (pack(w[:, :F]) << np.uint64(2 * F)) | pack(w[:, F + 1 :])
        r = (pack(3 - w[:, ::-1][:, :F]) << np.uint64(2 * F)) | pack(3 - w[:, ::-1][:, F + 1 :])
        ids.append(np.minimum(f, r))
    u, counts = np.unique(np.concatenate(ids), return_counts=True)
    return u[counts > 1]


# ---- per isolate: which sites does each tool keep? -----------------------
report = []
extra_mat = np.zeros((len(ska_id), len(names)), dtype=bool)
order = np.argsort(ska_id)
sorted_ids = ska_id[order]
per = Counter()
for n in names:
    cid, callele = read_castp(out / "profiles" / f"{n}.castp")
    multi = multi_copy_ids(sim / f"{n}.fa")
    m = mc[:, col[n]]
    present = mid[:, col[n]] != ord("-")
    acgt = m < 4
    in_cast = np.isin(ska_id, cid)
    is_multi = np.isin(ska_id, multi)
    # 1. Every CAST site is an SKA2 row with the same allele.
    hit = np.searchsorted(sorted_ids, cid)
    check((sorted_ids[np.minimum(hit, len(sorted_ids) - 1)] == cid).all(), f"{n}: CAST site missing in SKA2")
    rows = order[hit]
    check((mc[rows, col[n]] == callele).all(), f"{n}: allele differs")
    # 2. Every SKA2 site (ACGT middle) that CAST lacks is multi-copy here, or has
    #    palindromic flanks (CAST drops those too; counted apart).
    extra = acgt & ~in_cast
    pal = extra & palindromic
    check((is_multi[extra & ~palindromic]).all(), f"{n}: SKA2 keeps a single-copy site that CAST drops")
    # 2b. The converse: CAST keeps no multi-copy site.
    check(not (in_cast & is_multi).any(), f"{n}: CAST keeps a multi-copy site")
    # 3. Every ambiguous middle base in SKA2 is a multi-copy site here.
    amb = present & ~acgt
    check((is_multi[amb]).all(), f"{n}: SKA2 ambiguous base at a single-copy site")
    extra_mat[:, names.index(n)] = extra
    per["cast_sites"] += len(cid)
    per["ska_extra"] += int(extra.sum())
    per["ska_ambiguous"] += int(amb.sum())
    report.append(
        (n, len(cid), int(acgt.sum()), int((extra & ~pal).sum()), int(pal.sum()), int(amb.sum()), len(multi))
    )

# ---- per pair: d and n, and the trace of every difference ----------------
ska_only_rows = extra_mat.any(axis=1)
sub = mc[ska_only_rows]
sub_extra = extra_mat[ska_only_rows]
diff_d, diff_n, rows_out, frac, cast_ns = Counter(), Counter(), [], [], []
lab_a_d = Counter()
for pair in sorted(cast, key=sorted):
    a, b = sorted(pair)
    cd, cn = cast[pair]
    sd, sn = ska[pair]
    sd = int(round(sd))
    x, y = sub[:, col[a]], sub[:, col[b]]
    # Shared by SKA2 but not by CAST: both ACGT, and dropped by CAST in a or b.
    both = (x < 4) & (y < 4) & (sub_extra[:, names.index(a)] | sub_extra[:, names.index(b)])
    traced_n = int(both.sum())
    traced_d = int((both & (x != y)).sum())
    check(sn - cn == traced_n, f"{a} {b}: n difference {sn - cn} not traced ({traced_n})")
    check(sd - cd == traced_d, f"{a} {b}: d difference {sd - cd} not traced ({traced_d})")
    diff_d[sd - cd] += 1
    diff_n[sn - cn] += 1
    if a.endswith("@labA") and b.endswith("@labA"):
        lab_a_d[sd - cd] += 1
    cast_ns.append(cn)
    frac.append((sn - cn) / cn)
    rows_out.append(f"{a}\t{b}\t{cd}\t{cn}\t{sd}\t{sn}\t{traced_d}\t{traced_n}")

(out / "pairs.tsv").write_text(
    "a\tb\tcast_d\tcast_n\tska_d\tska_n\tska_only_d\tska_only_n\n" + "\n".join(rows_out) + "\n"
)
(out / "isolates.tsv").write_text(
    "isolate\tcast_sites\tska_acgt_sites\tska_extra_multi_copy\tska_extra_palindromic"
    "\tska_ambiguous_multi_copy\tmulti_copy_ids\n"
    + "\n".join("\t".join(map(str, r)) for r in report)
    + "\n"
)

print(f"ska {ska_version}, k {K}, {len(names)} assemblies, {len(cast)} pairs")
print(f"SKA2 rows (split k-mers): {len(ska_id)}; palindromic flanks: {palindromic_rows}")
print(f"SKA2 ambiguous middle bases (all samples): {dict(sorted(ambiguous_codes.items()))}")
print("ska_d - cast_d over pairs:", dict(sorted(diff_d.items())))
ns = sorted(diff_n.elements())
print(f"ska_n - cast_n over pairs: min {ns[0]}, median {ns[len(ns) // 2]}, max {ns[-1]}")
print(f"ska_d - cast_d over the {sum(lab_a_d.values())} lab A pairs:", dict(sorted(lab_a_d.items())))
cast_ns.sort()
print(f"cast_n over pairs: min {cast_ns[0]}, max {cast_ns[-1]}")
print(f"(ska_n - cast_n) / cast_n: min {100 * min(frac):.3f}%, max {100 * max(frac):.3f}%")
print(f"largest cast_d / cast_n: {100 * max(cast[p][0] / cast[p][1] for p in cast):.2f}%")
counts = Counter(r[3] for r in report)
print("extra multi-copy SKA2 sites per assembly (sites: assemblies):", dict(sorted(counts.items())))
print(f"extra palindromic SKA2 sites (all assemblies): {sum(r[4] for r in report)}")
print("trace: every CAST site is in SKA2 with the same allele; CAST keeps no multi-copy site;")
print("       every extra SKA2 site and every ambiguous SKA2 base is multi-copy in that assembly;")
print("       every difference in d and n is equal to the count from those multi-copy sites.")
PY

rm -rf "$out/profiles" "$out/ska.skf" "$out/ska_kmers.txt"
[[ $# -ge 2 ]] && echo "compare_ska2.sh: tables in $out" >&2
echo "compare_ska2.sh: ${SECONDS} s" >&2
