"""Record the Python proof of concept (poc/cast.py) outputs as milestone 1 expected values.

The Rust `cast` tool must reproduce these files with tolerance 0 (spec issue 7,
independent check 2). This script is test tooling, not shipped code.

Usage, from the repository root:

    python3 scripts/record_poc.py            # write tests/expected/m1/
    python3 scripts/record_poc.py --check    # recompute and compare with the committed files

Options:
    --sim-dir DIR   use assemblies already written by `poc/sim.py DIR`
                    (default: run poc/sim.py into a temporary folder)
    --out DIR       output folder (default tests/expected/m1)

What it writes (all text, all sorted, so a rerun gives byte-identical files):

    tiny_profile_a.tsv, tiny_profile_b.tsv, tiny_profile_c.tsv
        Every (site_id, allele) pair of the hand-designed test assemblies.
        For c.fa these follow SPEC 2.3, not the PoC (see poc_differs_c.tsv).
    tiny_pairs.tsv
        d and n for the pair a, b and for each file with itself.
    poc_differs_c.tsv
        The 2 sites of c.fa that the PoC keeps and SPEC 2.3 removes.
    hand_windows.tsv
        25 windows chosen by hand, written out base by base so a person can check
        the site identifier, the canonical allele and the filter outcome by eye.
        The filter outcome of each is written by hand in this script and checked.
    sim_profiles.tsv
        For each of the 70 simulated assemblies: SHA-256 of the input file, site
        count and PoC profile digest.
    sim_pairs.tsv
        d and n for all 2,415 pairs of the 70 simulated assemblies.
    provenance.json
        Python and numpy versions, input and PoC script hashes, digest definition.

PoC profile digest: SHA-256 of the text made of one line per site,
"<site_id as unsigned decimal>\\t<allele letter>\\n", sites in ascending site_id
order. This is NOT the spec profile hash (SPEC 2.4); the binary layout behind that
hash is not decided yet (spec issue 7, open question 3).

The tiny files, and 2 simulated assemblies, are also profiled by a second,
brute-force method that works on strings (no bit packing, no numpy), written by
the same author. The script stops if the two methods disagree.
"""
import argparse
import filecmp
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "poc"))
import cast  # poc/cast.py
import numpy as np

K = 31  # written here, not taken from poc/cast.py, so the brute force does not inherit it
F = 15
assert (cast.K, cast.F) == (K, F)
BASES = "ACGT"
COMP = str.maketrans("ACGT", "TGCA")
TINY = ROOT / "tests" / "test-files" / "m1"
SIM_SEED = 20261204  # hard-coded in poc/sim.py
BRUTE_CHECKED = ("OB00@labA", "OB00@labB")  # about 10 s each


# ---------------------------------------------------------------- brute force

def read_fasta(path):
    """[(name, sequence)] with case kept, line breaks removed."""
    recs, seen = [], set()
    for lineno, line in enumerate(Path(path).read_text(encoding="ascii").splitlines(), 1):
        if line.startswith(">"):
            fields = line[1:].split()
            if not fields:
                raise ValueError(f"{path}:{lineno}: header has no contig name")
            if fields[0] in seen:
                raise ValueError(f"{path}:{lineno}: contig name {fields[0]} occurs twice")
            seen.add(fields[0])
            recs.append([fields[0], []])
        elif line.strip():
            if not recs:
                raise ValueError(f"{path}:{lineno}: sequence before the first '>' header")
            recs[-1][1].append(line.strip())
    return [(n, "".join(p)) for n, p in recs]


def rc(s):
    return s.translate(COMP)[::-1]


def classify_window(w):
    """Return (outcome, forward_key, reverse_key, site_id, allele) for one window.

    Works on strings only. For equal-length strings over A<C<G<T, string order is
    the same as the order of the 2-bit packed integers (A=0, C=1, G=2, T=3, most
    significant base first), so the smaller string is the site identifier.
    """
    w = w.upper()
    left, mid, right = w[:F], w[F], w[F + 1:]
    if any(c not in BASES for c in left + right):
        return "removed: non-ACGT base", "", "", "", ""
    fwd = left + right
    rev = rc(right) + rc(left)
    key = min(fwd, rev)
    site_id = int(key.translate(str.maketrans("ACGT", "0123")), 4)
    if mid not in BASES:
        # The flanks are clean, so the identifier exists; only the allele is unknown.
        return "removed: non-ACGT base", fwd, rev, site_id, ""
    if fwd == rev:
        return "removed: palindromic", fwd, rev, "", ""
    allele = mid if fwd < rev else mid.translate(COMP)
    return "candidate", fwd, rev, site_id, allele


def spelled_ids(w):
    """Identifiers a window with a non-ACGT base still has (SPEC 2.3 rule).

    Clean flanks: the one identifier. Exactly one flank character that is not
    A, C, G or T (N, any IUPAC code, a gap, anything): one identifier for each of
    the 4 bases, whatever the character says. Two or more: none. Palindromic spellings are
    left out; they can only pair with palindromic windows, which never are sites.
    """
    w = w.upper()
    flanks = w[:F] + w[F + 1:]
    bad = [j for j, c in enumerate(flanks) if c not in BASES]
    if not bad:
        spellings = [flanks]
    elif len(bad) == 1:
        j = bad[0]
        spellings = [flanks[:j] + b + flanks[j + 1:] for b in BASES]
    else:
        spellings = []
    out = []
    for sp in spellings:
        fwd, rev = sp, rc(sp[F:]) + rc(sp[:F])
        if fwd != rev:
            out.append(int(min(fwd, rev).translate(str.maketrans("ACGT", "0123")), 4))
    return out


def brute_profile(path, rule="poc"):
    """{site_id: allele} and per-window outcomes, by brute force over strings.

    rule="poc": the single-copy filter counts only windows that passed the
    non-ACGT and palindrome filters (poc/cast.py).
    rule="spec": it also counts windows whose flanks are clean but whose middle
    base is not A, C, G or T (SPEC 2.3, record 0007), and windows with exactly
    one non-ACGT flank character under all 4 spellings (decisions of 2026-12-07
    on issue 13). Such a copy still exists in the
    genome, so the other copy is not single-copy.
    """
    occ = {}
    windows = {}
    for name, seq in read_fasta(path):
        for i in range(len(seq) - K + 1):
            out = classify_window(seq[i:i + K])
            windows[(name, i + F)] = out
            if out[0] == "candidate":
                occ.setdefault(out[3], []).append(out[4])
            elif rule == "spec" and out[0] == "removed: non-ACGT base":
                for site_id in spelled_ids(seq[i:i + K]):
                    occ.setdefault(site_id, []).append(None)
    prof = {s: a[0] for s, a in occ.items() if len(a) == 1 and a[0] is not None}
    for key, out in windows.items():
        if out[0] == "candidate":
            outcome = "kept" if out[3] in prof else "removed: not single-copy"
            windows[key] = (outcome,) + out[1:]
    return prof, windows


# ---------------------------------------------------------------- PoC wrappers

def poc_profile(path):
    p = cast.profile(str(path))
    if not np.all(p["key"][1:] > p["key"][:-1]):
        sys.exit(f"STOP: PoC profile of {path} is not in strictly ascending site_id order")
    return p["key"], p["base"]


def poc_pair(pa, pb):
    a = {"key": pa[0], "base": pa[1]}
    b = {"key": pb[0], "base": pb[1]}
    d, n, _ = cast.distance(a, b, recomb_filter=False)
    return int(d), int(n)


def profile_lines(keys, bases):
    return "".join(f"{int(k)}\t{BASES[int(b)]}\n" for k, b in zip(keys, bases))


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


# ---------------------------------------------------------------- tiny files

# (file, contig, centre offset, why chosen). Offsets are 0-based in the contig
# as written in the FASTA file.
HAND = [
    ("a.fa", "a_c1", 15, "kept", "first window of a contig"),
    ("a.fa", "a_c1", 33, "kept", "inside the lowercase stretch (offsets 20..45)"),
    ("a.fa", "a_c1", 50, "kept", "window spans the end of the lowercase stretch"),
    ("a.fa", "a_c1", 60, "kept", "substitution 1, allele in a"),
    ("a.fa", "a_c1", 95, "removed: palindromic", "palindromic window (right flank = revcomp of left)"),
    ("a.fa", "a_c1", 125, "kept", "overlaps the duplicated 31-mer partly, so unique"),
    ("a.fa", "a_c1", 140, "removed: not single-copy", "the duplicated 31-mer, copy 1 (forward)"),
    ("a.fa", "a_c1", 154, "kept", "last window of a contig"),
    ("a.fa", "a_c2", 25, "removed: not single-copy", "the duplicated 31-mer, copy 2 (reverse complement)"),
    ("a.fa", "a_c2", 60, "kept", "substitution 2, allele in a"),
    ("a.fa", "a_c2", 69, "kept", "last clean window before the N at offset 85"),
    ("a.fa", "a_c2", 70, "removed: non-ACGT base", "N at the last base of the window"),
    ("a.fa", "a_c2", 85, "removed: non-ACGT base", "N as the middle base"),
    ("a.fa", "a_c2", 100, "removed: non-ACGT base", "N at the first base of the window"),
    ("a.fa", "a_c2", 101, "kept", "first clean window after the N"),
    ("a.fa", "a_c2", 109, "kept", "last clean window before the R at offset 125"),
    ("a.fa", "a_c2", 110, "removed: non-ACGT base", "IUPAC R at the last base of the window"),
    ("b.fa", "b_c1", 60, "kept", "substitution 1, allele in b"),
    ("b.fa", "b_c2_rc", 79, "kept", "substitution 2, allele in b (contig given as revcomp)"),
    ("b.fa", "b_c2_rc", 38, "kept", "same site as a_c2 offset 101, other strand"),
    ("b.fa", "b_c1", 15, "kept", "same site as a_c1 offset 15, uppercase in b"),
    ("c.fa", "c_c1", 25, "removed: not single-copy", "repeat D copy 1; copy 2 has N as middle base (PoC keeps this site)"),
    ("c.fa", "c_c1", 95, "removed: non-ACGT base", "repeat D copy 2, N as middle base; identifier still exists"),
    ("c.fa", "c_c1", 145, "removed: not single-copy", "repeat E copy 1; copy 2 has R as middle base (PoC keeps this site)"),
    ("c.fa", "c_c1", 195, "removed: non-ACGT base", "repeat E copy 2, R as middle base; identifier still exists"),
]

def hand_windows_table():
    rows = [("file\tcontig\tcentre_offset_0based\twindow\tleft_flank\tmiddle\tright_flank"
             "\tforward_key\treverse_key\tsite_id\tallele\toutcome\twhy_chosen")]
    cache = {}
    for fname, contig, centre, expected, why in HAND:
        if fname not in cache:
            cache[fname] = (dict(read_fasta(TINY / fname)),
                            brute_profile(TINY / fname, rule="spec")[1])
        seqs, windows = cache[fname]
        if not F <= centre < len(seqs[contig]) - F:
            sys.exit(f"STOP: {fname} {contig} centre {centre} has no full window")
        w = seqs[contig][centre - F:centre + F + 1]
        outcome, fwd, rev, site_id, allele = windows[(contig, centre)]
        if outcome != expected:
            sys.exit(f"STOP: {fname} {contig} centre {centre}: outcome '{outcome}', "
                     f"expected '{expected}' ({why})")
        rows.append("\t".join(map(str, [fname, contig, centre, w, w[:F], w[F], w[F + 1:],
                                        fwd, rev, site_id, allele, outcome, why])))
    return "\n".join(rows) + "\n"


def record_tiny(out):
    profs = {}
    for name in ("a", "b"):
        path = TINY / f"{name}.fa"
        keys, bases = poc_profile(path)
        brute, _ = brute_profile(path)
        if brute != brute_profile(path, rule="spec")[0]:
            sys.exit(f"STOP: {path.name} must give the same profile under the PoC and SPEC 2.3 rules")
        poc_set = {(int(k), BASES[int(b)]) for k, b in zip(keys, bases)}
        if poc_set != set(brute.items()):
            sys.exit(f"STOP: PoC and brute force disagree on {path.name}: "
                     f"{len(poc_set - set(brute.items()))} only in PoC, "
                     f"{len(set(brute.items()) - poc_set)} only in brute force")
        (out / f"tiny_profile_{name}.tsv").write_text("site_id\tallele\n" + profile_lines(keys, bases))
        profs[name] = ((keys, bases), brute)
    rows = ["a\tb\td\tn"]
    for x, y in (("a", "a"), ("a", "b"), ("b", "b")):
        d, n = poc_pair(profs[x][0], profs[y][0])
        bx, by = profs[x][1], profs[y][1]
        shared = bx.keys() & by.keys()
        bd, bn = sum(bx[s] != by[s] for s in shared), len(shared)
        if (d, n) != (bd, bn):
            sys.exit(f"STOP: d, n disagree for {x},{y}: PoC {d},{n}; brute force {bd},{bn}")
        rows.append(f"{x}.fa\t{y}.fa\t{d}\t{n}")
    (out / "tiny_pairs.tsv").write_text("\n".join(rows) + "\n")
    record_c(out)
    (out / "hand_windows.tsv").write_text(hand_windows_table())


def record_c(out):
    """c.fa: the one place where these expected values follow SPEC 2.3, not the PoC."""
    path = TINY / "c.fa"
    keys, bases = poc_profile(path)
    poc_set = {(int(k), BASES[int(b)]) for k, b in zip(keys, bases)}
    if poc_set != set(brute_profile(path, rule="poc")[0].items()):
        sys.exit("STOP: PoC and brute force (PoC rule) disagree on c.fa")
    spec, windows = brute_profile(path, rule="spec")
    spec_set = set(spec.items())
    # Centres 25 and 145: the copy-1 windows of repeats D and E (middle-base rule,
    # issue 11). Centres 24 and 146: windows whose twin in the other copy differs
    # only by the N or R in a flank. The random base next to each planted repeat
    # matches the base next to its twin (c[9] = c[79] = T, c[161] = c[211] = A),
    # so each repeat is one base longer than planned (flank rule, issue 13).
    copy1 = {(windows[("c_c1", c)][3], windows[("c_c1", c)][4]) for c in (24, 25, 145, 146)}
    if not spec_set < poc_set or poc_set - spec_set != copy1:
        sys.exit("STOP: on c.fa the PoC must keep exactly the 4 sites that SPEC 2.3 removes")
    (out / "tiny_profile_c.tsv").write_text(
        "site_id\tallele\n" + "".join(f"{k}\t{a}\n" for k, a in sorted(spec_set)))
    (out / "poc_differs_c.tsv").write_text(
        "site_id\tallele\tpoc\tspec_2_3\n"
        + "".join(f"{k}\t{a}\tkept\tremoved: not single-copy\n" for k, a in sorted(copy1)))


# ---------------------------------------------------------------- simulated set

def record_sim(sim_dir, out):
    files = sorted(Path(sim_dir).glob("*.fa"))
    if len(files) != 70:
        sys.exit(f"STOP: expected 70 simulated assemblies in {sim_dir}, found {len(files)}")
    profs, rows, inputs = {}, ["assembly\tinput_sha256\tsites\tpoc_profile_digest"], {}
    for f in files:
        keys, bases = poc_profile(f)
        name = f.stem
        if name in BRUTE_CHECKED:
            # a second method on one isolate assembled by both simulated labs
            brute, _ = brute_profile(f, rule="spec")
            if set(brute.items()) != {(int(k), BASES[int(x)]) for k, x in zip(keys, bases)}:
                sys.exit(f"STOP: PoC and brute force disagree on {f.name}")
        profs[name] = (keys, bases)
        inputs[f.name] = sha256_file(f)
        digest = sha256_bytes(profile_lines(keys, bases).encode())
        rows.append(f"{name}\t{inputs[f.name]}\t{len(keys)}\t{digest}")
    (out / "sim_profiles.tsv").write_text("\n".join(rows) + "\n")
    pairs = ["a\tb\td\tn"]
    for x, y in combinations(sorted(profs), 2):
        d, n = poc_pair(profs[x], profs[y])
        pairs.append(f"{x}\t{y}\t{d}\t{n}")
    (out / "sim_pairs.tsv").write_text("\n".join(pairs) + "\n")
    return inputs


def provenance(out, sim_inputs):
    prov = {
        "what": "Python PoC outputs recorded as milestone 1 expected values (spec issue 7)",
        "poc_profile_digest": "SHA-256 of lines '<site_id decimal>\\t<allele>\\n', ascending site_id; "
                              "not the SPEC 2.4 profile hash",
        "k": K,
        "distance": "cast.distance(recomb_filter=False): d = shared sites with different alleles, "
                    "n = shared sites",
        "single_copy_filter": ("PoC counts identifiers only among windows that passed the non-ACGT "
                               "and palindrome filters. SPEC 2.3 also counts a window with clean "
                               "flanks and a non-ACGT middle base (issue 11), and a window with "
                               "exactly one non-ACGT flank character under all 4 spellings (issue 13). "
                               "Only c.fa tells them apart; tiny_profile_c.tsv follows SPEC 2.3, "
                               "poc_differs_c.tsv lists the PoC difference. The spec_2_3 side of both "
                               "files comes from the brute-force method in scripts/record_poc.py "
                               "(spelled_ids), written by the implementer, not from the PoC."),
        "sim_seed": SIM_SEED,
        "sim_command": "python3 poc/sim.py <dir>",
        "python": platform.python_version(),
        "numpy": np.__version__,
        "poc_sha256": {p: sha256_file(ROOT / "poc" / p) for p in ("cast.py", "sim.py")},
        "tiny_inputs_sha256": {p: sha256_file(TINY / p) for p in ("a.fa", "b.fa", "c.fa")},
        "sim_assemblies": len(sim_inputs),
    }
    (out / "provenance.json").write_text(json.dumps(prov, indent=2, sort_keys=True) + "\n")


def run(sim_dir, out):
    out.mkdir(parents=True, exist_ok=True)
    record_tiny(out)
    if sim_dir is None:
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, str(ROOT / "poc" / "sim.py"), tmp],
                           check=True, cwd=ROOT / "poc", stdout=subprocess.DEVNULL)
            inputs = record_sim(tmp, out)
    else:
        inputs = record_sim(sim_dir, out)
    provenance(out, inputs)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sim-dir", type=Path)
    ap.add_argument("--out", type=Path, default=ROOT / "tests" / "expected" / "m1")
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if not args.check:
        run(args.sim_dir, args.out)
        print(f"wrote {args.out}")
        return
    with tempfile.TemporaryDirectory() as tmp:
        run(args.sim_dir, Path(tmp))
        names = sorted(p.name for p in Path(tmp).iterdir())
        committed = (sorted(p.name for p in args.out.iterdir() if p.name != "README.md")
                     if args.out.is_dir() else [])  # README.md is written by hand
        bad = [f"missing {n}" for n in names if n not in committed]
        bad += [f"extra {n}" for n in committed if n not in names]
        for n in names:
            if n == "provenance.json" or n not in committed:
                continue  # provenance.json is compared below without the version fields
            if not filecmp.cmp(Path(tmp) / n, args.out / n, shallow=False):
                bad.append(n)
        if "provenance.json" in committed:
            old = json.loads((args.out / "provenance.json").read_text())
            new = json.loads((Path(tmp) / "provenance.json").read_text())
            for key in ("python", "numpy"):  # may differ between machines
                if old.pop(key, None) != new.get(key):
                    print(f"note: {key} {new[key]} here, recorded with another version")
                new.pop(key, None)
            if old != new:
                bad.append("provenance.json")
    if bad:
        sys.exit("DIFFERENT: " + ", ".join(bad))
    print(f"same: {len(names)} files match {args.out}")


if __name__ == "__main__":
    main()
