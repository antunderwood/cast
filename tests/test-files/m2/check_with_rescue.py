"""Second check of the milestone 2 expected values (issue 40), in Python.

    python3 tests/test-files/m2/check_with_rescue.py A.castp B.castp [W ALPHA]
    python3 tests/test-files/m2/check_with_rescue.py --thresholds
    python3 tests/test-files/m2/check_with_rescue.py --tail D N W ALPHA

With two profile files: reads the sites and positions of both (record 0010 layout),
builds the shared-site rows, and prints d, n and the filtered values from
`recomb_filter_free` in analysis/flank_rescue/rescue.py (F1, w = 1000 and
alpha = 1e-3 unless W and ALPHA are given). That code was written before this
milestone and shares no code with src/recomb.rs.

With --tail: prints lambda, m, alpha / m, P(X >= t) for t = 1 to 20 in 80-digit
decimal arithmetic, and T from `_threshold` (issue 41 README numbers).

With --thresholds: prints T from `_threshold` in rescue.py for the (d, n, w, alpha)
table pinned in tests/feedback_m2.rs, after checking each T against the exact
Poisson tail in 80-digit decimal arithmetic (a method that shares nothing with
either implementation). Needs numpy (rescue.py imports it).
"""

import struct
import sys
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "poc"))
sys.path.insert(0, str(ROOT / "analysis" / "flank_rescue"))
import rescue  # noqa: E402


def read_castp(path):
    raw = Path(path).read_bytes()
    assert raw[:8] == b"CASTPROF", path
    pos = 9 + raw[8]
    pos += 2  # k, input type
    (count,) = struct.unpack_from("<Q", raw, pos)
    pos += 8
    words = struct.unpack_from(f"<{count}Q", raw, pos)
    pos += 8 * count
    assert raw[pos : pos + 8] == b"CASTPOS1", path
    pos += 8
    (count2,) = struct.unpack_from("<Q", raw, pos)
    assert count2 == count, path
    pos += 8
    where = struct.unpack_from(f"<{2 * count}I", raw, pos)
    assert pos + 8 * count == len(raw), path
    return {w >> 2: (w & 3, where[2 * i], where[2 * i + 1]) for i, w in enumerate(words)}


def pair(a_path, b_path, window=1000, alpha=1e-3):
    a, b = read_castp(a_path), read_castp(b_path)
    rows = []
    for site in sorted(a.keys() & b.keys()):
        (xa, ca, oa), (xb, cb, ob) = a[site], b[site]
        rows.append((ca, oa, cb, ob, int(xa != xb)))
    rows = np.array(rows, dtype=np.int64).reshape(-1, 5)
    d, n = int(rows[:, 4].sum()), len(rows)
    fd, fn, masked = rescue.recomb_filter_free(rows, window, alpha)
    print(f"d\t{d}\nn\t{n}\nd_filtered\t{fd}\nn_filtered\t{fn}")
    print(f"masked_sites\t{n - fn}\nmasked_differences\t{masked}")


# (d, n, w, alpha): ordinary values, values at a step of T, the floor of 3, and
# n below w (m = 1) and just under a multiple of w (floor(n / w)).
TABLE = [
    (3, 4310, 1000, 1e-3), (22, 4310, 1000, 1e-3), (2, 3, 1000, 1e-3),
    (5, 100000, 1000, 1e-3), (50, 100000, 1000, 1e-3), (400, 100000, 1000, 1e-3),
    (40, 999, 1000, 1e-3), (40, 1999, 1000, 1e-3), (40, 2000, 1000, 1e-3),
    (1000, 3000000, 1000, 1e-3), (30000, 3000000, 1000, 1e-3),
    (50, 100000, 250, 1e-2), (50, 100000, 2000, 1e-4), (50, 100000, 500, 1e-3),
]


def exact_t(d, n, w, alpha):
    """Smallest T >= 3 with P(X >= T | lambda) < alpha / m, in 80-digit decimals."""
    getcontext().prec = 80
    lam = Decimal(d) / Decimal(n) * Decimal(w)
    limit = Decimal(repr(alpha)) / Decimal(max(1, n // w))
    term, cdf, t = (-lam).exp(), Decimal(0), 0
    while True:
        cdf += term
        if 1 - cdf < limit:  # P(X >= t + 1) < limit
            return max(t + 1, 3)
        t += 1
        term = term * lam / t


def tail(d, n, w, alpha):
    """P(X >= t | lambda) for t = 1 to 20, in 80-digit decimals."""
    getcontext().prec = 80
    lam = Decimal(d) / Decimal(n) * Decimal(w)
    m = max(1, n // w)
    print(f"lambda\t{lam:.4f}\nm\t{m}\nalpha/m\t{Decimal(repr(alpha)) / m:.3E}")
    term, cdf = (-lam).exp(), Decimal(0)
    for t in range(1, 21):
        cdf += term
        print(f"P(X>={t})\t{1 - cdf:.3E}")
        term = term * lam / t
    print(f"T\t{rescue._threshold(d, n, w, alpha)}")


def steps():
    """(d, n = 100000) where T at d differs from T at d - 1, w = 1000, alpha = 1e-3."""
    out, last = [], None
    for d in range(1, 301):
        t = rescue._threshold(d, 100000, 1000, 1e-3)
        if last is not None and t != last:
            out.append((d - 1, 100000, 1000, 1e-3))
            out.append((d, 100000, 1000, 1e-3))
        last = t
    return out[:12]


if __name__ == "__main__":
    if sys.argv[1:] == ["--thresholds"]:
        for d, n, w, alpha in TABLE + steps():
            t = rescue._threshold(d, n, w, alpha)
            assert t == exact_t(d, n, w, alpha), (d, n, w, alpha)
            print(f"({d}, {n}, {w}, {alpha!r}, {t}),")
    elif sys.argv[1] == "--tail":
        d, n, w = (int(x) for x in sys.argv[2:5])
        tail(d, n, w, float(sys.argv[5]))
    elif len(sys.argv) == 5:
        pair(sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]))
    else:
        pair(*sys.argv[1:3])
