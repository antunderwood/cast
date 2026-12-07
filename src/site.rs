//! One window: base codes, and the identifiers a window could have when one
//! flank base is ambiguous (docs/SPEC.md 2.2 and 2.3; decision of 2026-12-07 on #13).

/// Code for a base that is not A, C, G or T (N, IUPAC, U, gap, anything else).
pub(crate) const NOT_ACGT: u8 = 4;

/// 2-bit code of a base: A=0, C=1, G=2, T=3, either case; NOT_ACGT otherwise.
pub(crate) fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => NOT_ACGT,
    }
}

// The packed keys read a NOT_ACGT base as A (code & 3 == 0); `respell` relies on it.
const _: () = assert!(NOT_ACGT & 3 == 0);

/// The identifiers a window with exactly one non-ACGT flank character could have:
/// one for each of the 4 bases, whatever the character is (N, any IUPAC code, a
/// gap or U), palindromic spellings left out. The character is not trusted: an
/// assembler code that excludes the true base must not let a paralog in
/// (decision of 2026-12-07 on #13).
///
/// `fwd` and `rev` are the window's forward and reverse keys with the ambiguous
/// base read as A. The caller has counted exactly one non-ACGT base in the flanks.
/// A palindromic spelling can only share its identifier with another palindromic
/// window, and those are always removed, so leaving it out changes nothing.
pub(crate) fn spelled_ids(window: &[u8], fwd: u64, rev: u64) -> impl Iterator<Item = u64> + '_ {
    let k = window.len();
    let f = (k - 1) / 2;
    let q = (0..k)
        .find(|&p| p != f && code(window[p]) == NOT_ACGT)
        .expect("caller counted one non-ACGT flank base");
    (0..4u8).filter_map(move |base| {
        let (fw, rv) = respell(fwd, rev, q, k, base);
        (fw != rv).then_some(fw.min(rv))
    })
}

/// The forward and reverse keys of a window whose flank base at window position
/// `q` (0-based, not the middle) is replaced by `base`.
///
/// `fwd` and `rev` are the keys computed with that position read as A (code 0),
/// so the reverse key holds its complement, T (code 3) there.
fn respell(fwd: u64, rev: u64, q: usize, k: usize, base: u8) -> (u64, u64) {
    let f = (k - 1) / 2;
    // Index of a window position in the packed flank pair, first base = 0.
    let packed = |pos: usize| if pos < f { pos } else { pos - 1 };
    let shift = |t: usize| 2 * (2 * f - 1 - t) as u32;
    let fwd = fwd + ((base as u64) << shift(packed(q)));
    // In the reverse complement, window position q sits at k - 1 - q and carries
    // the complement 3 - base in place of 3.
    let rev = rev - ((base as u64) << shift(packed(k - 1 - q)));
    (fwd, rev)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn keys(w: &[u8], f: usize) -> (u64, u64) {
        let pack = |s: &[u8]| s.iter().fold(0u64, |v, &b| (v << 2) | (code(b) & 3) as u64);
        let comp: Vec<u8> = w
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        let fwd = (pack(&w[..f]) << (2 * f)) | pack(&w[f + 1..]);
        let rev = (pack(&comp[..f]) << (2 * f)) | pack(&comp[f + 1..]);
        (fwd, rev)
    }

    #[test]
    fn respell_equals_the_window_written_with_that_base() {
        // Fixed pseudo-random windows (a simple LCG, seed 13), for k = 3, 15, 31.
        let mut x: u64 = 13;
        for k in [3usize, 15, 31] {
            let f = (k - 1) / 2;
            let w: Vec<u8> = (0..k)
                .map(|_| {
                    x = x
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 62) as usize]
                })
                .collect();
            for q in (0..k).filter(|&q| q != f) {
                let mut as_a = w.clone();
                as_a[q] = b'A';
                let (fa, ra) = keys(&as_a, f);
                for base in 0..4u8 {
                    let mut spelled = w.clone();
                    spelled[q] = b"ACGT"[base as usize];
                    assert_eq!(
                        respell(fa, ra, q, k, base),
                        keys(&spelled, f),
                        "k {k} q {q} base {base}"
                    );
                }
            }
        }
    }
}
