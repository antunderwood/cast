//! Window-capped signature of a genome against a founder (research screen, not in the spec).
//!
//! A screen for the candidate step of naming: genome g is compared with a founder F.
//! The derived sites are the shared sites where g and F carry different alleles.
//! Each derived site falls in a window of the FOUNDER's own frame: (contig of F, offset in
//! F divided by the window size). A window that holds `c` derived sites switches on
//! `min(c, cap)` bits, bit `k` for k = 1..=min(c, cap), at a position fixed by the window
//! and k. Bits are toggled by XOR. Two genomes compared with the same founder use the same
//! windows, so a SNP that both carry cancels, and a window with many differences (an
//! import) adds at most `cap` bits whatever its SNP count.
//!
//! The signature distance of two genomes (popcount of the XOR) is a screen only: exact
//! filtered `d` stays the arbiter. See docs/decisions/0023 and the window-capped report.

use crate::profile::Profile;
use thiserror::Error;

/// Fixed parameters of one signature family. All labs must use the same values.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WindowCapParams {
    /// Window length in bases of the founder's contig.
    pub window_bp: u32,
    /// Most bits one window can switch on.
    pub cap: u32,
    /// Signature length in bits: a power of two, 64 or more.
    pub bits: u32,
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum WcError {
    #[error("window_bp must be 1 or more, cap 1 or more, bits a power of two of 64 or more")]
    BadParams,
    #[error("the two profiles differ in spec version or k")]
    Version,
}

impl WindowCapParams {
    pub fn new(window_bp: u32, cap: u32, bits: u32) -> Result<Self, WcError> {
        if window_bp == 0 || cap == 0 || bits < 64 || !bits.is_power_of_two() {
            return Err(WcError::BadParams);
        }
        Ok(Self {
            window_bp,
            cap,
            bits,
        })
    }
}

/// A signature: `bits / 64` words. Bit `i` is stored as numpy `packbits` does (big-endian
/// within each byte), so words equal the Python reference when read little-endian.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowSignature {
    pub words: Vec<u64>,
}

/// SplitMix64 with the golden-ratio increment added first (the reference's `mix`).
fn mix(x: u64) -> u64 {
    let mut x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

fn toggle(words: &mut [u64], i: u64) {
    let byte = (i % 64) / 8;
    let bit_in_byte = 7 - (i % 8);
    words[(i / 64) as usize] ^= 1u64 << (byte * 8 + bit_in_byte);
}

/// Window-capped signature of `g` against founder `f`. Empty derived set gives all zero.
pub fn window_signature(
    g: &Profile,
    f: &Profile,
    p: WindowCapParams,
) -> Result<WindowSignature, WcError> {
    if g.spec_version() != f.spec_version() || g.k() != f.k() {
        return Err(WcError::Version);
    }
    let (gs, fs, fp) = (g.sites(), f.sites(), f.positions());
    // Window keys of the derived sites, in founder site order (founder id order).
    let mut keys: Vec<u64> = Vec::new();
    let (mut i, mut j) = (0usize, 0usize);
    while i < gs.len() && j < fs.len() {
        match gs[i].id.cmp(&fs[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                if gs[i].allele != fs[j].allele {
                    let pos = fp[j];
                    keys.push((u64::from(pos.contig) << 32) | u64::from(pos.offset / p.window_bp));
                }
                i += 1;
                j += 1;
            }
        }
    }
    keys.sort_unstable();
    let mut words = vec![0u64; (p.bits / 64) as usize];
    let mask = u64::from(p.bits) - 1;
    let mut s = 0;
    while s < keys.len() {
        let mut e = s;
        while e < keys.len() && keys[e] == keys[s] {
            e += 1;
        }
        let c = (e - s) as u64;
        for k in 0..c.min(u64::from(p.cap)) {
            let h = mix(keys[s]
                .wrapping_mul(0x2545_F491_4F6C_DD1D)
                .wrapping_add(k + 1));
            toggle(&mut words, h & mask);
        }
        s = e;
    }
    Ok(WindowSignature { words })
}

/// Popcount of the XOR of two signatures of the same length.
pub fn signature_distance(a: &WindowSignature, b: &WindowSignature) -> u32 {
    assert_eq!(a.words.len(), b.words.len(), "signatures differ in length");
    a.words
        .iter()
        .zip(&b.words)
        .map(|(x, y)| (x ^ y).count_ones())
        .sum()
}

/// Candidate rule for level `t`: signature distance at most `t + margin`.
pub fn is_candidate(a: &WindowSignature, b: &WindowSignature, t: u32, margin: u32) -> bool {
    signature_distance(a, b) <= t + margin
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::{InputType, Site, SitePosition};
    use proptest::prelude::*;

    /// Profile with sites id 0..n on one contig, offset = 100 * id, allele per `alleles`.
    fn profile(alleles: &[u8]) -> Profile {
        let sites = alleles
            .iter()
            .enumerate()
            .map(|(i, &a)| Site {
                id: i as u64,
                allele: a,
            })
            .collect();
        let positions = (0..alleles.len())
            .map(|i| SitePosition {
                contig: 0,
                offset: 100 * i as u32,
            })
            .collect();
        Profile {
            spec_version: "cast:test".to_string(),
            k: 31,
            input_type: InputType::Assembly,
            sites,
            positions,
            by_position: Default::default(),
        }
    }
    fn par(w: u32, c: u32, b: u32) -> WindowCapParams {
        WindowCapParams::new(w, c, b).unwrap()
    }

    #[test]
    fn rejects_bad_parameters() {
        assert!(WindowCapParams::new(0, 1, 256).is_err());
        assert!(WindowCapParams::new(1000, 0, 256).is_err());
        assert!(WindowCapParams::new(1000, 1, 100).is_err());
        assert!(WindowCapParams::new(1000, 1, 32).is_err());
    }

    #[test]
    fn identical_genome_has_zero_signature() {
        let f = profile(b"ACGTACGTAC");
        let s = window_signature(&f, &f, par(1000, 3, 256)).unwrap();
        assert!(s.words.iter().all(|&w| w == 0));
    }

    /// Five sites per 1000 bases. With cap 1, ten differences in one window flip one bit,
    /// and the same ten differences spread over two windows flip two.
    #[test]
    fn import_window_adds_at_most_cap_bits() {
        let f = profile(&[b'A'; 40]);
        let mut a = vec![b'A'; 40];
        for x in a.iter_mut().take(10) {
            *x = b'C';
        }
        let g = profile(&a);
        let one = window_signature(&g, &f, par(1000, 1, 256)).unwrap();
        assert_eq!(one.words.iter().map(|w| w.count_ones()).sum::<u32>(), 1);
        let three = window_signature(&g, &f, par(1000, 3, 256)).unwrap();
        assert_eq!(three.words.iter().map(|w| w.count_ones()).sum::<u32>(), 3);
        // 10 differences at offsets 0..900 are all in window 0 of a 1000 bp window;
        // with 500 bp windows they split into two windows.
        let two = window_signature(&g, &f, par(500, 1, 256)).unwrap();
        assert_eq!(two.words.iter().map(|w| w.count_ones()).sum::<u32>(), 2);
    }

    /// A SNP both genomes carry cancels: signature distance 0 for two genomes with the same
    /// derived set, 1 for one extra private SNP.
    #[test]
    fn shared_snp_cancels() {
        let f = profile(&[b'A'; 50]);
        let mut a = vec![b'A'; 50];
        a[5] = b'G';
        let mut b = a.clone();
        let (ga, gb) = (profile(&a), profile(&b));
        let p = par(1000, 2, 256);
        let (sa, sb) = (
            window_signature(&ga, &f, p).unwrap(),
            window_signature(&gb, &f, p).unwrap(),
        );
        assert_eq!(signature_distance(&sa, &sb), 0);
        b[30] = b'T';
        let sb2 = window_signature(&profile(&b), &f, p).unwrap();
        assert_eq!(signature_distance(&sa, &sb2), 1);
    }

    #[test]
    fn version_mismatch_is_refused() {
        let f = profile(b"ACGT");
        let mut g = profile(b"ACGT");
        g.spec_version = "cast:other".to_string();
        assert_eq!(
            window_signature(&g, &f, par(1000, 1, 256)).unwrap_err(),
            WcError::Version
        );
    }

    proptest! {
        /// Symmetric, zero to self, and never above the number of differing sites
        /// between the two genomes in the shared frame (the unary counter property),
        /// as long as bit positions do not collide to raise it (they can only lower it).
        #[test]
        fn distance_is_symmetric_and_bounded(
            a in proptest::collection::vec(0usize..4, 60),
            b in proptest::collection::vec(0usize..4, 60),
            w in prop::sample::select(vec![200u32, 1000, 5000]),
            cap in 1u32..4,
        ) {
            let al = |v: &Vec<usize>| v.iter().map(|&x| b"ACGT"[x]).collect::<Vec<u8>>();
            let f = profile(&[b'A'; 60]);
            let (ga, gb) = (profile(&al(&a)), profile(&al(&b)));
            let p = par(w, cap, 1024);
            let (sa, sb) = (window_signature(&ga, &f, p).unwrap(), window_signature(&gb, &f, p).unwrap());
            prop_assert_eq!(signature_distance(&sa, &sb), signature_distance(&sb, &sa));
            prop_assert_eq!(signature_distance(&sa, &sa), 0);
            let sym = (0..60).filter(|&i| al(&a)[i] != al(&b)[i]).count() as u32;
            prop_assert!(signature_distance(&sa, &sb) <= sym);
        }
    }
}
