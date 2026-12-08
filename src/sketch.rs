//! Site-keyed sketch (docs/SPEC.md section 5; issue 48).
//!
//! A sketch is a fixed, seedless 1 in `s` sample of a profile's sites, chosen by a
//! hash of the site identifier only. The allele is not hashed, so two genomes that
//! share a site both keep it, and their sketches compare alleles at the same
//! sites. A sketch shortlists candidate relatives; it is not a distance. One
//! mismatch stands for about `s` substitutions, so pairs closer than about 1,000
//! SNPs mostly give 0 mismatches.
//!
//! Sketch file layout (record 0012), all integers little-endian:
//!
//! ```text
//!   8 bytes   "CASTSKCH"
//!   1 byte    length L of the spec version string
//!   L bytes   spec version, ASCII
//!   1 byte    k
//!   1 byte    input type: 0 = assembly, 1 = reads (copied from the profile)
//!   8 bytes   scale s (u64)
//!  32 bytes   SHA-256 profile hash of the source profile (record 0010)
//!   8 bytes   entry count S (u64)
//!   S x 8     (site_id << 2) | allele code (A=0, C=1, G=2, T=3), u64, ascending
//! ```

use crate::profile::{InputType, Profile, Site};
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

/// The scale `s` that the spec version pins (SPEC 1, SPEC 5).
pub const SKETCH_SCALE: u64 = 1000;

const MAGIC: &[u8; 8] = b"CASTSKCH";

/// SplitMix64 finaliser of a site identifier: fixed, public and seedless, so every
/// lab gets the same value. No constant is added first (as `mix64` in poc/cast.py).
pub fn site_hash(id: u64) -> u64 {
    let mut x = id;
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Does a site with hash `h` go into a sketch of scale `scale`?
///
/// SPEC 5 keeps a site if `h < 2^64 / scale`. For whole numbers that is exactly
/// `h <= (2^64 - 1) / scale` (integer division), which needs no 128-bit or
/// floating-point arithmetic. `scale` must be 1 or more.
pub fn keeps(h: u64, scale: u64) -> bool {
    h <= u64::MAX / scale
}

/// A site-keyed sketch of one profile.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Sketch {
    spec_version: String,
    k: u8,
    input_type: InputType,
    scale: u64,
    profile_hash: [u8; 32],
    entries: Vec<Site>,
}

impl Sketch {
    /// The sketch of a profile at the pinned scale: exactly the profile's sites
    /// whose identifier hash passes `keeps`, with their alleles, in the same order.
    pub fn from_profile(p: &Profile) -> Sketch {
        let entries = p
            .sites()
            .iter()
            .filter(|s| keeps(site_hash(s.id), SKETCH_SCALE))
            .copied()
            .collect();
        Sketch {
            spec_version: p.spec_version().to_string(),
            k: p.k(),
            input_type: p.input_type(),
            scale: SKETCH_SCALE,
            profile_hash: Sha256::digest(crate::io::hashed_bytes(p)).into(),
            entries,
        }
    }
    pub fn spec_version(&self) -> &str {
        &self.spec_version
    }
    pub fn k(&self) -> u8 {
        self.k
    }
    pub fn input_type(&self) -> InputType {
        self.input_type
    }
    pub fn scale(&self) -> u64 {
        self.scale
    }
    /// Profile hash of the source profile, lowercase hex (as `Profile::hash`).
    pub fn profile_hash(&self) -> String {
        self.profile_hash
            .iter()
            .map(|x| format!("{x:02x}"))
            .collect()
    }
    /// Kept sites in strictly ascending identifier order.
    pub fn entries(&self) -> &[Site] {
        &self.entries
    }
}

/// Values for one pair of sketches. `mismatches` is never given without `shared`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SketchComparison {
    pub a_entries: u64,
    pub b_entries: u64,
    /// Site identifiers in both sketches.
    pub shared: u64,
    /// Shared sites with different alleles.
    pub mismatches: u64,
    pub scale: u64,
}

impl SketchComparison {
    /// `shared / (a_entries + b_entries - shared)`; `None` when both are empty.
    pub fn site_jaccard(&self) -> Option<f64> {
        let union = self.a_entries + self.b_entries - self.shared;
        (union > 0).then(|| self.shared as f64 / union as f64)
    }
    /// `mismatches / shared`; `None` when no site is shared.
    pub fn mismatch_rate(&self) -> Option<f64> {
        (self.shared > 0).then(|| self.mismatches as f64 / self.shared as f64)
    }
    /// `mismatches * scale`: a coarse estimate of `d`, not an outbreak distance.
    /// `None` when no site is shared: there is no evidence, and a 0 would read as
    /// "identical" (Ant, 2026-12-08).
    pub fn est_substitutions(&self) -> Option<u64> {
        (self.shared > 0).then(|| self.mismatches.saturating_mul(self.scale))
    }
}

/// The two sketches must not be compared (SPEC 1).
#[derive(Debug, Error, PartialEq, Eq)]
pub enum SketchMismatch {
    #[error("cannot compare sketches of different spec versions: {a} and {b}")]
    SpecVersion { a: String, b: String },
    #[error("cannot compare sketches made with different k: {a} and {b}")]
    K { a: u8, b: u8 },
    #[error("cannot compare sketches of different scales: {a} and {b}")]
    Scale { a: u64, b: u64 },
}

/// Compare two sketches. Depends on these two sketches only.
pub fn compare_sketches(a: &Sketch, b: &Sketch) -> Result<SketchComparison, SketchMismatch> {
    if a.spec_version != b.spec_version {
        return Err(SketchMismatch::SpecVersion {
            a: a.spec_version.clone(),
            b: b.spec_version.clone(),
        });
    }
    if a.k != b.k {
        return Err(SketchMismatch::K { a: a.k, b: b.k });
    }
    if a.scale != b.scale {
        return Err(SketchMismatch::Scale {
            a: a.scale,
            b: b.scale,
        });
    }
    let (ea, eb) = (&a.entries, &b.entries);
    let (mut i, mut j, mut shared, mut mismatches) = (0, 0, 0u64, 0u64);
    while i < ea.len() && j < eb.len() {
        match ea[i].id.cmp(&eb[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared += 1;
                mismatches += (ea[i].allele != eb[j].allele) as u64;
                i += 1;
                j += 1;
            }
        }
    }
    Ok(SketchComparison {
        a_entries: ea.len() as u64,
        b_entries: eb.len() as u64,
        shared,
        mismatches,
        scale: a.scale,
    })
}

#[derive(Debug, Error)]
pub enum SketchIoError {
    #[error("{path}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}: not a CAST sketch file: {reason}")]
    BadSketch { path: PathBuf, reason: String },
    #[error(
        "{path}: spec version {found:?} is not supported by this build (supported: {supported}). \
         Sketches of different spec versions cannot be compared or converted: make the \
         profiles and sketches again with one CAST build"
    )]
    UnsupportedSpecVersion {
        path: PathBuf,
        found: String,
        supported: String,
    },
}

fn allele_code(allele: u8) -> u64 {
    match allele {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        other => unreachable!("allele {other} is not A, C, G or T"),
    }
}

/// The bytes of a sketch file (record 0012).
pub fn sketch_bytes(s: &Sketch) -> Vec<u8> {
    let v = s.spec_version.as_bytes();
    let mut b = Vec::with_capacity(8 + 1 + v.len() + 2 + 8 + 32 + 8 + 8 * s.entries.len());
    b.extend_from_slice(MAGIC);
    b.push(v.len() as u8);
    b.extend_from_slice(v);
    b.push(s.k);
    b.push(s.input_type as u8);
    b.extend_from_slice(&s.scale.to_le_bytes());
    b.extend_from_slice(&s.profile_hash);
    b.extend_from_slice(&(s.entries.len() as u64).to_le_bytes());
    for e in &s.entries {
        b.extend_from_slice(&((e.id << 2) | allele_code(e.allele)).to_le_bytes());
    }
    b
}

/// Write a sketch file under a temporary name beside `path`, then rename it, so an
/// interrupted run never leaves a half-written sketch at `path`.
pub fn write_sketch(path: &Path, s: &Sketch) -> Result<(), SketchIoError> {
    let bytes = sketch_bytes(s);
    let mut tmp_name = path.file_name().unwrap_or_default().to_os_string();
    tmp_name.push(format!(".tmp{}", std::process::id()));
    let tmp = path.with_file_name(tmp_name);
    let write = || -> std::io::Result<()> {
        let mut f = BufWriter::new(File::create(&tmp)?);
        f.write_all(&bytes)?;
        f.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        std::fs::rename(&tmp, path)
    };
    write().map_err(|source| {
        let _ = std::fs::remove_file(&tmp);
        SketchIoError::Io {
            path: path.to_path_buf(),
            source,
        }
    })
}

/// Spec versions whose sketches this build can read and compare (SPEC 1).
const SUPPORTED_SPEC_VERSIONS: &[&str] = &[crate::SPEC_VERSION];

/// Read a sketch file and check it (record 0012).
pub fn read_sketch(path: &Path) -> Result<Sketch, SketchIoError> {
    let bytes = std::fs::read(path).map_err(|source| SketchIoError::Io {
        path: path.to_path_buf(),
        source,
    })?;
    let bad = |reason: &str| SketchIoError::BadSketch {
        path: path.to_path_buf(),
        reason: reason.to_string(),
    };
    let short = || bad("file is too short");
    let mut at = 0usize;
    let mut take = |n: usize| -> Option<&[u8]> {
        let s = bytes.get(at..at.checked_add(n)?)?;
        at += n;
        Some(s)
    };
    if take(8).ok_or_else(short)? != MAGIC {
        return Err(bad("first 8 bytes are not CASTSKCH"));
    }
    let vlen = take(1).ok_or_else(short)?[0] as usize;
    let version = take(vlen).ok_or_else(short)?;
    if !version.is_ascii() {
        return Err(bad("spec version is not ASCII"));
    }
    let spec_version = String::from_utf8(version.to_vec()).expect("ASCII is UTF-8");
    if !SUPPORTED_SPEC_VERSIONS.contains(&spec_version.as_str()) {
        return Err(SketchIoError::UnsupportedSpecVersion {
            path: path.to_path_buf(),
            found: spec_version,
            supported: SUPPORTED_SPEC_VERSIONS.join(", "),
        });
    }
    let k = take(1).ok_or_else(short)?[0];
    if k % 2 == 0 || !(3..=31).contains(&k) {
        return Err(bad(&format!("k = {k}; k must be odd and from 3 to 31")));
    }
    let id_limit = 1u64 << (2 * (k as u32 - 1));
    let input_type = match take(1).ok_or_else(short)?[0] {
        0 => InputType::Assembly,
        1 => InputType::Reads,
        _ => return Err(bad("unknown input type")),
    };
    let u64_at = |s: &[u8]| u64::from_le_bytes(s.try_into().expect("8 bytes"));
    let scale = u64_at(take(8).ok_or_else(short)?);
    if scale != SKETCH_SCALE {
        return Err(bad(&format!(
            "scale {scale}; spec version {spec_version} pins the scale at {SKETCH_SCALE}"
        )));
    }
    let profile_hash: [u8; 32] = take(32).ok_or_else(short)?.try_into().expect("32 bytes");
    let n = u64_at(take(8).ok_or_else(short)?);
    let rest = bytes.len() - at;
    if usize::try_from(n).ok().and_then(|n| n.checked_mul(8)) != Some(rest) {
        return Err(bad(&format!(
            "entry count {n} does not fit the file size ({} bytes)",
            bytes.len()
        )));
    }
    let mut entries: Vec<Site> = Vec::with_capacity(n as usize);
    for chunk in bytes[at..].chunks_exact(8) {
        let x = u64_at(chunk);
        let site = Site {
            id: x >> 2,
            allele: b"ACGT"[(x & 3) as usize],
        };
        if site.id >= id_limit {
            return Err(bad(&format!(
                "site identifier {} is too large for k = {k}",
                site.id
            )));
        }
        if !keeps(site_hash(site.id), scale) {
            return Err(bad(&format!(
                "site identifier {} is not in a sketch of scale {scale}",
                site.id
            )));
        }
        if entries.last().is_some_and(|prev| prev.id >= site.id) {
            return Err(bad("entries are not in strictly ascending order"));
        }
        entries.push(site);
    }
    Ok(Sketch {
        spec_version,
        k,
        input_type,
        scale,
        profile_hash,
        entries,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Values computed with plain Python integers in
    /// tests/test-files/m3/make_sketch_profiles.py, and the same from `mix64` in
    /// poc/cast.py (tests/test-files/m3/README.md).
    #[test]
    fn hash_vectors() {
        assert_eq!(site_hash(0), 0);
        assert_eq!(site_hash(1), 6238072747940578789);
        assert_eq!(site_hash((1 << 60) - 1), 14183406112222320647);
        assert_eq!(site_hash(81985529216486895), 12880392674509918508);
        assert_eq!(site_hash(1187), 5125182048674490);
        // Identifiers whose hash is the keep edge and one above it, found by
        // inverting the finaliser in make_sketch_profiles.py. They are wider than
        // 60 bits, so they are not k = 31 sites; they test the hash and the rule.
        assert_eq!(site_hash(2515978590580126753), 18446744073709551);
        assert!(keeps(site_hash(2515978590580126753), SKETCH_SCALE));
        assert_eq!(site_hash(15664269394383120989), 18446744073709552);
        assert!(!keeps(site_hash(15664269394383120989), SKETCH_SCALE));
    }

    #[test]
    fn keep_rule_at_its_edge() {
        assert_eq!(u64::MAX / SKETCH_SCALE, 18446744073709551);
        assert!(keeps(18446744073709551, SKETCH_SCALE));
        assert!(!keeps(18446744073709552, SKETCH_SCALE));
        assert!(keeps(0, SKETCH_SCALE));
        assert!(!keeps(u64::MAX, SKETCH_SCALE));
    }

    /// `h < 2^64 / s` (SPEC 5 text) equals `h <= (2^64 - 1) / s` for every s,
    /// checked in 128-bit arithmetic at the edge for several scales.
    #[test]
    fn keep_rule_equals_the_spec_text() {
        for s in [1u64, 2, 3, 7, 1000, 1024, 999_983, u64::MAX] {
            let edge = u64::MAX / s;
            for h in [edge.saturating_sub(1), edge, edge.saturating_add(1)] {
                let spec = (h as u128) * (s as u128) < (1u128 << 64);
                assert_eq!(keeps(h, s), spec, "s = {s}, h = {h}");
            }
        }
    }
}
