//! Pairwise distance between two profiles (docs/SPEC.md section 3).

use crate::profile::Profile;
use thiserror::Error;

/// `d` and `n` for one pair. There is no way to get `d` without `n`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Comparison {
    /// Shared sites with different alleles.
    pub d: u64,
    /// Shared sites: identifiers present in both profiles.
    pub n: u64,
}

impl Comparison {
    /// `d / n * 1,000,000`, or `None` when no site is shared.
    pub fn d_per_mb_shared(&self) -> Option<f64> {
        (self.n > 0).then(|| self.d as f64 / self.n as f64 * 1_000_000.0)
    }
}

/// The two profiles must not be compared (SPEC 1).
#[derive(Debug, Error, PartialEq, Eq)]
pub enum VersionError {
    #[error("cannot compare profiles of different spec versions: {a} and {b}")]
    SpecVersion { a: String, b: String },
    #[error("cannot compare profiles made with different k: {a} and {b}")]
    K { a: u8, b: u8 },
}

/// `d` and `n` for two profiles. Depends on these two profiles only.
pub fn distance(a: &Profile, b: &Profile) -> Result<Comparison, VersionError> {
    if a.spec_version() != b.spec_version() {
        return Err(VersionError::SpecVersion {
            a: a.spec_version().to_string(),
            b: b.spec_version().to_string(),
        });
    }
    if a.k() != b.k() {
        return Err(VersionError::K { a: a.k(), b: b.k() });
    }
    let (sa, sb) = (a.sites(), b.sites());
    let (mut i, mut j, mut d, mut n) = (0, 0, 0u64, 0u64);
    while i < sa.len() && j < sb.len() {
        match sa[i].id.cmp(&sb[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                d += (sa[i].allele != sb[j].allele) as u64;
                i += 1;
                j += 1;
            }
        }
    }
    Ok(Comparison { d, n })
}
