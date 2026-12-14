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
    check_comparable(a, b)?;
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

/// Refuse a pair of profiles of different spec versions or different k (SPEC 1).
pub(crate) fn check_comparable(a: &Profile, b: &Profile) -> Result<(), VersionError> {
    if a.spec_version() != b.spec_version() {
        return Err(VersionError::SpecVersion {
            a: a.spec_version().to_string(),
            b: b.spec_version().to_string(),
        });
    }
    if a.k() != b.k() {
        return Err(VersionError::K { a: a.k(), b: b.k() });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::InputType;

    fn empty(version: &str, k: u8) -> Profile {
        Profile {
            spec_version: version.to_string(),
            k,
            input_type: InputType::Assembly,
            sites: Vec::new(),
            positions: Vec::new(),
            by_position: Default::default(),
        }
    }

    /// `read_profile` refuses unknown versions (issue 27), so a profile of another
    /// version can only be made inside the crate. The comparison still refuses it.
    #[test]
    fn different_versions_are_refused() {
        let (a, b) = (empty("cast:1", 31), empty("cast:2", 31));
        assert_eq!(
            distance(&a, &b).unwrap_err(),
            VersionError::SpecVersion {
                a: "cast:1".to_string(),
                b: "cast:2".to_string()
            }
        );
        assert_eq!(distance(&a, &a), Ok(Comparison { d: 0, n: 0 }));
    }
}
