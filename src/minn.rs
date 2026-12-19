//! The minimum shared-site guard (record 0018 draft, ticket B).
//!
//! `d` is only comparable when `n` is large enough: a distance on a small shared
//! set is biased low, because the sites a poor assembly loses are the sites that
//! would have differed (Ion Torrent and ONT genomes had 5 to 10 times fewer shared
//! sites). The guard flags a result when `n` is below a fraction of the species
//! median `n`, or when the genome's read mask had low read support.
//!
//! The guard flags, it never deletes: `d` and `n` are always reported, and a flagged
//! genome keeps its label. The constants are data, in `data/min_n.tsv`, fixed by the
//! spec version, with the panel and the command that made each value. A species with
//! no value has no guard, and asking for it is refused (as for the mixture limit of
//! record 0017).

use std::sync::OnceLock;
use thiserror::Error;

/// The fraction of the species median `n` below which a result is flagged, as
/// `NUMERATOR / DENOMINATOR`. A parameter of the spec version. It was set from the
/// `n` deficit of Ion Torrent and ONT genomes (5 to 10 times fewer shared sites) and
/// has not been tuned on outcome data.
pub const FRACTION_NUMERATOR: u64 = 1;
pub const FRACTION_DENOMINATOR: u64 = 2;

/// The versioned data, as shipped.
const DATA: &str = include_str!("../data/min_n.tsv");

/// The first line of `data/min_n.tsv`.
pub const MAGIC: &str = "#cast_min_n\t1";

/// One row of the data file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Entry {
    /// The spec version the value is fixed for.
    pub spec_version: String,
    pub species_code: String,
    /// `None`: not yet set (no panel run), so no guard for the species.
    pub median_n: Option<u64>,
    pub panel_genomes: u64,
    pub panel_date: String,
    pub panel: String,
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum MinNError {
    #[error(
        "species {0:?} has no minimum-n value in this spec version, so the guard cannot be \
         applied; the species with a value are listed in data/min_n.tsv"
    )]
    NoValue(String),
    #[error("data/min_n.tsv: {0}")]
    Data(String),
}

/// Parse the text of a `min_n.tsv`.
pub fn parse(text: &str) -> Result<Vec<Entry>, MinNError> {
    let bad = |line: usize, why: &str| MinNError::Data(format!("line {line}: {why}"));
    let mut lines = text.lines().enumerate();
    match lines.next() {
        Some((_, l)) if l == MAGIC => {}
        _ => return Err(bad(1, "expected the magic line #cast_min_n<TAB>1")),
    }
    let mut out: Vec<Entry> = Vec::new();
    let mut header_seen = false;
    for (i, l) in lines {
        let n = i + 1;
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let c: Vec<&str> = l.split('\t').collect();
        if !header_seen {
            if c.first() != Some(&"spec_version") {
                return Err(bad(n, "expected the column line"));
            }
            header_seen = true;
            continue;
        }
        if c.len() != 8 {
            return Err(bad(n, "expected 8 columns"));
        }
        let median_n = match c[2] {
            "unset" => None,
            v => Some(
                v.parse::<u64>()
                    .map_err(|_| bad(n, "median_n is not a number"))?,
            ),
        };
        if median_n == Some(0) {
            return Err(bad(n, "median_n of 0"));
        }
        let panel_genomes = c[3]
            .parse::<u64>()
            .map_err(|_| bad(n, "panel_genomes is not a number"))?;
        if out
            .iter()
            .any(|e| e.spec_version == c[0] && e.species_code == c[1])
        {
            return Err(bad(n, "species repeated for one spec version"));
        }
        out.push(Entry {
            spec_version: c[0].into(),
            species_code: c[1].into(),
            median_n,
            panel_genomes,
            panel_date: c[4].into(),
            panel: c[5].into(),
        });
    }
    if !header_seen {
        return Err(bad(2, "no column line"));
    }
    Ok(out)
}

fn table() -> &'static [Entry] {
    static T: OnceLock<Vec<Entry>> = OnceLock::new();
    T.get_or_init(|| parse(DATA).expect("data/min_n.tsv is checked by a unit test"))
}

/// The species median `n` for the current spec version, or `None` when the species
/// has no value: no guard.
pub fn median_n(species: &str) -> Option<u64> {
    #[cfg(feature = "test-limits")]
    if species == "TST" {
        return Some(TEST_MEDIAN_N);
    }
    median_n_in(table(), crate::SPEC_VERSION, species)
}

fn median_n_in(table: &[Entry], spec_version: &str, species: &str) -> Option<u64> {
    table
        .iter()
        .find(|e| e.spec_version == spec_version && e.species_code == species)
        .and_then(|e| e.median_n)
}

/// The test-only median `n` of the test species `TST` (feature `test-limits`, which
/// only the tests switch on), about that of the hand-built genomes of
/// `tests/test-files/m4`.
#[cfg(feature = "test-limits")]
pub const TEST_MEDIAN_N: u64 = 50_000;

/// `n` is below the fraction of `median`: `n * 2 < median`, in whole numbers, so a
/// pair at exactly half the median is not flagged and one at 0.49 is.
pub fn is_low_n(n: u64, median: u64) -> bool {
    n.saturating_mul(FRACTION_DENOMINATOR) < median.saturating_mul(FRACTION_NUMERATOR)
}

/// Why a result is flagged.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Guard {
    /// `n` is below half the species median `n`.
    pub low_n: bool,
    /// The genome's read mask had low read support (record 0017), the poor mask tier.
    pub poor_mask: bool,
}

impl Guard {
    /// The result is not to be used for a 0 to 2 SNP call, and the genome is not to
    /// found a cluster or end a bridge.
    pub fn flagged(&self) -> bool {
        self.low_n || self.poor_mask
    }
}

/// The guard for a result with `n` shared sites in `species`. `poor_mask` is true
/// when the mask report had low read support ([`crate::mask::low_read_support`]).
/// Refused for a species with no value.
pub fn guard(species: &str, n: u64, poor_mask: bool) -> Result<Guard, MinNError> {
    let median = median_n(species).ok_or_else(|| MinNError::NoValue(species.into()))?;
    Ok(Guard {
        low_n: is_low_n(n, median),
        poor_mask,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shipped_data_parses_and_names_the_current_version() {
        let t = parse(DATA).unwrap();
        assert!(!t.is_empty());
        assert!(
            t.iter().any(|e| e.spec_version == crate::SPEC_VERSION),
            "no row for the current spec version {}",
            crate::SPEC_VERSION
        );
        for e in &t {
            // A value always comes with the panel that made it.
            assert!(e.median_n.is_none() || (e.panel_genomes >= 20 && !e.panel.is_empty()));
        }
    }

    #[test]
    fn the_boundary_is_exactly_half() {
        let m = 1_000_000;
        assert!(is_low_n(499_999, m));
        assert!(!is_low_n(500_000, m));
        assert!(is_low_n(490_000, m), "0.49 of the median is flagged");
        assert!(!is_low_n(m, m));
        assert!(!is_low_n(0, 0), "a zero median flags nothing");
        // Odd medians: half of 7 is 3.5, so 3 is flagged and 4 is not.
        assert!(is_low_n(3, 7));
        assert!(!is_low_n(4, 7));
        // No overflow at the top of the range.
        assert!(!is_low_n(u64::MAX, u64::MAX));
    }

    #[test]
    fn the_guard_does_not_depend_on_the_order_of_a_pair() {
        // n is symmetric in the pair, so is the guard.
        let median = 1000;
        for (a, b) in [(499u64, 900u64), (500, 400), (0, 1000), (1000, 1000)] {
            let n = a.min(b); // the shared set cannot exceed either profile
            assert_eq!(is_low_n(n, median), is_low_n(b.min(a), median));
        }
    }

    #[test]
    fn a_species_with_no_value_is_refused() {
        assert_eq!(
            guard("ZZZ", 10, false).unwrap_err(),
            MinNError::NoValue("ZZZ".into())
        );
        assert_eq!(median_n("ZZZ"), None);
    }

    #[test]
    fn poor_mask_flags_whatever_n_is() {
        let t = parse(DATA).unwrap();
        let code = t
            .iter()
            .find(|e| e.spec_version == crate::SPEC_VERSION && e.median_n.is_some())
            .map(|e| e.species_code.clone())
            .expect("at least one species has a value");
        let m = median_n(&code).unwrap();
        let g = guard(&code, m, true).unwrap();
        assert!(!g.low_n && g.poor_mask && g.flagged());
        let g = guard(&code, m / 2 - 1, false).unwrap();
        assert!(g.low_n && !g.poor_mask && g.flagged());
        assert!(!guard(&code, m, false).unwrap().flagged());
    }

    #[test]
    fn malformed_data_is_refused() {
        assert!(parse("").is_err());
        assert!(parse("#cast_min_n\t2\n").is_err());
        let head = "#cast_min_n\t1\nspec_version\tspecies_code\tmedian_n\tpanel_genomes\tpanel_date\tpanel\tcommand\tnote\n";
        assert!(parse(&format!("{head}v\tSAL\tabc\t24\td\tp\tc\tn\n")).is_err());
        assert!(parse(&format!("{head}v\tSAL\t100\t24\td\tp\n")).is_err());
        assert!(parse(&format!(
            "{head}v\tSAL\t100\t24\td\tp\tc\tn\nv\tSAL\t100\t24\td\tp\tc\tn\n"
        ))
        .is_err());
        assert!(parse(&format!("{head}v\tSAL\t0\t24\td\tp\tc\tn\n")).is_err());
    }

    #[test]
    fn lookup_is_per_spec_version() {
        let t = parse(&format!(
            "#cast_min_n\t1\nspec_version\tspecies_code\tmedian_n\tpanel_genomes\tpanel_date\tpanel\tcommand\tnote\n\
             v1\tSAL\t100\t24\td\tp\tc\tn\nv2\tSAL\t200\t24\td\tp\tc\tn\nv1\tKPN\tunset\t0\td\tp\tc\tn\n"
        ))
        .unwrap();
        assert_eq!(median_n_in(&t, "v1", "SAL"), Some(100));
        assert_eq!(median_n_in(&t, "v2", "SAL"), Some(200));
        assert_eq!(median_n_in(&t, "v1", "KPN"), None);
        assert_eq!(median_n_in(&t, "v3", "SAL"), None);
    }
}
