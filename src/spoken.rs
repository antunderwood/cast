//! Spoken form of a label (SPEC 7.5, issue 65).
//!
//! A label such as `SAL1-L12045:33012.91233.140022.201113.320998` is long to read
//! over the phone. The spoken form names one level only: the species code, the
//! spec major version, the level and the species-wide number of the cluster at
//! that level, followed by a Damm check digit: `SAL1 t5 140022-4`. Because each
//! level numbers its clusters across the whole species (SPEC 7.5), the number at
//! one level names one cluster without the levels above it.
//!
//! The check digit is computed over the place of the level (t50 = 0, t25 = 1,
//! t10 = 2, t5 = 3, t2 = 4, t0 = 5) followed by the digits of the number. One
//! isolate often has the same number at several levels, so a misheard level
//! would otherwise name another real cluster. With the place in front, a
//! misheard level is one wrong digit, and the Damm digit catches every single
//! wrong digit and every swap of two neighbouring digits (Damm 2004). It does
//! not catch every other error: a dropped digit, two wrong digits and some
//! other swaps can pass. The species code and major version are checked
//! against the known codes and the running spec, not by the digit.
//!
//! The check digit is for display only. The founder table and the records keep
//! the plain numbers.

use std::fmt;

use thiserror::Error;

use crate::name::{check_species, spec_major, LADDER, T50};
use crate::SPEC_VERSION;

/// The quasigroup of order 10 of Damm (2004), as given in the Wikipedia article
/// "Damm algorithm": row = interim digit, column = next digit.
const DAMM: [[u8; 10]; 10] = [
    [0, 3, 1, 7, 5, 9, 8, 6, 4, 2],
    [7, 0, 9, 2, 1, 5, 4, 8, 6, 3],
    [4, 2, 0, 6, 8, 7, 1, 3, 5, 9],
    [1, 7, 5, 0, 9, 8, 3, 4, 2, 6],
    [6, 1, 2, 3, 0, 4, 5, 9, 7, 8],
    [3, 6, 7, 4, 2, 0, 9, 5, 8, 1],
    [5, 8, 6, 9, 7, 2, 0, 1, 3, 4],
    [8, 9, 4, 5, 3, 6, 2, 0, 1, 7],
    [9, 4, 3, 8, 6, 1, 7, 2, 0, 5],
    [2, 5, 8, 1, 4, 3, 6, 7, 9, 0],
];

/// The Damm check digit of a string of decimal digits; `None` if it is empty or
/// holds anything else. A string followed by its check digit gives 0.
pub fn damm(digits: &str) -> Option<u8> {
    if digits.is_empty() {
        return None;
    }
    let mut interim = 0u8;
    for b in digits.bytes() {
        if !b.is_ascii_digit() {
            return None;
        }
        interim = DAMM[interim as usize][(b - b'0') as usize];
    }
    Some(interim)
}

/// One level of a label, in spoken form. Made only by [`spoken_forms`],
/// [`parse_spoken`] or [`Spoken::new`], so every value is valid.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Spoken {
    species: String,
    major: String,
    /// Index into [`label_levels`].
    place: usize,
    number: u64,
}

impl Spoken {
    /// A spoken form for one level. Refuses an unknown species code, a level
    /// that labels do not number, and a number of 0.
    pub fn new(species: &str, major: &str, t: u64, number: u64) -> Result<Self, SpokenError> {
        check_species(species).map_err(|e| SpokenError::Species(e.to_string()))?;
        let place = place_of(t).ok_or_else(|| SpokenError::Level(format!("t{t}")))?;
        if number == 0 {
            return Err(SpokenError::Number("0".to_string()));
        }
        if !is_major(major) {
            return Err(SpokenError::Form(format!("{species}{major}")));
        }
        Ok(Spoken {
            species: species.to_string(),
            major: major.to_string(),
            place,
            number,
        })
    }

    /// Species code, for example `SAL`.
    pub fn species(&self) -> &str {
        &self.species
    }

    /// Spec major version, for example `1`.
    pub fn major(&self) -> &str {
        &self.major
    }

    /// The level in SNPs: one of 50, 25, 10, 5, 2, 0.
    pub fn t(&self) -> u64 {
        label_levels()[self.place]
    }

    /// The species-wide number of the cluster at that level (1 or more).
    pub fn number(&self) -> u64 {
        self.number
    }

    /// The Damm digit over the place of the level and the number.
    pub fn check_digit(&self) -> u8 {
        check_digit(self.place, &self.number.to_string())
    }
}

/// The Damm digit over `place` (one digit, 0 to 5) then `digits`.
fn check_digit(place: usize, digits: &str) -> u8 {
    damm(&format!("{place}{digits}")).expect("place and number are digits")
}

impl fmt::Display for Spoken {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}{} t{} {}-{}",
            self.species,
            self.major,
            self.t(),
            self.number,
            self.check_digit()
        )
    }
}

/// Why a spoken form or a label was refused.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum SpokenError {
    #[error(
        "{0:?}: not a spoken label; the form is <species><major> t<level> <number>-<check \
         digit>, for example \"SAL1 t5 140022-4\""
    )]
    Form(String),
    #[error("{0:?}: level must be one of t50, t25, t10, t5, t2, t0 (the levels a label numbers)")]
    Level(String),
    #[error("{0:?}: the number must be 1 or more, with no leading zero")]
    Number(String),
    #[error(
        "{form:?}: wrong check digit {found}; the level, a digit of the number or the check \
         digit was misheard, or two digits were swapped. Read the full label back before use"
    )]
    CheckDigit { form: String, found: u8 },
    #[error(
        "{form:?}: spec major version {found}, but this cast reads version {expected}; \
         labels of different spec versions name different clusters"
    )]
    Version {
        form: String,
        found: String,
        expected: String,
    },
    #[error("{0}")]
    Species(String),
    #[error("{0:?}: not a label of the form <species><major>-L<t50>:<t25>.<t10>.<t5>.<t2>.<t0>")]
    Label(String),
}

/// The levels that a label numbers, coarse to fine: t50, then t25 to t0.
fn label_levels() -> &'static [u64] {
    &LADDER[T50..]
}

/// The place of level `t` among [`label_levels`].
fn place_of(t: u64) -> Option<usize> {
    label_levels().iter().position(|&l| l == t)
}

/// A spec major version: digits, no leading zero.
fn is_major(major: &str) -> bool {
    parse_number(major).is_some()
}

/// A number as written in a label or a spoken form: digits, 1 or more, no
/// leading zero. A leading zero would leave the Damm digit unchanged, so a
/// spoken `0140022-0` must not read as `140022`.
fn parse_number(text: &str) -> Option<u64> {
    if text.is_empty() || text.starts_with('0') || !text.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    text.parse().ok()
}

/// Split `SAL1` into species code and major version.
fn split_prefix(prefix: &str) -> Option<(&str, &str)> {
    let at = prefix.find(|c: char| c.is_ascii_digit())?;
    let (species, major) = prefix.split_at(at);
    let ok =
        !species.is_empty() && species.bytes().all(|b| b.is_ascii_uppercase()) && is_major(major);
    ok.then_some((species, major))
}

/// The spoken form of each numbered level of a label, coarse to fine.
///
/// A provisional part (`P-<LABCODE>-<counter>-<hash>`) ends the numbered levels:
/// the levels from there on have no species-wide number, so no spoken form.
/// `SAL1-P-LABX-7-3f7b` gives none.
pub fn spoken_forms(label: &str) -> Result<Vec<Spoken>, SpokenError> {
    let bad = || SpokenError::Label(label.to_string());
    let (prefix, rest) = label.split_once('-').ok_or_else(bad)?;
    let (species, major) = split_prefix(prefix).ok_or_else(bad)?;
    check_species(species).map_err(|e| SpokenError::Species(e.to_string()))?;
    let mut numbers = Vec::new();
    if let Some(rest) = rest.strip_prefix('L') {
        let (l50, finer) = match rest.split_once(':') {
            Some((a, b)) => (a, Some(b)),
            None => (rest, None),
        };
        numbers.push(parse_number(l50).ok_or_else(bad)?);
        if let Some(finer) = finer {
            for part in finer.split('.') {
                if part.starts_with("P-") {
                    break;
                }
                numbers.push(parse_number(part).ok_or_else(bad)?);
            }
        }
    } else if !rest.starts_with("P-") {
        return Err(bad());
    }
    if numbers.len() > label_levels().len() {
        return Err(bad());
    }
    Ok(numbers
        .into_iter()
        .enumerate()
        .map(|(place, number)| Spoken {
            species: species.to_string(),
            major: major.to_string(),
            place,
            number,
        })
        .collect())
}

/// Read a spoken form such as `SAL1 t5 140022-4`. Refuses a wrong check digit,
/// an unknown species code, a level that labels do not number, and a spec major
/// version other than the one this build of cast reads.
pub fn parse_spoken(text: &str) -> Result<Spoken, SpokenError> {
    let form = || SpokenError::Form(text.to_string());
    let words: Vec<&str> = text.split_whitespace().collect();
    let [prefix, level, number] = words[..] else {
        return Err(form());
    };
    let (species, major) = split_prefix(prefix).ok_or_else(form)?;
    check_species(species).map_err(|e| SpokenError::Species(e.to_string()))?;
    let expected_major = spec_major(SPEC_VERSION);
    if major != expected_major {
        return Err(SpokenError::Version {
            form: text.to_string(),
            found: major.to_string(),
            expected: expected_major.to_string(),
        });
    }
    let place = level
        .strip_prefix('t')
        .and_then(|t| t.parse::<u64>().ok())
        .filter(|t| level == format!("t{t}"))
        .and_then(place_of)
        .ok_or_else(|| SpokenError::Level(level.to_string()))?;
    let (digits, check) = number.split_once('-').ok_or_else(form)?;
    let n = parse_number(digits).ok_or_else(|| SpokenError::Number(digits.to_string()))?;
    let found = match check.as_bytes() {
        [b] if b.is_ascii_digit() => b - b'0',
        _ => return Err(form()),
    };
    if found != check_digit(place, digits) {
        return Err(SpokenError::CheckDigit {
            form: text.to_string(),
            found,
        });
    }
    Ok(Spoken {
        species: species.to_string(),
        major: major.to_string(),
        place,
        number: n,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Published values: Wikipedia "Damm algorithm" worked example (572 gives 4)
    /// and the Rosetta Code task (5724 and 112946 valid; 5727 and 112949 not).
    #[test]
    fn damm_published_values() {
        assert_eq!(damm("572"), Some(4));
        assert_eq!(damm("5724"), Some(0));
        assert_eq!(damm("112946"), Some(0));
        assert_ne!(damm("5727"), Some(0));
        assert_ne!(damm("112949"), Some(0));
        assert_eq!(damm(""), None);
        assert_eq!(damm("12a"), None);
    }

    /// The example of SPEC 7.5: Damm over 3 (the place of t5) then 140022,
    /// worked out by hand with the published table: 4.
    #[test]
    fn spec_example() {
        let s = parse_spoken("SAL1 t5 140022-4").unwrap();
        assert_eq!((s.t(), s.number()), (5, 140022));
        assert_eq!(s.to_string(), "SAL1 t5 140022-4");
        assert_eq!(damm("3140022"), Some(4));
    }

    /// One isolate often has one number at several levels (isolate K of the M4
    /// test set is 3 at t25, t10 and t5). A misheard level must be refused.
    #[test]
    fn misheard_level_is_refused() {
        let good = Spoken::new("SAL", "1", 5, 3).unwrap().to_string();
        for t in [50, 25, 10, 2, 0] {
            let wrong = good.replace(" t5 ", &format!(" t{t} "));
            assert!(
                matches!(parse_spoken(&wrong), Err(SpokenError::CheckDigit { .. })),
                "{wrong} accepted"
            );
        }
    }

    #[test]
    fn forms_of_a_label() {
        let got: Vec<String> = spoken_forms("SAL1-L12045:33012.91233.140022.201113.320998")
            .unwrap()
            .iter()
            .map(|s| s.to_string())
            .collect();
        let t: Vec<String> = got
            .iter()
            .map(|g| g.split(' ').nth(1).unwrap().into())
            .collect();
        assert_eq!(t, ["t50", "t25", "t10", "t5", "t2", "t0"]);
        assert_eq!(got[3], "SAL1 t5 140022-4");
        for g in &got {
            assert_eq!(parse_spoken(g).unwrap().to_string(), *g);
        }
    }

    #[test]
    fn provisional_part_ends_the_numbered_levels() {
        let n = |l: &str| spoken_forms(l).unwrap().len();
        assert_eq!(n("TST1-P-LABX-2-6e4c"), 0);
        assert_eq!(n("TST1-L1:P-LABX-3-f934"), 1);
        assert_eq!(n("TST1-L1:3.3.P-LABX-1-78e7"), 3);
        assert_eq!(n("TST1-L1:3.3.3.3.P-LABX-4-7f79"), 5);
        assert_eq!(n("TST1-L1:3.3.3.4.4"), 6);
        // A label cut at a coarser level (SPEC 7.5).
        assert_eq!(n("SAL1-L12045:33012"), 2);
        assert_eq!(n("SAL1-L12045"), 1);
    }

    #[test]
    fn refusals() {
        let err = |s: &str| parse_spoken(s).unwrap_err();
        assert!(matches!(
            err("SAL1 t5 140022-0"),
            SpokenError::CheckDigit { found: 0, .. }
        ));
        assert!(matches!(
            err("SAL2 t5 140022-4"),
            SpokenError::Version { .. }
        ));
        assert!(matches!(err("SAL01 t5 140022-4"), SpokenError::Form(_)));
        assert!(matches!(err("SAL1 t100 140022-4"), SpokenError::Level(_)));
        assert!(matches!(err("SAL1 t05 140022-4"), SpokenError::Level(_)));
        assert!(matches!(err("SAL1 t5 0140022-4"), SpokenError::Number(_)));
        // 21 digits: more than a u64 holds.
        assert!(matches!(
            err("SAL1 t5 123456789012345678901-0"),
            SpokenError::Number(_)
        ));
        assert!(matches!(err("XYZ1 t5 140022-4"), SpokenError::Species(_)));
        assert!(matches!(err("SAL1 t5 140022"), SpokenError::Form(_)));
        assert!(matches!(err("SAL1-L12045:33012"), SpokenError::Form(_)));
        assert!(matches!(err("SAL1 t5 140022-10"), SpokenError::Form(_)));
        assert!(spoken_forms("SAL1-X1").is_err());
        assert!(spoken_forms("XYZ1-L1").is_err());
        assert!(spoken_forms("SAL1-L1:2.3.4.5.6.7").is_err());
        assert!(Spoken::new("SAL", "1", 7, 1).is_err());
        assert!(Spoken::new("SAL", "1", 5, 0).is_err());
    }
}
