//! Issue 65: the Damm check digit of a spoken label catches every single wrong
//! digit, every swap of two neighbouring digits and every misheard level, so
//! such an error never names another real cluster without warning. Other
//! errors (a dropped digit, two wrong digits) are not always caught.
//!
//! Run: cargo test --test prop_spoken

use cast::spoken::{parse_spoken, Spoken, SpokenError};
use proptest::prelude::*;

const LEVELS: [u64; 6] = [50, 25, 10, 5, 2, 0];

fn form(t: u64, number: &str, check: u8) -> String {
    format!("SAL1 t{t} {number}-{check}")
}

/// A change refused by the check digit, or, where the change puts a 0 first, as
/// a number with a leading zero (Damm ignores leading zeros, so cast refuses
/// them before the digit).
fn refused(text: &str, number: &str) -> Result<(), TestCaseError> {
    match parse_spoken(text) {
        Err(SpokenError::CheckDigit { .. }) => Ok(()),
        Err(SpokenError::Number(_)) if number.starts_with('0') => Ok(()),
        other => Err(TestCaseError::fail(format!("{text}: {other:?}"))),
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(2000))]

    /// Every change of one digit of the number, and every change of the check
    /// digit, is refused.
    #[test]
    fn every_single_digit_change_is_refused(
        number in 1u64..10_000_000,
        level in 0usize..6,
    ) {
        let t = LEVELS[level];
        let good = Spoken::new("SAL", "1", t, number).unwrap();
        let text = good.to_string();
        prop_assert_eq!(parse_spoken(&text).unwrap(), good.clone());
        let digits = number.to_string();
        let check = good.check_digit();
        for i in 0..digits.len() {
            for d in b'0'..=b'9' {
                let mut v = digits.clone().into_bytes();
                if v[i] == d { continue; }
                v[i] = d;
                let changed = String::from_utf8(v).unwrap();
                refused(&form(t, &changed, check), &changed)?;
            }
        }
        for c in 0..10u8 {
            if c != check {
                refused(&form(t, &digits, c), &digits)?;
            }
        }
    }

    /// Every swap of two neighbouring digits that differ, inside the number or
    /// between its last digit and the check digit, is refused.
    #[test]
    fn every_neighbour_swap_is_refused(
        number in 1u64..10_000_000,
        level in 0usize..6,
    ) {
        let t = LEVELS[level];
        let good = Spoken::new("SAL", "1", t, number).unwrap();
        let full = format!("{}{}", number, good.check_digit()).into_bytes();
        for i in 0..full.len() - 1 {
            if full[i] == full[i + 1] { continue; }
            let mut v = full.clone();
            v.swap(i, i + 1);
            let (n, c) = v.split_at(v.len() - 1);
            let n = std::str::from_utf8(n).unwrap();
            refused(&form(t, n, c[0] - b'0'), n)?;
        }
    }

    /// The right number and check digit at any other level is refused.
    #[test]
    fn every_misheard_level_is_refused(
        number in 1u64..10_000_000,
        level in 0usize..6,
    ) {
        let good = Spoken::new("SAL", "1", LEVELS[level], number).unwrap();
        let digits = number.to_string();
        for (other, &t) in LEVELS.iter().enumerate() {
            if other != level {
                refused(&form(t, &digits, good.check_digit()), &digits)?;
            }
        }
    }
}
