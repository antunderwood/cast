//! Pairwise recombination filter (docs/SPEC.md section 4, record 0008, variant F1).
//!
//! The filter uses the two profiles and nothing else: their shared sites, the
//! alleles, and where each shared site lies in each isolate's own assembly. It
//! looks for windows of shared sites that hold too many differences for clonal
//! descent, and removes the sites of those windows from `d` and `n`.

use crate::distance::{distance, Comparison, VersionError};
use crate::profile::Profile;
use thiserror::Error;

/// Default window size in shared sites (SPEC 4 step 2).
pub const DEFAULT_WINDOW: u64 = 1000;
/// Default family-wise error rate (SPEC 4 step 3).
pub const DEFAULT_ALPHA: f64 = 1e-3;
/// Smallest `alpha` accepted (see [`FilterParams::new`]).
pub const MIN_ALPHA: f64 = 1e-6;

/// Window size `w` and family-wise error rate `alpha`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilterParams {
    window: u64,
    alpha: f64,
}

/// A parameter outside its allowed range.
#[derive(Debug, Error, PartialEq)]
pub enum ParamError {
    #[error("window must be 1 to 4294967295 sites, got {0}")]
    Window(u64),
    #[error("alpha must be 1e-6 or more and less than 1, got {0}")]
    Alpha(f64),
}

impl FilterParams {
    /// `window` of 1 to `u32::MAX` sites; `alpha` from 1e-6 up to, not including, 1.
    /// [`threshold`] compares `1 - cdf` with `alpha / m` in 64-bit floating point,
    /// which cannot resolve tails much below 1e-13. With `alpha >= 1e-6` and `w >= 1`,
    /// `alpha / m` stays above that for any genome under 10 million sites at
    /// `w = 250` (2.5e-11).
    pub fn new(window: u64, alpha: f64) -> Result<Self, ParamError> {
        if window == 0 || window > u32::MAX as u64 {
            return Err(ParamError::Window(window));
        }
        if !(MIN_ALPHA..1.0).contains(&alpha) {
            return Err(ParamError::Alpha(alpha));
        }
        Ok(Self { window, alpha })
    }
    pub fn window(&self) -> u64 {
        self.window
    }
    pub fn alpha(&self) -> f64 {
        self.alpha
    }
}

impl Default for FilterParams {
    fn default() -> Self {
        Self {
            window: DEFAULT_WINDOW,
            alpha: DEFAULT_ALPHA,
        }
    }
}

/// Unfiltered and filtered values for one pair. Each `Comparison` holds `d`
/// with its `n`, so a filtered `d` never comes without the filtered `n`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilteredComparison {
    /// `d` and `n` before the filter (SPEC 3).
    pub unfiltered: Comparison,
    /// `d` and `n` after the masked sites are removed.
    pub filtered: Comparison,
    /// Shared sites removed from `n`.
    pub masked_sites: u64,
    /// Differences removed from `d` (masked sites with different alleles).
    pub masked_differences: u64,
    /// The parameters that gave these values.
    pub params: FilterParams,
}

/// `1 / e`, the closest `f64`.
const E_INV: f64 = 0.367_879_441_171_442_33;

/// Largest part of `lambda` taken out of the Poisson sum at one time.
/// `exp(-500)` is about 7e-218, well inside the `f64` range.
const CHUNK: f64 = 500.0;

/// `exp(-x)` for `0 <= x <= CHUNK`, with `+`, `*` and `/` only, in a fixed order.
/// The platform `exp` can differ in the last bit between C libraries, so `T`
/// does not use it (spec issue 39, rule 7). The unit test bounds the relative
/// error against the platform `exp` at 1e-12.
fn exp_neg(x: f64) -> f64 {
    debug_assert!((0.0..=CHUNK).contains(&x));
    let k = x.floor();
    let f = x - k;
    // e^-k by squaring and multiplying.
    let (mut whole, mut base, mut e) = (1.0f64, E_INV, k as u32);
    while e > 0 {
        if e & 1 == 1 {
            whole *= base;
        }
        base *= base;
        e >>= 1;
    }
    // e^-f for 0 <= f < 1: 25 terms of the series take the error below 1e-16.
    let (mut sum, mut term) = (1.0f64, 1.0f64);
    for i in 1..25 {
        term *= -f / i as f64;
        sum += term;
    }
    whole * sum
}

/// The threshold `T` of SPEC 4 step 3, for `d <= n`. With `d = 0` or `n = 0`
/// it is the floor, 3 (the filter is not run below `d = 3` in any case).
///
/// `lambda = d / n * w`, `m = max(1, floor(n / w))` (Ant, 2026-12-07), and `T` is
/// the smallest integer with `P(X >= T | lambda) < alpha / m`, with a floor of 3.
/// The method follows `_threshold` in `analysis/flank_rescue/rescue.py`: the
/// Poisson terms are added from 0 upwards, and `1 - cdf` is compared with
/// `alpha / m` after each one. Two changes keep it exact and finite for every
/// input: `exp(-lambda)` comes in parts of at most 500 when `lambda` is large,
/// and the sum stops at `T = w + 1`, because a window of at most `w` sites can
/// never hold more than `w` differences, so every larger `T` masks the same
/// (nothing).
pub fn threshold(d: u64, n: u64, params: &FilterParams) -> u64 {
    assert!(d <= n, "threshold needs d <= n, got d = {d}, n = {n}");
    if d == 0 {
        return 3;
    }
    let w = params.window;
    let lambda = d as f64 / n as f64 * w as f64;
    let m = (n / w).max(1) as f64;
    let limit = params.alpha / m;
    // The terms carry a factor exp(remaining) until `remaining` reaches 0.
    let first = lambda.min(CHUNK);
    let mut remaining = lambda - first;
    let mut term = exp_neg(first);
    let mut cdf = 0.0f64;
    let mut thr: u64 = 0;
    loop {
        cdf += term;
        if remaining == 0.0 && 1.0 - cdf < limit {
            break;
        }
        if thr >= w {
            // T > w: no window can reach it.
            break;
        }
        thr += 1;
        term *= lambda / thr as f64;
        // Take out more of exp(-lambda) when the terms grow large, and all of the
        // rest once the terms stop growing (thr >= lambda), before any test.
        while remaining > 0.0 && (term > 1e250 || thr as f64 >= lambda) {
            let c = remaining.min(CHUNK);
            let s = exp_neg(c);
            term *= s;
            cdf *= s;
            remaining -= c;
        }
    }
    (thr + 1).max(3)
}

/// One shared site: where it lies in A and in B, and whether the alleles differ.
struct Shared {
    a: u64,
    b: u64,
    differs: bool,
}

/// Contig index in the high 32 bits, offset in the low 32: sorts by contig, then offset.
fn key(contig: u32, offset: u32) -> u64 {
    ((contig as u64) << 32) | offset as u64
}

/// SPEC 4 step 4 in one isolate's contig order. `keys[i]` is the position of
/// shared site `i` in that isolate. Sets `marked[i]` for every site of a window
/// that holds at least `thr` differences. Windows of up to `w` sites start or end
/// at each difference and stop at the contig end.
fn mark(keys: &[u64], differs: &[bool], thr: u64, w: u64, marked: &mut [bool]) {
    let n = keys.len();
    let mut order: Vec<usize> = (0..n).collect();
    // Positions are distinct within one isolate, so the order is total.
    order.sort_unstable_by_key(|&i| keys[i]);
    let contig = |s: usize| keys[order[s]] >> 32;
    // cs[s] = differences among the first s sites in this order.
    let mut cs = vec![0u64; n + 1];
    for s in 0..n {
        cs[s + 1] = cs[s] + differs[order[s]] as u64;
    }
    // cover[s] counts hit windows that start at or before s, minus those ended.
    let mut cover = vec![0i64; n + 1];
    // w <= u32::MAX (FilterParams::new), so it fits usize on 64-bit and 32-bit.
    let w = w as usize;
    let mut start = 0;
    while start < n {
        let mut end = start + 1;
        while end < n && contig(end) == contig(start) {
            end += 1;
        }
        for st in start..end {
            if !differs[order[st]] {
                continue;
            }
            let fe = st.saturating_add(w).min(end); // forward window [st, fe)
            if cs[fe] - cs[st] >= thr {
                cover[st] += 1;
                cover[fe] -= 1;
            }
            let bs = (st + 1).saturating_sub(w).max(start); // backward window [bs, st]
            if cs[st + 1] - cs[bs] >= thr {
                cover[bs] += 1;
                cover[st + 1] -= 1;
            }
        }
        start = end;
    }
    let mut run = 0i64;
    for s in 0..n {
        run += cover[s];
        if run > 0 {
            marked[order[s]] = true;
        }
    }
}

/// Unfiltered and filtered `d` and `n` for two profiles (SPEC 4, variant F1).
/// Depends on these two profiles and `params` only. Refuses the same pairs as
/// [`distance`].
pub fn filtered_distance(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
) -> Result<FilteredComparison, VersionError> {
    let unfiltered = distance(a, b)?;
    let unchanged = FilteredComparison {
        unfiltered,
        filtered: unfiltered,
        masked_sites: 0,
        masked_differences: 0,
        params: *params,
    };
    // SPEC 4 step 1.
    if unfiltered.d < 3 {
        return Ok(unchanged);
    }
    let (sa, sb) = (a.sites(), b.sites());
    let (pa, pb) = (a.positions(), b.positions());
    let mut shared = Vec::with_capacity(unfiltered.n as usize);
    let (mut i, mut j) = (0, 0);
    while i < sa.len() && j < sb.len() {
        match sa[i].id.cmp(&sb[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                shared.push(Shared {
                    a: key(pa[i].contig, pa[i].offset),
                    b: key(pb[j].contig, pb[j].offset),
                    differs: sa[i].allele != sb[j].allele,
                });
                i += 1;
                j += 1;
            }
        }
    }
    let differs: Vec<bool> = shared.iter().map(|s| s.differs).collect();
    // The same merge as `distance`; the two must agree.
    debug_assert_eq!(shared.len() as u64, unfiltered.n);
    debug_assert_eq!(differs.iter().filter(|&&x| x).count() as u64, unfiltered.d);
    let thr = threshold(unfiltered.d, unfiltered.n, params);
    if thr > unfiltered.d {
        // No window can hold more differences than the pair has.
        return Ok(unchanged);
    }
    let mut marked = vec![false; shared.len()];
    let keys_a: Vec<u64> = shared.iter().map(|s| s.a).collect();
    mark(&keys_a, &differs, thr, params.window, &mut marked);
    let keys_b: Vec<u64> = shared.iter().map(|s| s.b).collect();
    mark(&keys_b, &differs, thr, params.window, &mut marked);
    let masked_sites = marked.iter().filter(|&&m| m).count() as u64;
    let masked_differences = marked
        .iter()
        .zip(&differs)
        .filter(|(&m, &x)| m && x)
        .count() as u64;
    Ok(FilteredComparison {
        filtered: Comparison {
            d: unfiltered.d - masked_differences,
            n: unfiltered.n - masked_sites,
        },
        masked_sites,
        masked_differences,
        ..unchanged
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::{InputType, Site, SitePosition};

    fn profile(alleles: &[u8], where_: &[(u32, u32)]) -> Profile {
        Profile {
            spec_version: crate::SPEC_VERSION.to_string(),
            k: 31,
            input_type: InputType::Assembly,
            sites: alleles
                .iter()
                .enumerate()
                .map(|(i, &allele)| Site {
                    id: i as u64,
                    allele,
                })
                .collect(),
            positions: where_
                .iter()
                .map(|&(contig, offset)| SitePosition { contig, offset })
                .collect(),
        }
    }

    /// Two contigs of 5 sites, given out of order. Differences at offsets 3 and 4
    /// of contig 0 and offset 0 of contig 1.
    fn two_contigs() -> (Vec<u64>, Vec<bool>) {
        let mut keys = Vec::new();
        let mut differs = Vec::new();
        for c in [1u32, 0] {
            for o in (0..5u32).rev() {
                keys.push(key(c, o));
                differs.push((c == 0 && o >= 3) || (c == 1 && o == 0));
            }
        }
        (keys, differs)
    }

    #[test]
    fn windows_stop_at_the_contig_end() {
        let (keys, differs) = two_contigs();
        // T = 3: a window across the contig break would hold 3 differences.
        let mut marked = vec![false; keys.len()];
        mark(&keys, &differs, 3, 10, &mut marked);
        assert!(marked.iter().all(|&m| !m));
        // T = 2: contig 0 is masked whole (the backward window from offset 4 is
        // cut at offset 0); contig 1 holds 1 difference and is kept.
        let mut marked = vec![false; keys.len()];
        mark(&keys, &differs, 2, 10, &mut marked);
        let got: Vec<(u64, bool)> = keys.iter().copied().zip(marked).collect();
        for (k, m) in got {
            assert_eq!(
                m,
                k >> 32 == 0,
                "contig {} offset {}",
                k >> 32,
                k & 0xffff_ffff
            );
        }
    }

    /// 30,000 shared sites, 12 differences. In A they lie 2,500 sites apart, so
    /// no window of 1,000 holds more than 1. In B they are the first 12 sites of
    /// the contig. Only the scan in B's order finds them (SPEC 4 step 5), and the
    /// result is the same in both argument orders (record 0002).
    #[test]
    fn the_scan_in_b_order_finds_what_a_order_misses() {
        let n = 30_000u32;
        let differs = |i: u32| i % 2_500 == 0;
        let alleles_a = vec![b'A'; n as usize];
        let alleles_b: Vec<u8> = (0..n)
            .map(|i| if differs(i) { b'C' } else { b'A' })
            .collect();
        let where_a: Vec<(u32, u32)> = (0..n).map(|i| (0, i)).collect();
        let mut next = 12;
        let where_b: Vec<(u32, u32)> = (0..n)
            .map(|i| {
                if differs(i) {
                    (0, i / 2_500)
                } else {
                    next += 1;
                    (0, next - 1)
                }
            })
            .collect();
        let (a, b) = (profile(&alleles_a, &where_a), profile(&alleles_b, &where_b));
        let p = FilterParams::default();
        let t = threshold(12, 30_000, &p);
        assert!(t <= 12, "T = {t}: the test needs T <= 12");
        // Forward windows from B offsets 0 to 12 - T hit; the last reaches 12 - T + 999.
        let want = FilteredComparison {
            unfiltered: Comparison { d: 12, n: 30_000 },
            filtered: Comparison {
                d: 0,
                n: 30_000 - (12 - t + 1_000),
            },
            masked_sites: 12 - t + 1_000,
            masked_differences: 12,
            params: p,
        };
        assert_eq!(filtered_distance(&a, &b, &p).unwrap(), want);
        assert_eq!(filtered_distance(&b, &a, &p).unwrap(), want);
        // With A's positions for both, nothing is masked.
        let b_in_a_order = profile(&alleles_b, &where_a);
        let r = filtered_distance(&a, &b_in_a_order, &p).unwrap();
        assert_eq!((r.masked_sites, r.filtered.d), (0, 12));
    }

    /// SPEC 4 known behaviour: in a pair at outbreak distance, T is 3, so 3 clonal
    /// SNPs within w shared sites are masked as if they were an import. 1.2 million
    /// shared sites, 10 SNPs: 7 spread 100,000 sites apart and 3 within 400 sites.
    #[test]
    fn three_clustered_clonal_snps_are_masked() {
        let n = 1_200_000u32;
        let snp = |i: u32| {
            (i % 100_000 == 50_000 && i < 750_000) || [900_000, 900_200, 900_400].contains(&i)
        };
        let a_alleles = vec![b'A'; n as usize];
        let b_alleles: Vec<u8> = (0..n).map(|i| if snp(i) { b'C' } else { b'A' }).collect();
        let at: Vec<(u32, u32)> = (0..n).map(|i| (0, i)).collect();
        let (a, b) = (profile(&a_alleles, &at), profile(&b_alleles, &at));
        let p = FilterParams::default();
        assert_eq!(threshold(10, 1_200_000, &p), 3);
        let r = filtered_distance(&a, &b, &p).unwrap();
        assert_eq!(
            r.unfiltered,
            Comparison {
                d: 10,
                n: 1_200_000
            }
        );
        // Backward windows from 900,400 and forward windows from 900,000 hit:
        // sites 899,401 to 900,999 are masked, with the 3 clustered SNPs in them.
        assert_eq!((r.masked_sites, r.masked_differences), (1_599, 3));
        assert_eq!(r.filtered.d, 7);
    }

    #[test]
    fn exp_neg_is_close_to_exp() {
        for i in 0..=5000 {
            let x = i as f64 * 0.1;
            let (ours, libm) = (exp_neg(x), (-x).exp());
            assert!(((ours - libm) / libm).abs() < 1e-12, "x = {x}");
        }
    }

    #[test]
    fn parameters_out_of_range_are_refused() {
        assert_eq!(FilterParams::new(0, 1e-3), Err(ParamError::Window(0)));
        for alpha in [0.0, 1.0, -1e-3, 9.9e-7, f64::NAN] {
            assert!(FilterParams::new(1000, alpha).is_err(), "{alpha}");
        }
    }

    #[test]
    fn threshold_stops_for_large_lambda() {
        // lambda = w: every shared site differs.
        let p = FilterParams::default();
        assert!(threshold(5000, 5000, &p) <= 1001);
        assert!(FilterParams::new(1000, MIN_ALPHA).is_ok());
    }
}
