//! Pairwise recombination filter (docs/SPEC.md section 4, record 0008, variant F1).
//!
//! The filter uses the two profiles and nothing else: their shared sites, the
//! alleles, and where each shared site lies in each isolate's own assembly. It
//! looks for windows of shared sites that hold too many differences for clonal
//! descent, and removes the sites of those windows from `d` and `n`.

use crate::distance::{check_comparable, Comparison, VersionError};
use crate::profile::{Profile, SitePosition};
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

/// Contig index in the high 32 bits, offset in the low 32: sorts by contig, then offset.
fn key(contig: u32, offset: u32) -> u64 {
    ((contig as u64) << 32) | offset as u64
}

/// The sites of one profile in the order of their positions (contig, then
/// offset), kept with the profile once made (see [`Profile::position_order`]).
#[derive(Debug, Clone)]
pub(crate) struct PositionOrder {
    /// Site indices (into `sites()`) by position.
    by_pos: Vec<u32>,
    /// Place of each site (by site index) in `by_pos`: the inverse of `by_pos`.
    rank: Vec<u32>,
    /// Indices into `by_pos` where a contig starts, ascending; starts with 0
    /// when there is any site.
    breaks: Vec<u32>,
}

/// The [`PositionOrder`] of a profile with these `positions`. `None` when there
/// are more than `u32::MAX` sites, or when two sites share a position (never in
/// a profile made by `cast profile`, but a profile file is not checked for
/// it). Then the filter sorts each pair's shared sites, the method before this
/// cache, so the output never depends on it.
///
/// Positions are spread over a dense table of (contig, offset) slots when that
/// table is small, so the order costs one pass; else the positions are sorted.
pub(crate) fn position_order(positions: &[SitePosition]) -> Option<PositionOrder> {
    let n = positions.len();
    if n >= u32::MAX as usize {
        return None;
    }
    let contigs = positions
        .iter()
        .map(|p| p.contig as usize + 1)
        .max()
        .unwrap_or(0);
    let mut span = vec![0u64; contigs.min(n + 1)];
    let dense = contigs <= n + 1 && {
        for p in positions {
            let c = &mut span[p.contig as usize];
            *c = (*c).max(p.offset as u64 + 1);
        }
        span.iter().sum::<u64>() <= 4 * n as u64 + (1 << 20)
    };
    let by_pos: Vec<u32> = if dense {
        let mut base = Vec::with_capacity(span.len());
        let mut total = 0u64;
        for s in &span {
            base.push(total);
            total += s;
        }
        let mut slot = vec![u32::MAX; total as usize];
        for (i, p) in positions.iter().enumerate() {
            let g = (base[p.contig as usize] + p.offset as u64) as usize;
            if slot[g] != u32::MAX {
                return None;
            }
            slot[g] = i as u32;
        }
        slot.into_iter().filter(|&i| i != u32::MAX).collect()
    } else {
        let mut order: Vec<(u64, u32)> = positions
            .iter()
            .enumerate()
            .map(|(i, p)| (key(p.contig, p.offset), i as u32))
            .collect();
        order.sort_unstable();
        if order.windows(2).any(|w| w[0].0 == w[1].0) {
            return None;
        }
        order.into_iter().map(|(_, i)| i).collect()
    };
    let mut breaks = Vec::new();
    let mut rank = vec![0u32; n];
    for (p, &i) in by_pos.iter().enumerate() {
        rank[i as usize] = p as u32;
        if p == 0 || positions[i as usize].contig != positions[by_pos[p - 1] as usize].contig {
            breaks.push(p as u32);
        }
    }
    Some(PositionOrder {
        by_pos,
        rank,
        breaks,
    })
}

/// SPEC 4 step 4 in one isolate's contig order, from its [`PositionOrder`].
/// `unshared` lists the isolate's sites (site indices) that the other isolate
/// lacks, and `differs` its shared sites with different alleles. The shared
/// rank of a shared site is its place among the shared sites in position
/// order: its place `p` in `by_pos` minus the unshared sites before `p`.
/// Returns the isolate's site indices of every shared site in a window of up
/// to `w` shared sites that starts or ends at a difference, stops at the
/// contig end, and holds at least `thr` differences. The same windows as
/// [`mark_ordered`], computed from the unshared sites and the differences
/// alone, so the cost does not grow with the shared sites.
fn hit_sites(
    order: &PositionOrder,
    unshared: &[u32],
    differs: &[u32],
    n: usize,
    thr: u64,
    w: u64,
) -> Vec<u32> {
    let place = |i: &u32| order.rank[*i as usize] as usize;
    let mut gaps: Vec<usize> = unshared.iter().map(place).collect();
    gaps.sort_unstable();
    // Shared rank of the shared site at place p, or the shared sites before p.
    let shared_before = |p: usize| p - gaps.partition_point(|&g| g < p);
    let mut diff_rank: Vec<usize> = differs.iter().map(|i| shared_before(place(i))).collect();
    diff_rank.sort_unstable();
    let mut seg_start: Vec<usize> = order
        .breaks
        .iter()
        .map(|&b| shared_before(b as usize))
        .collect();
    seg_start.push(n);
    // Differences with rank in [x, y).
    let count = |x: usize, y: usize| {
        (diff_rank.partition_point(|&r| r < y) - diff_rank.partition_point(|&r| r < x)) as u64
    };
    let w = w as usize;
    let mut hits: Vec<(usize, usize)> = Vec::new();
    let mut seg = 0;
    for &st in &diff_rank {
        while seg_start[seg + 1] <= st {
            seg += 1;
        }
        let (start, end) = (seg_start[seg], seg_start[seg + 1]);
        let fe = st.saturating_add(w).min(end); // forward window [st, fe)
        if count(st, fe) >= thr {
            hits.push((st, fe));
        }
        let bs = (st + 1).saturating_sub(w).max(start); // backward window [bs, st]
        if count(bs, st + 1) >= thr {
            hits.push((bs, st + 1));
        }
    }
    hits.sort_unstable();
    // Join overlapping windows: disjoint rank ranges, ascending.
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    for (x, y) in hits {
        match ranges.last_mut() {
            Some(last) if x <= last.1 => last.1 = last.1.max(y),
            _ => ranges.push((x, y)),
        }
    }
    // The sites of each range, in position order, skipping the unshared sites.
    let mut out = Vec::new();
    for (x, y) in ranges {
        // The place of shared rank x: the least p with p = x + (gaps at or
        // before p). The sequence below rises to it and stops there.
        let mut p = x;
        loop {
            let q = x + gaps.partition_point(|&g| g <= p);
            if q == p {
                break;
            }
            p = q;
        }
        let mut g = gaps.partition_point(|&q| q < p);
        let mut r = x;
        while r < y {
            if g < gaps.len() && gaps[g] == p {
                g += 1;
            } else {
                out.push(order.by_pos[p]);
                r += 1;
            }
            p += 1;
        }
    }
    out
}

/// SPEC 4 step 4 in one isolate's contig order. `keys[i]` is the position of
/// shared site `i` in that isolate. Sets `marked[i]` for every site of a window
/// that holds at least `thr` differences. Windows of up to `w` sites start or end
/// at each difference and stop at the contig end.
#[cfg(test)]
fn mark(keys: &[u64], differs: &[bool], thr: u64, w: u64, marked: &mut [bool]) {
    let order = sorted_order(keys);
    mark_ordered(&order, |s| keys[s] >> 32, differs, thr, w, marked);
}

/// Shared sites in the order of their positions `keys` in one isolate.
fn sorted_order(keys: &[u64]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..keys.len()).collect();
    // Positions are distinct within one isolate, so the order is total.
    order.sort_unstable_by_key(|&i| keys[i]);
    order
}

/// SPEC 4 step 4 over shared sites given in one isolate's contig order:
/// `order` lists the shared sites by position, and `contig(s)` is the contig of
/// shared site `s`. Sets `marked[s]` for every site of a window that holds at
/// least `thr` differences. Windows of up to `w` sites start or end at each
/// difference and stop at the contig end.
pub(crate) fn mark_ordered(
    order: &[usize],
    contig: impl Fn(usize) -> u64,
    differs: &[bool],
    thr: u64,
    w: u64,
    marked: &mut [bool],
) {
    let n = order.len();
    let contig = |s: usize| contig(order[s]);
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

/// [`mark_ordered`] over a list of items that need not be shared sites: R2 puts the
/// substituted bases of brackets in it too (record 0009). `order` lists the items in
/// one genome's position order.
pub(crate) fn mark_items(
    order: &[usize],
    contig: impl Fn(usize) -> u64,
    differs: &[bool],
    thr: u64,
    w: u64,
    marked: &mut [bool],
) {
    mark_ordered(order, contig, differs, thr, w, marked);
}

/// Unfiltered and filtered `d` and `n` for two profiles (SPEC 4, variant F1).
/// Depends on these two profiles and `params` only. Refuses the same pairs as
/// [`crate::distance::distance`].
///
/// The windows run in each isolate's position order. That order comes from the
/// [`PositionOrder`] each profile keeps (made once per profile), so a pair costs
/// one merge and one pass over each profile instead of two sorts of its shared
/// sites.
/// [`filtered_distance_by_sorting`] is the earlier method, kept for tests: the
/// two give identical results.
pub fn filtered_distance(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
) -> Result<FilteredComparison, VersionError> {
    filtered_distance_with(a, b, params, true)
}

/// [`filtered_distance`] with the shared sites sorted by position for every
/// pair (the method before [`PositionOrder`]). Identical output; slower.
#[doc(hidden)]
pub fn filtered_distance_by_sorting(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
) -> Result<FilteredComparison, VersionError> {
    filtered_distance_with(a, b, params, false)
}

fn filtered_distance_with(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
    use_order: bool,
) -> Result<FilteredComparison, VersionError> {
    check_comparable(a, b)?;
    let orders = if use_order {
        a.position_order().zip(b.position_order())
    } else {
        None
    };
    match orders {
        Some((oa, ob)) => Ok(filter_by_order(a, b, oa, ob, params, false).0),
        None => Ok(filter_by_sorting(a, b, params, false).0),
    }
}

/// [`filtered_distance`] and the identifiers of the kept differences, in
/// ascending order: the sites that count in the filtered `d` (SPEC 4). Their
/// number is `filtered.d`. This is the set the triangle check works on
/// (`cast name triangle`, docs/decisions/0024): it depends on the two
/// profiles and `params` only.
pub fn filtered_distance_with_ids(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
) -> Result<(FilteredComparison, Vec<u64>), VersionError> {
    check_comparable(a, b)?;
    let (fc, ids) = match a.position_order().zip(b.position_order()) {
        Some((oa, ob)) => filter_by_order(a, b, oa, ob, params, true),
        None => filter_by_sorting(a, b, params, true),
    };
    debug_assert_eq!(ids.len() as u64, fc.filtered.d);
    Ok((fc, ids))
}

/// The filter from each profile's [`PositionOrder`]: one merge that flags the
/// shared sites and the differences in each profile, then one pass over each
/// profile in position order. Only the sites of hit windows are listed, and
/// they are matched between the two isolates by site identifier.
fn filter_by_order(
    a: &Profile,
    b: &Profile,
    oa: &PositionOrder,
    ob: &PositionOrder,
    params: &FilterParams,
    want_ids: bool,
) -> (FilteredComparison, Vec<u64>) {
    let (sa, sb) = (a.sites(), b.sites());
    // Site indices, in each profile, of the sites the other lacks and of the
    // shared sites that differ. Both lists are short in a close pair.
    let (mut un_a, mut un_b, mut diff_a, mut diff_b) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let (mut i, mut j, mut n) = (0, 0, 0u64);
    while i < sa.len() && j < sb.len() {
        match sa[i].id.cmp(&sb[j].id) {
            std::cmp::Ordering::Less => {
                un_a.push(i as u32);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                un_b.push(j as u32);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                n += 1;
                if sa[i].allele != sb[j].allele {
                    diff_a.push(i as u32);
                    diff_b.push(j as u32);
                }
                i += 1;
                j += 1;
            }
        }
    }
    un_a.extend(i as u32..sa.len() as u32);
    un_b.extend(j as u32..sb.len() as u32);
    let d = diff_a.len() as u64;
    let unfiltered = Comparison { d, n };
    let unchanged = FilteredComparison {
        unfiltered,
        filtered: unfiltered,
        masked_sites: 0,
        masked_differences: 0,
        params: *params,
    };
    // Identifiers of all differences (ascending: `diff_a` is in site order).
    let all_ids = |want: bool| -> Vec<u64> {
        if want {
            diff_a.iter().map(|&i| sa[i as usize].id).collect()
        } else {
            Vec::new()
        }
    };
    // SPEC 4 step 1.
    if d < 3 {
        return (unchanged, all_ids(want_ids));
    }
    let thr = threshold(d, n, params);
    if thr > d {
        // No window can hold more differences than the pair has.
        return (unchanged, all_ids(want_ids));
    }
    // Every masked site, once from each isolate's order, as (identifier,
    // differs). `diff_a` and `diff_b` are in site order, so a binary search
    // tells a difference.
    let mut masked: Vec<(u64, bool)> =
        hit_sites(oa, &un_a, &diff_a, n as usize, thr, params.window)
            .into_iter()
            .map(|i| (sa[i as usize].id, diff_a.binary_search(&i).is_ok()))
            .collect();
    masked.extend(
        hit_sites(ob, &un_b, &diff_b, n as usize, thr, params.window)
            .into_iter()
            .map(|j| (sb[j as usize].id, diff_b.binary_search(&j).is_ok())),
    );
    masked.sort_unstable();
    masked.dedup();
    let masked_sites = masked.len() as u64;
    let masked_differences = masked.iter().filter(|m| m.1).count() as u64;
    let kept = if want_ids {
        // `masked` is sorted by (identifier, differs): the identifiers of the
        // masked differences, ascending.
        let gone: Vec<u64> = masked.iter().filter(|m| m.1).map(|m| m.0).collect();
        all_ids(true)
            .into_iter()
            .filter(|id| gone.binary_search(id).is_err())
            .collect()
    } else {
        Vec::new()
    };
    (
        FilteredComparison {
            filtered: Comparison {
                d: d - masked_differences,
                n: n - masked_sites,
            },
            masked_sites,
            masked_differences,
            ..unchanged
        },
        kept,
    )
}

/// The filter with the shared sites sorted by position for every pair (the
/// method before [`PositionOrder`]).
fn filter_by_sorting(
    a: &Profile,
    b: &Profile,
    params: &FilterParams,
    want_ids: bool,
) -> (FilteredComparison, Vec<u64>) {
    let (sa, sb) = (a.sites(), b.sites());
    let (pa, pb) = (a.positions(), b.positions());
    let cap = sa.len().min(sb.len());
    let mut keys_a: Vec<u64> = Vec::with_capacity(cap);
    let mut keys_b: Vec<u64> = Vec::with_capacity(cap);
    let mut differs: Vec<bool> = Vec::with_capacity(cap);
    let mut shared_ids: Vec<u64> = Vec::new();
    let (mut i, mut j, mut d) = (0, 0, 0u64);
    while i < sa.len() && j < sb.len() {
        match sa[i].id.cmp(&sb[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                let x = sa[i].allele != sb[j].allele;
                d += x as u64;
                differs.push(x);
                if want_ids {
                    shared_ids.push(sa[i].id);
                }
                keys_a.push(key(pa[i].contig, pa[i].offset));
                keys_b.push(key(pb[j].contig, pb[j].offset));
                i += 1;
                j += 1;
            }
        }
    }
    let unfiltered = Comparison {
        d,
        n: differs.len() as u64,
    };
    let unchanged = FilteredComparison {
        unfiltered,
        filtered: unfiltered,
        masked_sites: 0,
        masked_differences: 0,
        params: *params,
    };
    let diff_ids = |marked: Option<&[bool]>| -> Vec<u64> {
        if !want_ids {
            return Vec::new();
        }
        shared_ids
            .iter()
            .zip(&differs)
            .enumerate()
            .filter(|(s, (_, &x))| x && !marked.is_some_and(|m| m[*s]))
            .map(|(_, (&id, _))| id)
            .collect()
    };
    // SPEC 4 step 1.
    if unfiltered.d < 3 {
        return (unchanged, diff_ids(None));
    }
    let thr = threshold(unfiltered.d, unfiltered.n, params);
    if thr > unfiltered.d {
        // No window can hold more differences than the pair has.
        return (unchanged, diff_ids(None));
    }
    let mut marked = vec![false; differs.len()];
    let order = sorted_order(&keys_a);
    mark_ordered(
        &order,
        |s| keys_a[s] >> 32,
        &differs,
        thr,
        params.window,
        &mut marked,
    );
    drop(order);
    let order = sorted_order(&keys_b);
    mark_ordered(
        &order,
        |s| keys_b[s] >> 32,
        &differs,
        thr,
        params.window,
        &mut marked,
    );
    let masked_sites = marked.iter().filter(|&&m| m).count() as u64;
    let masked_differences = marked
        .iter()
        .zip(&differs)
        .filter(|(&m, &x)| m && x)
        .count() as u64;
    let kept = diff_ids(Some(&marked));
    (
        FilteredComparison {
            filtered: Comparison {
                d: unfiltered.d - masked_differences,
                n: unfiltered.n - masked_sites,
            },
            masked_sites,
            masked_differences,
            ..unchanged
        },
        kept,
    )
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
            by_position: Default::default(),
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

    /// splitmix64, for the differential test below.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn below(&mut self, m: u64) -> u64 {
            self.next() % m
        }
    }

    /// A random profile: `n` site identifiers drawn from 0..`ids`, each with a
    /// random allele, placed at distinct random positions on `contigs` contigs.
    /// With `sparse`, offsets are spread up to 4e9 apart, so the order is made
    /// by sorting, not by the dense table. With `clash`, two sites share a
    /// position, so no order can be made and the filter must sort.
    fn random_profile(
        rng: &mut Rng,
        n: usize,
        ids: u64,
        contigs: u32,
        sparse: bool,
        clash: bool,
    ) -> Profile {
        let mut set = std::collections::BTreeSet::new();
        while set.len() < n {
            set.insert(rng.below(ids));
        }
        let sites: Vec<Site> = set
            .into_iter()
            .map(|id| Site {
                id,
                allele: b"ACGT"[rng.below(4) as usize],
            })
            .collect();
        let mut used = std::collections::HashSet::new();
        let mut positions = Vec::with_capacity(n);
        for _ in 0..n {
            loop {
                let contig = rng.below(contigs as u64) as u32;
                let offset = if sparse {
                    rng.below(4_000_000_000) as u32
                } else {
                    rng.below(3 * n as u64 + 1) as u32
                };
                if used.insert((contig, offset)) {
                    positions.push(SitePosition { contig, offset });
                    break;
                }
            }
        }
        if clash && n >= 2 {
            positions[n - 1] = positions[0];
        }
        Profile {
            spec_version: crate::SPEC_VERSION.to_string(),
            k: 31,
            input_type: InputType::Assembly,
            sites,
            positions,
            by_position: Default::default(),
        }
    }

    /// Differential test: the filter from each profile's position order gives
    /// exactly what the per-pair sort gives (the method before), over random
    /// pairs with many differences, many contigs, short windows and low
    /// thresholds, so that windows overlap, stop at contig ends and hit often.
    #[test]
    fn position_order_matches_sorting() {
        let mut rng = Rng(20261214);
        let mut masked_cases = 0;
        let mut sorted_cases = 0;
        for case in 0..10_000 {
            let n = 1 + rng.below(400) as usize;
            let ids = n as u64 + rng.below(n as u64 / 2 + 1);
            let contigs = 1 + rng.below(6) as u32;
            let sparse = case % 7 == 0;
            let clash = case % 11 == 0;
            let a = random_profile(&mut rng, n, ids, contigs, sparse, clash);
            let m = n / 2 + rng.below(n as u64 / 2 + 1) as usize;
            let cb = 1 + rng.below(6) as u32;
            let mut b =
                random_profile(&mut rng, m.min(ids as usize), ids, cb, case % 5 == 0, false);
            // Half the pairs are close: B takes A's allele at most shared sites.
            if case % 2 == 0 {
                for s in b.sites.iter_mut() {
                    if let Ok(i) = a.sites.binary_search_by_key(&s.id, |x| x.id) {
                        if rng.below(10) != 0 {
                            s.allele = a.sites[i].allele;
                        }
                    }
                }
                // An import: a run of A's sites, in A's position order, that differ in B.
                let mut by_pos: Vec<usize> = (0..a.sites.len()).collect();
                by_pos.sort_by_key(|&i| key(a.positions[i].contig, a.positions[i].offset));
                let start = rng.below(by_pos.len() as u64) as usize;
                let len = 3 + rng.below(20) as usize;
                for &i in by_pos.iter().skip(start).take(len) {
                    if let Ok(j) = b.sites.binary_search_by_key(&a.sites[i].id, |x| x.id) {
                        b.sites[j].allele = if a.sites[i].allele == b'A' {
                            b'C'
                        } else {
                            b'A'
                        };
                    }
                }
            }
            let window = 1 + rng.below(60);
            let alpha = [1e-3, 0.5, 0.9, 1e-6][rng.below(4) as usize];
            let p = FilterParams::new(window, alpha).unwrap();
            let fast = filtered_distance(&a, &b, &p).unwrap();
            let slow = filtered_distance_by_sorting(&a, &b, &p).unwrap();
            assert_eq!(fast, slow, "case {case}");
            assert_eq!(
                filtered_distance(&b, &a, &p).unwrap(),
                fast,
                "case {case}, B then A"
            );
            masked_cases += (fast.masked_sites > 0) as usize;
            sorted_cases += a.position_order().is_none() as usize;
        }
        // The cases must exercise the masking and the fallback.
        assert!(masked_cases > 2000, "{masked_cases} cases masked");
        assert!(
            sorted_cases > 100,
            "{sorted_cases} cases fell back to sorting"
        );
    }

    /// The order made from the dense table equals the order made by sorting.
    #[test]
    fn dense_and_sorted_orders_agree() {
        let mut rng = Rng(7);
        for _ in 0..200 {
            let n = 1 + rng.below(500) as usize;
            let c = 1 + rng.below(9) as u32;
            let p = random_profile(&mut rng, n, 4 * n as u64, c, false, false);
            let o = position_order(&p.positions).unwrap();
            let mut want: Vec<u32> = (0..n as u32).collect();
            want.sort_by_key(|&i| {
                key(
                    p.positions[i as usize].contig,
                    p.positions[i as usize].offset,
                )
            });
            assert_eq!(o.by_pos, want);
            let starts: Vec<u32> = (0..n)
                .filter(|&q| {
                    q == 0
                        || p.positions[want[q] as usize].contig
                            != p.positions[want[q - 1] as usize].contig
                })
                .map(|q| q as u32)
                .collect();
            assert_eq!(o.breaks, starts);
        }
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
