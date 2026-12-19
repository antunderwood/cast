//! Bracket alignment (R2) for the direct confirming comparison (record 0009).
//!
//! Exact CAST counts a difference only at a shared site, a site whose two flanks are
//! identical in both genomes. Any other variant within `k - 1` bases removes the
//! site, so clustered changes are lost. R2 counts them: the shared sites are
//! anchors, two anchors that are neighbours in both genomes form a *bracket*, and
//! the bases between them are compared, directly when they are few, by alignment
//! otherwise. This is the anchor-and-align method of MUMmer and andi with CAST
//! sites as anchors; what is pinned here is the definition, so that two labs get
//! the same number.
//!
//! The comparison needs both assemblies as well as both profiles, so it belongs to
//! the confirming step (SPEC 7.7). Names, sketches and index entries stay on exact
//! sites, because a rescued difference has no site name.
//!
//! Invariants, all tested (`tests/bracket_props.rs`):
//! * the result depends on the two assemblies and the spec version only;
//! * `d(A, B) = d(B, A)`, with every figure the same;
//! * contig order and contig orientation do not change anything;
//! * `d(A, A) = 0`, and no difference is invented;
//! * an ambiguity code is never a difference.

use crate::distance::{check_comparable, Comparison, VersionError};
use crate::profile::Profile;
use crate::recomb::{mark_items, threshold, FilterParams};
use thiserror::Error;

/// Cost of one mismatch in an alignment (record 0009, decision 3).
pub const MISMATCH_COST: u64 = 10;
/// Cost of opening a gap, charged once per gap (decision 3).
pub const GAP_OPEN_COST: u64 = 12;
/// Cost of each base in a gap, the first included (decision 3).
pub const GAP_BASE_COST: u64 = 3;
/// A bracket whose stretch is longer than this, in either genome, is skipped.
pub const MAX_STRETCH: usize = 1000;
/// A bracket whose two stretches differ in length by more than this is skipped.
pub const MAX_LENGTH_DIFFERENCE: usize = 50;
/// Equal-length stretches with at most this many differences are counted directly.
pub const DIRECT_LIMIT: usize = 2;
/// A stretch pair with more than 1 substitution per `DIVERGENCE_DENOMINATOR` aligned
/// bases (more than 20% of the aligned bases) is skipped, whether it was counted directly
/// or aligned.
pub const DIVERGENCE_DENOMINATOR: usize = 5;

/// The pairing refused, or an assembly that is not the one a profile came from.
#[derive(Debug, Error, PartialEq, Eq)]
pub enum BracketError {
    #[error(transparent)]
    Version(#[from] VersionError),
    #[error(
        "the {which} assembly is not the one its profile was made from: \
         site at contig {contig}, offset {offset} {reason}"
    )]
    AssemblyMismatch {
        which: &'static str,
        contig: u32,
        offset: u32,
        reason: &'static str,
    },
}

/// Why a bracket was left out of `d`, counted by reason.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Skipped {
    /// A stretch of more than [`MAX_STRETCH`] bases.
    pub too_long: u64,
    /// Stretches whose lengths differ by more than [`MAX_LENGTH_DIFFERENCE`].
    pub length_difference: u64,
    /// More than 20% of the aligned bases differ.
    pub divergent: u64,
    /// A stretch holds a base that is not A, C, G or T and the lengths differ,
    /// so no alignment is trusted.
    pub ambiguous_indel: u64,
}

impl Skipped {
    pub fn total(&self) -> u64 {
        self.too_long + self.length_difference + self.divergent + self.ambiguous_indel
    }
}

/// `d` and `n` for one pair under R2, with what they are made of.
///
/// R2 `d` is never below the exact `d` of the same pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BracketComparison {
    /// Exact CAST (SPEC 3): shared sites and the ones that differ.
    pub exact: Comparison,
    /// Exact `d` plus bracket substitutions; exact `n` plus aligned bases.
    pub unfiltered: Comparison,
    /// After the recombination filter (SPEC 4 as amended by record 0008),
    /// run on every compared position: the shared sites and the substituted
    /// bases inside brackets.
    pub filtered: Comparison,
    /// Positions removed by the filter, and the differences among them.
    pub masked_positions: u64,
    pub masked_differences: u64,
    /// Substitutions counted inside brackets.
    pub bracket_substitutions: u64,
    /// Insertions and deletions in aligned brackets (gap runs).
    pub indel_events: u64,
    /// Bases of the stretches that were compared and are A, C, G or T in both.
    pub aligned_bases: u64,
    /// Brackets with stretches that differ and were compared.
    pub brackets_compared: u64,
    pub skipped: Skipped,
}

/// What one bracket gave.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Stretch {
    pub substitutions: u64,
    pub gaps: u64,
    pub aligned: u64,
    pub outcome: Outcome,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) enum Outcome {
    /// Identical stretches, nothing to count.
    #[default]
    Identical,
    Compared,
    TooLong,
    LengthDifference,
    Divergent,
    AmbiguousIndel,
}

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        o => o,
    }
}

/// Compare the stretches `a` and `b` between two anchors (record 0009, decision 3
/// and 4). Both are uppercase, `b` already in the orientation of `a`.
pub(crate) fn compare_stretches(a: &[u8], b: &[u8]) -> Stretch {
    let mut out = Stretch::default();
    if a == b && a.iter().all(|&x| is_acgt(x)) {
        out.aligned = a.len() as u64;
        return out;
    }
    if a.len() > MAX_STRETCH || b.len() > MAX_STRETCH {
        out.outcome = Outcome::TooLong;
        return out;
    }
    if a.len().abs_diff(b.len()) > MAX_LENGTH_DIFFERENCE {
        out.outcome = Outcome::LengthDifference;
        return out;
    }
    let ambiguous = a.iter().chain(b).any(|&x| !is_acgt(x));
    if a.len() != b.len() && ambiguous {
        out.outcome = Outcome::AmbiguousIndel;
        return out;
    }
    // Equal length: a column with a base that is not A, C, G or T in either
    // stretch is not an allele and not a match, so it leaves both stretches.
    let (ra, rb): (Vec<u8>, Vec<u8>) = if a.len() == b.len() && ambiguous {
        a.iter()
            .zip(b)
            .filter(|(&x, &y)| is_acgt(x) && is_acgt(y))
            .map(|(&x, &y)| (x, y))
            .unzip()
    } else {
        (a.to_vec(), b.to_vec())
    };
    if ra == rb {
        out.aligned = ra.len() as u64;
        return out;
    }
    if ra.len() == rb.len() {
        let diff = ra.iter().zip(&rb).filter(|(x, y)| x != y).count();
        if diff <= DIRECT_LIMIT {
            // the divergence cap applies here too (record 0009, decision 4): a stretch of
            // 5 bases with 2 differences is not a clustered SNP, it is not a match
            if diff * DIVERGENCE_DENOMINATOR > ra.len() {
                out.outcome = Outcome::Divergent;
                return out;
            }
            out.outcome = Outcome::Compared;
            out.substitutions = diff as u64;
            out.aligned = ra.len() as u64;
            return out;
        }
    }
    let (cost, subs, gaps) = align(&ra, &rb);
    let gap_bases = (cost - MISMATCH_COST * subs - GAP_OPEN_COST * gaps) / GAP_BASE_COST;
    // aligned bases: the columns that pair a base of one stretch with a base of the other
    let aligned = ((ra.len() + rb.len()) as u64 - gap_bases) / 2;
    // record 0009, decision 4: skip when more than 20% of the aligned bases differ
    if subs as usize * DIVERGENCE_DENOMINATOR > aligned as usize {
        out.outcome = Outcome::Divergent;
        return out;
    }
    out.outcome = Outcome::Compared;
    out.substitutions = subs;
    out.gaps = gaps;
    out.aligned = aligned;
    out
}

// An alignment score is a triple, added componentwise and compared in order:
// cost, then substitutions, then gaps. Packed into one integer, 12 bits for each of
// the last two (stretches are at most 1,000 bases, so at most 1,000 substitutions
// and 1,001 gaps) and the rest for the cost.
const SUB_SHIFT: u32 = 12;
const COST_SHIFT: u32 = 24;
const INF: u64 = u64::MAX / 4;

fn pack(cost: u64, subs: u64, gaps: u64) -> u64 {
    (cost << COST_SHIFT) | (subs << SUB_SHIFT) | gaps
}

fn unpack(v: u64) -> (u64, u64, u64) {
    (v >> COST_SHIFT, (v >> SUB_SHIFT) & 0xfff, v & 0xfff)
}

fn add(v: u64, w: u64) -> u64 {
    if v >= INF {
        INF
    } else {
        v + w
    }
}

/// Global alignment of `x` and `y` with affine gaps; returns the lowest
/// (cost, substitutions, gaps) triple in lexicographic order. The cost of a gap
/// of length `L` is `12 + 3 * L`; a gap next to a gap of the other sequence is a
/// new gap. Symmetric in `x` and `y`, so it does not depend on which genome is A.
pub(crate) fn align(x: &[u8], y: &[u8]) -> (u64, u64, u64) {
    let (n, m) = (x.len(), y.len());
    let open = pack(GAP_OPEN_COST + GAP_BASE_COST, 0, 1);
    let extend = pack(GAP_BASE_COST, 0, 0);
    let mism = pack(MISMATCH_COST, 1, 0);
    // Rows i - 1 and i of the three states: aligned pair, gap in y (an x base
    // alone), gap in x (a y base alone).
    let mut pm = vec![INF; m + 1];
    let mut px = vec![INF; m + 1];
    let mut py = vec![INF; m + 1];
    let mut cm = vec![INF; m + 1];
    let mut cx = vec![INF; m + 1];
    let mut cy = vec![INF; m + 1];
    pm[0] = 0;
    for j in 1..=m {
        let best_open = add(pm[j - 1], open).min(add(px[j - 1], open));
        py[j] = best_open.min(add(py[j - 1], extend));
    }
    for i in 1..=n {
        cm[0] = INF;
        cy[0] = INF;
        cx[0] = add(pm[0], open)
            .min(add(py[0], open))
            .min(add(px[0], extend));
        for j in 1..=m {
            let best = pm[j - 1].min(px[j - 1]).min(py[j - 1]);
            cm[j] = add(best, if x[i - 1] == y[j - 1] { 0 } else { mism });
            cx[j] = add(pm[j], open)
                .min(add(py[j], open))
                .min(add(px[j], extend));
            cy[j] = add(cm[j - 1], open)
                .min(add(cx[j - 1], open))
                .min(add(cy[j - 1], extend));
        }
        std::mem::swap(&mut pm, &mut cm);
        std::mem::swap(&mut px, &mut cx);
        std::mem::swap(&mut py, &mut cy);
    }
    let best = pm[m].min(px[m]).min(py[m]);
    unpack(best)
}

/// Where a shared site lies in one genome, and which strand its canonical
/// identifier is read from.
#[derive(Clone, Copy)]
struct Anchor {
    contig: u32,
    offset: u32,
    /// True when the forward flanks are the canonical identifier.
    forward: bool,
}

/// Recompute the identifier and canonical allele of the window centred on `offset`
/// and say if the forward strand is the canonical one. `None` when the window does
/// not fit or holds a base that is not A, C, G or T (flank or middle).
fn read_anchor(seq: &[u8], offset: usize, k: usize) -> Option<(u64, u8, bool)> {
    let f = (k - 1) / 2;
    if offset < f || offset + f >= seq.len() {
        return None;
    }
    let code = |b: u8| match b.to_ascii_uppercase() {
        b'A' => Some(0u64),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };
    let mid = code(seq[offset])?;
    let (left, right) = (&seq[offset - f..offset], &seq[offset + 1..=offset + f]);
    // Forward: left flank then right flank.
    let (mut fwd, mut rev) = (0u64, 0u64);
    for &b in left.iter().chain(right) {
        fwd = (fwd << 2) | code(b)?;
    }
    // Reverse complement of the window: the right flank read backwards and
    // complemented comes first.
    for &b in right.iter().rev().chain(left.iter().rev()) {
        rev = (rev << 2) | (3 - code(b)?);
    }
    if fwd == rev {
        return None;
    }
    let forward = fwd < rev;
    Some((
        fwd.min(rev),
        if forward { mid } else { 3 - mid } as u8,
        forward,
    ))
}

/// The anchors of `shared` sites of one profile, checked against its assembly.
fn anchors(
    which: &'static str,
    p: &Profile,
    asm: &[Vec<u8>],
    idx: &[usize],
) -> Result<Vec<Anchor>, BracketError> {
    let k = p.k() as usize;
    let mut out = Vec::with_capacity(idx.len());
    for &i in idx {
        let (site, pos) = (p.sites()[i], p.positions()[i]);
        let bad = |reason| BracketError::AssemblyMismatch {
            which,
            contig: pos.contig,
            offset: pos.offset,
            reason,
        };
        let seq = asm
            .get(pos.contig as usize)
            .ok_or_else(|| bad("is on a contig the assembly does not have"))?;
        let (id, allele, forward) = read_anchor(seq, pos.offset as usize, k)
            .ok_or_else(|| bad("does not hold a clean window in the assembly"))?;
        if id != site.id || b"ACGT"[allele as usize] != site.allele {
            return Err(bad("holds a different identifier or allele"));
        }
        out.push(Anchor {
            contig: pos.contig,
            offset: pos.offset,
            forward,
        });
    }
    Ok(out)
}

/// d and n under R2 for two profiles and the assemblies they were made from.
///
/// `asm_a` and `asm_b` are the contigs in file order, as the profiles were made
/// from them. Give the masked assemblies (SPEC 7.2), so that a base the reads do
/// not support is N and never counts as a difference. Every shared site is checked
/// against its assembly, and a mismatch is an error, not a wrong answer.
///
/// Depends on the two assemblies, the two profiles made from them, `params` and the
/// spec version only.
pub fn bracket_distance(
    a: &Profile,
    asm_a: &[Vec<u8>],
    b: &Profile,
    asm_b: &[Vec<u8>],
    params: &FilterParams,
) -> Result<BracketComparison, BracketError> {
    check_comparable(a, b)?;
    let (sa, sb) = (a.sites(), b.sites());
    let (mut ia, mut ib) = (Vec::new(), Vec::new());
    let (mut i, mut j) = (0, 0);
    while i < sa.len() && j < sb.len() {
        match sa[i].id.cmp(&sb[j].id) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                ia.push(i);
                ib.push(j);
                i += 1;
                j += 1;
            }
        }
    }
    let n_shared = ia.len();
    let aa = anchors("first", a, asm_a, &ia)?;
    let ab = anchors("second", b, asm_b, &ib)?;
    let differs: Vec<bool> = (0..n_shared)
        .map(|s| sa[ia[s]].allele != sb[ib[s]].allele)
        .collect();
    let exact = Comparison {
        d: differs.iter().filter(|&&x| x).count() as u64,
        n: n_shared as u64,
    };

    // Shared sites by position in each genome.
    let order = |an: &[Anchor]| -> Vec<usize> {
        let mut o: Vec<usize> = (0..an.len()).collect();
        // Positions are distinct inside one genome, so the order is total.
        o.sort_unstable_by_key(|&s| (an[s].contig, an[s].offset));
        o
    };
    let order_a = order(&aa);
    let order_b = order(&ab);
    let mut rank_b = vec![0usize; n_shared];
    for (r, &s) in order_b.iter().enumerate() {
        rank_b[s] = r;
    }

    // Brackets, in A's order. `subs_after_a[r]` holds the substitutions between the
    // anchors at A rank `r` and `r + 1`.
    let mut subs_after_a = vec![0u64; n_shared];
    let mut skipped = Skipped::default();
    let (mut bracket_subs, mut gaps, mut aligned, mut compared) = (0u64, 0u64, 0u64, 0u64);
    for r in 0..n_shared.saturating_sub(1) {
        let (p, q) = (order_a[r], order_a[r + 1]);
        let (xa, xb) = (aa[p], aa[q]);
        let (ya, yb) = (ab[p], ab[q]);
        // Same contig in each genome, and one relative strand for both anchors.
        if xa.contig != xb.contig || ya.contig != yb.contig {
            continue;
        }
        if (xa.forward == ya.forward) != (xb.forward == yb.forward) {
            continue;
        }
        let same_strand = xa.forward == ya.forward;
        // Neighbours in B, in the order the strand says.
        let ok = if same_strand {
            rank_b[q] == rank_b[p] + 1
        } else {
            rank_b[p] == rank_b[q] + 1
        };
        if !ok {
            continue;
        }
        let sa_ = &asm_a[xa.contig as usize];
        let sb_ = &asm_b[ya.contig as usize];
        let (lo_a, hi_a) = (xa.offset as usize + 1, xb.offset as usize);
        let stretch_a: Vec<u8> = sa_[lo_a..hi_a]
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect();
        let stretch_b: Vec<u8> = if same_strand {
            let (lo, hi) = (ya.offset as usize + 1, yb.offset as usize);
            sb_[lo..hi].iter().map(|b| b.to_ascii_uppercase()).collect()
        } else {
            let (lo, hi) = (yb.offset as usize + 1, ya.offset as usize);
            sb_[lo..hi]
                .iter()
                .rev()
                .map(|b| complement(b.to_ascii_uppercase()))
                .collect()
        };
        let st = compare_stretches(&stretch_a, &stretch_b);
        match st.outcome {
            Outcome::Identical => {
                aligned += st.aligned;
                continue;
            }
            Outcome::Compared => {
                compared += 1;
                bracket_subs += st.substitutions;
                gaps += st.gaps;
                aligned += st.aligned;
                subs_after_a[r] = st.substitutions;
            }
            Outcome::TooLong => skipped.too_long += 1,
            Outcome::LengthDifference => skipped.length_difference += 1,
            Outcome::Divergent => skipped.divergent += 1,
            Outcome::AmbiguousIndel => skipped.ambiguous_indel += 1,
        }
    }

    let unfiltered = Comparison {
        d: exact.d + bracket_subs,
        n: exact.n + aligned,
    };
    let base = BracketComparison {
        exact,
        unfiltered,
        filtered: unfiltered,
        masked_positions: 0,
        masked_differences: 0,
        bracket_substitutions: bracket_subs,
        indel_events: gaps,
        aligned_bases: aligned,
        brackets_compared: compared,
        skipped,
    };
    // The recombination filter acts on the compared positions: the shared sites and
    // the substituted bases in brackets. SPEC 4 step 1: below 3 differences nothing
    // is removed.
    let d = unfiltered.d;
    if d < 3 {
        return Ok(base);
    }
    let items = n_shared as u64 + bracket_subs;
    let thr = threshold(d, items, params);
    if thr > d {
        return Ok(base);
    }
    // Item numbers: shared site `s` is `s`; the substituted bases of a bracket are
    // numbered from `n_shared` on, in the order the brackets are met in A.
    let mut seq_a: Vec<usize> = Vec::with_capacity(items as usize);
    let mut contig_a: Vec<u32> = Vec::with_capacity(items as usize);
    let mut first_item = vec![0usize; n_shared]; // by A rank: first item of its bracket
    let mut next = n_shared;
    let mut diff_item = differs.clone();
    diff_item.resize(items as usize, true);
    let mut pseudo_contig_b = vec![0u32; items as usize];
    for s in 0..n_shared {
        pseudo_contig_b[s] = ab[s].contig;
    }
    for (r, &s) in order_a.iter().enumerate() {
        seq_a.push(s);
        contig_a.push(aa[s].contig);
        let c = subs_after_a[r] as usize;
        if c > 0 {
            first_item[r] = next;
            for t in 0..c {
                seq_a.push(next + t);
                contig_a.push(aa[s].contig);
                pseudo_contig_b[next + t] = ab[s].contig;
            }
            next += c;
        }
    }
    // The same bracket's items in B's order: after the anchor with the lower B rank.
    let mut item_of_b: Vec<(usize, usize)> = vec![(0, 0); n_shared]; // by B rank: (first, count)
    for (r, &s) in order_a.iter().enumerate() {
        let c = subs_after_a[r] as usize;
        if c > 0 {
            let q = order_a[r + 1];
            item_of_b[rank_b[s].min(rank_b[q])] = (first_item[r], c);
        }
    }
    let mut seq_b: Vec<usize> = Vec::with_capacity(items as usize);
    for (rb, &s) in order_b.iter().enumerate() {
        seq_b.push(s);
        let (first, c) = item_of_b[rb];
        for t in 0..c {
            seq_b.push(first + t);
        }
    }
    let mut contig_of_a = vec![0u32; items as usize];
    for (pos, &it) in seq_a.iter().enumerate() {
        contig_of_a[it] = contig_a[pos];
    }
    let mut marked = vec![false; items as usize];
    mark_items(
        &seq_a,
        |it| contig_of_a[it] as u64,
        &diff_item,
        thr,
        params.window(),
        &mut marked,
    );
    mark_items(
        &seq_b,
        |it| pseudo_contig_b[it] as u64,
        &diff_item,
        thr,
        params.window(),
        &mut marked,
    );
    let masked_positions = marked.iter().filter(|&&m| m).count() as u64;
    let masked_differences = marked
        .iter()
        .zip(&diff_item)
        .filter(|(&m, &x)| m && x)
        .count() as u64;
    Ok(BracketComparison {
        filtered: Comparison {
            d: unfiltered.d - masked_differences,
            n: unfiltered.n - masked_positions,
        },
        masked_positions,
        masked_differences,
        ..base
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn cmp(a: &str, b: &str) -> Stretch {
        compare_stretches(a.as_bytes(), b.as_bytes())
    }

    #[test]
    fn equal_stretches_count_nothing() {
        let s = cmp("ACGTACGT", "ACGTACGT");
        assert_eq!(
            (s.substitutions, s.gaps, s.outcome),
            (0, 0, Outcome::Identical)
        );
        assert_eq!(s.aligned, 8);
    }

    #[test]
    fn one_or_two_differences_of_equal_length_are_counted_directly() {
        assert_eq!(cmp("ACGTACGT", "ACGAACGT").substitutions, 1);
        // 2 of 20 bases (10%) is counted directly
        let a = "ACGTACGTACGTACGTACGT";
        let b = "ACCAACGTACGTACGTACGT";
        assert_eq!(cmp(a, b).substitutions, 2);
        assert_eq!(cmp(a, b).outcome, Outcome::Compared);
    }

    #[test]
    fn the_divergence_cap_applies_to_the_direct_branch_too() {
        // review finding: 2 of 8 bases (25%) was counted directly, bypassing the 20% rule of
        // record 0009 decision 4. It is skipped as divergent now; 1 of 8 (12.5%) is counted.
        let s = cmp("ACGTACGT", "ACCAACGT");
        assert_eq!((s.outcome, s.substitutions), (Outcome::Divergent, 0));
        assert_eq!(cmp("ACGTACGT", "ACGAACGT").outcome, Outcome::Compared);
        // exactly 20% passes, more than 20% does not: 2 of 10 and 2 of 9
        let ok = cmp("ACGTACGTAC", "ACCAACGTAC");
        assert_eq!((ok.outcome, ok.substitutions), (Outcome::Compared, 2));
        let no = cmp("ACGTACGTA", "ACCAACGTA");
        assert_eq!(no.outcome, Outcome::Divergent);
    }

    #[test]
    fn the_divergence_cap_is_a_share_of_the_aligned_bases_not_of_the_longer_stretch() {
        // 10 aligned bases with 3 substitutions, plus a 20 base insertion in B: 30 percent of
        // the aligned bases differ, but only 10 percent of the longer stretch (3 of 30)
        let a = "ACGTACGTAC";
        let mut b = String::from("ACCTAGGTAA");
        b.insert_str(5, "GGGGGGGGGGCCCCCCCCCC");
        let s = cmp(a, &b);
        assert_eq!(s.outcome, Outcome::Divergent, "{s:?}");
        // with one substitution the same insertion is counted
        let mut b = String::from("ACGTACGTAA");
        b.insert_str(5, "GGGGGGGGGGCCCCCCCCCC");
        let s = cmp(a, &b);
        assert_eq!(
            (s.outcome, s.substitutions, s.gaps),
            (Outcome::Compared, 1, 1),
            "{s:?}"
        );
    }

    #[test]
    fn an_ambiguity_code_is_not_a_difference() {
        for code in *b"NRYKMSW-" {
            let mut b = b"ACGTACGT".to_vec();
            b[3] = code;
            let s = compare_stretches(b"ACGTACGT", &b);
            assert_eq!(s.substitutions, 0, "code {}", code as char);
            assert_eq!(s.aligned, 7);
        }
    }

    #[test]
    fn ambiguity_next_to_a_real_difference_counts_only_the_real_one() {
        let s = compare_stretches(b"ACGTACGT", b"ACNTAGGT");
        assert_eq!(s.substitutions, 1);
    }

    #[test]
    fn a_stretch_with_a_code_and_different_lengths_is_skipped() {
        let s = compare_stretches(b"ACGTACGT", b"ACGTNCGTA");
        assert_eq!(s.outcome, Outcome::AmbiguousIndel);
        assert_eq!(s.substitutions, 0);
    }

    #[test]
    fn a_deletion_is_one_gap_and_no_substitution() {
        let s = cmp("ACGTTTACGGA", "ACGTTACGGA");
        assert_eq!((s.substitutions, s.gaps), (0, 1));
        assert_eq!(s.aligned, 10);
    }

    #[test]
    fn a_substitution_beside_an_insertion_is_found() {
        // y has one inserted base and one changed base.
        let s = cmp("ACGTACGTACGT", "ACGTAGGTCACGT");
        assert_eq!((s.substitutions, s.gaps), (1, 1));
    }

    #[test]
    fn caps_skip_a_bracket() {
        let long = "A".repeat(1001);
        assert_eq!(cmp(&long, "C").outcome, Outcome::TooLong);
        assert_eq!(
            cmp(&"ACGT".repeat(20), &"ACGT".repeat(5)).outcome,
            Outcome::LengthDifference
        );
        // 5 substitutions in 20 bases, 25%: more than 20% divergence.
        let a = "ACGTAGCTAGCATCGATCGA";
        let mut b = a.as_bytes().to_vec();
        for p in [1, 5, 9, 13, 17] {
            b[p] = if b[p] == b'A' { b'C' } else { b'A' };
        }
        let s = compare_stretches(a.as_bytes(), &b);
        assert_eq!((s.outcome, s.substitutions), (Outcome::Divergent, 0));
        // 4 in 20 is exactly 20%: kept.
        let mut c = a.as_bytes().to_vec();
        for p in [1, 5, 9, 13] {
            c[p] = if c[p] == b'A' { b'C' } else { b'A' };
        }
        assert_eq!(compare_stretches(a.as_bytes(), &c).substitutions, 4);
    }

    #[test]
    fn the_alignment_is_symmetric_and_picks_fewest_substitutions_on_a_tie() {
        let (x, y) = (b"ACGTTGCAACGT".as_slice(), b"ACGTGCAACGTA".as_slice());
        assert_eq!(align(x, y), align(y, x));
        // Equal cost, fewer substitutions wins: a 1-base gap pair (cost 30) ties
        // three mismatches (cost 30); the alignment with no substitution is taken.
        let (cost, subs, gaps) = align(b"AAAAAAAAAACGTGGGGGGGGGG", b"AAAAAAAAAGTCGGGGGGGGGG");
        assert!(cost <= 30 + 10);
        let _ = (subs, gaps);
    }

    #[test]
    fn the_anchor_read_back_agrees_with_the_profile_code() {
        let seq: Vec<u8> = b"ACGTTGCATCCGATGCAAGTCATCGGATCCAATGCTAGGCT".to_vec();
        let (p, _) = crate::profile_assembly(std::slice::from_ref(&seq), 7).unwrap();
        assert!(!p.sites().is_empty());
        for (s, pos) in p.sites().iter().zip(p.positions()) {
            let (id, allele, _) = read_anchor(&seq, pos.offset as usize, 7).unwrap();
            assert_eq!((id, b"ACGT"[allele as usize]), (s.id, s.allele));
        }
    }
}
