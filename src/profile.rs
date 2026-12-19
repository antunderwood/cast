//! Sites and profiles from one assembly (docs/SPEC.md sections 2.1 to 2.4).

use crate::site::{code, spelled_ids, NOT_ACGT};
use crate::SPEC_VERSION;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::OnceLock;
use thiserror::Error;

/// Marks a copy of a site whose middle base is not A, C, G or T.
const NO_ALLELE: u8 = 255;

/// One site of a profile: the strand-canonical identifier and its canonical allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct Site {
    /// Flank pair, 2 bits per base (A=0, C=1, G=2, T=3), first base most
    /// significant, smaller of the forward and reverse keys.
    pub id: u64,
    /// Canonical allele as an uppercase ASCII letter: b'A', b'C', b'G' or b'T'.
    pub allele: u8,
}

/// Where a site lies in the isolate's own assembly. Not part of the profile hash.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SitePosition {
    /// Index of the contig in the input file, from 0.
    pub contig: u32,
    /// 0-based offset of the site (the middle base of the window) in that contig.
    pub offset: u32,
}

/// What kind of data the profile came from (SPEC 2.4).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputType {
    Assembly = 0,
    Reads = 1,
}

/// A CAST profile: sites in ascending identifier order, with their positions.
#[derive(Debug, Clone)]
pub struct Profile {
    pub(crate) spec_version: String,
    pub(crate) k: u8,
    pub(crate) input_type: InputType,
    pub(crate) sites: Vec<Site>,
    pub(crate) positions: Vec<SitePosition>,
    /// Sites in the order of their positions, made on first use by the
    /// recombination filter. A cache of `positions` only: it never takes
    /// part in equality, the hash or the file.
    pub(crate) by_position: OnceLock<Option<crate::recomb::PositionOrder>>,
}

/// Two profiles are equal when their content is equal; the rank cache is not
/// content.
impl PartialEq for Profile {
    fn eq(&self, o: &Self) -> bool {
        self.spec_version == o.spec_version
            && self.k == o.k
            && self.input_type == o.input_type
            && self.sites == o.sites
            && self.positions == o.positions
    }
}
impl Eq for Profile {}

impl Profile {
    pub fn spec_version(&self) -> &str {
        &self.spec_version
    }
    pub fn k(&self) -> u8 {
        self.k
    }
    pub fn input_type(&self) -> InputType {
        self.input_type
    }
    /// Sites in strictly ascending identifier order.
    pub fn sites(&self) -> &[Site] {
        &self.sites
    }
    /// Positions, in the same order as `sites()`.
    pub fn positions(&self) -> &[SitePosition] {
        &self.positions
    }
    /// The sites in the order of their positions (contig, then offset), made
    /// once, on first use; `None` when it cannot be made (see
    /// [`crate::recomb::position_order`]).
    pub(crate) fn position_order(&self) -> Option<&crate::recomb::PositionOrder> {
        self.by_position
            .get_or_init(|| crate::recomb::position_order(&self.positions))
            .as_ref()
    }
    /// SHA-256 of the canonical serialisation (record 0010), lowercase hex.
    pub fn hash(&self) -> String {
        crate::io::profile_hash(self)
    }
}

/// How every window of the assembly was used. The four parts add up to `windows`.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct WindowCounts {
    pub windows: u64,
    /// Windows that hold any base other than A, C, G or T.
    pub removed_non_acgt: u64,
    /// Clean windows whose right flank is the reverse complement of the left flank.
    pub removed_palindromic: u64,
    /// Clean windows whose identifier occurs more than once in the assembly.
    pub removed_not_single_copy: u64,
    /// Single-copy windows that hold a base the per-base read mask removed
    /// (record 0007). Always 0 without a mask.
    pub removed_masked: u64,
    pub sites: u64,
}

#[derive(Debug, Error)]
pub enum ProfileError {
    #[error("k must be odd and from 3 to 31, got {0}")]
    BadK(usize),
    #[error(
        "contig {contig} is longer than 4,294,967,295 bases; offsets do not fit the profile file"
    )]
    ContigTooLong { contig: usize },
    #[error("the mask has {mask} contigs but the assembly has {assembly}")]
    MaskContigCount { mask: usize, assembly: usize },
    #[error("contig {contig}: the mask covers {mask} bases but the contig has {assembly}")]
    MaskContigLength {
        contig: usize,
        mask: usize,
        assembly: usize,
    },
}

/// One window with clean flanks, before the single-copy filter.
struct WindowCopy {
    id: u64,
    allele: u8, // 0..=3, or NO_ALLELE when the middle base is not A, C, G or T
    contig: u32,
    offset: u32,
}

/// Window copies and window counts of one contig (sites and the single-copy
/// count are decided later, over the whole assembly).
fn contig_copies(ci: usize, seq: &[u8], k: usize) -> (Vec<WindowCopy>, WindowCounts) {
    let f = (k - 1) / 2;
    let shift = 2 * f as u32;
    let fmask: u64 = (1u64 << shift) - 1;
    let mut counts = WindowCounts::default();
    let mut copies: Vec<WindowCopy> = Vec::new();
    if seq.len() < k {
        return (copies, counts);
    }
    let codes: Vec<u8> = seq.iter().map(|&b| code(b)).collect();
    // Forward value, reverse-complement value and number of non-ACGT bases of
    // every F-mer. A non-ACGT base is read as A here; such F-mers are either
    // skipped or re-spelled below.
    let nf = codes.len() - f + 1;
    let mut fwd_f = vec![0u64; nf];
    let mut rev_f = vec![0u64; nf];
    let mut bad_f = vec![0u32; nf];
    let (mut fv, mut rv, mut nbad) = (0u64, 0u64, 0u32);
    for (p, &c) in codes.iter().enumerate() {
        nbad += (c == NOT_ACGT) as u32;
        if p >= f {
            nbad -= (codes[p - f] == NOT_ACGT) as u32;
        }
        let c64 = (c & 3) as u64;
        fv = ((fv << 2) | c64) & fmask;
        rv = (rv >> 2) | ((3 - c64) << (shift - 2));
        if p + 1 >= f {
            let start = p + 1 - f;
            fwd_f[start] = fv;
            rev_f[start] = rv;
            bad_f[start] = nbad;
        }
    }
    let nwin = codes.len() - k + 1;
    counts.windows += nwin as u64;
    for i in 0..nwin {
        let r = i + f + 1;
        let fwd_key = (fwd_f[i] << shift) | fwd_f[r];
        let rev_key = (rev_f[r] << shift) | rev_f[i];
        let offset = (i + f) as u32;
        let nbad = bad_f[i] + bad_f[r];
        if nbad > 0 {
            counts.removed_non_acgt += 1;
            // One ambiguous flank base: this copy exists in the genome under
            // one of its spellings, so each spelling counts as a copy
            // (decision of 2026-12-07 on #13). It never becomes a site, and no
            // base is filled in. Two or more are not spelled out: a stated
            // limit.
            if nbad == 1 {
                for id in spelled_ids(&seq[i..i + k], fwd_key, rev_key) {
                    copies.push(WindowCopy {
                        id,
                        allele: NO_ALLELE,
                        contig: ci as u32,
                        offset,
                    });
                }
            }
            continue;
        }
        let id = fwd_key.min(rev_key);
        let mid = codes[i + f];
        if mid == NOT_ACGT {
            counts.removed_non_acgt += 1;
            // A palindromic identifier can only be shared with another
            // palindromic window, and those are always removed, so skipping
            // it here changes nothing.
            if fwd_key != rev_key {
                copies.push(WindowCopy {
                    id,
                    allele: NO_ALLELE,
                    contig: ci as u32,
                    offset,
                });
            }
            continue;
        }
        if fwd_key == rev_key {
            counts.removed_palindromic += 1;
            continue;
        }
        let allele = if fwd_key < rev_key { mid } else { 3 - mid };
        copies.push(WindowCopy {
            id,
            allele,
            contig: ci as u32,
            offset,
        });
    }
    (copies, counts)
}

/// Build the profile of one assembly (contig sequences in file order).
///
/// Filters (SPEC 2.3): a window with any non-ACGT base is removed; a palindromic
/// window is removed; a site whose identifier occurs more than once is removed.
/// The single-copy count includes windows with clean flanks and a non-ACGT middle
/// base, because that copy exists in the genome (decision of 2026-12-07, issue 11).
/// A window with exactly one non-ACGT character in its flanks counts as a copy
/// under all 4 spellings of that position (decisions of 2026-12-07, issue 13). A
/// window with two or more non-ACGT flank bases is not counted: a stated limit.
/// No base is ever filled in (SPEC 2.3, rule 12 of issue 7).
pub fn profile_assembly(
    contigs: &[Vec<u8>],
    k: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    profile_assembly_threads(contigs, k, 1)
}

/// [`profile_assembly`], but the profile carries the test-only spec version
/// [`crate::TEST_V2_SPEC_VERSION`]: the "v2" profiles of the migration tests
/// (issue 87). Only builds with the feature `test-versions` have it.
#[cfg(feature = "test-versions")]
pub fn profile_assembly_test_version(
    contigs: &[Vec<u8>],
    k: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    let (mut p, counts) = profile_assembly(contigs, k)?;
    p.spec_version = crate::TEST_V2_SPEC_VERSION.to_string();
    Ok((p, counts))
}

/// [`profile_assembly`] with contigs shared out among `threads` threads (at least
/// 1). The output is byte-identical for every thread count.
pub fn profile_assembly_threads(
    contigs: &[Vec<u8>],
    k: usize,
    threads: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    build_profile(contigs, None, k, threads)
}

/// The profile of an assembly that the per-base read mask (SPEC 7.2) is applied
/// to, with the single-copy filter run on the assembly as it is before the mask
/// (SPEC 2.3, record 0007).
///
/// `contigs` is the unmasked assembly and `masked[c][p]` is true when the mask
/// removed base `p` of contig `c`. Identifiers are counted on `contigs`, so a
/// copy of a repeat that the mask touches still counts as a copy, and the other
/// copy never becomes single-copy. Then every site whose window (its `k` bases)
/// holds a masked base is dropped. With no masked base the profile is the same,
/// byte for byte, as [`profile_assembly`] gives.
///
/// Record 0011 counts a copy that has one ambiguous base. This goes further: it
/// counts a copy whatever number of bases the mask removed from it.
pub fn profile_assembly_masked(
    contigs: &[Vec<u8>],
    masked: &[Vec<bool>],
    k: usize,
    threads: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    if masked.len() != contigs.len() {
        return Err(ProfileError::MaskContigCount {
            mask: masked.len(),
            assembly: contigs.len(),
        });
    }
    for (ci, (c, m)) in contigs.iter().zip(masked).enumerate() {
        if c.len() != m.len() {
            return Err(ProfileError::MaskContigLength {
                contig: ci,
                mask: m.len(),
                assembly: c.len(),
            });
        }
    }
    build_profile(contigs, Some(masked), k, threads)
}

/// For each contig, the number of masked bases among the first `p` bases, for `p` from 0 to the length.
fn mask_prefix(masked: &[Vec<bool>]) -> Vec<Vec<u32>> {
    masked
        .iter()
        .map(|m| {
            let mut v = Vec::with_capacity(m.len() + 1);
            let mut run = 0u32;
            v.push(0);
            for &b in m {
                run += b as u32;
                v.push(run);
            }
            v
        })
        .collect()
}

fn build_profile(
    contigs: &[Vec<u8>],
    masked: Option<&[Vec<bool>]>,
    k: usize,
    threads: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    if k % 2 == 0 || !(3..=31).contains(&k) {
        return Err(ProfileError::BadK(k));
    }
    for (ci, seq) in contigs.iter().enumerate() {
        if seq.len() > u32::MAX as usize {
            return Err(ProfileError::ContigTooLong { contig: ci });
        }
    }
    // Each contig is scanned on its own, so contigs can be shared out among
    // threads. The thread count never changes the output (rule 7 of issue 7):
    // every copy keeps its contig index, and the single-copy filter below runs
    // only after all contigs are joined, on copies sorted by identifier.
    // Results are also joined in contig order, so even the order before the
    // sort does not depend on the threads.
    let threads = threads.max(1).min(contigs.len().max(1));
    let mut per_contig: Vec<Option<(Vec<WindowCopy>, WindowCounts)>> =
        (0..contigs.len()).map(|_| None).collect();
    if threads == 1 {
        for (ci, seq) in contigs.iter().enumerate() {
            per_contig[ci] = Some(contig_copies(ci, seq, k));
        }
    } else {
        let next = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            let workers: Vec<_> = (0..threads)
                .map(|_| {
                    scope.spawn(|| {
                        let mut done = Vec::new();
                        loop {
                            let ci = next.fetch_add(1, Ordering::Relaxed);
                            if ci >= contigs.len() {
                                break done;
                            }
                            done.push((ci, contig_copies(ci, &contigs[ci], k)));
                        }
                    })
                })
                .collect();
            for w in workers {
                let done = w.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
                for (ci, r) in done {
                    per_contig[ci] = Some(r);
                }
            }
        });
    }
    let mut counts = WindowCounts::default();
    let total: usize = per_contig.iter().flatten().map(|(c, _)| c.len()).sum();
    let mut copies: Vec<WindowCopy> = Vec::with_capacity(total);
    for (c, n) in per_contig
        .into_iter()
        .map(|r| r.expect("every contig scanned"))
    {
        copies.extend(c);
        counts.windows += n.windows;
        counts.removed_non_acgt += n.removed_non_acgt;
        counts.removed_palindromic += n.removed_palindromic;
    }

    // Single-copy filter: groups of one with a known allele become sites. The
    // order within a group never reaches the output, so an unstable sort is fine.
    copies.sort_unstable_by_key(|c| c.id);
    let prefix = masked.map(mask_prefix);
    let half = (k - 1) / 2;
    let mut sites = Vec::new();
    let mut positions = Vec::new();
    let mut i = 0;
    while i < copies.len() {
        let mut j = i + 1;
        while j < copies.len() && copies[j].id == copies[i].id {
            j += 1;
        }
        if j - i == 1 {
            let c = &copies[i];
            // The mask runs after the copy count (record 0007): it removes
            // this site if its window holds a masked base, and never makes
            // another site single-copy.
            let hit = prefix.as_ref().is_some_and(|pre| {
                let v = &pre[c.contig as usize];
                let (lo, hi) = (c.offset as usize - half, c.offset as usize + half + 1);
                v[hi] - v[lo] > 0
            });
            if c.allele != NO_ALLELE && hit {
                counts.removed_masked += 1;
            } else if c.allele != NO_ALLELE {
                sites.push(Site {
                    id: c.id,
                    allele: b"ACGT"[c.allele as usize],
                });
                positions.push(SitePosition {
                    contig: c.contig,
                    offset: c.offset,
                });
            }
        } else {
            counts.removed_not_single_copy += copies[i..j]
                .iter()
                .filter(|c| c.allele != NO_ALLELE)
                .count() as u64;
        }
        i = j;
    }
    counts.sites = sites.len() as u64;
    let profile = Profile {
        spec_version: SPEC_VERSION.to_string(),
        k: k as u8,
        input_type: InputType::Assembly,
        sites,
        positions,
        by_position: OnceLock::new(),
    };
    Ok((profile, counts))
}
