//! Sites and profiles from one assembly (docs/SPEC.md sections 2.1 to 2.4).

use crate::SPEC_VERSION;
use thiserror::Error;

/// Code for a base that is not A, C, G or T (N, IUPAC, U, gap, anything else).
const NOT_ACGT: u8 = 4;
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
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Profile {
    pub(crate) spec_version: String,
    pub(crate) k: u8,
    pub(crate) input_type: InputType,
    pub(crate) sites: Vec<Site>,
    pub(crate) positions: Vec<SitePosition>,
}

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
}

fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => NOT_ACGT,
    }
}

/// One window with clean flanks, before the single-copy filter.
struct WindowCopy {
    id: u64,
    allele: u8, // 0..=3, or NO_ALLELE when the middle base is not A, C, G or T
    contig: u32,
    offset: u32,
}

/// Build the profile of one assembly (contig sequences in file order).
///
/// Filters (SPEC 2.3): a window with any non-ACGT base is removed; a palindromic
/// window is removed; a site whose identifier occurs more than once is removed.
/// The single-copy count includes windows with clean flanks and a non-ACGT middle
/// base, because that copy exists in the genome (decision of 2026-12-07, issue 11).
/// No base is ever filled in (SPEC 2.3, rule 12 of issue 7).
pub fn profile_assembly(
    contigs: &[Vec<u8>],
    k: usize,
) -> Result<(Profile, WindowCounts), ProfileError> {
    if k % 2 == 0 || !(3..=31).contains(&k) {
        return Err(ProfileError::BadK(k));
    }
    let f = (k - 1) / 2;
    let shift = 2 * f as u32;
    let fmask: u64 = (1u64 << shift) - 1;
    let mut counts = WindowCounts::default();
    let mut copies: Vec<WindowCopy> = Vec::new();

    for (ci, seq) in contigs.iter().enumerate() {
        if seq.len() > u32::MAX as usize {
            return Err(ProfileError::ContigTooLong { contig: ci });
        }
        if seq.len() < k {
            continue;
        }
        let codes: Vec<u8> = seq.iter().map(|&b| code(b)).collect();
        // Forward value, reverse-complement value and cleanliness of every F-mer.
        let nf = codes.len() - f + 1;
        let mut fwd_f = vec![0u64; nf];
        let mut rev_f = vec![0u64; nf];
        let mut clean_f = vec![false; nf];
        let (mut fv, mut rv, mut last_bad) = (0u64, 0u64, None::<usize>);
        for (p, &c) in codes.iter().enumerate() {
            if c == NOT_ACGT {
                last_bad = Some(p);
            }
            let c64 = (c & 3) as u64;
            fv = ((fv << 2) | c64) & fmask;
            rv = (rv >> 2) | ((3 - c64) << (shift - 2));
            if p + 1 >= f {
                let start = p + 1 - f;
                fwd_f[start] = fv;
                rev_f[start] = rv;
                clean_f[start] = last_bad.map_or(true, |b| b < start);
            }
        }
        let nwin = codes.len() - k + 1;
        counts.windows += nwin as u64;
        for i in 0..nwin {
            let r = i + f + 1;
            if !(clean_f[i] && clean_f[r]) {
                counts.removed_non_acgt += 1;
                continue;
            }
            let fwd_key = (fwd_f[i] << shift) | fwd_f[r];
            let rev_key = (rev_f[r] << shift) | rev_f[i];
            let id = fwd_key.min(rev_key);
            let mid = codes[i + f];
            let offset = (i + f) as u32;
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
    }

    // Single-copy filter: groups of one with a known allele become sites. The
    // order within a group never reaches the output, so an unstable sort is fine.
    copies.sort_unstable_by_key(|c| c.id);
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
            if c.allele != NO_ALLELE {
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
    };
    Ok((profile, counts))
}
