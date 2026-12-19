//! `cast mask`: the per-base read mask of SPEC 7.2 and the mixed-position count of
//! record 0017 (issue 83).
//!
//! Input: the isolate's own assembly and the text that
//! `samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa own.bam` writes for the
//! isolate's own short reads mapped to that assembly (positions 1-based, one BAM).
//! The pileup is read one line at a time; only the assembly is held in memory.
//!
//! Mask (record 0007, agreement rule; port of `analysis/nanopore/scripts/mask.py`):
//! a base becomes N when its depth is under 10, or when under 90% of the reads
//! carry the assembly base. Depth counts every read at the position, deletions
//! included, at every base quality. A position that the pileup does not list has
//! no read support, so it is masked as low depth. `mask.py` keeps such a
//! position. With `-a`, samtools lists every position of each contig that has at
//! least one read, so the two differ only on contigs with no read at all (those
//! need `-aa`; `cast mask` masks them whole).
//!
//! Each line is checked against samtools' own depth column: the reads counted
//! from the bases column must equal it (with `-Q 0` samtools counts and prints
//! the same reads), so a line the parser misreads is refused, not used.
//!
//! Mixed position (record 0017; port of the awk rule of
//! `analysis/phe_replay/mixcheck.sh`): at least 20 reads of base quality 20 or
//! more, deletions not counted, and a fraction from 0.20 to 0.80 of those reads
//! carry a base other than the assembly base. This is the fraction of reads
//! that do not carry the assembly base, not the fraction of the second most
//! common base: at a position where no read carries the assembly base (an
//! assembly error, or an IUPAC code in the assembly) the fraction is 1.0 and the
//! position is not mixed. The report counts tested positions whose assembly
//! base is not A, C, G or T, so such codes are visible.

use crate::io::{read_assembly, CastIoError};
use flate2::read::MultiGzDecoder;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

/// Depth under this masks the base (SPEC 7.2).
pub const MIN_DEPTH: u64 = 10;
/// Reads of base quality at least this count for the mixture test (record 0017).
pub const MIXTURE_MIN_BASE_QUALITY: u8 = 20;
/// Reads of that quality needed for a position to be tested for mixture.
pub const MIXTURE_MIN_DEPTH: u64 = 20;
/// Magic line of the mask report (spec issue 81, section 3.2).
pub const REPORT_MAGIC: &str = "#cast_mask_report\t1";
/// ReadCountss of the mask report, in order.
pub const REPORT_COLUMNS: [&str; 16] = [
    "spec_version",
    "bases",
    "unmasked_bases",
    "masked_bases",
    "masked_low_depth",
    "masked_disagree",
    "positions_not_in_pileup",
    "positions_tested",
    "median_tested_depth",
    "mixed_positions",
    "mixed_per_mb",
    "tested_non_acgt_assembly",
    "mixture_limit",
    "flag",
    "bwa_version",
    "samtools_version",
];

#[derive(Debug, Error)]
pub enum MaskError {
    #[error(transparent)]
    Io(#[from] CastIoError),
    #[error("{path}, line {line}: {reason}")]
    Pileup {
        path: PathBuf,
        line: usize,
        reason: String,
    },
    #[error("{path}: contig name {name:?} occurs more than once")]
    DuplicateContig { path: PathBuf, name: String },
    #[error("{path}: no pileup lines; expected samtools mpileup -a text")]
    EmptyPileup { path: PathBuf },
    #[error("mixture limit must be a number of 0 or more, not {0}")]
    BadLimit(f64),
    #[error("output {out} is the same file as input or output {other}")]
    SamePath { out: PathBuf, other: PathBuf },
    #[error("the masked assembly does not belong to the assembly: {0}")]
    MaskedMismatch(String),
}

/// The bases that `cast mask` removed, from the assembly and the masked
/// assembly it wrote: `true` where the masked base differs from the base of the
/// assembly (case ignored). A base that the assembly already holds as N stays
/// `false`, because record 0011 treats it as part of the assembly.
///
/// The two files must hold the same contigs, in the same order, with the same
/// names and lengths; anything else is refused, so that a masked file of
/// another assembly is never read as a mask.
pub fn removed_bases(
    assembly: &[crate::io::Contig],
    masked: &[crate::io::Contig],
) -> Result<Vec<Vec<bool>>, MaskError> {
    if assembly.len() != masked.len() {
        return Err(MaskError::MaskedMismatch(format!(
            "{} contigs in the assembly, {} in the masked assembly",
            assembly.len(),
            masked.len()
        )));
    }
    let mut out = Vec::with_capacity(assembly.len());
    for (i, (a, m)) in assembly.iter().zip(masked).enumerate() {
        if a.name != m.name || a.seq.len() != m.seq.len() {
            return Err(MaskError::MaskedMismatch(format!(
                "contig {i}: {:?} of {} bases against {:?} of {} bases",
                a.name,
                a.seq.len(),
                m.name,
                m.seq.len()
            )));
        }
        let mut bits = Vec::with_capacity(a.seq.len());
        for (p, (x, y)) in a.seq.iter().zip(&m.seq).enumerate() {
            let changed = !x.eq_ignore_ascii_case(y);
            // The mask only ever writes N. Any other change is not a mask.
            if changed && !y.eq_ignore_ascii_case(&b'N') {
                return Err(MaskError::MaskedMismatch(format!(
                    "contig {i} position {}: the base {:?} became {:?}, but a mask only writes N",
                    p + 1,
                    *x as char,
                    *y as char
                )));
            }
            bits.push(changed);
        }
        out.push(bits);
    }
    Ok(out)
}

/// Read counts at one pileup position (one assembly base).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ReadCounts {
    /// Every read, deletions included, any base quality (the mask's depth).
    pub depth: u64,
    /// Reads that carry the assembly base (`.` or `,`), any base quality.
    pub assembly_base: u64,
    /// Reads of base quality >= 20 that carry the assembly base.
    pub hq_assembly_base: u64,
    /// Reads of base quality >= 20 that carry another base (deletions and
    /// reference skips not counted).
    pub hq_other: u64,
}

impl ReadCounts {
    /// SPEC 7.2: depth under 10 masks the base.
    pub fn low_depth(&self) -> bool {
        self.depth < MIN_DEPTH
    }

    /// SPEC 7.2: under 90% of the reads carry the assembly base (exact integer test).
    pub fn disagrees(&self) -> bool {
        10 * self.assembly_base < 9 * self.depth
    }

    /// Reads of base quality >= 20, deletions not counted (mixture depth).
    pub fn hq_depth(&self) -> u64 {
        self.hq_assembly_base + self.hq_other
    }

    /// Record 0017: tested for mixture.
    pub fn tested(&self) -> bool {
        self.hq_depth() >= MIXTURE_MIN_DEPTH
    }

    /// Record 0017: tested, and 0.20 <= other / (assembly + other) <= 0.80 (exact).
    pub fn mixed(&self) -> bool {
        let total = self.hq_depth();
        self.tested() && 5 * self.hq_other >= total && 5 * self.hq_other <= 4 * total
    }
}

/// Count the reads of one pileup position from its bases and quality columns.
///
/// Read start marks (`^` and one mapping-quality character), read end marks (`$`)
/// and insertion or deletion marks (`+3ACG`, `-2TT`) are not reads. Every other
/// character is one read with one base quality (Phred + 33): `.` and `,` carry
/// the assembly base, `*` and `#` are deletions, `>` and `<` are reference
/// skips (both count in the mask's depth, not in the mixture test), anything
/// else is another base.
pub fn count_reads(bases: &[u8], quals: &[u8]) -> Result<ReadCounts, String> {
    let mut c = ReadCounts::default();
    let mut i = 0;
    let mut q = 0;
    while i < bases.len() {
        match bases[i] {
            b'^' => {
                if i + 1 >= bases.len() {
                    return Err("read start mark '^' without its mapping quality".into());
                }
                i += 2;
            }
            b'$' => i += 1,
            b'+' | b'-' => {
                let start = i + 1;
                let mut j = start;
                while j < bases.len() && bases[j].is_ascii_digit() {
                    j += 1;
                }
                let len: usize = std::str::from_utf8(&bases[start..j])
                    .ok()
                    .and_then(|s| s.parse().ok())
                    .ok_or("insertion or deletion mark without a length")?;
                i = j
                    .checked_add(len)
                    .filter(|&end| end <= bases.len())
                    .ok_or("insertion or deletion mark longer than the bases column")?;
            }
            b => {
                let qual = *quals
                    .get(q)
                    .ok_or("fewer base qualities than reads in the bases column")?;
                if qual < 33 {
                    return Err(format!("base quality character {qual:#04x} below '!'"));
                }
                q += 1;
                i += 1;
                c.depth += 1;
                let hq = qual - 33 >= MIXTURE_MIN_BASE_QUALITY;
                match b {
                    b'.' | b',' => {
                        c.assembly_base += 1;
                        if hq {
                            c.hq_assembly_base += 1;
                        }
                    }
                    b'*' | b'#' | b'>' | b'<' => {}
                    _ => {
                        if hq {
                            c.hq_other += 1;
                        }
                    }
                }
            }
        }
    }
    if q != quals.len() {
        return Err("more base qualities than reads in the bases column".into());
    }
    Ok(c)
}

/// Counts of one mask run; the mask report is made from these.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct MaskCounts {
    pub bases: u64,
    pub masked_low_depth: u64,
    pub masked_disagree: u64,
    /// Positions the pileup did not list; masked and counted as low depth.
    pub not_in_pileup: u64,
    pub tested: u64,
    pub mixed: u64,
    /// Tested positions whose assembly base is not A, C, G or T.
    pub tested_non_acgt: u64,
    /// Number of tested positions at each mixture depth (for the median).
    pub tested_depths: BTreeMap<u64, u64>,
}

impl MaskCounts {
    pub fn masked(&self) -> u64 {
        self.masked_low_depth + self.masked_disagree
    }

    /// Mixed positions per Mb of tested positions; None when no position was tested.
    pub fn mixed_per_mb(&self) -> Option<f64> {
        (self.tested > 0).then(|| self.mixed as f64 * 1_000_000.0 / self.tested as f64)
    }

    /// Lower median of the mixture depth over tested positions (the value at rank
    /// ceil(tested / 2)); None when no position was tested. Detection of a minor
    /// strain depends on depth, so the report gives it with the count.
    pub fn median_tested_depth(&self) -> Option<u64> {
        let rank = self.tested.div_ceil(2);
        let mut seen = 0;
        for (&depth, &count) in &self.tested_depths {
            seen += count;
            if seen >= rank && rank > 0 {
                return Some(depth);
            }
        }
        None
    }
}

/// One contig of the masked assembly: its name (first word of the header) and
/// its bases in uppercase, N where masked.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MaskedContig {
    pub name: String,
    pub seq: Vec<u8>,
}

fn open_text(path: &Path) -> Result<Box<dyn BufRead>, CastIoError> {
    let io = |source| CastIoError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut file = BufReader::new(File::open(path).map_err(io)?);
    let is_gzip = file.fill_buf().map_err(io)?.starts_with(&[0x1f, 0x8b]);
    Ok(if is_gzip {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    })
}

/// Mask the assembly with the pileup read from `pileup` (`path` is for messages).
///
/// `assembly` is the assembly's path, also for messages only.
pub fn mask_assembly(
    contigs: Vec<(String, Vec<u8>)>,
    assembly: &Path,
    pileup: impl BufRead,
    path: &Path,
) -> Result<(Vec<MaskedContig>, MaskCounts), MaskError> {
    let err = |line: usize, reason: String| MaskError::Pileup {
        path: path.to_path_buf(),
        line,
        reason,
    };
    let mut index: HashMap<String, usize> = HashMap::new();
    let mut out: Vec<MaskedContig> = Vec::with_capacity(contigs.len());
    let mut seen: Vec<Vec<bool>> = Vec::with_capacity(contigs.len());
    for (name, seq) in contigs {
        if index.insert(name.clone(), out.len()).is_some() {
            return Err(MaskError::DuplicateContig {
                path: assembly.to_path_buf(),
                name,
            });
        }
        seen.push(vec![false; seq.len()]);
        out.push(MaskedContig {
            name,
            seq: seq.to_ascii_uppercase(),
        });
    }
    let mut counts = MaskCounts::default();
    let mut lines = 0u64;
    for (i, line) in pileup.split(b'\n').enumerate() {
        let n = i + 1;
        let line = line.map_err(|source| {
            MaskError::Io(CastIoError::ReadLine {
                path: path.to_path_buf(),
                line: n,
                source,
            })
        })?;
        let line = line.strip_suffix(b"\r").unwrap_or(&line);
        if line.is_empty() {
            continue;
        }
        lines += 1;
        let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if cols.len() != 6 {
            return Err(err(
                n,
                format!(
                    "{} columns; expected 6 (contig, position, base, depth, bases, qualities) \
                     from samtools mpileup on one BAM",
                    cols.len()
                ),
            ));
        }
        let name = String::from_utf8_lossy(cols[0]);
        let &c = index
            .get(name.as_ref())
            .ok_or_else(|| err(n, format!("contig {name:?} is not in the assembly")))?;
        let pos: usize = std::str::from_utf8(cols[1])
            .ok()
            .and_then(|s| s.parse().ok())
            .filter(|&p| p >= 1)
            .ok_or_else(|| err(n, "position is not a whole number of 1 or more".into()))?;
        let len = out[c].seq.len();
        if pos > len {
            return Err(err(
                n,
                format!("{name} position {pos} is past the contig end ({len} bases)"),
            ));
        }
        let pos0 = pos - 1;
        if seen[c][pos0] {
            return Err(err(n, format!("{name} position {pos} occurs twice")));
        }
        seen[c][pos0] = true;
        let asm = out[c].seq[pos0];
        let piled = cols[2].to_ascii_uppercase();
        let base_ok = match piled.as_slice() {
            // At a position with no reads, samtools 1.19.2 `mpileup -a` can
            // write N or another base than the assembly's (issue 84: contig
            // ends of GCA_006632225.1 and GCA_008050695.1). Such a position is
            // masked for depth below, so its base column is not checked.
            [_] if cols[3] == b"0" => true,
            [b] => *b == asm || (*b == b'N' && !matches!(asm, b'A' | b'C' | b'G' | b'T')),
            _ => false,
        };
        if !base_ok {
            return Err(err(
                n,
                format!(
                    "{name} position {pos}: the pileup base is {:?} but the assembly base is {:?}; \
                     the pileup was made against another assembly",
                    String::from_utf8_lossy(cols[2]),
                    asm as char
                ),
            ));
        }
        let at = |r: String| err(n, format!("{name} position {pos}: {r}"));
        let depth: u64 = std::str::from_utf8(cols[3])
            .ok()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| at("depth column is not a whole number".into()))?;
        let reads = if depth == 0 {
            if !matches!(cols[4], b"" | b"*") || !matches!(cols[5], b"" | b"*") {
                return Err(at(
                    "depth 0 but the bases or qualities column is not empty".into()
                ));
            }
            ReadCounts::default()
        } else {
            count_reads(cols[4], cols[5]).map_err(at)?
        };
        if reads.depth != depth {
            return Err(at(format!(
                "the depth column says {depth} but the bases column holds {} reads; \
                 the line is not samtools mpileup -Q 0 text, or is cut",
                reads.depth
            )));
        }
        if reads.tested() {
            counts.tested += 1;
            *counts.tested_depths.entry(reads.hq_depth()).or_insert(0) += 1;
            if !matches!(asm, b'A' | b'C' | b'G' | b'T') {
                counts.tested_non_acgt += 1;
            }
        }
        if reads.mixed() {
            counts.mixed += 1;
        }
        if reads.low_depth() {
            counts.masked_low_depth += 1;
            out[c].seq[pos0] = b'N';
        } else if reads.disagrees() {
            counts.masked_disagree += 1;
            out[c].seq[pos0] = b'N';
        }
    }
    if lines == 0 {
        return Err(MaskError::EmptyPileup {
            path: path.to_path_buf(),
        });
    }
    for (contig, seen) in out.iter_mut().zip(&seen) {
        counts.bases += contig.seq.len() as u64;
        for (b, &s) in contig.seq.iter_mut().zip(seen) {
            if !s {
                *b = b'N';
                counts.not_in_pileup += 1;
                counts.masked_low_depth += 1;
            }
        }
    }
    Ok((out, counts))
}

/// Inputs of `cast mask`.
pub struct Options<'a> {
    pub assembly: &'a Path,
    pub pileup: &'a Path,
    pub output: &'a Path,
    pub report: &'a Path,
    /// Mixed positions per Mb of tested positions above which the flag is set.
    pub mixture_limit_per_mb: Option<f64>,
    pub bwa_version: Option<&'a str>,
    pub samtools_version: Option<&'a str>,
}

/// Result of `cast mask`.
#[derive(Debug, Clone)]
pub struct Summary {
    pub counts: MaskCounts,
    /// `mixed` when mixed positions per Mb are above the limit, or the read
    /// support is low ([`low_read_support`]); else empty.
    pub flag: &'static str,
}

/// The flag for these counts, given a limit: `mixed` when the read support is
/// low ([`low_read_support`]: tested x 2 < bases, so also a genome with no
/// tested position), or when mixed positions per Mb are above the limit
/// (mixed x 1,000,000 > limit x tested, on the unrounded values). No limit: no
/// flag.
pub fn flag(counts: &MaskCounts, limit_per_mb: Option<f64>) -> &'static str {
    match limit_per_mb {
        Some(_) if low_read_support(counts) => "mixed",
        Some(limit)
            if counts.tested > 0
                && counts.mixed as f64 * 1_000_000.0 > limit * counts.tested as f64 =>
        {
            "mixed"
        }
        _ => "",
    }
}

/// Low read support (record 0017, issue 84): fewer than half of the
/// assembly's bases are tested positions. A count of mixed positions from
/// such a small, depth-biased part of the genome does not rule a mixture out
/// (on real reads, 5 of 906 genomes; they held the top TB and pneumococcus
/// counts), so the genome is flagged `mixed` like one over the limit.
/// Whole numbers only: tested x 2 < bases.
pub fn low_read_support(counts: &MaskCounts) -> bool {
    counts.tested.saturating_mul(2) < counts.bases
}

/// Refuse an output path that is an input or the other output.
fn check_paths(o: &Options) -> Result<(), MaskError> {
    let same = |a: &Path, b: &Path| {
        a == b || matches!((a.canonicalize(), b.canonicalize()), (Ok(x), Ok(y)) if x == y)
    };
    for (out, others) in [
        (o.output, [o.assembly, o.pileup, o.report]),
        (o.report, [o.assembly, o.pileup, o.output]),
    ] {
        for other in others {
            if same(out, other) {
                return Err(MaskError::SamePath {
                    out: out.to_path_buf(),
                    other: other.to_path_buf(),
                });
            }
        }
    }
    Ok(())
}

/// Run `cast mask`: write the masked FASTA and the mask report.
pub fn run(o: &Options) -> Result<Summary, MaskError> {
    let limit = match o.mixture_limit_per_mb {
        // + 0.0 turns -0 into 0, so the report never says -0.
        Some(l) if l.is_finite() && l >= 0.0 => Some(l + 0.0),
        Some(l) => return Err(MaskError::BadLimit(l)),
        None => None,
    };
    check_paths(o)?;
    let contigs: Vec<(String, Vec<u8>)> = read_assembly(o.assembly)?
        .into_iter()
        .map(|c| (c.name, c.seq))
        .collect();
    let (masked, counts) = mask_assembly(contigs, o.assembly, open_text(o.pileup)?, o.pileup)?;
    let flag = flag(&counts, limit);
    write_fasta(o.output, &masked)?;
    write_report(o, limit, &counts, flag)?;
    Ok(Summary { counts, flag })
}

fn create(path: &Path) -> Result<BufWriter<File>, CastIoError> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|source| CastIoError::Io {
            path: path.to_path_buf(),
            source,
        })
}

/// FASTA as `mask.py` writes it: header = contig name, 80 bases a line.
fn write_fasta(path: &Path, contigs: &[MaskedContig]) -> Result<(), CastIoError> {
    let io = |source| CastIoError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut w = create(path)?;
    for c in contigs {
        writeln!(w, ">{}", c.name).map_err(io)?;
        for chunk in c.seq.chunks(80) {
            w.write_all(chunk).map_err(io)?;
            w.write_all(b"\n").map_err(io)?;
        }
    }
    w.flush().map_err(io)
}

fn write_report(
    o: &Options,
    limit: Option<f64>,
    c: &MaskCounts,
    flag: &str,
) -> Result<(), CastIoError> {
    let io = |source| CastIoError::Io {
        path: o.report.to_path_buf(),
        source,
    };
    let na = |v: Option<String>| v.unwrap_or_else(|| "NA".into());
    let values = [
        crate::SPEC_VERSION.to_string(),
        c.bases.to_string(),
        (c.bases - c.masked()).to_string(),
        c.masked().to_string(),
        c.masked_low_depth.to_string(),
        c.masked_disagree.to_string(),
        c.not_in_pileup.to_string(),
        c.tested.to_string(),
        na(c.median_tested_depth().map(|v| v.to_string())),
        c.mixed.to_string(),
        na(c.mixed_per_mb().map(|v| format!("{v:.3}"))),
        c.tested_non_acgt.to_string(),
        na(limit.map(|v| v.to_string())),
        flag.to_string(),
        na(o.bwa_version.map(clean_field)),
        na(o.samtools_version.map(clean_field)),
    ];
    let mut w = create(o.report)?;
    writeln!(w, "{REPORT_MAGIC}").map_err(io)?;
    writeln!(w, "{}", REPORT_COLUMNS.join("\t")).map_err(io)?;
    writeln!(w, "{}", values.join("\t")).map_err(io)?;
    w.flush().map_err(io)
}

/// A version string as given, with tabs and line ends made spaces so the TSV stays whole.
fn clean_field(s: &str) -> String {
    s.chars()
        .map(|ch| {
            if matches!(ch, '\t' | '\n' | '\r') {
                ' '
            } else {
                ch
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use proptest::prelude::*;

    fn col(bases: &str, quals: &str) -> ReadCounts {
        count_reads(bases.as_bytes(), quals.as_bytes()).unwrap()
    }

    fn mask_text(
        contigs: Vec<(String, Vec<u8>)>,
        p: &str,
    ) -> Result<(Vec<MaskedContig>, MaskCounts), MaskError> {
        mask_assembly(contigs, Path::new("a"), p.as_bytes(), Path::new("p"))
    }

    #[test]
    fn marks_are_not_reads() {
        // ^ with mapping-quality characters that look like marks, $ ends, indels
        // with a two-digit length.
        let c = col("^$.^+,^^.$.+12ACGTACGTACGT,-2aaT", "??????");
        // Reads: . , . . , T (the 12 inserted bases and "aa" are not reads).
        assert_eq!(c.depth, 6);
        assert_eq!(c.assembly_base, 5);
        assert_eq!(c.hq_other, 1);
    }

    #[test]
    fn deletions_and_skips_count_in_depth_not_in_mixture() {
        let c = col("..**#><", "???????");
        assert_eq!(c.depth, 7);
        assert_eq!(c.assembly_base, 2);
        assert_eq!(c.hq_depth(), 2);
    }

    #[test]
    fn malformed_columns_are_refused() {
        assert!(count_reads(b"..", b"?").is_err());
        assert!(count_reads(b".", b"??").is_err());
        assert!(count_reads(b".+3AC", b"?").is_err());
        assert!(count_reads(b".+A", b"?").is_err());
        assert!(count_reads(b"^", b"").is_err());
        // A length that would overflow, and one with too many digits to parse.
        assert!(count_reads(b".+18446744073709551615A", b"?").is_err());
        assert!(count_reads(b".+123456789012345678901234567890A", b"?").is_err());
    }

    fn asm() -> Vec<(String, Vec<u8>)> {
        vec![("c".into(), b"ACGT".to_vec())]
    }

    #[test]
    fn positions_missing_from_the_pileup_are_masked() {
        let p = "c\t1\tA\t10\t..........\t??????????\nc\t3\tG\t10\t..........\t??????????\n";
        let (m, counts) = mask_text(asm(), p).unwrap();
        assert_eq!(m[0].seq, b"ANGN");
        assert_eq!(counts.not_in_pileup, 2);
        assert_eq!(counts.masked_low_depth, 2);
    }

    #[test]
    fn base_column_at_zero_depth_is_not_checked() {
        // samtools 1.19.2 `mpileup -a` can write N, or a base other than the
        // assembly's, at positions with no reads (seen at contig ends of
        // GCA_006632225.1 and GCA_008050695.1, issue 84). Such a position is
        // masked for depth; it is not a sign that the pileup was made against
        // another assembly.
        let p = "c\t1\tA\t10\t..........\t??????????\nc\t2\tN\t0\t*\t*\nc\t3\tT\t0\t*\t*\n";
        let (m, counts) = mask_text(asm(), p).unwrap();
        assert_eq!(m[0].seq, b"ANNN");
        assert_eq!(counts.masked_low_depth, 3);
        // With reads, an N against an A, C, G or T base is still refused.
        let p = "c\t2\tN\t10\t..........\t??????????\n";
        assert!(mask_text(asm(), p).is_err());
    }

    #[test]
    fn crlf_and_empty_lines_are_read() {
        let p = "c\t1\tA\t10\t..........\t??????????\r\n\nc\t2\tC\t0\t*\t*";
        let (m, _) = mask_text(asm(), p).unwrap();
        assert_eq!(m[0].seq, b"ANNN");
    }

    #[test]
    fn bad_pileups_are_refused() {
        for p in [
            "",                                     // no lines
            "x\t1\tA\t0\t*\t*\n",                   // unknown contig
            "c\t5\tA\t0\t*\t*\n",                   // past the end
            "c\t0\tA\t0\t*\t*\n",                   // not 1-based
            "c\t1\tA\t0\t*\t*\nc\t1\tA\t0\t*\t*\n", // twice
            "c\t1\tC\t1\t.\t?\n",                   // other assembly (checked where reads are)
            "c\t1\tA\t0\t*\t*\t0\t*\t*\n",          // two BAMs
            "c\t1\tA\t0\t*\n",                      // too few columns
            "c\t1\tA\t3\t..\t??\n",                 // depth column disagrees
            "c\t1\tA\t0\t.\t?\n",                   // depth 0 with a read
            "c\t1\tA\tx\t.\t?\n",                   // depth not a number
        ] {
            assert!(mask_text(asm(), p).is_err(), "{p:?}");
        }
        let two = vec![("c".into(), b"A".to_vec()), ("c".into(), b"C".to_vec())];
        assert!(matches!(
            mask_text(two, "c\t1\tA\t0\t*\t*\n"),
            Err(MaskError::DuplicateContig { .. })
        ));
    }

    #[test]
    fn errors_name_the_contig_and_position() {
        let e = mask_text(asm(), "c\t2\tC\t3\t..\t??\n")
            .unwrap_err()
            .to_string();
        assert!(e.contains("line 1") && e.contains("c position 2"), "{e}");
    }

    #[test]
    fn ambiguous_assembly_base_matches_pileup_n() {
        let a = vec![("c".into(), b"AR".to_vec())];
        assert!(mask_text(a.clone(), "c\t2\tN\t0\t*\t*\n").is_ok());
        assert!(mask_text(a.clone(), "c\t2\tR\t0\t*\t*\n").is_ok());
        // Every read is "another base" at an R, so it is never mixed, but counted.
        let p = format!("c\t2\tN\t20\t{}\t{}\n", "AG".repeat(10), "?".repeat(20));
        let (_, counts) = mask_text(a, &p).unwrap();
        assert_eq!(
            (counts.tested, counts.mixed, counts.tested_non_acgt),
            (1, 0, 1)
        );
    }

    #[test]
    fn median_is_the_lower_middle() {
        let mut c = MaskCounts::default();
        assert_eq!(c.median_tested_depth(), None);
        for d in [20, 30, 40, 50] {
            c.tested += 1;
            *c.tested_depths.entry(d).or_insert(0) += 1;
        }
        assert_eq!(c.median_tested_depth(), Some(30));
        c.tested += 1;
        *c.tested_depths.entry(60).or_insert(0) += 1;
        assert_eq!(c.median_tested_depth(), Some(40));
    }

    #[test]
    fn flag_needs_a_limit_and_a_tested_position() {
        let c = MaskCounts {
            tested: 4,
            mixed: 1,
            ..Default::default()
        };
        assert_eq!(flag(&c, None), "");
        assert_eq!(flag(&c, Some(250_000.0)), "");
        assert_eq!(flag(&c, Some(249_999.0)), "mixed");
        assert_eq!(flag(&MaskCounts::default(), Some(0.0)), "");
    }

    #[test]
    fn low_read_support_is_flagged_mixed() {
        // 4 of 8 bases tested: half, not fewer than half.
        let half = MaskCounts {
            bases: 8,
            tested: 4,
            ..Default::default()
        };
        assert!(!low_read_support(&half));
        assert_eq!(flag(&half, Some(1_000_000.0)), "");
        // 3 of 7: fewer than half, flagged with no mixed position.
        let low = MaskCounts {
            bases: 7,
            tested: 3,
            ..Default::default()
        };
        assert!(low_read_support(&low));
        assert_eq!(flag(&low, Some(1_000_000.0)), "mixed");
        // No limit (a species not yet calibrated): no flag at all.
        assert_eq!(flag(&low, None), "");
        // Nothing tested in a genome with bases: flagged.
        let none = MaskCounts {
            bases: 10,
            ..Default::default()
        };
        assert_eq!(flag(&none, Some(0.0)), "mixed");
    }

    /// One read: (kind 0 = assembly base, 1 = other base, 2 = deletion '*',
    /// 3 = deletion '#', 4 = reference skip, quality, start mark with this
    /// mapping-quality character, end mark, indel length after it, indel sign).
    fn read() -> impl Strategy<Value = (u8, u8, Option<u8>, bool, usize, bool)> {
        (
            0u8..5,
            0u8..42,
            prop::option::of(33u8..127),
            any::<bool>(),
            0usize..13,
            any::<bool>(),
        )
    }

    proptest! {
        /// Counts from the written column equal counts from the reads, and the
        /// mask and mixture decisions follow the rules with real numbers.
        #[test]
        fn counts_match_the_reads(reads in prop::collection::vec(read(), 0..60)) {
            let mut bases = String::new();
            let mut quals = String::new();
            for &(kind, q, start, end, indel, plus) in &reads {
                if let Some(m) = start { bases.push('^'); bases.push(m as char); }
                bases.push(match kind { 0 => '.', 1 => 'g', 2 => '*', 3 => '#', _ => '>' });
                if indel > 0 {
                    let seq: String = "ACGTN".chars().cycle().take(indel).collect();
                    bases.push_str(&format!("{}{indel}{seq}", if plus { '+' } else { '-' }));
                }
                if end { bases.push('$'); }
                quals.push((q + 33) as char);
            }
            let c = count_reads(bases.as_bytes(), quals.as_bytes()).unwrap();
            let depth = reads.len() as f64;
            let asm = reads.iter().filter(|r| r.0 == 0).count() as f64;
            let hq_a = reads.iter().filter(|r| r.0 == 0 && r.1 >= 20).count() as f64;
            let hq_o = reads.iter().filter(|r| r.0 == 1 && r.1 >= 20).count() as f64;
            prop_assert_eq!(c.depth as f64, depth);
            prop_assert_eq!(c.low_depth(), depth < 10.0);
            if depth > 0.0 {
                prop_assert_eq!(c.disagrees(), asm / depth < 0.9);
            }
            let t = hq_a + hq_o;
            prop_assert_eq!(c.tested(), t >= 20.0);
            if t > 0.0 {
                let f = hq_o / t;
                prop_assert_eq!(c.mixed(), t >= 20.0 && (0.2..=0.8).contains(&f));
            }
        }

        /// Rule 5 on random contigs and pileups: names and lengths kept, each base
        /// is N or the uppercase input base, and the counts add up.
        #[test]
        fn mask_conserves_bases(
            seqs in prop::collection::vec(prop::collection::vec(prop::sample::select(b"ACGTacgtNR".to_vec()), 1..30), 1..4),
            cover in prop::collection::vec((any::<bool>(), 0usize..25, 0usize..25), 0..120),
        ) {
            let contigs: Vec<(String, Vec<u8>)> = seqs
                .iter()
                .enumerate()
                .map(|(i, s)| (format!("c{i}"), s.clone()))
                .collect();
            let mut p = String::new();
            let mut k = 0;
            for (ci, s) in seqs.iter().enumerate() {
                for (i, &b) in s.iter().enumerate() {
                    if cover.is_empty() { continue; }
                    let (listed, same, other) = cover[k % cover.len()];
                    k += 1;
                    if !listed { continue; }
                    let up = b.to_ascii_uppercase();
                    let refc = if matches!(up, b'A' | b'C' | b'G' | b'T') { up as char } else { 'N' };
                    let reads = format!("{}{}", ".".repeat(same), "t".repeat(other));
                    if reads.is_empty() {
                        p.push_str(&format!("c{ci}\t{}\t{refc}\t0\t*\t*\n", i + 1));
                    } else {
                        p.push_str(&format!("c{ci}\t{}\t{refc}\t{}\t{reads}\t{}\n", i + 1, same + other, "?".repeat(same + other)));
                    }
                }
            }
            match mask_text(contigs.clone(), &p) {
                Err(MaskError::EmptyPileup { .. }) => prop_assert!(p.is_empty()),
                Err(e) => prop_assert!(false, "{e}"),
                Ok((m, c)) => {
                    prop_assert_eq!(m.len(), contigs.len());
                    let mut n_masked = 0u64;
                    for (out, (name, seq)) in m.iter().zip(&contigs) {
                        prop_assert_eq!(&out.name, name);
                        prop_assert_eq!(out.seq.len(), seq.len());
                        for (&o, &i) in out.seq.iter().zip(seq) {
                            prop_assert!(o == b'N' || o == i.to_ascii_uppercase());
                            if o == b'N' && !i.eq_ignore_ascii_case(&b'N') { n_masked += 1; }
                        }
                    }
                    let total: u64 = contigs.iter().map(|c| c.1.len() as u64).sum();
                    prop_assert_eq!(c.bases, total);
                    prop_assert_eq!(c.masked(), c.masked_low_depth + c.masked_disagree);
                    prop_assert!(c.masked() <= c.bases);
                    // Every changed base was masked (input N can also be counted).
                    prop_assert!(n_masked <= c.masked());
                    prop_assert!(c.mixed <= c.tested);
                }
            }
        }
    }

    fn contig(name: &str, seq: &str) -> crate::io::Contig {
        crate::io::Contig {
            name: name.into(),
            seq: seq.as_bytes().to_vec(),
        }
    }

    #[test]
    fn removed_bases_are_the_bases_the_mask_turned_to_n() {
        let a = [contig("c", "ACGTNacgt")];
        let m = [contig("c", "ANGTNacNt")];
        let r = removed_bases(&a, &m).unwrap();
        // Position 2 (C to N) and 8 (g to N). The assembly's own N is not a mask.
        assert_eq!(
            r[0],
            vec![false, true, false, false, false, false, false, true, false]
        );
    }

    #[test]
    fn a_masked_file_of_another_assembly_is_refused() {
        let a = [contig("c", "ACGT")];
        assert!(removed_bases(&a, &[contig("d", "ACGT")]).is_err());
        assert!(removed_bases(&a, &[contig("c", "ACG")]).is_err());
        assert!(removed_bases(&a, &[]).is_err());
        // A base that changed to something other than N is not a mask.
        assert!(removed_bases(&a, &[contig("c", "ACGA")]).is_err());
    }
}
