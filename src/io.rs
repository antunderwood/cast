//! Reading assemblies, and the profile file (record 0010).
//!
//! Profile file layout, all integers little-endian:
//!
//! ```text
//! hashed part (the profile hash is SHA-256 of exactly these bytes)
//!   8 bytes   "CASTPROF"
//!   1 byte    length L of the spec version string
//!   L bytes   spec version, ASCII, for example "cast:1-dev.1"
//!   1 byte    k
//!   1 byte    input type: 0 = assembly, 1 = reads
//!   8 bytes   site count S (u64)
//!   S x 8     (site_id << 2) | allele code (A=0, C=1, G=2, T=3), u64, ascending
//! positions part (not hashed)
//!   8 bytes   "CASTPOS1"
//!   8 bytes   site count S again (u64)
//!   S x 8     contig index (u32), then 0-based site offset in that contig (u32)
//! ```

use crate::profile::{InputType, Profile, Site, SitePosition};
use flate2::read::MultiGzDecoder;
use sha2::{Digest, Sha256};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};
use thiserror::Error;

const MAGIC: &[u8; 8] = b"CASTPROF";
const POS_MAGIC: &[u8; 8] = b"CASTPOS1";

#[derive(Debug, Error)]
pub enum CastIoError {
    #[error("{path}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}, line {line}")]
    ReadLine {
        path: PathBuf,
        line: usize,
        #[source]
        source: std::io::Error,
    },
    #[error("{path}, line {line}: sequence before the first '>' header")]
    SequenceBeforeHeader { path: PathBuf, line: usize },
    #[error("{path}: no FASTA records")]
    NoRecords { path: PathBuf },
    #[error("{path}: not a CAST profile file: {reason}")]
    BadProfile { path: PathBuf, reason: String },
    /// A profile of a spec version that this build does not know. Comparing it
    /// would coerce one version into another (SPEC 1), so it is refused on read.
    #[error(
        "{path}: spec version {found:?} is not supported by this build (supported: {supported}). \
         Profiles of different spec versions cannot be compared or converted: profile both \
         assemblies again with one CAST build"
    )]
    UnsupportedSpecVersion {
        path: PathBuf,
        found: String,
        supported: String,
    },
}

/// One FASTA record. The sequence keeps its case and any non-ACGT characters;
/// the profile code decides what they mean.
#[derive(Debug, Clone)]
pub struct Contig {
    pub name: String,
    pub seq: Vec<u8>,
}

fn io_err(path: &Path) -> impl Fn(std::io::Error) -> CastIoError + '_ {
    move |source| CastIoError::Io {
        path: path.to_path_buf(),
        source,
    }
}

/// Read a FASTA assembly, plain or gzip (detected from the first two bytes).
/// Line ends may be LF or CRLF. Every other character is kept as it is.
pub fn read_assembly(path: &Path) -> Result<Vec<Contig>, CastIoError> {
    let mut file = BufReader::new(File::open(path).map_err(io_err(path))?);
    let is_gzip = file
        .fill_buf()
        .map_err(io_err(path))?
        .starts_with(&[0x1f, 0x8b]);
    let reader: Box<dyn BufRead> = if is_gzip {
        Box::new(BufReader::new(MultiGzDecoder::new(file)))
    } else {
        Box::new(file)
    };
    let mut contigs: Vec<Contig> = Vec::new();
    for (i, line) in reader.split(b'\n').enumerate() {
        let line = line.map_err(|source| CastIoError::ReadLine {
            path: path.to_path_buf(),
            line: i + 1,
            source,
        })?;
        let line = line.trim_ascii();
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            let name = String::from_utf8_lossy(&line[1..]);
            let name = name.split_whitespace().next().unwrap_or("").to_string();
            contigs.push(Contig {
                name,
                seq: Vec::new(),
            });
        } else {
            match contigs.last_mut() {
                Some(c) => c.seq.extend_from_slice(line),
                None => {
                    return Err(CastIoError::SequenceBeforeHeader {
                        path: path.to_path_buf(),
                        line: i + 1,
                    })
                }
            }
        }
    }
    if contigs.is_empty() {
        return Err(CastIoError::NoRecords {
            path: path.to_path_buf(),
        });
    }
    Ok(contigs)
}

/// The hashed part of the profile file (record 0010).
pub fn hashed_bytes(p: &Profile) -> Vec<u8> {
    let v = p.spec_version.as_bytes();
    let mut b = Vec::with_capacity(8 + 1 + v.len() + 2 + 8 + 8 * p.sites.len());
    b.extend_from_slice(MAGIC);
    b.push(v.len() as u8);
    b.extend_from_slice(v);
    b.push(p.k);
    b.push(p.input_type as u8);
    b.extend_from_slice(&(p.sites.len() as u64).to_le_bytes());
    for s in &p.sites {
        let code = match s.allele {
            b'A' => 0u64,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            other => unreachable!("allele {other} is not A, C, G or T"),
        };
        b.extend_from_slice(&((s.id << 2) | code).to_le_bytes());
    }
    b
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|x| format!("{x:02x}")).collect()
}

/// SHA-256 of the hashed part, lowercase hex.
pub fn profile_hash(p: &Profile) -> String {
    hex(&Sha256::digest(hashed_bytes(p)))
}

/// Write a profile file. Returns the profile hash.
///
/// The file is written under a temporary name beside `path` and then renamed, so
/// an interrupted run never leaves a half-written profile at `path`.
pub fn write_profile(path: &Path, p: &Profile) -> Result<String, CastIoError> {
    let hashed = hashed_bytes(p);
    let mut tmp_name = path.file_name().unwrap_or_default().to_os_string();
    tmp_name.push(format!(".tmp{}", std::process::id()));
    let tmp = path.with_file_name(tmp_name);
    let write = || -> std::io::Result<()> {
        let mut f = BufWriter::new(File::create(&tmp)?);
        f.write_all(&hashed)?;
        f.write_all(POS_MAGIC)?;
        f.write_all(&(p.positions.len() as u64).to_le_bytes())?;
        for pos in &p.positions {
            f.write_all(&pos.contig.to_le_bytes())?;
            f.write_all(&pos.offset.to_le_bytes())?;
        }
        f.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        std::fs::rename(&tmp, path)
    };
    if let Err(source) = write() {
        let _ = std::fs::remove_file(&tmp);
        return Err(CastIoError::Io {
            path: path.to_path_buf(),
            source,
        });
    }
    Ok(hex(&Sha256::digest(&hashed)))
}

/// Spec versions whose profiles this build can read and compare (SPEC 1).
const SUPPORTED_SPEC_VERSIONS: &[&str] = &[crate::SPEC_VERSION];

/// Read a profile file and check its structure (record 0010). A profile whose
/// spec version this build does not support is refused (issue 27).
pub fn read_profile(path: &Path) -> Result<Profile, CastIoError> {
    read_profile_of(path, SUPPORTED_SPEC_VERSIONS)
}

/// [`read_profile`], but only a profile of one of the spec versions
/// `versions` is read: `cast name migrate` reads only profiles of the version
/// it migrates to (issue 87), which in test builds is a test-only version.
pub(crate) fn read_profile_of(path: &Path, versions: &[&str]) -> Result<Profile, CastIoError> {
    let bytes = std::fs::read(path).map_err(io_err(path))?;
    let bad = |reason: &str| CastIoError::BadProfile {
        path: path.to_path_buf(),
        reason: reason.to_string(),
    };
    let short = || bad("file is too short");
    let mut r = Cursor { b: &bytes, at: 0 };
    if r.take(8).ok_or_else(short)? != MAGIC {
        return Err(bad("first 8 bytes are not CASTPROF"));
    }
    let vlen = r.u8().ok_or_else(short)? as usize;
    let version = r.take(vlen).ok_or_else(short)?;
    if !version.is_ascii() {
        return Err(bad("spec version is not ASCII"));
    }
    let spec_version = String::from_utf8(version.to_vec()).expect("ASCII is UTF-8");
    if !versions.contains(&spec_version.as_str()) {
        return Err(CastIoError::UnsupportedSpecVersion {
            path: path.to_path_buf(),
            found: spec_version,
            supported: versions.join(", "),
        });
    }
    let k = r.u8().ok_or_else(short)?;
    if k % 2 == 0 || !(3..=31).contains(&k) {
        return Err(bad(&format!("k = {k}; k must be odd and from 3 to 31")));
    }
    let id_limit = 1u64 << (2 * (k as u32 - 1));
    let input_type = match r.u8().ok_or_else(short)? {
        0 => InputType::Assembly,
        1 => InputType::Reads,
        _ => return Err(bad("unknown input type")),
    };
    let n = r.u64().ok_or_else(short)?;
    // Both parts hold 8 bytes per site, and the positions part has a 16-byte header.
    let needed = usize::try_from(n)
        .ok()
        .and_then(|n| n.checked_mul(16))
        .and_then(|b| b.checked_add(16));
    if needed != Some(bytes.len() - r.at) {
        return Err(bad(&format!(
            "site count {n} does not fit the file size ({} bytes)",
            bytes.len()
        )));
    }
    let n = n as usize;
    let mut sites: Vec<Site> = Vec::with_capacity(n);
    for _ in 0..n {
        let x = r.u64().ok_or_else(short)?;
        let site = Site {
            id: x >> 2,
            allele: b"ACGT"[(x & 3) as usize],
        };
        if site.id >= id_limit {
            return Err(bad(&format!(
                "site identifier {} is too large for k = {k}",
                site.id
            )));
        }
        if sites.last().is_some_and(|prev| prev.id >= site.id) {
            return Err(bad("sites are not in strictly ascending order"));
        }
        sites.push(site);
    }
    if r.take(8).ok_or_else(short)? != POS_MAGIC {
        return Err(bad("positions part does not start with CASTPOS1"));
    }
    if r.u64().ok_or_else(short)? != n as u64 {
        return Err(bad("positions count differs from the site count"));
    }
    let mut positions = Vec::with_capacity(n);
    for _ in 0..n {
        let contig = r.u32().ok_or_else(short)?;
        let offset = r.u32().ok_or_else(short)?;
        positions.push(SitePosition { contig, offset });
    }
    Ok(Profile {
        spec_version,
        k,
        input_type,
        sites,
        positions,
        by_position: Default::default(),
    })
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let s = self.b.get(self.at..self.at.checked_add(n)?)?;
        self.at += n;
        Some(s)
    }
    fn u8(&mut self) -> Option<u8> {
        self.take(1).map(|s| s[0])
    }
    fn u32(&mut self) -> Option<u32> {
        self.take(4)
            .map(|s| u32::from_le_bytes(s.try_into().expect("4 bytes")))
    }
    fn u64(&mut self) -> Option<u64> {
        self.take(8)
            .map(|s| u64::from_le_bytes(s.try_into().expect("8 bytes")))
    }
}
