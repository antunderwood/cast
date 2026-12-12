//! Two-lab pilot: exact unfiltered CAST d and n by private set intersection
//! cardinality (PSI-CA). Research code, not part of cast. See README.md.
//!
//! Protocol (Diffie-Hellman PSI-CA, semi-honest; after De Cristofaro, Gasti and
//! Tsudik 2012). H maps an item to a Ristretto255 point. Lab A holds secret a,
//! lab B holds secret b. Two sets per lab: site ids, and (site id, allele) keys.
//!   round1 (A): send H(x)^a for each x of A, sorted.
//!   round2 (B): return (H(x)^a)^b for A's items, cut to 16 bytes and sorted
//!               (the sort hides which item is which), and send H(y)^b for B's
//!               items, sorted.
//!   finish (A): raise B's points to a, cut to 16 bytes, count the matches.
//! A learns n = |ids_A & ids_B| and s = |keys_A & keys_B|, so d = n - s.
//! B learns only the sizes of A's sets. The spec version is in H and in every
//! message; a mismatch is refused.
//!
//! Cached mode (faster per query): each lab blinds its own two sets once per
//! isolate, with a key kept for that isolate, and reuses them for every query.
//! A query then costs one re-blinding of the other lab's sets per lab, about
//! half the work of the three-step run. The price: the same blinded points go
//! to every partner, so partners can tell that two queries used the same
//! isolate, and replies to repeated queries can be compared. Rotate the key
//! (run prepare again) on a fixed schedule.
//!   psi_pilot prepare A.castp A.cache        (once per isolate and key period)
//!   psi_pilot query A.cache A2B.msg          (lab A: no curve work)
//!   psi_pilot answer B.cache A2B.msg B2A.msg PARTNER runs.tsv LIMIT  (lab B)
//!     Lab B answers at most LIMIT queries from PARTNER against this isolate.
//!     runs.tsv logs every answer; the check runs before any curve work.
//!     PARTNER is the name lab B gives the asking lab; it is not authenticated.
//!   psi_pilot finish-cached A.cache B2A.msg  (lab A: prints spec, n, d)
//!
//! Usage:
//!   psi_pilot round1 A.castp A.key A2B.msg
//!   psi_pilot round2 B.castp A2B.msg B2A.msg
//!   psi_pilot finish A.key B2A.msg
//!   psi_pilot plain A.castp B.castp        (plaintext d and n, for the check)
//! THREADS (environment) sets the threads; default 4.

use anyhow::{bail, Context, Result};
use curve25519_dalek::ristretto::{CompressedRistretto, RistrettoPoint};
use curve25519_dalek::scalar::Scalar;
use rand_core::OsRng;
use sha2::{Digest, Sha256, Sha512};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::time::Instant;

const MAGIC: &[u8; 8] = b"CASTPSI1";
const CUT: usize = 16;

fn threads() -> usize {
    std::env::var("THREADS")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(4)
}

/// Apply f to each element in parallel chunks; output order = input order.
fn par_map<T: Sync, U: Send>(xs: &[T], f: impl Fn(&T) -> U + Sync) -> Vec<U> {
    let t = threads().max(1);
    let chunk = xs.len().div_ceil(t).max(1);
    std::thread::scope(|s| {
        let hs: Vec<_> = xs
            .chunks(chunk)
            .map(|c| s.spawn(|| c.iter().map(&f).collect::<Vec<U>>()))
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

struct Sets {
    spec: String,
    ids: Vec<Vec<u8>>,
    keys: Vec<Vec<u8>>,
}

fn items(p: &Path) -> Result<Sets> {
    let pr = cast::read_profile(p).with_context(|| p.display().to_string())?;
    let spec = pr.spec_version().to_string();
    let dom = format!("CAST-PSI-pilot|{spec}|");
    let mut ids = Vec::with_capacity(pr.sites().len());
    let mut keys = Vec::with_capacity(pr.sites().len());
    for s in pr.sites() {
        let mut i = dom.as_bytes().to_vec();
        i.extend_from_slice(b"id|");
        i.extend_from_slice(&s.id.to_le_bytes());
        ids.push(i);
        let mut k = dom.as_bytes().to_vec();
        k.extend_from_slice(b"key|");
        k.extend_from_slice(&s.id.to_le_bytes());
        k.push(s.allele);
        keys.push(k);
    }
    Ok(Sets { spec, ids, keys })
}

fn blind_items(xs: &[Vec<u8>], k: &Scalar) -> Vec<[u8; 32]> {
    let mut v = par_map(xs, |x| {
        (RistrettoPoint::hash_from_bytes::<Sha512>(x) * k)
            .compress()
            .to_bytes()
    });
    v.sort_unstable();
    v
}

fn decompress(b: &[u8; 32]) -> RistrettoPoint {
    CompressedRistretto(*b)
        .decompress()
        .expect("not a Ristretto point")
}

fn reblind_cut(xs: &[[u8; 32]], k: &Scalar) -> Vec<[u8; CUT]> {
    let mut v = par_map(xs, |x| {
        let c = (decompress(x) * k).compress().to_bytes();
        let mut o = [0u8; CUT];
        o.copy_from_slice(&c[..CUT]);
        o
    });
    v.sort_unstable();
    v
}

fn count_common<T: Ord>(a: &[T], b: &[T]) -> u64 {
    let (mut i, mut j, mut n) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                n += 1;
                i += 1;
                j += 1;
            }
        }
    }
    n
}

// Message: MAGIC, spec (u32 length + bytes), then sections of (u64 count, u32 width, bytes).
struct Msg {
    spec: String,
    sections: Vec<(usize, Vec<u8>)>,
}

fn write_msg(p: &Path, m: &Msg) -> Result<u64> {
    let mut w = BufWriter::new(File::create(p)?);
    w.write_all(MAGIC)?;
    w.write_all(&(m.spec.len() as u32).to_le_bytes())?;
    w.write_all(m.spec.as_bytes())?;
    for (width, data) in &m.sections {
        w.write_all(&((data.len() / width) as u64).to_le_bytes())?;
        w.write_all(&(*width as u32).to_le_bytes())?;
        w.write_all(data)?;
    }
    w.flush()?;
    Ok(std::fs::metadata(p)?.len())
}

fn read_msg(p: &Path, n_sections: usize) -> Result<Msg> {
    let mut r = BufReader::new(File::open(p).with_context(|| p.display().to_string())?);
    let mut m = [0u8; 8];
    r.read_exact(&mut m)?;
    if &m != MAGIC {
        bail!("{}: not a CAST PSI pilot message", p.display());
    }
    let mut u4 = [0u8; 4];
    r.read_exact(&mut u4)?;
    let mut spec = vec![0u8; u32::from_le_bytes(u4) as usize];
    r.read_exact(&mut spec)?;
    let mut sections = Vec::new();
    for _ in 0..n_sections {
        let mut u8b = [0u8; 8];
        r.read_exact(&mut u8b)?;
        r.read_exact(&mut u4)?;
        let (n, width) = (
            u64::from_le_bytes(u8b) as usize,
            u32::from_le_bytes(u4) as usize,
        );
        let mut data = vec![0u8; n * width];
        r.read_exact(&mut data)?;
        sections.push((width, data));
    }
    Ok(Msg {
        spec: String::from_utf8(spec)?,
        sections,
    })
}

fn flat<const W: usize>(v: &[[u8; W]]) -> Vec<u8> {
    v.iter().flatten().copied().collect()
}

fn unflat<const W: usize>(s: &(usize, Vec<u8>)) -> Result<Vec<[u8; W]>> {
    if s.0 != W {
        bail!("section width {} where {} was expected", s.0, W);
    }
    Ok(s.1.chunks_exact(W).map(|c| c.try_into().unwrap()).collect())
}

fn cache_key(c: &Msg) -> Result<Scalar> {
    let kb: [u8; 32] = c.sections[0]
        .1
        .as_slice()
        .try_into()
        .map_err(|_| anyhow::anyhow!("bad cache file"))?;
    Option::<Scalar>::from(Scalar::from_canonical_bytes(kb)).context("bad key in cache file")
}

fn fingerprint(sections: &[(usize, Vec<u8>)]) -> String {
    let mut h = Sha256::new();
    for (w, d) in sections {
        h.update((*w as u64).to_le_bytes());
        h.update((d.len() as u64).to_le_bytes());
        h.update(d);
    }
    h.finalize()[..8]
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

/// Refuse a query once PARTNER has had LIMIT answers against this isolate, then log it.
/// Log line: partner, isolate fingerprint, query fingerprint, A's set sizes, unix time.
fn gate_run(log: &Path, partner: &str, own: &Msg, q: &Msg, limit: usize) -> Result<()> {
    if partner.is_empty() || partner.contains(['\t', '\n']) {
        bail!("PARTNER must be a non-empty name without tabs or newlines");
    }
    let iso = fingerprint(&own.sections[1..]);
    let qfp = fingerprint(&q.sections);
    let past = match std::fs::read_to_string(log) {
        Ok(t) => t
            .lines()
            .filter(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                f.len() >= 2 && f[0] == partner && f[1] == iso
            })
            .count(),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => 0,
        Err(e) => return Err(e).context(log.display().to_string()),
    };
    if past >= limit {
        bail!(
            "run limit reached: {partner} has had {past} of {limit} answers against isolate {iso}; query refused (see {})",
            log.display()
        );
    }
    let sizes: Vec<String> = q
        .sections
        .iter()
        .map(|(w, d)| (d.len() / w).to_string())
        .collect();
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)?
        .as_secs();
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(log)?;
    writeln!(f, "{partner}\t{iso}\t{qfp}\t{}\t{now}", sizes.join(","))?;
    eprintln!(
        "answer\trun\t{}\tof\t{limit}\tpartner\t{partner}\tisolate\t{iso}",
        past + 1
    );
    Ok(())
}

fn check_spec(own: &str, other: &str) -> Result<()> {
    if own != other {
        bail!("spec version mismatch: this lab {own}, other lab {other}; comparison refused");
    }
    Ok(())
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let t0 = Instant::now();
    match a.get(1).map(String::as_str) {
        Some("round1") if a.len() == 5 => {
            let s = items(Path::new(&a[2]))?;
            let k = Scalar::random(&mut OsRng);
            std::fs::write(&a[3], k.to_bytes())?;
            let ids = blind_items(&s.ids, &k);
            let keys = blind_items(&s.keys, &k);
            let bytes = write_msg(
                Path::new(&a[4]),
                &Msg {
                    spec: s.spec,
                    sections: vec![(32, flat(&ids)), (32, flat(&keys))],
                },
            )?;
            eprintln!(
                "round1\titems\t{}\tbytes\t{}\tseconds\t{:.1}",
                ids.len(),
                bytes,
                t0.elapsed().as_secs_f64()
            );
        }
        Some("round2") if a.len() == 5 => {
            let s = items(Path::new(&a[2]))?;
            let m = read_msg(Path::new(&a[3]), 2)?;
            check_spec(&s.spec, &m.spec)?;
            let k = Scalar::random(&mut OsRng);
            let a_ids = reblind_cut(&unflat::<32>(&m.sections[0])?, &k);
            let a_keys = reblind_cut(&unflat::<32>(&m.sections[1])?, &k);
            let b_ids = blind_items(&s.ids, &k);
            let b_keys = blind_items(&s.keys, &k);
            let bytes = write_msg(
                Path::new(&a[4]),
                &Msg {
                    spec: s.spec,
                    sections: vec![
                        (CUT, flat(&a_ids)),
                        (CUT, flat(&a_keys)),
                        (32, flat(&b_ids)),
                        (32, flat(&b_keys)),
                    ],
                },
            )?;
            eprintln!(
                "round2\titems\t{}\tbytes\t{}\tseconds\t{:.1}",
                b_ids.len(),
                bytes,
                t0.elapsed().as_secs_f64()
            );
        }
        Some("finish") if a.len() == 4 => {
            let kb: [u8; 32] = std::fs::read(&a[2])?
                .try_into()
                .map_err(|_| anyhow::anyhow!("bad key file"))?;
            let k = Option::<Scalar>::from(Scalar::from_canonical_bytes(kb)).context("bad key")?;
            let m = read_msg(Path::new(&a[3]), 4)?;
            let a_ids = unflat::<CUT>(&m.sections[0])?;
            let a_keys = unflat::<CUT>(&m.sections[1])?;
            let b_ids = reblind_cut(&unflat::<32>(&m.sections[2])?, &k);
            let b_keys = reblind_cut(&unflat::<32>(&m.sections[3])?, &k);
            let n = count_common(&a_ids, &b_ids);
            let same = count_common(&a_keys, &b_keys);
            println!("spec\t{}\tn\t{}\td\t{}", m.spec, n, n - same);
            eprintln!("finish\tseconds\t{:.1}", t0.elapsed().as_secs_f64());
        }
        Some("prepare") if a.len() == 4 => {
            let s = items(Path::new(&a[2]))?;
            let k = Scalar::random(&mut OsRng);
            let ids = blind_items(&s.ids, &k);
            let keys = blind_items(&s.keys, &k);
            let mut sec = vec![(32, k.to_bytes().to_vec())];
            sec.push((32, flat(&ids)));
            sec.push((32, flat(&keys)));
            let bytes = write_msg(
                Path::new(&a[3]),
                &Msg {
                    spec: s.spec,
                    sections: sec,
                },
            )?;
            eprintln!(
                "prepare\titems\t{}\tbytes\t{}\tseconds\t{:.1}",
                ids.len(),
                bytes,
                t0.elapsed().as_secs_f64()
            );
        }
        Some("query") if a.len() == 4 => {
            let c = read_msg(Path::new(&a[2]), 3)?;
            let bytes = write_msg(
                Path::new(&a[3]),
                &Msg {
                    spec: c.spec,
                    sections: c.sections[1..].to_vec(),
                },
            )?;
            eprintln!(
                "query\tbytes\t{}\tseconds\t{:.1}",
                bytes,
                t0.elapsed().as_secs_f64()
            );
        }
        Some("answer") if a.len() == 8 => {
            let c = read_msg(Path::new(&a[2]), 3)?;
            let m = read_msg(Path::new(&a[3]), 2)?;
            check_spec(&c.spec, &m.spec)?;
            let limit: usize = a[7].parse().context("LIMIT must be a whole number")?;
            gate_run(Path::new(&a[6]), &a[5], &c, &m, limit)?;
            let k = cache_key(&c)?;
            let a_ids = reblind_cut(&unflat::<32>(&m.sections[0])?, &k);
            let a_keys = reblind_cut(&unflat::<32>(&m.sections[1])?, &k);
            let bytes = write_msg(
                Path::new(&a[4]),
                &Msg {
                    spec: c.spec.clone(),
                    sections: vec![
                        (CUT, flat(&a_ids)),
                        (CUT, flat(&a_keys)),
                        c.sections[1].clone(),
                        c.sections[2].clone(),
                    ],
                },
            )?;
            eprintln!(
                "answer\tbytes\t{}\tseconds\t{:.1}",
                bytes,
                t0.elapsed().as_secs_f64()
            );
        }
        Some("finish-cached") if a.len() == 4 => {
            let c = read_msg(Path::new(&a[2]), 3)?;
            let m = read_msg(Path::new(&a[3]), 4)?;
            check_spec(&c.spec, &m.spec)?;
            let k = cache_key(&c)?;
            let a_ids = unflat::<CUT>(&m.sections[0])?;
            let a_keys = unflat::<CUT>(&m.sections[1])?;
            let b_ids = reblind_cut(&unflat::<32>(&m.sections[2])?, &k);
            let b_keys = reblind_cut(&unflat::<32>(&m.sections[3])?, &k);
            let n = count_common(&a_ids, &b_ids);
            let same = count_common(&a_keys, &b_keys);
            println!("spec\t{}\tn\t{}\td\t{}", m.spec, n, n - same);
            eprintln!("finish-cached\tseconds\t{:.1}", t0.elapsed().as_secs_f64());
        }
        Some("plain") if a.len() == 4 => {
            let pa = cast::read_profile(Path::new(&a[2]))?;
            let pb = cast::read_profile(Path::new(&a[3]))?;
            check_spec(pa.spec_version(), pb.spec_version())?;
            let ka: Vec<(u64, u8)> = pa.sites().iter().map(|s| (s.id, s.allele)).collect();
            let kb: Vec<(u64, u8)> = pb.sites().iter().map(|s| (s.id, s.allele)).collect();
            let ia: Vec<u64> = ka.iter().map(|x| x.0).collect();
            let ib: Vec<u64> = kb.iter().map(|x| x.0).collect();
            let (n, same) = (count_common(&ia, &ib), count_common(&ka, &kb));
            println!("spec\t{}\tn\t{}\td\t{}", pa.spec_version(), n, n - same);
        }
        _ => bail!("usage: see the header of src/main.rs"),
    }
    Ok(())
}
