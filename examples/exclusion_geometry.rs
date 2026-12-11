//! Per-triple statistics for the exclusion geometry study
//! (analysis/m4_exclusion_species/GEOMETRY.md). Research code, not part of cast.
//!
//! For each triple (A, B, F) it compares A and B with F on the sites of F:
//! - unfiltered d and n of A-F and B-F;
//! - T = sites of F that A and B both hold, and d of A-F and B-F on T;
//! - for each window size W (in bases of F's own assembly): l_win, the sum over
//!   windows of max(0, d_w(A,F) - holes_w(B) - d_w(B,F), d_w(B,F) - holes_w(A) -
//!   d_w(A,F)), where holes_w(X) = sites of F in w that X lacks. This is a proven
//!   lower bound on unfiltered d(A, B). lfull_win: the sum of |d_w(A,F) - d_w(B,F)|
//!   over windows that both cover fully (also proven, weaker); capC_win: l_win
//!   with each window's term capped at C (C = 1, 2, 3), against recombination;
//! - for each bucket count K (by a hash of the site id): the sum over all buckets of
//!   |d_k(A,F) - d_k(B,F)| (no coverage rule).
//! - l_site: sites of T where exactly one of A and B differs from F (the limit of
//!   one site per window; it needs B's alleles at F's sites).
//!
//! For each pair (A, B) it also gives d and n on landmark sites (1 in 1,024 site ids
//! by hash).
//!
//! Usage:
//!   cargo run --release --example exclusion_geometry -- LIST.tsv TRIPLES.tsv OUT.tsv PAIRS_OUT.tsv THREADS
//! LIST.tsv: name <tab> profile path. TRIPLES.tsv: a <tab> b <tab> f (no header).
//! Output rows are in the order of TRIPLES.tsv.

use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

const WINDOWS: [u32; 4] = [100, 1_000, 10_000, 100_000];
const BUCKETS: [u32; 2] = [256, 4096];
const GOLDEN: u64 = 0x9E37_79B9_7F4A_7C15;

struct Compact {
    ids: Vec<u64>,
    alleles: Vec<u8>,
}

fn load(p: &std::path::Path) -> Result<Compact> {
    let pr = cast::read_profile(p).with_context(|| p.display().to_string())?;
    Ok(Compact {
        ids: pr.sites().iter().map(|s| s.id).collect(),
        alleles: pr.sites().iter().map(|s| s.allele).collect(),
    })
}

/// For each site of F: 0 = absent in X, 1 = same allele, 2 = different allele.
fn status(f_ids: &[u64], f_al: &[u8], x: &Compact) -> Vec<u8> {
    let mut out = vec![0u8; f_ids.len()];
    let (mut i, mut j) = (0usize, 0usize);
    while i < f_ids.len() && j < x.ids.len() {
        match f_ids[i].cmp(&x.ids[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                out[i] = if f_al[i] == x.alleles[j] { 1 } else { 2 };
                i += 1;
                j += 1;
            }
        }
    }
    out
}

fn bucket(id: u64, k: u32) -> usize {
    (id.wrapping_mul(GOLDEN) >> (64 - k.trailing_zeros())) as usize
}

fn landmark(a: &Compact, b: &Compact) -> (u64, u64) {
    let (mut i, mut j, mut d, mut n) = (0usize, 0usize, 0u64, 0u64);
    while i < a.ids.len() && j < b.ids.len() {
        match a.ids[i].cmp(&b.ids[j]) {
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
            std::cmp::Ordering::Equal => {
                if bucket(a.ids[i], 1024) == 0 {
                    n += 1;
                    d += (a.alleles[i] != b.alleles[j]) as u64;
                }
                i += 1;
                j += 1;
            }
        }
    }
    (d, n)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 6 {
        bail!("usage: exclusion_geometry LIST.tsv TRIPLES.tsv OUT.tsv PAIRS_OUT.tsv THREADS");
    }
    let threads: usize = a[5].parse()?;
    let mut paths: HashMap<String, std::path::PathBuf> = HashMap::new();
    for l in std::fs::read_to_string(&a[1])?
        .lines()
        .filter(|l| !l.is_empty())
    {
        let (x, y) = l.split_once('\t').context("LIST line")?;
        paths.insert(x.to_string(), y.into());
    }
    let mut triples: Vec<(String, String, String)> = Vec::new();
    for l in std::fs::read_to_string(&a[2])?
        .lines()
        .filter(|l| !l.is_empty())
    {
        let v: Vec<&str> = l.split('\t').collect();
        if v.len() != 3 {
            bail!("TRIPLES line needs 3 fields: {l}");
        }
        triples.push((v[0].into(), v[1].into(), v[2].into()));
    }
    // Load every genome named in a triple, compactly (ids and alleles only).
    let mut names: Vec<String> = triples
        .iter()
        .flat_map(|(x, y, _)| [x.clone(), y.clone()])
        .collect();
    names.sort();
    names.dedup();
    let mut prof: HashMap<String, Compact> = HashMap::new();
    for n in &names {
        prof.insert(n.clone(), load(paths.get(n).context("name not in LIST")?)?);
    }
    // Landmark d and n for each distinct pair.
    let mut pairs: Vec<(String, String)> = triples
        .iter()
        .map(|(x, y, _)| (x.clone(), y.clone()))
        .collect();
    pairs.sort();
    pairs.dedup();
    let mut pw = std::io::BufWriter::new(std::fs::File::create(&a[4])?);
    writeln!(pw, "a\tb\td_landmark\tn_landmark")?;
    for (x, y) in &pairs {
        let (d, n) = landmark(&prof[x], &prof[y]);
        writeln!(pw, "{x}\t{y}\t{d}\t{n}")?;
    }
    // Group triples by F.
    let mut by_f: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (i, t) in triples.iter().enumerate() {
        by_f.entry(t.2.clone()).or_default().push(i);
    }
    let mut rows: Vec<String> = vec![String::new(); triples.len()];
    for (f, idx) in &by_f {
        let fp = cast::read_profile(paths.get(f).context("F not in LIST")?)?;
        let f_ids: Vec<u64> = fp.sites().iter().map(|s| s.id).collect();
        let f_al: Vec<u8> = fp.sites().iter().map(|s| s.allele).collect();
        let pos = fp.positions();
        // Dense window index of each site of F, and the number of windows.
        let wins: Vec<(Vec<u32>, usize)> = WINDOWS
            .iter()
            .map(|&w| {
                let mut key: HashMap<u64, u32> = HashMap::new();
                let v: Vec<u32> = pos
                    .iter()
                    .map(|p| {
                        let k = ((p.contig as u64) << 32) | (p.offset / w) as u64;
                        let n = key.len() as u32;
                        *key.entry(k).or_insert(n)
                    })
                    .collect();
                (v, key.len())
            })
            .collect();
        let bks: Vec<Vec<usize>> = BUCKETS
            .iter()
            .map(|&k| f_ids.iter().map(|&id| bucket(id, k)).collect())
            .collect();
        let mut st: HashMap<&str, Vec<u8>> = HashMap::new();
        let mut need: Vec<&str> = idx
            .iter()
            .flat_map(|&i| [triples[i].0.as_str(), triples[i].1.as_str()])
            .collect();
        need.sort();
        need.dedup();
        let computed: Vec<(&str, Vec<u8>)> = std::thread::scope(|s| {
            let chunks: Vec<&[&str]> = need.chunks(need.len().div_ceil(threads).max(1)).collect();
            let hs: Vec<_> = chunks
                .into_iter()
                .map(|c| {
                    let (f_ids, f_al, prof) = (&f_ids, &f_al, &prof);
                    s.spawn(move || {
                        c.iter()
                            .map(|&n| (n, status(f_ids, f_al, &prof[n])))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        for (n, v) in computed {
            st.insert(n, v);
        }
        let done: Vec<(usize, String)> = std::thread::scope(|s| {
            let chunks: Vec<&[usize]> = idx.chunks(idx.len().div_ceil(threads).max(1)).collect();
            let hs: Vec<_> = chunks
                .into_iter()
                .map(|c| {
                    let (st, triples, f_ids, wins, bks) = (&st, &triples, &f_ids, &wins, &bks);
                    s.spawn(move || {
                        c.iter()
                            .map(|&i| {
                                let (x, y, f) = &triples[i];
                                let (sa, sb) = (&st[x.as_str()], &st[y.as_str()]);
                                let (mut naf, mut daf, mut nbf, mut dbf) = (0u64, 0u64, 0u64, 0u64);
                                let (mut nt, mut dta, mut dtb, mut xo) = (0u64, 0u64, 0u64, 0u64);
                                for k in 0..f_ids.len() {
                                    let (p, q) = (sa[k], sb[k]);
                                    naf += (p > 0) as u64;
                                    daf += (p == 2) as u64;
                                    nbf += (q > 0) as u64;
                                    dbf += (q == 2) as u64;
                                    if p > 0 && q > 0 {
                                        nt += 1;
                                        dta += (p == 2) as u64;
                                        dtb += (q == 2) as u64;
                                        xo += (p != q) as u64;
                                    }
                                }
                                let mut row = format!(
                "{x}\t{y}\t{f}\t{}\t{naf}\t{daf}\t{nbf}\t{dbf}\t{nt}\t{dta}\t{dtb}\t{xo}",
                f_ids.len()
            );
                                for wi in 0..WINDOWS.len() {
                                    // window -> (sites of F, n_A, n_B, d_A, d_B)
                                    let mut acc: Vec<[u64; 5]> = vec![[0; 5]; wins[wi].1];
                                    for k in 0..f_ids.len() {
                                        let e = &mut acc[wins[wi].0[k] as usize];
                                        e[0] += 1;
                                        e[1] += (sa[k] > 0) as u64;
                                        e[2] += (sb[k] > 0) as u64;
                                        e[3] += (sa[k] == 2) as u64;
                                        e[4] += (sb[k] == 2) as u64;
                                    }
                                    // Exact per-window bound: on T_w (sites of F in w held by A and B),
                                    // d_T(A,F) >= d_w(A,F) - holes_w(B) and d_T(B,F) <= d_w(B,F), and the
                                    // same with A and B swapped. Summed over windows it is <= d(A, B).
                                    let (mut l, mut lfull) = (0u64, 0u64);
                                    let mut lcap = [0u64; 3];
                                    for e in &acc {
                                        let (ga, gb) = (e[0] - e[1], e[0] - e[2]);
                                        let x = e[3].saturating_sub(gb).saturating_sub(e[4]);
                                        let y = e[4].saturating_sub(ga).saturating_sub(e[3]);
                                        l += x.max(y);
                                        for (c, v) in lcap.iter_mut().enumerate() {
                                            *v += x.max(y).min(c as u64 + 1);
                                        }
                                        if ga == 0 && gb == 0 {
                                            lfull += e[3].abs_diff(e[4]);
                                        }
                                    }
                                    row.push_str(&format!(
                                        "\t{l}\t{lfull}\t{}\t{}\t{}",
                                        lcap[0], lcap[1], lcap[2]
                                    ));
                                }
                                for bi in 0..BUCKETS.len() {
                                    let k = BUCKETS[bi] as usize;
                                    let (mut da, mut db) = (vec![0i64; k], vec![0i64; k]);
                                    for s in 0..f_ids.len() {
                                        da[bks[bi][s]] += (sa[s] == 2) as i64;
                                        db[bks[bi][s]] += (sb[s] == 2) as i64;
                                    }
                                    let l: i64 = (0..k).map(|j| (da[j] - db[j]).abs()).sum();
                                    row.push_str(&format!("\t{l}"));
                                }
                                (i, row)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        for (i, r) in done {
            rows[i] = r;
        }
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(&a[3])?);
    let mut h =
        String::from("a\tb\tf\tsites_f\tn_af\td_af\tn_bf\td_bf\tn_t\td_t_af\td_t_bf\tl_site");
    for wsz in WINDOWS {
        h.push_str(&format!(
            "\tl_win{wsz}\tlfull_win{wsz}\tcap1_win{wsz}\tcap2_win{wsz}\tcap3_win{wsz}"
        ));
    }
    for k in BUCKETS {
        h.push_str(&format!("\tl_bucket{k}"));
    }
    writeln!(w, "{h}")?;
    for r in rows {
        writeln!(w, "{r}")?;
    }
    Ok(())
}
