//! Shared helpers of the R2 tests: a seeded random source, background genomes and
//! the spike-in editor (a port of `flank_spike.py`, same design, own random stream).
#![allow(dead_code)]

/// xorshift64*: small, seeded, identical on every platform.
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }
    pub fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }
    /// Uniform in `lo..hi`.
    pub fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + (self.next() >> 11) as usize % (hi - lo)
    }
    pub fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    pub fn pick<T: Copy>(&mut self, xs: &[T]) -> T {
        xs[self.range(0, xs.len())]
    }
}

pub fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        o => o,
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| comp(b)).collect()
}

/// A random contig with a GC bias, homopolymer runs and no repeats.
pub fn random_contig(rng: &mut Rng, len: usize, gc: f64) -> Vec<u8> {
    let mut s = Vec::with_capacity(len);
    while s.len() < len {
        let b = if rng.chance(gc) {
            rng.pick(b"GC")
        } else {
            rng.pick(b"AT")
        };
        s.push(b);
        // A homopolymer run now and then.
        if rng.chance(0.004) {
            for _ in 0..rng.range(3, 9) {
                s.push(b);
            }
        }
    }
    s.truncate(len);
    s
}

/// A background genome of three contigs with six copies of a 1.3 kb insertion
/// sequence and a diverged paralog pair, so the single-copy filter has work to do.
pub fn background(seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng::new(seed);
    let mut contigs = vec![
        random_contig(&mut rng, 90_000, 0.52),
        random_contig(&mut rng, 60_000, 0.50),
        random_contig(&mut rng, 50_000, 0.55),
    ];
    let is_el = random_contig(&mut rng, 1300, 0.5);
    for c in 0..6 {
        let ci = c % 3;
        let at = rng.range(2000, contigs[ci].len() - 3000);
        contigs[ci][at..at + 1300].copy_from_slice(&is_el);
    }
    // A diverged paralog: 2 kb copied with 3% substitutions.
    let src = rng.range(5000, 40_000);
    let dst = rng.range(50_000, 85_000);
    let mut copy = contigs[0][src..src + 2000].to_vec();
    for b in copy.iter_mut() {
        if rng.chance(0.03) {
            *b = sub(&mut rng, *b);
        }
    }
    contigs[0][dst..dst + 2000].copy_from_slice(&copy);
    contigs
}

pub fn sub(rng: &mut Rng, c: u8) -> u8 {
    let options: Vec<u8> = b"ACGT".iter().copied().filter(|&x| x != c).collect();
    rng.pick(&options)
}

pub const CLASSES: [&str; 6] = ["iso", "snp2", "snp_del", "snp_ins", "mnp2", "cl3"];

/// Edit a copy of `seqs` at known places, at least `spacing` bases apart: one edit
/// class per pair, `n_events` events (a port of `make` in `flank_spike.py`).
/// Returns the edited contigs and the truth: the number of substituted bases.
///
/// The third value counts events that no method can count: a SNP beside an indel
/// whose edited stretch is also reachable from the original by one indel alone, so
/// the SNP is not in the data (information-theoretic ambiguity). They are left out
/// of the truth. The rule was added after the Python round 1 held-out result showed
/// 2 such events in 60, and is stated in `rounds.md`; it is checked, not assumed.
pub fn spike(
    seqs: &[Vec<u8>],
    rng: &mut Rng,
    cls: &str,
    n_events: usize,
) -> (Vec<Vec<u8>>, u64, u64) {
    let spacing = 3000usize;
    // One entry per base, so an insertion or a deletion does not shift a later edit.
    let mut s: Vec<Vec<Vec<u8>>> = seqs
        .iter()
        .map(|c| c.iter().map(|&b| vec![b]).collect())
        .collect();
    let cand: Vec<usize> = (0..seqs.len())
        .filter(|&i| seqs[i].len() > 40_000)
        .collect();
    // Edits go where the background has a site at every base of the window: this
    // keeps them out of repeat copies, where exact CAST cannot see a SNP at all
    // (SPEC 2.3), so that the test judges the flank repair and not the single-copy
    // filter. The Python harness did not do this and its backgrounds had few repeats.
    let unique: Vec<Vec<bool>> = {
        let (p, _) = cast::profile_assembly(seqs, 31).unwrap();
        let mut u: Vec<Vec<bool>> = seqs.iter().map(|c| vec![false; c.len()]).collect();
        for pos in p.positions() {
            u[pos.contig as usize][pos.offset as usize] = true;
        }
        u
    };
    let mut taken: Vec<Vec<usize>> = vec![Vec::new(); seqs.len()];
    let (mut events, mut truth, mut tries, mut ambiguous) = (0usize, 0u64, 0usize, 0u64);
    while events < n_events && tries < 100_000 {
        tries += 1;
        let ci = rng.pick(&cand);
        let len = seqs[ci].len();
        let p = rng.range(200, len - 200);
        if taken[ci].iter().any(|&q| p.abs_diff(q) < spacing) {
            continue;
        }
        if seqs[ci][p - 60..p + 60]
            .iter()
            .any(|b| !b"ACGT".contains(b))
        {
            continue;
        }
        if unique[ci][p - 45..p + 45].iter().any(|&u| !u) {
            continue;
        }
        taken[ci].push(p);
        let one = |s: &mut Vec<Vec<Vec<u8>>>, rng: &mut Rng, at: usize| {
            let b = s[ci][at][0];
            s[ci][at] = vec![sub(rng, b)];
        };
        match cls {
            "iso" => {
                one(&mut s, rng, p);
                truth += 1;
            }
            "snp2" => {
                let g = rng.range(1, 16);
                one(&mut s, rng, p);
                one(&mut s, rng, p + g);
                truth += 2;
            }
            "mnp2" => {
                one(&mut s, rng, p);
                one(&mut s, rng, p + 1);
                truth += 2;
            }
            "cl3" => {
                let mut q: Vec<usize> = Vec::new();
                while q.len() < 3 {
                    let x = rng.range(0, 30);
                    if !q.contains(&x) {
                        q.push(x);
                    }
                }
                for x in q {
                    one(&mut s, rng, p + x);
                    truth += 1;
                }
            }
            "snp_del" | "snp_ins" => {
                let l = rng.range(1, 7);
                let side: i64 = if rng.chance(0.5) { -1 } else { 1 };
                // The SNP must not lie inside a deleted stretch.
                let lo = if side == 1 { (l + 1).max(2) } else { 2 };
                let g = rng.range(lo, 11);
                let q = (p as i64 + side * g as i64) as usize;
                one(&mut s, rng, q);
                truth += 1;
                let (lo, hi) = (p.min(q) - 3, p.max(q) + l + 4);
                let before: Vec<u8> = seqs[ci][lo..hi].to_vec();
                if cls == "snp_del" {
                    for k in 0..l {
                        s[ci][p + k] = Vec::new();
                    }
                } else {
                    for _ in 0..l {
                        let b = rng.pick(b"ACGT");
                        s[ci][p].push(b);
                    }
                }
                let after: Vec<u8> = s[ci][lo..hi].iter().flatten().copied().collect();
                if reachable_by_one_indel(&before, &after, l) {
                    truth -= 1;
                    ambiguous += 1;
                }
            }
            other => panic!("unknown class {other}"),
        }
        events += 1;
    }
    (flatten(s), truth, ambiguous)
}

/// True when `a` and `b` differ in length by `l` and the longer one with some `l`
/// consecutive bases removed is the shorter one: one indel explains everything.
fn reachable_by_one_indel(a: &[u8], b: &[u8], l: usize) -> bool {
    let (long, short) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    if long.len() != short.len() + l {
        return false;
    }
    (0..=short.len()).any(|s| long[..s] == short[..s] && long[s + l..] == short[s..])
}

fn flatten(s: Vec<Vec<Vec<u8>>>) -> Vec<Vec<u8>> {
    s.into_iter()
        .map(|c| c.into_iter().flatten().collect())
        .collect()
}

/// Independent assembly-like noise (a port of `add_noise`): homopolymer length
/// errors, IUPAC codes, N runs and single-base errors. Returns the noisy contigs
/// and the number of substitution errors made.
pub fn add_noise(seqs: &[Vec<u8>], rng: &mut Rng) -> (Vec<Vec<u8>>, u64) {
    let mut s: Vec<Vec<Vec<u8>>> = seqs
        .iter()
        .map(|c| c.iter().map(|&b| vec![b]).collect())
        .collect();
    let cand: Vec<usize> = (0..seqs.len())
        .filter(|&i| seqs[i].len() > 40_000)
        .collect();
    let pos = |rng: &mut Rng| {
        let ci = rng.pick(&cand);
        (ci, rng.range(300, seqs[ci].len() - 300))
    };
    let mut nsub = 0u64;
    for _ in 0..20 {
        let (ci, p) = pos(rng);
        let x = s[ci][p].clone();
        s[ci][p].extend(x);
    }
    for _ in 0..10 {
        let (ci, p) = pos(rng);
        s[ci][p] = vec![rng.pick(b"RYKMSW")];
    }
    for _ in 0..3 {
        let (ci, p) = pos(rng);
        for k in 0..rng.range(5, 51) {
            s[ci][p + k] = vec![b'N'];
        }
    }
    for _ in 0..20 {
        let (ci, p) = pos(rng);
        if s[ci][p].len() == 1 && b"ACGT".contains(&s[ci][p][0]) {
            let b = s[ci][p][0];
            s[ci][p] = vec![sub(rng, b)];
            nsub += 1;
        }
    }
    (flatten(s), nsub)
}

/// Presentation changes that must not change any figure (acceptance T1): contig
/// order shuffled, each contig reverse-complemented at random, lower-cased at random.
pub fn scramble(seqs: &[Vec<u8>], rng: &mut Rng) -> Vec<Vec<u8>> {
    let mut v: Vec<Vec<u8>> = seqs
        .iter()
        .map(|c| {
            let mut c = if rng.chance(0.5) {
                revcomp(c)
            } else {
                c.clone()
            };
            if rng.chance(0.5) {
                c.make_ascii_lowercase();
            }
            c
        })
        .collect();
    for i in (1..v.len()).rev() {
        let j = rng.range(0, i + 1);
        v.swap(i, j);
    }
    v
}
