//! Recombination filter: randomised tests of spec issue 39 rules 1 to 6 (issue 41).
//!
//! Each case builds a random ancestor and descendants from it. A descendant has a
//! few background SNPs and, often, an import: a block of 8 to 30 SNPs, 16 to 50
//! bases apart, so that the filter has something to mask. Each descendant is then
//! assembled on its own: every ancestral contig is broken at 0 to 3 random points,
//! each piece may be reverse-complemented, and the pieces are written in a random
//! order. So A and B break in different places, and the scan in B's order can find
//! what the scan in A's order misses.
//!
//! The rules need no expected values: each compares the filter with itself.
//! `share_of_pairs_that_mask` prints how often the filter masks anything on these
//! inputs (run with `--nocapture`), and fails if that share drops below a third,
//! so that the rules are not tested on pairs where the filter does nothing.
//!
//! Limits: genomes are 2 to 9 kb, so n is a few thousand sites and T is about 5 to
//! 16. Imports are evenly spaced blocks. Rule 6 is tested with up to 12 other
//! profiles per case, and once with 100 others in one fixed order.
//!
//! Each case comes from one 64-bit seed, printed when a case fails. Proptest seeds
//! each run at random; set PROPTEST_RNG_SEED to repeat a run.
//!
//! Run: cargo test --test prop_recomb

use cast::{filtered_distance, profile_assembly, FilterParams, FilteredComparison, Profile};
use proptest::prelude::*;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

/// splitmix64: a small fixed generator, so a seed always gives the same genomes.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// A number from 0 to m - 1.
    fn below(&mut self, m: usize) -> usize {
        (self.next() % m as u64) as usize
    }
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + self.below(hi - lo + 1)
    }
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Changes the base at `p` to one of the other three.
fn snp(g: &mut [u8], p: usize, rng: &mut Rng) {
    let i = b"ACGT".iter().position(|&x| x == g[p]).unwrap();
    g[p] = b"ACGT"[(i + 1 + rng.below(3)) % 4];
}

fn ancestor(rng: &mut Rng) -> Vec<Vec<u8>> {
    (0..rng.range(1, 2))
        .map(|_| {
            (0..rng.range(2000, 4500))
                .map(|_| b"ACGT"[rng.below(4)])
                .collect()
        })
        .collect()
}

/// A descendant of `anc`: 0 to 4 background SNPs, and an import with chance
/// `import_in_4` in 4.
fn descend(anc: &[Vec<u8>], import_in_4: usize, rng: &mut Rng) -> Vec<Vec<u8>> {
    let mut g = anc.to_vec();
    for _ in 0..rng.below(5) {
        let c = rng.below(g.len());
        let p = rng.below(g[c].len());
        snp(&mut g[c], p, rng);
    }
    if rng.below(4) < import_in_4 {
        let c = rng.below(g.len());
        let mut p = rng.below(g[c].len());
        for _ in 0..rng.range(8, 30) {
            if p >= g[c].len() {
                break;
            }
            snp(&mut g[c], p, rng);
            p += rng.range(16, 50);
        }
    }
    g
}

/// One lab's assembly of genome `g`: each contig broken at 0 to 3 points, each
/// piece perhaps reverse-complemented, the pieces in a random order.
fn assemble(g: &[Vec<u8>], rng: &mut Rng) -> Vec<Vec<u8>> {
    let mut pieces = Vec::new();
    for c in g {
        let mut cuts: Vec<usize> = (0..rng.below(4)).map(|_| rng.below(c.len())).collect();
        cuts.push(0);
        cuts.push(c.len());
        cuts.sort_unstable();
        cuts.dedup();
        for w in cuts.windows(2) {
            let piece = c[w[0]..w[1]].to_vec();
            pieces.push(if rng.below(2) == 0 { piece } else { rc(&piece) });
        }
    }
    shuffle(&mut pieces, rng);
    pieces
}

fn shuffle<T>(v: &mut [T], rng: &mut Rng) {
    for i in (1..v.len()).rev() {
        v.swap(i, rng.below(i + 1));
    }
}

/// Every contig reverse-complemented, and the contig order reversed (rule 4).
fn flip_all(g: &[Vec<u8>]) -> Vec<Vec<u8>> {
    g.iter().rev().map(|c| rc(c)).collect()
}

fn profile(g: &[Vec<u8>]) -> Profile {
    profile_assembly(g, 31).unwrap().0
}

/// The assemblies of one case: A, B and `others` more isolates of the same ancestor.
/// B carries an import 3 times in 4, A once in 4, the others twice in 4.
fn family(seed: u64, others: usize) -> (Vec<Vec<Vec<u8>>>, Rng) {
    let mut rng = Rng(seed);
    let anc = ancestor(&mut rng);
    let mut out = Vec::new();
    for i in 0..2 + others {
        let chance = match i {
            0 => 1,
            1 => 3,
            _ => 2,
        };
        let g = descend(&anc, chance, &mut rng);
        out.push(assemble(&g, &mut rng));
    }
    (out, rng)
}

fn filtered(a: &Profile, b: &Profile) -> FilteredComparison {
    filtered_distance(a, b, &FilterParams::default()).unwrap()
}

/// Rule 1, and rule 2 when d < 3.
fn check_accounting(r: &FilteredComparison) -> Result<(), TestCaseError> {
    let (u, f) = (r.unfiltered, r.filtered);
    prop_assert_eq!(f.n, u.n - r.masked_sites);
    prop_assert_eq!(f.d, u.d - r.masked_differences);
    prop_assert!(f.d <= f.n);
    prop_assert!(r.masked_differences <= r.masked_sites);
    if u.d < 3 {
        prop_assert_eq!(f, u);
        prop_assert_eq!((r.masked_sites, r.masked_differences), (0, 0));
    }
    Ok(())
}

proptest! {
    // No failure files are written into the repository; a failing case is printed.
    #![proptest_config(ProptestConfig {
        cases: 64,
        failure_persistence: None,
        // The seed is the whole input: shrinking it gives an unrelated genome.
        max_shrink_iters: 0,
        ..ProptestConfig::default()
    })]

    /// Rules 1, 3 and 5: accounting in both argument orders, symmetry, and self.
    #[test]
    fn accounting_symmetry_and_self(seed in any::<u64>()) {
        let (g, _) = family(seed, 0);
        let (a, b) = (profile(&g[0]), profile(&g[1]));
        let ab = filtered(&a, &b);
        let ba = filtered(&b, &a);
        check_accounting(&ab)?;
        check_accounting(&ba)?;
        prop_assert_eq!(ab, ba, "rule 3");
        for p in [&a, &b] {
            let s = filtered(p, p);
            check_accounting(&s)?;
            let n = p.sites().len() as u64;
            prop_assert_eq!((s.unfiltered.d, s.unfiltered.n), (0, n), "rule 5");
            prop_assert_eq!((s.filtered.d, s.filtered.n), (0, n), "rule 5");
        }
    }

    /// Rule 4: reversing the contig order and reverse-complementing every contig,
    /// or putting the contigs in another random order, changes nothing, for B and
    /// for A.
    #[test]
    fn contig_order_and_strand_change_nothing(seed in any::<u64>()) {
        let (g, mut rng) = family(seed, 0);
        let (a, b) = (profile(&g[0]), profile(&g[1]));
        let want = filtered(&a, &b);
        for (which, x) in [(0usize, &g[0]), (1, &g[1])] {
            let mut shuffled = x.clone();
            shuffle(&mut shuffled, &mut rng);
            for (how, y) in [("flip", flip_all(x)), ("shuffle", shuffled)] {
                let p = profile(&y);
                let got = if which == 0 { filtered(&p, &b) } else { filtered(&a, &p) };
                prop_assert_eq!(got, want, "{} of {}", how, ["A", "B"][which]);
            }
        }
    }

    /// Rule 2 on pairs made to have d < 3: B has 0 to 2 SNPs and no import, A none.
    #[test]
    fn below_3_nothing_changes(seed in any::<u64>()) {
        let mut rng = Rng(seed);
        let anc = ancestor(&mut rng);
        let mut gb = anc.clone();
        for _ in 0..rng.below(3) {
            let c = rng.below(gb.len());
            let p = rng.below(gb[c].len());
            snp(&mut gb[c], p, &mut rng);
        }
        let a = profile(&assemble(&anc, &mut rng));
        let b = profile(&assemble(&gb, &mut rng));
        let r = filtered(&a, &b);
        prop_assert!(r.unfiltered.d < 3);
        check_accounting(&r)?;
    }
}

/// How often the generator gives a pair that the filter masks, on 200 fixed seeds.
/// The rules above are only worth testing if this is a good share.
#[test]
fn share_of_pairs_that_mask() {
    let total = 200;
    let mut masked = 0;
    for seed in 0..total {
        let (g, _) = family(seed, 0);
        let r = filtered(&profile(&g[0]), &profile(&g[1]));
        if r.masked_sites > 0 {
            masked += 1;
        }
    }
    eprintln!(
        "{masked} of {total} pairs masked ({:.0}%)",
        100.0 * masked as f64 / total as f64
    );
    assert!(3 * masked >= total, "only {masked} of {total} pairs masked");
}

// ---------------------------------------------------------------- command line

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("prop_recomb")
        .join(test);
    fs::create_dir_all(&d).unwrap();
    d
}

/// The filter fields of every row of `cast dist`, in pair order (i, j), i < j.
fn dist(paths: &[&PathBuf]) -> Vec<Vec<String>> {
    let out = Command::new(env!("CARGO_BIN_EXE_cast"))
        .arg("dist")
        .args(paths)
        .output()
        .expect("run cast");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let rows: Vec<Vec<String>> = stdout
        .lines()
        .skip(1)
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 12, "{l}");
            // d, n, d_filtered, n_filtered, masked_sites, masked_differences, w, alpha
            f[3..5]
                .iter()
                .chain(&f[6..])
                .map(|s| s.to_string())
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), paths.len() * (paths.len() - 1) / 2);
    rows
}

/// The row of inputs i and j (i != j) among m inputs.
fn row(rows: &[Vec<String>], m: usize, i: usize, j: usize) -> &Vec<String> {
    let (i, j) = (i.min(j), i.max(j));
    // Rows before row i: (m - 1) + (m - 2) + ... + (m - i).
    &rows[i * m - i * (i + 1) / 2 + (j - i - 1)]
}

/// Writes the profiles of a family and returns their paths, A first, B second.
fn write_family(dir: &Path, g: &[Vec<Vec<u8>>]) -> Vec<PathBuf> {
    g.iter()
        .enumerate()
        .map(|(i, x)| {
            let path = dir.join(format!("p{i}.castp"));
            cast::write_profile(&path, &profile(x)).unwrap();
            path
        })
        .collect()
}

/// Rule 6: the A, B row with the others in `order` equals the row of A and B alone.
fn check_intrinsic(paths: &[PathBuf], order: &[usize]) -> Result<(), TestCaseError> {
    let alone = dist(&[&paths[0], &paths[1]]);
    let picked: Vec<&PathBuf> = order.iter().map(|&i| &paths[i]).collect();
    let rows = dist(&picked);
    let ia = order.iter().position(|&i| i == 0).unwrap();
    let ib = order.iter().position(|&i| i == 1).unwrap();
    prop_assert_eq!(
        row(&rows, order.len(), ia, ib),
        &alone[0],
        "order {:?}",
        order
    );
    Ok(())
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 16,
        failure_persistence: None,
        max_shrink_iters: 0,
        ..ProptestConfig::default()
    })]

    /// Rule 6: A and B with 0 to 12 other isolates of the same ancestor, in a
    /// random order, give the same filtered values as A and B alone.
    #[test]
    fn other_profiles_change_no_filtered_value(seed in any::<u64>(), others in 0usize..=12) {
        let (g, mut rng) = family(seed, others);
        let dir = out_dir(&format!("case_{seed}"));
        let paths = write_family(&dir, &g);
        let mut order: Vec<usize> = (0..paths.len()).collect();
        shuffle(&mut order, &mut rng);
        check_intrinsic(&paths, &order)?;
        fs::remove_dir_all(&dir).unwrap();
    }
}

/// Rule 6 with 100 others (spec issue 39), in one fixed order: B first, A in the
/// middle. One run of `cast dist` on 102 profiles takes most of this file's
/// run time in a debug build, so other orders are left to `other_profiles_change_no_filtered_value`.
/// The seed is fixed, and its A, B pair is masked, so the filtered values are tested.
#[test]
fn a_hundred_others_change_no_filtered_value() {
    let seed = (0..1000)
        .find(|&s| {
            let (g, _) = family(s, 0);
            filtered(&profile(&g[0]), &profile(&g[1])).masked_sites > 0
        })
        .expect("no seed under 1,000 gives a masked pair");
    let (g, _) = family(seed, 100);
    let dir = out_dir("hundred");
    let _ = fs::remove_dir_all(&dir);
    let dir = out_dir("hundred");
    let paths = write_family(&dir, &g);
    let mut order: Vec<usize> = vec![1];
    order.extend(2..52);
    order.push(0);
    order.extend(52..102);
    check_intrinsic(&paths, &order).unwrap();
}
