//! Spike-in test of the flank repair (record 0009, R2): a port of the pre-registered
//! acceptance tests F1 to F5 (`manuscript/c27/acceptance_tests.md`, spike-in design of
//! `flank_spike.py`). Same held-out design: the parameters below are fixed before the
//! held-out seeds are run, one pair per background and edit class, 20 events per pair.
//!
//! Differences from the Python harness, stated: the random stream is this crate's
//! own (xorshift64*), so no pair equals a Python pair; the backgrounds are synthetic
//! (GC bias, homopolymers, six copies of an insertion sequence, a diverged paralog)
//! unless real FASTA files are named in `CAST_SPIKE_BACKGROUNDS`, a `:` separated
//! list, in which case the `#[ignore]` test `spike_in_on_real_backgrounds` runs the
//! same criteria on them (`cargo test --release --test flank_spike -- --ignored --nocapture`).
//!
//! Pass criteria, as registered:
//! * F1 recovery: per class, pooled d / truth at least 0.98;
//! * F2 no false SNPs: excess at most 1% of truth, and at most 1% of pairs with any;
//! * F3 no harm: isolated SNPs, d = truth in every pair;
//! * F4 noise: excess over true SNPs plus substitution errors at most 1%;
//! * F5 invariance: no figure changes under presentation changes, at least 24 pairs.

mod common;
use cast::bracket::bracket_distance;
use cast::{profile_assembly, FilterParams};
use common::{add_noise, background, scramble, spike, Rng, CLASSES};

/// Held-out seeds (the Python round used 20270000 and above; development seeds are
/// below 20270000 and were used to write the harness).
const HELD_OUT_SEED: u64 = 20_270_000;
const N_BACKGROUNDS: u64 = 3;

struct Row {
    class: &'static str,
    truth: u64,
    ambiguous: u64,
    exact: u64,
    r2: u64,
}

fn pair(bg: &[Vec<u8>], seed: u64, cls: &'static str, noise: bool) -> Row {
    let mut rng = Rng::new(seed);
    let (b, mut truth, ambiguous) = spike(bg, &mut rng, cls, 20);
    let (a, b) = if noise {
        let (a2, n1) = add_noise(bg, &mut rng);
        let (b2, n2) = add_noise(&b, &mut rng);
        truth += n1 + n2;
        (a2, b2)
    } else {
        (bg.to_vec(), b)
    };
    let pa = profile_assembly(&a, 31).unwrap().0;
    let pb = profile_assembly(&b, 31).unwrap().0;
    let r = bracket_distance(&pa, &a, &pb, &b, &FilterParams::default()).unwrap();
    Row {
        class: cls,
        truth,
        ambiguous,
        exact: r.exact.d,
        r2: r.unfiltered.d,
    }
}

fn run(backgrounds: &[Vec<Vec<u8>>], seed0: u64, noise: bool) -> Vec<Row> {
    let mut rows = Vec::new();
    for (bi, bg) in backgrounds.iter().enumerate() {
        for (ci, &cls) in CLASSES.iter().enumerate() {
            rows.push(pair(bg, seed0 + bi as u64 * 100 + ci as u64, cls, noise));
        }
    }
    rows
}

/// Wilson 95% lower bound for `k` of `n`.
fn wilson_lower(k: u64, n: u64) -> f64 {
    let (k, n, z) = (k as f64, n as f64, 1.96f64);
    let p = k / n;
    (p + z * z / (2.0 * n) - z * ((p * (1.0 - p) + z * z / (4.0 * n)) / n).sqrt())
        / (1.0 + z * z / n)
}

fn judge(rows: &[Row], label: &str, noise: bool) {
    println!("--- {label} ---");
    println!("class\ttruth\texact\tr2\tr2/truth\twilson95_lower\tambiguous_events_left_out");
    let (mut truth_all, mut excess_all, mut pairs_excess) = (0u64, 0u64, 0usize);
    for cls in CLASSES {
        let r: Vec<&Row> = rows.iter().filter(|r| r.class == cls).collect();
        let t: u64 = r.iter().map(|r| r.truth).sum();
        let found: u64 = r.iter().map(|r| r.r2.min(r.truth)).sum();
        let d: u64 = r.iter().map(|r| r.r2).sum();
        let e: u64 = r.iter().map(|r| r.exact).sum();
        let lower = wilson_lower(found, t);
        let amb: u64 = r.iter().map(|r| r.ambiguous).sum();
        println!(
            "{cls}\t{t}\t{e}\t{d}\t{:.3}\t{lower:.3}\t{amb}",
            d as f64 / t as f64
        );
        // F1, with the noise rows judged on F4 below instead: noise adds
        // substitutions the truth counts, but a masked or ambiguous base can
        // hide a true SNP, so recovery is reported there and not judged.
        if !noise {
            assert!(
                d as f64 / t as f64 >= 0.98,
                "F1: class {cls} recovered {d} of {t}"
            );
            if cls == "iso" {
                assert!(
                    r.iter().all(|r| r.r2 == r.truth),
                    "F3: an isolated SNP was not counted exactly"
                );
            }
        }
        truth_all += t;
        excess_all += r.iter().map(|r| r.r2.saturating_sub(r.truth)).sum::<u64>();
        pairs_excess += r.iter().filter(|r| r.r2 > r.truth).count();
    }
    println!(
        "excess {excess_all} of truth {truth_all}; pairs with excess {pairs_excess} of {}",
        rows.len()
    );
    // F2, and F4 when noise is on (the truth then holds the substitution errors).
    assert!(
        excess_all as f64 <= 0.01 * truth_all as f64,
        "F2/F4: excess {excess_all} of {truth_all}"
    );
    assert!(
        pairs_excess as f64 <= 0.01 * rows.len() as f64,
        "F2/F4: {pairs_excess} of {} pairs have excess",
        rows.len()
    );
}

fn synthetic() -> Vec<Vec<Vec<u8>>> {
    (0..N_BACKGROUNDS).map(|i| background(900 + i)).collect()
}

#[test]
fn f1_to_f3_clean_pairs() {
    judge(
        &run(&synthetic(), HELD_OUT_SEED, false),
        "held-out, clean (F1 F2 F3)",
        false,
    );
}

#[test]
fn f4_noisy_pairs() {
    judge(
        &run(&synthetic(), HELD_OUT_SEED + 100, true),
        "held-out, noise (F4)",
        true,
    );
}

/// F5: no figure changes when the two assemblies are swapped, or their contigs are
/// shuffled, reverse-complemented or lower-cased. 24 pairs.
#[test]
fn f5_invariance_24_pairs() {
    let bgs = synthetic();
    let mut violations = 0;
    let mut n = 0;
    'outer: for (bi, bg) in bgs.iter().enumerate() {
        for (ci, &cls) in CLASSES.iter().enumerate() {
            for noise in [false, true] {
                let seed = HELD_OUT_SEED + 300 + bi as u64 * 100 + ci as u64 + noise as u64 * 50;
                let mut rng = Rng::new(seed);
                let (b, _, _) = spike(bg, &mut rng, cls, 20);
                let (a, b) = if noise {
                    (add_noise(bg, &mut rng).0, add_noise(&b, &mut rng).0)
                } else {
                    (bg.clone(), b)
                };
                let p = FilterParams::default();
                let f = |x: &[Vec<u8>], y: &[Vec<u8>]| {
                    let (px, py) = (
                        profile_assembly(x, 31).unwrap().0,
                        profile_assembly(y, 31).unwrap().0,
                    );
                    bracket_distance(&px, x, &py, y, &p).unwrap()
                };
                let base = f(&a, &b);
                let swapped = f(&b, &a);
                let (sa, sb) = (scramble(&a, &mut rng), scramble(&b, &mut rng));
                let scrambled = f(&sa, &sb);
                if base != swapped || base != scrambled {
                    violations += 1;
                }
                n += 1;
                if n == 36 {
                    break 'outer;
                }
            }
        }
    }
    println!("F5: {n} pairs, {violations} violations");
    assert!(n >= 24);
    assert_eq!(violations, 0);
}

#[test]
#[ignore = "needs real assemblies: CAST_SPIKE_BACKGROUNDS=a.fna:b.fna:c.fna"]
fn spike_in_on_real_backgrounds() {
    let list = std::env::var("CAST_SPIKE_BACKGROUNDS").expect("CAST_SPIKE_BACKGROUNDS");
    let bgs: Vec<Vec<Vec<u8>>> = list
        .split(':')
        .map(|p| {
            cast::read_assembly(std::path::Path::new(p))
                .unwrap()
                .into_iter()
                .map(|c| c.seq.to_ascii_uppercase())
                .collect()
        })
        .collect();
    judge(&run(&bgs, HELD_OUT_SEED, false), "real, clean", false);
    judge(&run(&bgs, HELD_OUT_SEED + 100, true), "real, noise", true);
}
