//! Properties of bracket alignment (R2, record 0009): symmetry, determinism, no
//! false SNPs on identical inputs, and invariance under contig order and
//! orientation. Ticket scope item 2.

mod common;
use cast::bracket::{bracket_distance, BracketComparison};
use cast::{profile_assembly, FilterParams, Profile};
use common::{random_contig, scramble, sub, Rng};
use proptest::bool as pbool;
use proptest::prelude::{prop_assert, prop_assert_eq, proptest, ProptestConfig};

fn prof(c: &[Vec<u8>]) -> Profile {
    profile_assembly(c, 31).unwrap().0
}

fn r2(a: &[Vec<u8>], b: &[Vec<u8>]) -> BracketComparison {
    bracket_distance(&prof(a), a, &prof(b), b, &FilterParams::default()).unwrap()
}

fn small_background(seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng::new(seed);
    vec![
        random_contig(&mut rng, 14_000, 0.5),
        random_contig(&mut rng, 9_000, 0.5),
    ]
}

/// Edit `g` at random: substitutions, and short insertions and deletions.
fn edit(g: &[Vec<u8>], rng: &mut Rng, subs: usize, indels: usize) -> Vec<Vec<u8>> {
    let mut out = g.to_vec();
    for _ in 0..subs {
        let ci = rng.range(0, out.len());
        let p = rng.range(100, out[ci].len() - 100);
        out[ci][p] = sub(rng, out[ci][p]);
    }
    for _ in 0..indels {
        let ci = rng.range(0, out.len());
        let p = rng.range(100, out[ci].len() - 100);
        let l = rng.range(1, 7);
        if rng.chance(0.5) {
            out[ci].drain(p..p + l);
        } else {
            for _ in 0..l {
                let b = rng.pick(b"ACGT");
                out[ci].insert(p, b);
            }
        }
    }
    out
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    /// d(A, B) = d(B, A), with every figure the same, and the call is deterministic.
    #[test]
    fn symmetric_and_deterministic(seed in 0u64..5000, subs in 0usize..12, indels in 0usize..4) {
        let a = small_background(seed);
        let b = edit(&a, &mut Rng::new(seed + 1), subs, indels);
        let ab = r2(&a, &b);
        prop_assert_eq!(ab, r2(&b, &a));
        prop_assert_eq!(ab, r2(&a, &b));
    }

    /// An assembly against itself, with or without noise, has d = 0, and the
    /// filter leaves nothing to remove.
    #[test]
    fn no_false_snps_on_identical_inputs(seed in 0u64..5000, noisy in pbool::ANY) {
        let mut a = small_background(seed);
        if noisy {
            // Noise needs contigs over 40 kb; add the codes by hand instead.
            let mut rng = Rng::new(seed + 7);
            for _ in 0..20 {
                let ci = rng.range(0, a.len());
                let p = rng.range(100, a[ci].len() - 100);
                a[ci][p] = rng.pick(b"RYKMSWN");
            }
        }
        let r = r2(&a, &a.clone());
        prop_assert_eq!(r.unfiltered.d, 0);
        prop_assert_eq!(r.filtered.d, 0);
        prop_assert_eq!(r.bracket_substitutions, 0);
        prop_assert_eq!(r.skipped.total(), 0);
    }

    /// The same ambiguity codes in both genomes, or in one only, never add a difference.
    #[test]
    fn ambiguity_codes_add_no_difference(seed in 0u64..5000) {
        let a = small_background(seed);
        let mut b = a.clone();
        let mut rng = Rng::new(seed + 3);
        for _ in 0..15 {
            let ci = rng.range(0, b.len());
            let p = rng.range(100, b[ci].len() - 100);
            b[ci][p] = rng.pick(b"RYKMSWN-");
        }
        let r = r2(&a, &b);
        prop_assert_eq!(r.unfiltered.d, 0);
        prop_assert_eq!(r.exact.d, 0);
    }

    /// Contig order, contig orientation and case do not change any figure.
    #[test]
    fn invariant_under_contig_order_orientation_and_case(seed in 0u64..5000, subs in 1usize..12, indels in 0usize..3) {
        let a = small_background(seed);
        let b = edit(&a, &mut Rng::new(seed + 1), subs, indels);
        let base = r2(&a, &b);
        let mut rng = Rng::new(seed + 9);
        let (sa, sb) = (scramble(&a, &mut rng), scramble(&b, &mut rng));
        prop_assert_eq!(base, r2(&sa, &sb));
        prop_assert_eq!(base, r2(&sb, &sa));
    }

    /// R2 never reports fewer differences than exact CAST, and for substitutions
    /// alone (no indel) it counts no more than were made.
    #[test]
    fn r2_is_at_least_exact_and_invents_nothing(seed in 0u64..5000, subs in 0usize..15) {
        let a = small_background(seed);
        let b = edit(&a, &mut Rng::new(seed + 1), subs, 0);
        let r = r2(&a, &b);
        prop_assert!(r.unfiltered.d >= r.exact.d);
        prop_assert!(r.unfiltered.d <= subs as u64);
    }

    /// A single insertion or deletion alone makes no SNP.
    #[test]
    fn one_indel_alone_makes_no_snp(seed in 0u64..5000) {
        let a = small_background(seed);
        let b = edit(&a, &mut Rng::new(seed + 1), 0, 1);
        let r = r2(&a, &b);
        prop_assert_eq!(r.unfiltered.d, 0, "{:?}", r);
    }
}

#[test]
fn a_profile_with_the_wrong_assembly_is_refused() {
    let a = small_background(1);
    let pa = prof(&a);
    // The same contigs in another order: every position is now wrong.
    let swapped = vec![a[1].clone(), a[0].clone()];
    let e = bracket_distance(&pa, &swapped, &pa, &a, &FilterParams::default());
    assert!(e.is_err(), "{e:?}");
    // A profile compared with the assembly of an unrelated genome.
    let other = small_background(2);
    assert!(bracket_distance(&pa, &other, &pa, &a, &FilterParams::default()).is_err());
}
