//! Record 0007: the single-copy filter counts repeat copies on the assembly as it
//! is before the per-base read mask, and the mask only removes sites.
//!
//! Ticket A acceptance tests 1 to 3, with a brute-force check on random genomes.

use cast::{profile_assembly, profile_assembly_masked, Profile};
use proptest::prelude::*;
use std::collections::BTreeSet;

const K: usize = 31;

/// A deterministic pseudo-random base string (LCG), so the fixtures never change.
fn dna(seed: u64, len: usize) -> Vec<u8> {
    let mut x = seed;
    (0..len)
        .map(|_| {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 62) as usize]
        })
        .collect()
}

/// 200 bases: 69 unique, a 61 base repeat, 9 unique, the same repeat again, then unique.
/// Returns the genome and the start of each repeat copy.
fn repeat_genome() -> (Vec<u8>, usize, usize) {
    let rep = dna(7, 61);
    let mut g = dna(1, 40);
    let c1 = g.len();
    g.extend(&rep);
    g.extend(dna(2, 30));
    let c2 = g.len();
    g.extend(&rep);
    g.extend(dna(3, 200 - g.len()));
    assert_eq!(g.len(), 200);
    (g, c1, c2)
}

fn none(contigs: &[Vec<u8>]) -> Vec<Vec<bool>> {
    contigs.iter().map(|c| vec![false; c.len()]).collect()
}

fn mask_at(len: usize, at: &[usize]) -> Vec<bool> {
    let mut m = vec![false; len];
    for &p in at {
        m[p] = true;
    }
    m
}

/// Offsets (middle bases) of the profile's sites on contig 0.
fn offsets(p: &Profile) -> BTreeSet<u32> {
    p.positions().iter().map(|s| s.offset).collect()
}

/// The literal order, which record 0007 replaces: write N, then profile.
fn literal_order(g: &[u8], mask: &[bool]) -> Profile {
    let m: Vec<u8> = g
        .iter()
        .zip(mask)
        .map(|(&b, &x)| if x { b'N' } else { b })
        .collect();
    profile_assembly(&[m], K).unwrap().0
}

#[test]
fn masking_three_bases_in_one_copy_never_lets_the_other_copy_in() {
    let (g, c1, c2) = repeat_genome();
    // Three masked bases inside copy 1, more than one per window.
    let mask = mask_at(200, &[c1 + 20, c1 + 24, c1 + 28]);
    // Sites whose whole window lies inside copy 2: middle base 15 or more
    // bases from each end. Sites nearer the ends have unique flank on one side.
    let in_copy2 = |o: u32| ((c2 + 15) as u32..=(c2 + 45) as u32).contains(&o);

    // The literal order: the profile holds sites of copy 2. This is the defect.
    let lit = literal_order(&g, &mask);
    assert!(
        offsets(&lit).iter().any(|&o| in_copy2(o)),
        "the literal order should let copy 2 in; if it does not, the fixture tests nothing"
    );

    // Count before the mask: no site of copy 2, and none of copy 1.
    let (p, counts) = profile_assembly_masked(std::slice::from_ref(&g), &[mask], K, 1).unwrap();
    assert!(offsets(&p).iter().all(|&o| !in_copy2(o)));
    // A site in copy 1 whose window holds a masked base was dropped by the
    // mask, not by the copy count, and every window is accounted for once.
    assert_eq!(
        counts.windows,
        counts.removed_non_acgt
            + counts.removed_palindromic
            + counts.removed_not_single_copy
            + counts.removed_masked
            + counts.sites
    );
}

#[test]
fn masking_either_copy_gives_the_same_sites() {
    let (g, c1, c2) = repeat_genome();
    let m1 = mask_at(200, &[c1 + 10, c1 + 30, c1 + 50]);
    let m2 = mask_at(200, &[c2 + 10, c2 + 30, c2 + 50]);
    let (a, _) = profile_assembly_masked(std::slice::from_ref(&g), &[m1], K, 1).unwrap();
    let (b, _) = profile_assembly_masked(std::slice::from_ref(&g), &[m2], K, 1).unwrap();
    // Lab A masks copy 1, lab B masks copy 2. Neither holds a repeat site, so
    // no paralog pair is compared and d = 0 at every shared site.
    let d = cast::distance(&a, &b).unwrap();
    assert_eq!(d.d, 0);
    assert!(d.n > 0);
    // The literal order is the contrast: copy-2 sites enter A's profile and
    // copy-1 sites enter B's, under the same identifiers.
    let la = literal_order(
        &repeat_genome().0,
        &mask_at(200, &[c1 + 10, c1 + 30, c1 + 50]),
    );
    let lb = literal_order(
        &repeat_genome().0,
        &mask_at(200, &[c2 + 10, c2 + 30, c2 + 50]),
    );
    let ids = |p: &Profile| p.sites().iter().map(|s| s.id).collect::<BTreeSet<_>>();
    assert!(
        ids(&la) != ids(&lb),
        "literal order gives two labs different repeat sites"
    );
}

#[test]
fn without_a_mask_the_profile_is_byte_identical() {
    for seed in 1..8u64 {
        let g = dna(seed, 3000);
        let contigs = vec![g[..1700].to_vec(), g[1700..].to_vec()];
        let (plain, pc) = profile_assembly(&contigs, K).unwrap();
        let (masked, mc) = profile_assembly_masked(&contigs, &none(&contigs), K, 1).unwrap();
        assert_eq!(plain, masked);
        assert_eq!(plain.hash(), masked.hash());
        assert_eq!(mc.removed_masked, 0);
        assert_eq!(pc, mc);
    }
}

#[test]
fn mask_shape_errors_are_refused() {
    let g = vec![dna(1, 100)];
    assert!(profile_assembly_masked(&g, &[], K, 1).is_err());
    assert!(profile_assembly_masked(&g, &[vec![false; 99]], K, 1).is_err());
}

/// Brute force: sites of the unmasked profile whose window holds no masked base.
fn brute(contigs: &[Vec<u8>], mask: &[Vec<bool>]) -> Vec<(u64, u8)> {
    let (full, _) = profile_assembly(contigs, K).unwrap();
    let f = (K - 1) / 2;
    full.sites()
        .iter()
        .zip(full.positions())
        .filter(|(_, pos)| {
            let m = &mask[pos.contig as usize];
            let o = pos.offset as usize;
            !m[o - f..=o + f].iter().any(|&x| x)
        })
        .map(|(s, _)| (s.id, s.allele))
        .collect()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(48))]

    /// The masked profile is exactly the unmasked profile minus the sites whose
    /// window holds a masked base. The mask never adds a site.
    #[test]
    fn mask_only_removes_sites(
        seed in 0u64..1000,
        repeat in 0usize..2,
        cuts in proptest::collection::vec(0usize..600, 0..12),
    ) {
        let mut g = dna(seed, 600);
        if repeat == 1 {
            let r = g[50..120].to_vec();
            g[300..370].copy_from_slice(&r);
        }
        let contigs = vec![g];
        let mask = vec![mask_at(600, &cuts)];
        let (p, _) = profile_assembly_masked(&contigs, &mask, K, 1).unwrap();
        let got: Vec<(u64, u8)> = p.sites().iter().map(|s| (s.id, s.allele)).collect();
        prop_assert_eq!(got, brute(&contigs, &mask));
    }

    /// Masking one copy or the other of a repeat gives profiles that agree at
    /// every shared site, whatever bases are masked.
    #[test]
    fn masking_different_copies_never_adds_a_difference(
        seed in 0u64..1000,
        a in proptest::collection::vec(0usize..70, 1..6),
        b in proptest::collection::vec(0usize..70, 1..6),
    ) {
        let mut g = dna(seed, 600);
        let r = g[50..120].to_vec();
        g[300..370].copy_from_slice(&r);
        let ma: Vec<usize> = a.iter().map(|x| 50 + x).collect();
        let mb: Vec<usize> = b.iter().map(|x| 300 + x).collect();
        let (pa, _) = profile_assembly_masked(&[g.clone()], &[mask_at(600, &ma)], K, 1).unwrap();
        let (pb, _) = profile_assembly_masked(&[g.clone()], &[mask_at(600, &mb)], K, 1).unwrap();
        prop_assert_eq!(cast::distance(&pa, &pb).unwrap().d, 0);
        // And the thread count never changes the bytes.
        let (pt, _) = profile_assembly_masked(&[g], &[mask_at(600, &ma)], K, 4).unwrap();
        prop_assert_eq!(pa, pt);
    }
}
