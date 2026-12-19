//! Conformance vectors for R2 (record 0009, "Tests" in Consequences): close SNP pairs,
//! a SNP next to an indel, an insertion plus a deletion, and reversed contigs.
//! Hand-built genomes, so the expected figures are fixed numbers, not a second
//! implementation.

mod common;
use cast::bracket::bracket_distance;
use cast::{profile_assembly, FilterParams};
use common::{random_contig, revcomp, Rng};

fn genome() -> Vec<u8> {
    random_contig(&mut Rng::new(77), 6000, 0.5)
}

fn run(a: &[u8], b: &[u8]) -> cast::bracket::BracketComparison {
    let (a, b) = (vec![a.to_vec()], vec![b.to_vec()]);
    let pa = profile_assembly(&a, 31).unwrap().0;
    let pb = profile_assembly(&b, 31).unwrap().0;
    bracket_distance(&pa, &a, &pb, &b, &FilterParams::default()).unwrap()
}

fn flip(b: u8) -> u8 {
    if b == b'A' {
        b'C'
    } else {
        b'A'
    }
}

#[test]
fn two_snps_one_to_fifteen_bases_apart_are_both_counted() {
    for gap in 1..=15usize {
        let a = genome();
        let mut b = a.clone();
        b[3000] = flip(b[3000]);
        b[3000 + gap] = flip(b[3000 + gap]);
        let r = run(&a, &b);
        assert_eq!(r.exact.d, 0, "gap {gap}: exact CAST sees neither SNP");
        assert_eq!(r.unfiltered.d, 2, "gap {gap}");
        assert_eq!(r.bracket_substitutions, 2);
    }
}

#[test]
fn an_isolated_snp_is_counted_by_the_site_not_by_a_bracket() {
    let a = genome();
    let mut b = a.clone();
    b[3000] = flip(b[3000]);
    let r = run(&a, &b);
    assert_eq!(
        (r.exact.d, r.unfiltered.d, r.bracket_substitutions),
        (1, 1, 0)
    );
}

#[test]
fn a_snp_beside_a_deletion_is_counted_once_and_the_deletion_is_not_a_snp() {
    let a = genome();
    let mut found = 0;
    for gap in [3usize, 5, 8, 10] {
        let mut b = a.clone();
        b[3000 + gap] = flip(b[3000 + gap]);
        b.drain(3000..3003);
        let r = run(&a, &b);
        assert_eq!(r.exact.d, 0);
        // A SNP right after a deletion is not countable when it turns the base into
        // the one that the deletion would otherwise remove first: one deletion of
        // another stretch then explains the whole difference (record 0009, open
        // point on ambiguity; the same 2 of 60 events as the held-out spike-in).
        let ambiguous = gap == 3 && flip(a[3003]) == a[3000];
        assert_eq!(
            r.unfiltered.d,
            if ambiguous { 0 } else { 1 },
            "gap {gap}: {r:?}"
        );
        assert_eq!(r.indel_events, 1);
        found += 1;
    }
    assert_eq!(found, 4);
}

#[test]
fn a_snp_beside_an_insertion_is_counted_once() {
    let a = genome();
    let mut b = a.clone();
    b[3004] = flip(b[3004]);
    for _ in 0..3 {
        b.insert(3000, b'G');
    }
    let r = run(&a, &b);
    assert_eq!((r.exact.d, r.unfiltered.d, r.indel_events), (0, 1, 1));
}

#[test]
fn an_insertion_and_a_deletion_of_one_base_close_together_make_no_snp() {
    let a = genome();
    // Delete one base, insert one base 6 bases on: the stretches have equal length
    // but differ across the 6 shifted columns, so the alignment is used.
    let mut b = a.clone();
    b.remove(3000);
    b.insert(3007, b'T');
    let r = run(&a, &b);
    assert_eq!(r.unfiltered.d, 0, "{r:?}");
    assert_eq!(r.indel_events, 2);
}

#[test]
fn reversed_contigs_give_the_same_figures() {
    let a = genome();
    let mut b = a.clone();
    b[2000] = flip(b[2000]);
    b[2004] = flip(b[2004]);
    b.drain(4000..4002);
    let base = run(&a, &b);
    assert_eq!(run(&revcomp(&a), &b), base);
    assert_eq!(run(&a, &revcomp(&b)), base);
    assert_eq!(run(&revcomp(&a), &revcomp(&b)), base);
    assert_eq!(run(&b, &a), base);
}

#[test]
fn an_ambiguity_code_between_anchors_is_not_a_snp() {
    let a = genome();
    let mut b = a.clone();
    b[3000] = b'R';
    b[3004] = flip(b[3004]);
    let r = run(&a, &b);
    assert_eq!(r.unfiltered.d, 1);
}
