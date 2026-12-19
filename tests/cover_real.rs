//! Replay of the labels thread's real-data results on real filtered distance matrices.
//!
//! The matrices are filtered d from released cast (a6b85ce) on public assemblies, in file
//! (accession) order, which stands in for public order. The numbers are MEASURED, not
//! proven: real filtered d violates the triangle inequality, so the no-false-split
//! guarantee (which needs a metric) fails for a few close pairs. The tests pin the
//! measured counts, so a change to the rule that changes them is seen, and they say in
//! the assertion messages that a failure is not a bug in a proof.
// Index loops over a matrix read clearer than iterator chains here.
#![allow(clippy::needless_range_loop)]
use cast::cover::*;

fn load(name: &str) -> (Vec<String>, Vec<Vec<u32>>) {
    let p = format!("{}/tests/expected/{name}", env!("CARGO_MANIFEST_DIR"));
    read_matrix(&std::fs::read_to_string(p).unwrap()).unwrap()
}

/// For each level: (close pairs with d <= t, of which not linked), counting a pair (a, b)
/// with a before b as linked when primary(a) is in ball(b).
fn unlinked(names: &[String], m: &[Vec<u32>], delta: u32) -> Vec<(usize, usize)> {
    let params = Params {
        delta,
        ..Params::default()
    };
    let n = names.len();
    let table = build_table(names.to_vec(), &vec![true; n], |a, b| m[a][b], &params);
    let addrs: Vec<Address> = (0..n)
        .map(|g| table.address_registered(g, |x| m[g][x]))
        .collect();
    (0..params.levels.len())
        .map(|li| {
            let t = params.levels[li];
            let (mut close, mut split) = (0, 0);
            for a in 0..n {
                for b in a + 1..n {
                    if m[a][b] <= t {
                        close += 1;
                        let pa = table.primary[li][a].unwrap();
                        if !addrs[b].ball[li].contains(&pa) {
                            split += 1;
                        }
                    }
                }
            }
            (close, split)
        })
        .collect()
}

#[test]
fn real_klebsiella_outbreak_39_genomes_delta_1() {
    let (names, m) = load("cover_kleb39_matrix.tsv");
    assert_eq!(names.len(), 39);
    let r = unlinked(&names, &m, 1);
    let close: Vec<usize> = r.iter().map(|x| x.0).collect();
    let split: Vec<usize> = r.iter().map(|x| x.1).collect();
    // labels thread: 0 of 741, 741, 740, 703, 604, 423 and 1 of 179 (t2)
    assert_eq!(close, [741, 741, 740, 703, 604, 423, 179]);
    assert_eq!(
        split,
        [0, 0, 0, 0, 0, 0, 1],
        "measured on real d, which is not a metric; not a proof"
    );
}

#[test]
fn real_campylobacter_300_genomes_non_metric_leaves_measured_splits() {
    let (names, m) = load("cover_cj300_matrix.tsv");
    assert_eq!(names.len(), 300);
    let d1 = unlinked(&names, &m, 1);
    let d2 = unlinked(&names, &m, 2);
    let close: Vec<usize> = d1.iter().map(|x| x.0).collect();
    // labels thread (T17): close pairs 8,292 / 6,171 / 5,111 / 3,084 / 1,770 / 1,013 / 555;
    // not linked 0 / 0 / 1 / 3 / 0 / 7 / 5 with delta 1 and 0 / 0 / 1 / 3 / 0 / 2 / 1 with delta 2
    assert_eq!(close, [8292, 6171, 5111, 3084, 1770, 1013, 555]);
    let s1: Vec<usize> = d1.iter().map(|x| x.1).collect();
    let s2: Vec<usize> = d2.iter().map(|x| x.1).collect();
    assert_eq!(s1, [0, 0, 1, 3, 0, 7, 5], "delta 1: measured, not a proof");
    assert_eq!(s2, [0, 0, 1, 3, 0, 2, 1], "delta 2: measured, not a proof");
}

/// The guarantee on this real set is conditional: count the triples that break the
/// triangle inequality, so the reader sees why zero is not reached.
#[test]
fn real_d_is_not_a_metric_so_the_guarantee_is_conditional() {
    let (_, m) = load("cover_kleb39_matrix.tsv");
    let n = m.len();
    let (mut triples, mut bad, mut worst) = (0u64, 0u64, 0u32);
    for a in 0..n {
        for b in 0..n {
            for c in 0..n {
                if a == b || b == c || a == c {
                    continue;
                }
                triples += 1;
                if m[a][c] > m[a][b] + m[b][c] {
                    bad += 1;
                    worst = worst.max(m[a][c] - m[a][b] - m[b][c]);
                }
            }
        }
    }
    // labels thread (T12): largest excess 13 SNPs on this set
    assert!(bad > 0, "expected real d to break the triangle inequality");
    assert_eq!(worst, 13);
    assert_eq!(triples, 39 * 38 * 37, "ordered triples of distinct genomes");
}
