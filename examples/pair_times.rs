//! CPU time of one comparison, old filter against new, on a fixed random sample
//! of pairs (thread "Speed up CAST naming", issue 89).
//!
//! Usage: cargo run --release --example pair_times -- PROFILE_DIR ACCESSIONS PAIRS SEED
//!
//! ACCESSIONS: a file with one accession per line (profiles are
//! PROFILE_DIR/<accession>.castp). Draws PAIRS pairs of distinct accessions with
//! a fixed generator (splitmix64 from SEED), reads both profiles, and times on
//! one thread: `filtered_distance_by_sorting` (the filter before issue 89) and
//! `filtered_distance` (with the position order already made, as in a naming
//! run, where it is made once per profile read). Checks that the two agree.
//! Prints one row per pair, then the medians. Also prints the median time to
//! read, check and order one profile.

use cast::recomb::filtered_distance_by_sorting;
use cast::{filtered_distance, read_profile, FilterParams};
use std::path::Path;
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let dir = Path::new(&a[1]);
    let accs: Vec<String> = std::fs::read_to_string(&a[2])
        .unwrap()
        .lines()
        .filter(|l| !l.is_empty())
        .map(String::from)
        .collect();
    let pairs: usize = a[3].parse().unwrap();
    let mut state: u64 = a[4].parse().unwrap();
    let mut next = || {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    let params = FilterParams::default();
    let (mut old_ms, mut new_ms, mut load_ms) = (Vec::new(), Vec::new(), Vec::new());
    println!("a\tb\td\tn\tfiltered_d\tfiltered_n\told_ms\tnew_ms");
    for _ in 0..pairs {
        let i = (next() % accs.len() as u64) as usize;
        let mut j = (next() % accs.len() as u64) as usize;
        while j == i {
            j = (next() % accs.len() as u64) as usize;
        }
        let mut load = |acc: &str| {
            let t = Instant::now();
            let p = read_profile(&dir.join(format!("{acc}.castp"))).unwrap();
            std::hint::black_box(p.hash());
            // A comparison of the profile with itself makes its position order.
            std::hint::black_box(filtered_distance(&p, &p, &params).unwrap());
            load_ms.push(t.elapsed().as_secs_f64() * 1000.0);
            p
        };
        let (pa, pb) = (load(&accs[i]), load(&accs[j]));
        let t = Instant::now();
        let old = filtered_distance_by_sorting(&pa, &pb, &params).unwrap();
        old_ms.push(t.elapsed().as_secs_f64() * 1000.0);
        let t = Instant::now();
        let new = filtered_distance(&pa, &pb, &params).unwrap();
        new_ms.push(t.elapsed().as_secs_f64() * 1000.0);
        assert_eq!(old, new, "{} {}", accs[i], accs[j]);
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}",
            accs[i],
            accs[j],
            new.unfiltered.d,
            new.unfiltered.n,
            new.filtered.d,
            new.filtered.n,
            old_ms.last().unwrap(),
            new_ms.last().unwrap()
        );
    }
    let median = |v: &mut Vec<f64>| {
        v.sort_by(|x, y| x.partial_cmp(y).unwrap());
        v[v.len() / 2]
    };
    println!("# median_old_ms\t{:.1}", median(&mut old_ms));
    println!("# median_new_ms\t{:.1}", median(&mut new_ms));
    println!(
        "# median_profile_read_check_order_ms\t{:.1}",
        median(&mut load_ms)
    );
}
