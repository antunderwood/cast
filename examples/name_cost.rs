//! Split the cost of one naming comparison into its parts (thread "Speed up
//! CAST naming"): file read, parse, hash check, unfiltered merge, and the
//! recombination filter.
//!
//! Usage: cargo run --release --example name_cost -- A.castp B.castp [REPEATS]

use cast::recomb::filtered_distance_by_sorting;
use cast::{distance, filtered_distance, read_profile, FilterParams};
use std::path::Path;
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (a, b) = (Path::new(&args[1]), Path::new(&args[2]));
    let reps: usize = args.get(3).map_or(5, |s| s.parse().unwrap());
    let ms = |t: Instant| t.elapsed().as_secs_f64() * 1000.0 / reps as f64;

    let t = Instant::now();
    for _ in 0..reps {
        std::hint::black_box(std::fs::read(b).unwrap());
    }
    println!("file_read_ms\t{:.1}", ms(t));

    let t = Instant::now();
    for _ in 0..reps {
        std::hint::black_box(read_profile(b).unwrap());
    }
    println!("read_and_parse_ms\t{:.1}", ms(t));

    let pa = read_profile(a).unwrap();
    let pb = read_profile(b).unwrap();
    let t = Instant::now();
    for _ in 0..reps {
        std::hint::black_box(pb.hash());
    }
    println!("hash_ms\t{:.1}", ms(t));

    let t = Instant::now();
    let mut c = None;
    for _ in 0..reps {
        c = Some(distance(&pa, &pb).unwrap());
    }
    println!("merge_ms\t{:.1}", ms(t));
    let params = FilterParams::default();
    let t = Instant::now();
    let mut g = None;
    for _ in 0..reps {
        g = Some(filtered_distance_by_sorting(&pa, &pb, &params).unwrap());
    }
    println!("filtered_by_sorting_ms\t{:.1}", ms(t));
    let t = Instant::now();
    let first = filtered_distance(&pa, &pb, &params).unwrap();
    println!(
        "first_call_with_order_ms\t{:.1}",
        t.elapsed().as_secs_f64() * 1000.0
    );
    let t = Instant::now();
    let mut f = None;
    for _ in 0..reps {
        f = Some(filtered_distance(&pa, &pb, &params).unwrap());
    }
    println!("filtered_distance_ms\t{:.1}", ms(t));
    let (c, f) = (c.unwrap(), f.unwrap());
    assert_eq!(f, g.unwrap());
    assert_eq!(f, first);
    println!(
        "sites\t{}\t{}\nd_n\t{}\t{}\nfiltered_d_n\t{}\t{}",
        pa.sites().len(),
        pb.sites().len(),
        c.d,
        c.n,
        f.filtered.d,
        f.filtered.n
    );
}
