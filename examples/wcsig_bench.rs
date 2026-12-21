//! Parity and timing for window-capped signatures.
//! Usage: wcsig_bench WINDOW_BP CAP BITS FOUNDER.castp G1.castp [G2.castp ...]
//! Prints one line per genome: the signature as little-endian hex words, and at the end
//! the mean time per signature distance and per signature build.
use cast::wcsig::{signature_distance, window_signature, WindowCapParams};
use std::time::Instant;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p = WindowCapParams::new(
        a[1].parse().unwrap(),
        a[2].parse().unwrap(),
        a[3].parse().unwrap(),
    )
    .unwrap();
    let f = cast::read_profile(std::path::Path::new(&a[4])).unwrap();
    let mut sigs = Vec::new();
    let t0 = Instant::now();
    for g in &a[5..] {
        let gp = cast::read_profile(std::path::Path::new(g)).unwrap();
        let t = Instant::now();
        let s = window_signature(&gp, &f, p).unwrap();
        sigs.push((t.elapsed(), s.clone()));
        println!(
            "{}\t{}",
            g,
            s.words
                .iter()
                .map(|w| format!("{:016x}", w))
                .collect::<Vec<_>>()
                .join("")
        );
    }
    let _ = t0;
    let build: f64 = sigs.iter().map(|(t, _)| t.as_secs_f64()).sum::<f64>() / sigs.len() as f64;
    let reps = 2_000_000u64;
    let mut acc = 0u64;
    let t = Instant::now();
    for r in 0..reps {
        let (x, y) = (
            &sigs[(r as usize) % sigs.len()].1,
            &sigs[(r as usize * 7 + 1) % sigs.len()].1,
        );
        acc += u64::from(signature_distance(x, y));
    }
    let per = t.elapsed().as_secs_f64() / reps as f64;
    eprintln!(
        "build_s_per_genome_vs_founder {:.4} distance_ns {:.1} (acc {})",
        build,
        per * 1e9,
        acc
    );
}
