//! Speed of `cast profile` and `cast dist` on one public assembly and one pair
//! (milestone 1, ticket 8, issue 18). A report, not a gate.
//!
//! Inputs, pinned by accession and by profile hash (Ant, 2026-12-07):
//! - A: Salmonella Typhimurium LT2, GCF_000006945.2 (chromosome and pSLT).
//! - B: Salmonella Typhimurium SL1344, GCF_000210855.2 (chromosome and 3 plasmids).
//!
//! Run (see analysis/m1_bench/README.md for the download commands):
//!
//! ```text
//! CAST_BENCH_A=.../GCF_000006945.2_ASM694v2_genomic.fna.gz \
//! CAST_BENCH_B=.../GCF_000210855.2_ASM21085v2_genomic.fna.gz \
//! cargo bench --bench profile
//! ```
//!
//! Without the two variables the bench prints how to get the files and stops, so
//! `cargo bench` with no data does not fail. Times are wall-clock on one thread,
//! with `std::time::Instant`; peak memory is measured outside, with
//! GNU `/usr/bin/time -v` on the `cast` command (the independent check of the
//! ticket). The timed region excludes freeing memory and writing the profile.
//! The targets are a proposal (issue 7, open question 5): profile under 5 s on one
//! core, pair under 1 s.

use std::env;
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};

use cast::{
    distance, profile_assembly, read_assembly, read_profile, write_profile, DEFAULT_K, SPEC_VERSION,
};

/// Profile hashes of the pinned assemblies with `cast:1-dev.1`, k = 31. They make sure
/// that the bench times the pinned genomes and not some other file.
const LT2_HASH: &str = "543b383c2e0cfd2711e5232a42b3c5073a83f41c63d10b7acb921ab9f771af7b";
const SL1344_HASH: &str = "602e65bfd5be3ede72126375cbf30e158ad2fab4da80ec4f9a48c6f7f36a94eb";

const RUNS: usize = 5;
const PROFILE_TARGET: Duration = Duration::from_secs(5);
const PAIR_TARGET: Duration = Duration::from_secs(1);

fn input(var: &str) -> Option<PathBuf> {
    env::var_os(var).map(PathBuf::from)
}

/// Median and the slowest of the runs.
fn summary(mut times: Vec<Duration>) -> (Duration, Duration) {
    times.sort();
    (times[times.len() / 2], times[times.len() - 1])
}

fn verdict(slowest: Duration, target: Duration) -> &'static str {
    if slowest < target {
        "under target"
    } else {
        "OVER TARGET"
    }
}

/// Reads and profiles one assembly on one thread, `RUNS` times. Checks the profile
/// hash after the first run, so a wrong file stops the bench early. Returns the
/// times and the profile of the last run.
fn time_profile(path: &Path, var: &str, pinned: &str) -> (Vec<Duration>, cast::Profile) {
    let mut times = Vec::with_capacity(RUNS);
    let mut last = None;
    for _ in 0..RUNS {
        let start = Instant::now();
        let contigs = read_assembly(path).expect("read assembly");
        let seqs: Vec<Vec<u8>> = contigs.into_iter().map(|c| c.seq).collect();
        let (profile, _counts) = profile_assembly(&seqs, DEFAULT_K).expect("profile");
        times.push(start.elapsed());
        assert_eq!(profile.hash(), pinned, "{var} is not the pinned assembly");
        last = Some(profile);
    }
    (times, last.expect("RUNS > 0"))
}

/// Removes the temporary folder also when the bench stops on an error.
struct TempDir(PathBuf);

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn main() {
    // `cargo bench` passes `--bench`; `cargo test --benches` does not. Run the
    // timings only under `cargo bench`, so that a test run never needs the data.
    if !env::args().any(|a| a == "--bench") {
        return;
    }
    let (Some(a_path), Some(b_path)) = (input("CAST_BENCH_A"), input("CAST_BENCH_B")) else {
        eprintln!(
            "profile bench: set CAST_BENCH_A (LT2, GCF_000006945.2) and CAST_BENCH_B \
             (SL1344, GCF_000210855.2) to the NCBI genomic FASTA files; see \
             analysis/m1_bench/README.md. Nothing was timed."
        );
        return;
    };

    let (a_times, a) = time_profile(&a_path, "CAST_BENCH_A", LT2_HASH);
    let (b_times, b) = time_profile(&b_path, "CAST_BENCH_B", SL1344_HASH);

    // A pair as `cast dist` does it: read both profile files, then compare. The
    // files were just written, so they are read from the page cache.
    let dir = TempDir(env::temp_dir().join(format!("cast-bench-{}", std::process::id())));
    std::fs::create_dir_all(&dir.0).expect("temporary folder");
    let (a_file, b_file) = (dir.0.join("lt2.castp"), dir.0.join("sl1344.castp"));
    write_profile(&a_file, &a).expect("write A");
    write_profile(&b_file, &b).expect("write B");
    let mut pair_times = Vec::with_capacity(RUNS);
    let mut compare_times = Vec::with_capacity(RUNS);
    let mut result = None;
    for _ in 0..RUNS {
        let start = Instant::now();
        let pa = read_profile(&a_file).expect("read A");
        let pb = read_profile(&b_file).expect("read B");
        let mid = Instant::now();
        let c = distance(&pa, &pb).expect("same version and k");
        compare_times.push(mid.elapsed());
        pair_times.push(start.elapsed());
        result = Some(c);
    }
    drop(dir);
    let c = result.expect("RUNS > 0");

    let (p_med, p_max) = summary(a_times);
    let (b_med, b_max) = summary(b_times);
    let (d_med, d_max) = summary(pair_times);
    let (c_med, c_max) = summary(compare_times);
    println!("{SPEC_VERSION}, k {DEFAULT_K}, one thread, {RUNS} runs each (median, slowest)");
    println!(
        "profile LT2 ({} sites, read + profile): {:.3} s, {:.3} s ({})",
        a.sites().len(),
        p_med.as_secs_f64(),
        p_max.as_secs_f64(),
        verdict(p_max, PROFILE_TARGET)
    );
    println!(
        "profile SL1344 ({} sites, read + profile): {:.3} s, {:.3} s ({})",
        b.sites().len(),
        b_med.as_secs_f64(),
        b_max.as_secs_f64(),
        verdict(b_max, PROFILE_TARGET)
    );
    println!(
        "pair LT2 vs SL1344 (read 2 profiles + compare): {:.3} s, {:.3} s ({})",
        d_med.as_secs_f64(),
        d_max.as_secs_f64(),
        verdict(d_max, PAIR_TARGET)
    );
    println!(
        "  of which compare only: {:.3} s, {:.3} s",
        c_med.as_secs_f64(),
        c_max.as_secs_f64()
    );
    println!(
        "pair result (unfiltered, no per-base mask): d {}, n {}",
        c.d, c.n
    );
}
