//! Determinism: the same assembly gives a byte-identical profile file on every
//! platform and with any thread count (ticket 6, #16; spec issue #7 rule 7).
//! Every input is profiled with `--threads 1` and `--threads 8`.
//!
//! The same constants are checked on Linux x86_64 and macOS arm64 in CI, so a
//! pass on both means the files are byte-identical across the two platforms.
//!
//! Independent checks:
//! - Tiny files: the profile hash printed by `cast profile` equals the hash that
//!   scripts/profile_hash.py computes from the ticket 1 expected profiles (no code
//!   shared with the crate). The whole-file SHA-256 (which also covers the
//!   positions part) was recorded from this crate on Linux on 2026-12-07.
//! - Simulated assemblies: the (identifier, allele) set equals the PoC digest in
//!   tests/expected/m1/sim_profiles.tsv. The profile hash and file SHA-256 were
//!   recorded from this crate on Linux on 2026-12-07.
//!
//! The simulated assemblies are not in the repository. CI writes them with
//! `python3 poc/sim.py <dir>` and sets CAST_SIM_DIR; locally run
//! `CAST_SIM_DIR=<dir> cargo test --release --test determinism -- --include-ignored`.
//!
//! Run: cargo test --test determinism

use sha2::{Digest, Sha256};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const THREADS: [&str; 2] = ["1", "8"];

/// (input, profile hash, SHA-256 of the whole profile file).
const TINY: [(&str, &str, &str); 3] = [
    (
        "a",
        // python3 scripts/profile_hash.py tests/expected/m1/tiny_profile_a.tsv
        "3016d05f14a386c6ab6e65a55f7e86a0b774ad8827df9f90eac1ead24f7ee75f",
        "5437267fbd81ca9502addf4fca01380323e81d7698a5f08e2b1bee451c37bbff",
    ),
    (
        "b",
        "6c9934302fc5a82f3102e01d8b392e2f04c63d515a7c186b8d9e0fd5ff8c67a1",
        "5f794f4cef80e50278f473c5a3ba025645b594a474011d1adb4f378218126d18",
    ),
    (
        "c",
        "1c547f48be5cb4906976a57d0cd1440d6eef3f254127f44c3eba873df0c7d30e",
        "da6d5898643dcbb1411a48b8073d9eb8800aeb843f52436b8b0d84a8cba53e4d",
    ),
];

/// Five simulated assemblies: two lineages, an outbreak isolate from both labs,
/// and a recombinant. (name, profile hash, SHA-256 of the whole profile file).
const SIM: [(&str, &str, &str); 5] = [
    (
        "L1_bg0@labA",
        "9fe06fded2c0f759a33d1f80e1ba63baa8038312148a54bd1f929dfa8b438a5e",
        "c5f298202c808a7dab1749f05a87595441658b7ca070b1ba8dbd6e4aeeb20565",
    ),
    (
        "L3_bg1@labA",
        "de94b34b5d898e8a46af8f9cce40a8bddf7b8d380cf7e04efda166b4e12fa666",
        "2bf3cc5280520160a230f5ea1e0ddd623c0e7b2be8e8db41079e4bad75ea953e",
    ),
    (
        "OB00@labA",
        "bdeeb55a7b7cf193925c762b5592116f61b4282f42ff66b7425368c11b6e6566",
        "c400ee60a606bb90117976b40f9f2cdefe542a2c3b2699ba4ef7f9212efbd133",
    ),
    (
        "OB00@labB",
        "61e1f0ed699d91d9fe8b6cae2478d314e848b7fa17c768952d830941e88e3734",
        "c6220a12a3971ce56299b7e30c86469f1f307eff85e243b557c427ec612e31f6",
    ),
    (
        "OB05@labA",
        "acc2b8a90254f54914a0a427e2e072b5bb94b32455dce6e0001b97e02a4f064b",
        "9c95f9590cbd8ac9ffda8b07ed37906f017698a3feb3fb24551976654153c555",
    ),
];

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

fn sha256_file(path: &Path) -> String {
    hex(&Sha256::digest(
        fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())),
    ))
}

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("determinism")
        .join(test);
    fs::create_dir_all(&d).unwrap();
    d
}

/// Runs `cast profile` and returns the printed profile hash and the file SHA-256.
fn profile(input: &Path, output: &Path, extra: &[&str]) -> (String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_cast"))
        .arg("profile")
        .arg(input)
        .arg("-o")
        .arg(output)
        .args(extra)
        .output()
        .expect("run cast");
    assert!(
        out.status.success(),
        "{}: {}",
        input.display(),
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let hash = stdout
        .lines()
        .find_map(|l| l.strip_prefix("profile_hash\t"))
        .expect("profile_hash line")
        .to_string();
    (hash, sha256_file(output))
}

#[test]
fn tiny_files_give_the_recorded_bytes() {
    let dir = out_dir("tiny");
    for (name, hash, file_sha) in TINY {
        let input = Path::new(ROOT).join(format!("tests/test-files/m1/{name}.fa"));
        for t in THREADS {
            let got = profile(
                &input,
                &dir.join(format!("{name}_t{t}.castp")),
                &["--threads", t],
            );
            assert_eq!(
                got,
                (hash.to_string(), file_sha.to_string()),
                "{name}, {t} threads"
            );
        }
    }
}

/// The PoC digest: SHA-256 of lines "<site_id decimal>\t<allele>\n" in ascending
/// site_id (tests/expected/m1/provenance.json).
fn poc_digest(path: &Path) -> String {
    let p = cast::read_profile(path).unwrap();
    let mut h = Sha256::new();
    for s in p.sites() {
        h.update(format!("{}\t{}\n", s.id, s.allele as char).as_bytes());
    }
    hex(&h.finalize())
}

#[test]
#[ignore = "needs CAST_SIM_DIR (poc/sim.py output); CI sets it"]
fn simulated_assemblies_give_the_recorded_bytes() {
    let sim = PathBuf::from(std::env::var("CAST_SIM_DIR").expect("set CAST_SIM_DIR"));
    let expected =
        fs::read_to_string(Path::new(ROOT).join("tests/expected/m1/sim_profiles.tsv")).unwrap();
    let dir = out_dir("sim");
    for (name, hash, file_sha) in SIM {
        let row: Vec<&str> = expected
            .lines()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|f| f[0] == name)
            .unwrap_or_else(|| panic!("{name} not in sim_profiles.tsv"));
        let input = sim.join(format!("{name}.fa"));
        assert_eq!(sha256_file(&input), row[1], "{name}: input differs");
        for t in THREADS {
            let output = dir.join(format!("{name}_t{t}.castp"));
            let got = profile(&input, &output, &["--threads", t]);
            assert_eq!(
                poc_digest(&output),
                row[3],
                "{name}, {t} threads: sites differ from the PoC"
            );
            assert_eq!(
                got,
                (hash.to_string(), file_sha.to_string()),
                "{name}, {t} threads"
            );
        }
    }
    // The same input gzipped, at 8 threads.
    let (name, hash, file_sha) = SIM[3];
    let gz = dir.join(format!("{name}.fa.gz"));
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    std::io::Write::write_all(&mut enc, &fs::read(sim.join(format!("{name}.fa"))).unwrap())
        .unwrap();
    fs::write(&gz, enc.finish().unwrap()).unwrap();
    let got = profile(
        &gz,
        &dir.join(format!("{name}_gz.castp")),
        &["--threads", "8"],
    );
    assert_eq!(
        got,
        (hash.to_string(), file_sha.to_string()),
        "{name} gzipped"
    );
}

// ---------------------------------------------------------------- thread counts

use proptest::prelude::*;

/// Random multi-contig genomes with a repeat copied to two other contigs (once as
/// its reverse complement), and a few ambiguous bases, so that the single-copy
/// filter must see every contig. Three copies catch a filter that runs per
/// thread and then again over all.
fn genome() -> impl Strategy<Value = Vec<Vec<u8>>> {
    (
        proptest::collection::vec(
            proptest::collection::vec(prop::sample::select(b"ACGTACGTNR".to_vec()), 0..300),
            1..12,
        ),
        any::<prop::sample::Index>(),
        any::<prop::sample::Index>(),
        any::<prop::sample::Index>(),
    )
        .prop_map(|(mut g, from, to, to2)| {
            let (a, b, c) = (from.index(g.len()), to.index(g.len()), to2.index(g.len()));
            if g[a].len() >= 60 {
                let rep = g[a][..60].to_vec();
                let rc: Vec<u8> = rep
                    .iter()
                    .rev()
                    .map(|x| match x {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        b'T' => b'A',
                        b'R' => b'Y',
                        y => *y,
                    })
                    .collect();
                g[b].extend_from_slice(&rep);
                g[c].extend_from_slice(&rc);
            }
            g
        })
}

proptest! {
    #![proptest_config(ProptestConfig {
        cases: 200,
        failure_persistence: None,
        ..ProptestConfig::default()
    })]

    /// Any thread count gives the same profile, positions and window counts as 1.
    #[test]
    fn thread_count_never_changes_the_profile(
        g in genome(),
        t in 2usize..17,
        k in prop::sample::select(vec![5usize, 11, 31]),
    ) {
        let one = cast::profile_assembly_threads(&g, k, 1).unwrap();
        let many = cast::profile_assembly_threads(&g, k, t).unwrap();
        prop_assert_eq!(&many.0, &one.0);
        prop_assert_eq!(many.1, one.1);
        prop_assert_eq!(cast::io::hashed_bytes(&many.0), cast::io::hashed_bytes(&one.0));
    }
}
