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
//! All hashes are for spec version `cast:1-dev.1` (issue 31); the version string
//! is part of both. If a hash here fails after a change to the code, the change
//! alters profiles: raise N in SPEC_VERSION (src/lib.rs) and in docs/SPEC.md
//! section 1, update the default in scripts/profile_hash.py, and record the new
//! hashes. Do not record new hashes under the old N: on a PR, CI runs
//! scripts/check_version_bump.sh, which refuses a changed hash without N + 1.
//! The hashes catch only changes that these inputs show; a rule change that no
//! input here reaches (for example very short contigs or long repeats) passes.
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

/// Added to every hash failure (issue 31).
const BUMP: &str = "If the profile changed on purpose: raise N in SPEC_VERSION \
                    (cast:1-dev.N, src/lib.rs) by 1, change docs/SPEC.md section 1 \
                    and the default in scripts/profile_hash.py to match, then \
                    record the new hashes. Do not record new hashes under the old N \
                    (scripts/check_version_bump.sh fails in CI).";

/// (input, profile hash, SHA-256 of the whole profile file).
const TINY: [(&str, &str, &str); 3] = [
    (
        "a",
        // python3 scripts/profile_hash.py tests/expected/m1/tiny_profile_a.tsv
        "c87d65cd777c17fc74952c9b13d10ddca36dc5980736c2591a0bf7825bafc122",
        "9772eaf78068fccfb2adb3264ec0f8c50913c708d5aed1066e64f1e258500789",
    ),
    (
        "b",
        "c2cc638a9b75662b1fbac7e5ba77dda0bad9c091c26bcf2d7ba74a9d8526dcf5",
        "9e867ed018703624da772a36f175b89dafbfbf1283756e301ad8829f0b0a0b9a",
    ),
    (
        "c",
        "8ad7f68adb4c9888d39c3d8dcc35c78e521797db5d442ab17b2526f3d6c70f41",
        "7bbe3d2faba785de53eeb4901c1948602c23c6f4828a26225c73c2a0bab99fdb",
    ),
];

/// Five simulated assemblies: two lineages, an outbreak isolate from both labs,
/// and a recombinant. (name, profile hash, SHA-256 of the whole profile file).
const SIM: [(&str, &str, &str); 5] = [
    (
        "L1_bg0@labA",
        "e13dd34550c118df6d6d51409cbc6d94438536379395b247b15274503b371444",
        "5bee72af8a0ad7659558d80b5ddea38d87d3afe7bff9d9f33e70192fbaa4fff7",
    ),
    (
        "L3_bg1@labA",
        "f5c31f46e047881b1b8d43727e631184a954c5bb2d7f51172dafba8ba876c4a9",
        "c301d2fe090f32c445a06c5d8a73aedab176004908853981129745f749e3e9d3",
    ),
    (
        "OB00@labA",
        "88c70db82d5ee76f7b09e09ff62c050feeaee6d3207458a68e760bc46fc98878",
        "a0b5c697dda16fd3a58c5271849d799169ed4c8e915aca0fe9d8e5853c682e74",
    ),
    (
        "OB00@labB",
        "65458143f455aeaeb623444c6f6fde73eec88ec7c07f1be216302073579bd8ac",
        "97e8dab2bdb1f4d630dd276eb9e359ba6af03d3cb31e4a0b8874611737d8add7",
    ),
    (
        "OB05@labA",
        "90b097502a11b39a1837d6fff7a9669a9e5ebab2f56f8bf0ab79bc5059810ee0",
        "b22d6776ae9c8840f79f266e12450e548b0d9e855d009c3ef0c6f634f896171c",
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
                "{name}, {t} threads. {BUMP}"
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
                "{name}, {t} threads. {BUMP}"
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
        "{name} gzipped. {BUMP}"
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
