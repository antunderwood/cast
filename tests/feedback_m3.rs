//! Milestone 3 feedback test: the site-keyed sketch (SPEC 5) end to end on the
//! hand-built profiles in tests/test-files/m3/ (issue 49).
//!
//! Expected values: worked out by hand in tests/test-files/m3/README.md from
//! hash values computed with plain Python integers
//! (tests/test-files/m3/make_sketch_profiles.py), which share no code with
//! src/sketch.rs and agree with `mix64` in poc/cast.py.
//!
//! Run: cargo test --test feedback_m3

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

const HEADER: &str = "spec_version\ta_hash\tb_hash\tscale\ta_entries\tb_entries\t\
                      shared\tmismatches\tsite_jaccard\tmismatch_rate\test_substitutions";

const HASH_A: &str = "3e807d98d41b77c3cc0891d05c607f2c892824a36affeb880d3f89430c3cf65f";
const HASH_B: &str = "08d7136efae41052b6f42ddf2f3e1630f30d051d66d21cf1cca37fe195919696";
const HASH_C: &str = "1041203251f99332f8a414b98ac4767efe36ca6cd911092c5281e465eab443f7";

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .expect("run cast")
}

fn cast(args: &[&str]) -> String {
    let out = run(args);
    assert!(
        out.status.success(),
        "cast {:?} failed: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_m3")
        .join(test);
    fs::create_dir_all(&d).unwrap();
    d
}

fn input(name: &str) -> String {
    Path::new(ROOT)
        .join("tests/test-files/m3")
        .join(format!("{name}.castp"))
        .to_str()
        .unwrap()
        .to_string()
}

/// `cast sketch` on tests/test-files/m3/{name}.castp; checks the printed entry count.
fn sketch(test: &str, name: &str, entries: u64) -> String {
    let out = dir(test).join(format!("{name}.casts"));
    let stdout = cast(&["sketch", &input(name), "-o", out.to_str().unwrap()]);
    assert!(
        stdout.contains(&format!("entries\t{entries}\n")),
        "{stdout}"
    );
    out.to_str().unwrap().to_string()
}

fn row(fields: &[&str]) -> String {
    format!("{}\t{}", cast::SPEC_VERSION, fields.join("\t"))
}

#[test]
fn pair_with_one_shared_mismatch() {
    let a = sketch("pair", "a", 3);
    let b = sketch("pair", "b", 3);
    let out = cast(&["sketch-dist", &a, &b]);
    let expected = format!(
        "{HEADER}\n{}\n",
        row(&[HASH_A, HASH_B, "1000", "3", "3", "2", "1", "0.500000", "0.500000", "1000"])
    );
    assert_eq!(out, expected);
}

#[test]
fn no_shared_site_and_empty_sketches() {
    let a = sketch("empty", "a", 3);
    let c = sketch("empty", "c", 0);
    let out = cast(&["sketch-dist", &a, &c, &c]);
    let expected = format!(
        "{HEADER}\n{}\n{}\n{}\n",
        row(&[HASH_A, HASH_C, "1000", "3", "0", "0", "0", "0.000000", "NA", "NA"]),
        row(&[HASH_A, HASH_C, "1000", "3", "0", "0", "0", "0.000000", "NA", "NA"]),
        row(&[HASH_C, HASH_C, "1000", "0", "0", "0", "0", "NA", "NA", "NA"]),
    );
    assert_eq!(out, expected);
}

#[test]
fn same_profile_gives_the_same_sketch_bytes() {
    let one = sketch("bytes1", "a", 3);
    let two = sketch("bytes2", "a", 3);
    let bytes = fs::read(&one).unwrap();
    assert_eq!(bytes, fs::read(&two).unwrap());
    // Record 0012: 8 magic + 1 + version + 1 k + 1 input type + 8 scale
    // + 32 profile hash + 8 count + 8 bytes per entry.
    let v = cast::SPEC_VERSION.len();
    assert_eq!(bytes.len(), 8 + 1 + v + 1 + 1 + 8 + 32 + 8 + 3 * 8);
    assert_eq!(&bytes[..8], b"CASTSKCH");
}

#[test]
fn a_profile_file_is_not_a_sketch() {
    let out = run(&["sketch-dist", &input("a"), &input("b")]);
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("not a CAST sketch file"), "{err}");
}

#[test]
fn output_on_top_of_the_input_profile_is_refused() {
    let p = dir("same").join("a.castp");
    fs::copy(input("a"), &p).unwrap();
    let before = fs::read(&p).unwrap();
    let out = run(&["sketch", p.to_str().unwrap(), "-o", p.to_str().unwrap()]);
    assert!(!out.status.success());
    assert_eq!(fs::read(&p).unwrap(), before);
}
