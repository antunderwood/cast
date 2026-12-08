//! Milestone 2 feedback test: the recombination filter (SPEC 4, F1) end to end on
//! the hand-built pair in tests/test-files/m2/ (issue 40).
//!
//! Expected values: worked out by hand in tests/test-files/m2/README.md, then
//! checked with `recomb_filter_free` and `_threshold` in
//! analysis/flank_rescue/rescue.py, Python code that shares nothing with
//! src/recomb.rs (tests/test-files/m2/check_with_rescue.py).
//!
//! Run: cargo test --test feedback_m2

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");

const HEADER: &str = "spec_version\ta_hash\tb_hash\td\tn\td_per_mb_shared\t\
                      d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha";

fn cast(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_cast"))
        .args(args)
        .output()
        .expect("run cast");
    assert!(
        out.status.success(),
        "cast {:?} failed: {}",
        args,
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn profile(test: &str, name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("feedback_m2")
        .join(test);
    fs::create_dir_all(&dir).unwrap();
    let out = dir.join(format!("{name}.castp"));
    let input = Path::new(ROOT)
        .join("tests/test-files/m2")
        .join(format!("{name}.fa"));
    let stdout = cast(&[
        "profile",
        input.to_str().unwrap(),
        "-o",
        out.to_str().unwrap(),
    ]);
    // Hand count: 5,000 random bases give 4,970 windows, all single-copy.
    assert!(stdout.contains("\nsites\t4970\n"), "{stdout}");
    out
}

/// The last 6 fields of the one row of `cast dist A B`.
fn filter_fields(a: &Path, b: &Path) -> Vec<String> {
    let stdout = cast(&["dist", a.to_str().unwrap(), b.to_str().unwrap()]);
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines.len(), 2, "{stdout}");
    assert_eq!(lines[0], HEADER);
    let f: Vec<&str> = lines[1].split('\t').collect();
    assert_eq!(f.len(), 12, "{}", lines[1]);
    f[3..5]
        .iter()
        .chain(&f[6..])
        .map(|s| s.to_string())
        .collect()
}

/// One import of 20 SNPs inside a contig, 2 background SNPs far from it.
/// README.md: d = 22, n = 4,310, T = 16, masked sites = 10 (21 - 2T) + 1,999 = 1,889,
/// all 20 import SNPs masked, the 2 background SNPs kept.
#[test]
fn import_inside_a_contig_is_masked() {
    let a = profile("import", "import_a");
    let b = profile("import", "import_b");
    let want = ["22", "4310", "2", "2421", "1889", "20", "1000", "0.001"];
    assert_eq!(filter_fields(&a, &b), want);
    // Rule 3 (symmetry) on this pair; ticket 41 tests it in general.
    assert_eq!(filter_fields(&b, &a), want);
}

/// Rule 5 (self): nothing differs, so nothing is masked.
#[test]
fn self_comparison_is_unchanged() {
    let a = profile("self", "import_a");
    assert_eq!(
        filter_fields(&a, &a),
        ["0", "4970", "0", "4970", "0", "0", "1000", "0.001"]
    );
}

/// T pinned for a table of (d, n, w, alpha), from `_threshold` in rescue.py:
/// `python3 tests/test-files/m2/check_with_rescue.py --thresholds`.
/// It holds ordinary values, both sides of each step of T at n = 100,000, the
/// floor of 3, n under w (m = 1), n just under and at 2w (m = floor(n / w)),
/// and lambda over 500 (d = 2, n = 3: lambda = 667).
#[test]
fn threshold_matches_the_python_reference() {
    #[rustfmt::skip]
    let table: &[(u64, u64, u64, f64, u64)] = &[
        (3, 4310, 1000, 0.001, 6),
        (22, 4310, 1000, 0.001, 16),
        (2, 3, 1000, 0.001, 749),
        (5, 100000, 1000, 0.001, 4),
        (50, 100000, 1000, 0.001, 7),
        (400, 100000, 1000, 0.001, 16),
        (40, 999, 1000, 0.001, 62),
        (40, 1999, 1000, 0.001, 36),
        (40, 2000, 1000, 0.001, 37),
        (1000, 3000000, 1000, 0.001, 7),
        (30000, 3000000, 1000, 0.001, 30),
        (50, 100000, 250, 0.01, 4),
        (50, 100000, 2000, 0.0001, 9),
        (50, 100000, 500, 0.001, 6),
        (3, 100000, 1000, 0.001, 3),
        (4, 100000, 1000, 0.001, 4),
        (12, 100000, 1000, 0.001, 4),
        (13, 100000, 1000, 0.001, 5),
        (27, 100000, 1000, 0.001, 5),
        (28, 100000, 1000, 0.001, 6),
        (46, 100000, 1000, 0.001, 6),
        (47, 100000, 1000, 0.001, 7),
        (71, 100000, 1000, 0.001, 7),
        (72, 100000, 1000, 0.001, 8),
        (99, 100000, 1000, 0.001, 8),
        (100, 100000, 1000, 0.001, 9),
    ];
    for &(d, n, w, alpha, t) in table {
        let p = cast::FilterParams::new(w, alpha).unwrap();
        assert_eq!(
            cast::threshold(d, n, &p),
            t,
            "d={d} n={n} w={w} alpha={alpha}"
        );
    }
}

/// lambda = w when every shared site differs. exp(-1000) is below the smallest
/// f64, where the Python reference never stops; here T stops at w + 1, which
/// masks nothing, as any T above w would.
#[test]
fn threshold_stops_when_every_site_differs() {
    let p = cast::FilterParams::default();
    assert_eq!(cast::threshold(3, 3, &p), 1001);
}
