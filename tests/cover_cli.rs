//! `cast cover`: build a table from a matrix, address a sample, compare addresses.
//! Real data: the 39 genome Klebsiella outbreak matrix (filtered d, public assemblies).

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const ROOT: &str = env!("CARGO_MANIFEST_DIR");
const CAST: &str = env!("CARGO_BIN_EXE_cast");

fn cast(args: &[&str]) -> Result<String, String> {
    let o = Command::new(CAST).args(args).output().unwrap();
    if o.status.success() {
        Ok(String::from_utf8(o.stdout).unwrap())
    } else {
        Err(String::from_utf8_lossy(&o.stderr).into_owned())
    }
}
fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}
fn work(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("cover_cli")
        .join(test);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}
fn matrix() -> PathBuf {
    Path::new(ROOT).join("tests/expected/cover_kleb39_matrix.tsv")
}

/// Genome list for the 39 genomes: snapshot 1, ascending dates; genome 4 has a low n,
/// genome 9 is flagged mixed. The median n is given on the command line (a species
/// with no value in data/min_n.tsv needs it).
fn genomes(dir: &Path) -> PathBuf {
    let m = fs::read_to_string(matrix()).unwrap();
    let names: Vec<&str> = m.lines().next().unwrap().split('\t').skip(1).collect();
    let mut t = String::from("accession\tsnapshot\tpublic_date\tn\tmixed\n");
    for (i, a) in names.iter().enumerate() {
        let n = if i == 4 { 1_000_000 } else { 4_000_000 };
        t.push_str(&format!(
            "{a}\t1\t2025-01-{:02}\t{n}\t{}\n",
            i + 1,
            u8::from(i == 9)
        ));
    }
    let p = dir.join("genomes.tsv");
    fs::write(&p, t).unwrap();
    p
}

#[test]
fn build_is_deterministic_and_refuses_low_n_and_mixed() {
    let d = work("build");
    let g = genomes(&d);
    let (t1, t2) = (d.join("t1.tsv"), d.join("t2.tsv"));
    let run = |out: &Path| {
        cast(&[
            "cover",
            "build",
            "--matrix",
            s(&matrix()),
            "--genomes",
            s(&g),
            "--species",
            "KPN",
            "--median-n",
            "4000000",
            "-o",
            s(out),
        ])
        .unwrap()
    };
    let o1 = run(&t1);
    run(&t2);
    assert_eq!(fs::read(&t1).unwrap(), fs::read(&t2).unwrap());
    assert!(o1.contains("genomes\t39"), "{o1}");
    assert!(o1.contains("refused\t2"), "{o1}");
    let text = fs::read_to_string(&t1).unwrap();
    assert!(text.starts_with("#cast_cover_table\t3\n"));
    assert!(text.contains("low-n:1000000:4000000"));
    assert!(text.contains("\tmixed\t"));
    // the species default comes from data/min_n.tsv: KPN has one, ECO has none
    cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "KPN",
        "-o",
        s(&d.join("t3.tsv")),
    ])
    .unwrap();
    let e = cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "ECO",
        "-o",
        s(&d.join("t4.tsv")),
    ])
    .unwrap_err();
    assert!(e.contains("no minimum-n value"), "{e}");
}

#[test]
fn address_of_a_sample_and_relate_by_containment() {
    let d = work("address");
    let g = genomes(&d);
    let t = d.join("t.tsv");
    cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "KPN",
        "--median-n",
        "4000000",
        "-o",
        s(&t),
    ])
    .unwrap();
    // a query: the distances of genome 20 to the founders, read from the matrix
    let m = fs::read_to_string(matrix()).unwrap();
    let rows: Vec<Vec<&str>> = m.lines().map(|l| l.split('\t').collect()).collect();
    let table = fs::read_to_string(&t).unwrap();
    let founders: std::collections::BTreeSet<&str> = table
        .lines()
        .filter(|l| l.starts_with("founders_t"))
        .flat_map(|l| l.split('\t').nth(1).unwrap().split(','))
        .collect();
    let col_of = |name: &str| rows[0].iter().position(|x| *x == name).unwrap();
    let dist = |q: usize| {
        let mut out = String::new();
        for f in &founders {
            out.push_str(&format!("{f}\t{}\n", rows[q + 1][col_of(f)]));
        }
        out
    };
    let (qa, qb) = (d.join("qa.tsv"), d.join("qb.tsv"));
    fs::write(&qa, dist(20)).unwrap();
    fs::write(&qb, dist(21)).unwrap();
    let a = cast(&[
        "cover",
        "address",
        "--table",
        s(&t),
        "--distances",
        s(&qa),
        "--n",
        "4000000",
    ])
    .unwrap();
    let b = cast(&["cover", "address", "--table", s(&t), "--distances", s(&qb)]).unwrap();
    assert!(a.contains("registration\tok"), "{a}");
    let field = |o: &str, k: &str| -> String {
        o.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}\t")))
            .unwrap()
            .to_string()
    };
    let (wa, wb) = (field(&a, "address"), field(&b, "address"));
    // the spoken form is the written one up to the ball
    assert!(wa.starts_with(&field(&a, "spoken")));
    // two genomes of one outbreak are same-cell or contained at the coarse levels
    let r = cast(&["cover", "relate", &wa, &wb]).unwrap();
    assert!(r.contains("level1\tsame-cell"), "{r}");
    assert!(r.lines().any(|l| l.starts_with("shared_prefix\t")), "{r}");
    // a mistyped digit is refused by the check character
    let mut bad = wa.clone().into_bytes();
    bad[0] = if bad[0] == b'9' { b'8' } else { bad[0] + 1 };
    let e = cast(&["cover", "relate", std::str::from_utf8(&bad).unwrap(), &wb]).unwrap_err();
    assert!(e.contains("check character"), "{e}");
    // a refused sample: low n
    let c = cast(&[
        "cover",
        "address",
        "--table",
        s(&t),
        "--distances",
        s(&qa),
        "--n",
        "1000",
    ])
    .unwrap();
    assert!(c.contains("registration\trefused\tLowN"), "{c}");
    let c = cast(&[
        "cover",
        "address",
        "--table",
        s(&t),
        "--distances",
        s(&qa),
        "--n",
        "4000000",
        "--mixed",
    ])
    .unwrap();
    assert!(c.contains("registration\trefused\tMixed"), "{c}");
}

#[test]
fn a_table_for_another_spec_version_or_a_missing_founder_distance_is_refused() {
    let d = work("refuse");
    let g = genomes(&d);
    let t = d.join("t.tsv");
    cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "KPN",
        "--median-n",
        "4000000",
        "-o",
        s(&t),
    ])
    .unwrap();
    let q = d.join("q.tsv");
    fs::write(&q, "GCA_000000000.1\t0\n").unwrap();
    let e = cast(&["cover", "address", "--table", s(&t), "--distances", s(&q)]).unwrap_err();
    assert!(e.contains("no distance given for founder"), "{e}");
    let other = d.join("other.tsv");
    let text = fs::read_to_string(&t).unwrap();
    fs::write(
        &other,
        text.replacen("spec_version\t", "spec_version\tx-", 1),
    )
    .unwrap();
    let e = cast(&[
        "cover",
        "address",
        "--table",
        s(&other),
        "--distances",
        s(&q),
    ])
    .unwrap_err();
    // the spec version is in the chain, so an edited version fails the id first
    assert!(
        e.contains("across versions is refused") || e.contains("table_id does not match"),
        "{e}"
    );
}

#[test]
fn id_verify_and_rebuild_commands() {
    let d = work("chain");
    // five snapshots of the 39 genomes; the second list differs from snapshot 3 on
    let m = fs::read_to_string(matrix()).unwrap();
    let names: Vec<&str> = m.lines().next().unwrap().split('\t').skip(1).collect();
    let list = |snap_of: &dyn Fn(usize) -> usize| {
        let mut t = String::from("accession\tsnapshot\tpublic_date\tn\tmixed\n");
        for (i, a) in names.iter().enumerate() {
            t.push_str(&format!(
                "{a}\t{}\t2025-01-{:02}\t4000000\t0\n",
                snap_of(i),
                i + 1
            ));
        }
        t
    };
    let (ga, gb) = (d.join("ga.tsv"), d.join("gb.tsv"));
    fs::write(&ga, list(&|i| i / 8 + 1)).unwrap();
    // genome 20 arrives a snapshot later in the second list
    fs::write(&gb, list(&|i| if i == 20 { 5 } else { i / 8 + 1 })).unwrap();
    let build = |g: &Path, out: &Path| {
        cast(&[
            "cover",
            "build",
            "--matrix",
            s(&matrix()),
            "--genomes",
            s(g),
            "--species",
            "KPN",
            "--median-n",
            "4000000",
            "-o",
            s(out),
        ])
        .unwrap()
    };
    let (ta, tb) = (d.join("ta.tsv"), d.join("tb.tsv"));
    let oa = build(&ga, &ta);
    build(&gb, &tb);
    let id_a = oa
        .lines()
        .find_map(|l| l.strip_prefix("table_id\t"))
        .unwrap();
    let ida = cast(&["cover", "id", s(&ta)]).unwrap();
    assert!(ida.contains(&format!("table_id\t{id_a}")), "{ida}");
    assert_eq!(ida.matches("snapshot\t").count(), 5);
    // identical to itself
    let v = cast(&["cover", "verify", s(&ta), s(&ta)]).unwrap();
    assert!(v.contains("result\tidentical"), "{v}");
    // the two lists differ first at snapshot 3 (index 2)
    let v = cast(&["cover", "verify", s(&ta), s(&tb)]).unwrap();
    assert!(v.contains("result\tdiffer"), "{v}");
    assert!(v.contains("first_differing_snapshot_index\t2"), "{v}");
    // rebuild b from snapshot 3 on gives exactly the table a full build of b gives
    let tc = d.join("tc.tsv");
    let r = cast(&[
        "cover",
        "rebuild",
        "--table",
        s(&ta),
        "--from-snapshot",
        "3",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&gb),
        "--output",
        s(&tc),
    ])
    .unwrap();
    assert!(r.contains("kept\t16"), "{r}");
    assert!(r.contains("rebuilt\t23"), "{r}");
    assert_eq!(fs::read(&tb).unwrap(), fs::read(&tc).unwrap());
    // rebuilding from snapshot 4 would keep a genome (20) that moved: refused
    let e = cast(&[
        "cover",
        "rebuild",
        "--table",
        s(&ta),
        "--from-snapshot",
        "4",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&gb),
        "--output",
        s(&d.join("td.tsv")),
    ])
    .unwrap_err();
    assert!(
        e.contains("differs from the table before snapshot 4"),
        "{e}"
    );
    // a table whose file was edited fails its own id
    let text = fs::read_to_string(&ta).unwrap();
    fs::write(d.join("te.tsv"), text.replacen(id_a, &"0".repeat(64), 1)).unwrap();
    let e = cast(&["cover", "id", s(&d.join("te.tsv"))]).unwrap_err();
    assert!(e.contains("table_id does not match"), "{e}");
}

#[test]
fn a_replaced_assembly_changes_the_id_and_verify_names_the_snapshot() {
    let d = work("replaced");
    let m = fs::read_to_string(matrix()).unwrap();
    let names: Vec<&str> = m.lines().next().unwrap().split('\t').skip(1).collect();
    let list = |replaced: Option<usize>| {
        let mut t = String::from("accession\tsnapshot\tpublic_date\tn\tmixed\tprofile_hash\n");
        for (i, a) in names.iter().enumerate() {
            let v = if replaced == Some(i) { 7 } else { 0 };
            t.push_str(&format!(
                "{a}\t{}\t2025-01-{:02}\t4000000\t0\t{:064x}\n",
                i / 8 + 1,
                i + 1,
                (i as u64 + 1) * 1000 + v
            ));
        }
        t
    };
    let (ga, gb) = (d.join("ga.tsv"), d.join("gb.tsv"));
    fs::write(&ga, list(None)).unwrap();
    fs::write(&gb, list(Some(12))).unwrap(); // genome 12 is in snapshot 2
    let (ta, tb) = (d.join("ta.tsv"), d.join("tb.tsv"));
    for (g, t) in [(&ga, &ta), (&gb, &tb)] {
        cast(&[
            "cover",
            "build",
            "--matrix",
            s(&matrix()),
            "--genomes",
            s(g),
            "--species",
            "KPN",
            "--median-n",
            "4000000",
            "-o",
            s(t),
        ])
        .unwrap();
    }
    let v = cast(&["cover", "verify", s(&ta), s(&tb)]).unwrap();
    assert!(v.contains("result\tdiffer"), "{v}");
    assert!(v.contains("first_differing_snapshot_index\t1"), "{v}");
}

#[test]
fn names_resolve_and_head_commands_on_the_real_klebsiella_set() {
    let d = work("names");
    let g = genomes(&d);
    // the recommended design pins the t250 table only
    let t = d.join("t.tsv");
    cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "KPN",
        "--median-n",
        "4000000",
        "--ladder",
        "250",
        "-o",
        s(&t),
    ])
    .unwrap();
    let (log, names) = (d.join("log.tsv"), d.join("names.tsv"));
    let run = |log: &Path, names: &Path| {
        cast(&[
            "cover",
            "names",
            "--table",
            s(&t),
            "--matrix",
            s(&matrix()),
            "--log",
            s(log),
            "--output",
            s(names),
        ])
        .unwrap()
    };
    let o = run(&log, &names);
    assert!(o.contains("clusters_t5\t"), "{o}");
    let (log2, names2) = (d.join("log2.tsv"), d.join("names2.tsv"));
    run(&log2, &names2);
    assert_eq!(fs::read(&log).unwrap(), fs::read(&log2).unwrap());
    assert_eq!(fs::read(&names).unwrap(), fs::read(&names2).unwrap());
    let nt = fs::read_to_string(&names).unwrap();
    assert!(nt.starts_with("#cast_cover_names\t1\n"));
    assert!(nt.contains("accession\tregion\tt50\tt25\tt10\tt5\n"));
    // the two refused genomes (low n, mixed) are not named
    assert_eq!(nt.lines().filter(|l| l.starts_with("GCA_")).count(), 37);
    // head: same as the one printed, and a log of another table is refused
    let h = cast(&["cover", "head", "--table", s(&t), "--log", s(&log)]).unwrap();
    let head_line = o.lines().find(|l| l.starts_with("head\t")).unwrap();
    assert!(h.contains(head_line), "{h}");
    let other = d.join("other.tsv");
    cast(&[
        "cover",
        "build",
        "--matrix",
        s(&matrix()),
        "--genomes",
        s(&g),
        "--species",
        "KPN",
        "--median-n",
        "4000000",
        "-o",
        s(&other),
    ])
    .unwrap();
    let e = cast(&["cover", "head", "--table", s(&other), "--log", s(&log)]).unwrap_err();
    assert!(e.contains("the log is for table"), "{e}");
    // resolve: a name that is not an alias resolves to itself; an aliased one moves forward
    let text = fs::read_to_string(&log).unwrap();
    let row = text
        .lines()
        .skip_while(|l| !l.starts_with("level\t"))
        .nth(1);
    if let Some(row) = row {
        let f: Vec<&str> = row.split('\t').collect();
        let r = cast(&["cover", "resolve", "--log", s(&log), "--level", f[0], f[1]]).unwrap();
        assert!(r.starts_with(&format!("{}\t", f[1])), "{r}");
        assert!(!r.trim().ends_with(&format!("\t{}", f[1])), "{r}");
    }
    let r = cast(&[
        "cover",
        "resolve",
        "--log",
        s(&log),
        "--level",
        "5",
        "GCA_nobody",
    ])
    .unwrap();
    assert_eq!(r.trim(), "GCA_nobody\tGCA_nobody");
    // an edited log is refused
    fs::write(d.join("bad.tsv"), text.replacen("rows\t", "rows\t9", 1)).unwrap();
    assert!(cast(&[
        "cover",
        "resolve",
        "--log",
        s(&d.join("bad.tsv")),
        "--level",
        "5",
        "x"
    ])
    .is_err());
}
