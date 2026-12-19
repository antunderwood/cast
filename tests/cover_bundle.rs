//! Release bundles (record 0021, draft): make one from real cast profiles, check it, and
//! break it in each way the check must see. Integrity only; the signature is never verified.

mod common;

use cast::cover::*;
use cast::cover_bundle::*;
use common::{random_contig, Rng};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

const CAST: &str = env!("CARGO_BIN_EXE_cast");
const SPEC: &str = "cast:1-dev.1";

fn cast(args: &[&str]) -> Result<String, String> {
    let o = Command::new(CAST).args(args).output().unwrap();
    if o.status.success() {
        Ok(String::from_utf8(o.stdout).unwrap())
    } else {
        Err(format!(
            "{}{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        ))
    }
}
fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}
fn work(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join("cover_bundle")
        .join(test);
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

/// Six small genomes of one clade (copies of one 6 kb contig with a few edits each), their
/// profiles written to `dir/<accession>.castp`. Genome 3 can be replaced by another assembly.
/// Returns the accessions and the profile hashes. The distances for the table come from the
/// number of edits, a stand-in: the table logic is under test here, not the distance.
fn make_profiles(dir: &Path, replace_3: bool) -> (Vec<String>, Vec<String>) {
    fs::create_dir_all(dir).unwrap();
    let base = random_contig(&mut Rng::new(42), 6000, 0.5);
    let mut accs = Vec::new();
    let mut hashes = Vec::new();
    for i in 0..6usize {
        let mut c = base.clone();
        for e in 0..(i * 3) {
            let at = 200 + e * 150 + i * 7;
            c[at] = if c[at] == b'A' { b'C' } else { b'A' };
        }
        if replace_3 && i == 3 {
            c[5000] = if c[5000] == b'G' { b'T' } else { b'G' };
        }
        let acc = format!("GCA_{:09}.1", 100 + i);
        let (p, _) = cast::profile_assembly(&[c], 31).unwrap();
        let h = cast::write_profile(&dir.join(format!("{acc}.castp")), &p).unwrap();
        accs.push(acc);
        hashes.push(h);
    }
    (accs, hashes)
}

fn table(accs: &[String], hashes: &[String]) -> Table {
    let genomes: Vec<GenomeIn> = accs
        .iter()
        .zip(hashes)
        .enumerate()
        .map(|(i, (a, h))| GenomeIn {
            key: GenomeKey {
                snapshot: 1 + (i / 3) as u32,
                public_date: format!("2025-01-{:02}", i + 1),
                accession: a.clone(),
            },
            n: 1000,
            mixed: false,
            profile_hash: h.clone(),
        })
        .collect();
    let idx = |a: &str| accs.iter().position(|x| x == a).unwrap();
    // stand-in distance: 3 per step of edits
    build_ordered(
        "TST",
        genomes,
        1000,
        |a, b| 3 * (idx(a) as i64 - idx(b) as i64).unsigned_abs() as u32,
        &Params::default(),
    )
    .unwrap()
}

fn bundle(test: &str, replace_3: bool) -> (PathBuf, PathBuf, Table) {
    let d = work(test);
    let pdir = d.join("profiles_in");
    let (accs, hashes) = make_profiles(&pdir, replace_3);
    let t = table(&accs, &hashes);
    let tfile = d.join("table.tsv");
    fs::write(&tfile, table_text(&t, SPEC)).unwrap();
    let out = d.join("bundle");
    let n = make_bundle(&table_text(&t, SPEC), &pdir, &out).unwrap();
    assert_eq!(n, founder_accessions(&t).len());
    (d, out, t)
}

#[test]
fn a_bundle_made_from_real_profiles_verifies() {
    let (_, out, t) = bundle("ok", false);
    let r = verify_bundle(&out).unwrap();
    assert!(r.integrity_ok(), "{:?}", r.problems);
    assert_eq!(r.table_id, table_id(&t, SPEC));
    assert_eq!(r.founders, founder_accessions(&t).len());
    assert_eq!(r.profiles_checked, r.founders);
    assert_eq!(r.signature, Signature::Absent);
    // the CLI says the same and passes
    let o = cast(&["cover", "verify", s(&out)]).unwrap();
    assert!(o.contains("bundle_result\tintegrity_ok"), "{o}");
    assert!(o.contains("signature\tabsent"), "{o}");
}

#[test]
fn every_kind_of_damage_is_seen() {
    let first = |t: &Table| founder_accessions(t)[0].to_string();
    let mut seen = 0;
    // 1. a profile byte changed
    let (_, out, t) = bundle("flip", false);
    let f = out.join("profiles").join(format!("{}.castp", first(&t)));
    let mut b = fs::read(&f).unwrap();
    let k = b.len() / 3;
    b[k] ^= 1;
    fs::write(&f, b).unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(!r.integrity_ok());
    seen += 1;
    // 2. a profile missing
    let (_, out, t) = bundle("missing", false);
    fs::remove_file(out.join("profiles").join(format!("{}.castp", first(&t)))).unwrap();
    assert!(!verify_bundle(&out).unwrap().integrity_ok());
    seen += 1;
    // 3. an unlisted profile
    let (_, out, t) = bundle("extra", false);
    let f = out.join("profiles").join(format!("{}.castp", first(&t)));
    fs::copy(&f, out.join("profiles").join("GCA_999999999.1.castp")).unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("not in the manifest")),
        "{:?}",
        r.problems
    );
    seen += 1;
    // 4. table file edited
    let (_, out, _) = bundle("table", false);
    let tt = fs::read_to_string(out.join("table.tsv")).unwrap();
    fs::write(
        out.join("table.tsv"),
        tt.replacen("species\tTST", "species\tXYZ", 1),
    )
    .unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("table_sha256")),
        "{:?}",
        r.problems
    );
    seen += 1;
    // 5. manifest hash edited
    let (_, out, t) = bundle("manifest", false);
    let m = fs::read_to_string(out.join("manifest.tsv")).unwrap();
    let h = {
        let line = m.lines().find(|l| l.starts_with(&first(&t))).unwrap();
        line.split('\t').nth(1).unwrap().to_string()
    };
    fs::write(out.join("manifest.tsv"), m.replacen(&h, &"0".repeat(64), 1)).unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems
            .iter()
            .any(|p| p.contains("differs from the table")),
        "{:?}",
        r.problems
    );
    seen += 1;
    // 6. a replaced assembly: another profile under the same accession in the bundle
    let (d, out, t) = bundle("replaced", false);
    let (_, _) = make_profiles(&d.join("other"), true);
    // genome 3 differs in the replaced set; it founds at fine levels, so it is in the bundle
    let acc3 = "GCA_000000103.1";
    assert!(founder_accessions(&t).contains(&acc3));
    fs::copy(
        d.join("other").join(format!("{acc3}.castp")),
        out.join("profiles").join(format!("{acc3}.castp")),
    )
    .unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("profile hash is")),
        "{:?}",
        r.problems
    );
    seen += 1;
    assert_eq!(seen, 6);
}

#[test]
fn a_signature_file_is_reported_and_never_verified() {
    let (_, out, _) = bundle("sig", false);
    fs::write(out.join("manifest.sig"), "some-scheme\nnot checked\n").unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(r.integrity_ok(), "{:?}", r.problems);
    assert_eq!(r.signature, Signature::PresentNotVerified);
    let o = cast(&["cover", "verify", s(&out)]).unwrap();
    assert!(o.contains("present, not verified"), "{o}");
}

#[test]
fn a_bundle_is_not_made_from_a_profile_the_table_does_not_name_or_into_an_old_directory() {
    let d = work("refuse");
    let pdir = d.join("profiles_in");
    let (accs, hashes) = make_profiles(&pdir, false);
    let t = table(&accs, &hashes);
    let text = table_text(&t, SPEC);
    // another profile under a founder's name
    let f = founder_accessions(&t)[0].to_string();
    make_profiles(&d.join("alt"), true);
    // a founder whose profile in the directory is a different genome's
    let src = pdir.join(format!("{}.castp", founder_accessions(&t)[1]));
    fs::copy(&src, d.join("alt").join(format!("{f}.castp"))).unwrap();
    let e = make_bundle(&text, &d.join("alt"), &d.join("b1"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("the table says"), "{e}");
    // an existing output directory
    fs::create_dir_all(d.join("b2")).unwrap();
    assert!(make_bundle(&text, &pdir, &d.join("b2")).is_err());
    // a table with no profile hashes cannot be bundled
    let mut nh = t.clone();
    for m in &mut nh.meta {
        m.profile_hash = NO_HASH.into();
    }
    let e = make_bundle(&table_text(&nh, SPEC), &pdir, &d.join("b3"))
        .unwrap_err()
        .to_string();
    assert!(e.contains("no profile hash"), "{e}");
}

#[test]
fn bundle_command_and_comparing_two_bundles_names_the_snapshot_of_a_replaced_assembly() {
    let d = work("cli");
    // bundle A from the original profiles, bundle B from a set where genome 3 was replaced
    let (pa, pb) = (d.join("pa"), d.join("pb"));
    let (accs, ha) = make_profiles(&pa, false);
    let (_, hb) = make_profiles(&pb, true);
    assert_ne!(ha[3], hb[3]);
    let (ta, tb) = (table(&accs, &ha), table(&accs, &hb));
    let (fa, fb) = (d.join("ta.tsv"), d.join("tb.tsv"));
    fs::write(&fa, table_text(&ta, SPEC)).unwrap();
    fs::write(&fb, table_text(&tb, SPEC)).unwrap();
    let (ba, bb) = (d.join("ba"), d.join("bb"));
    // the CLI writes bundles and says the id
    let o = cast(&[
        "cover",
        "bundle",
        "--table",
        s(&fa),
        "--profiles",
        s(&pa),
        "-o",
        s(&ba),
    ])
    .unwrap();
    assert!(
        o.contains(&format!("table_id\t{}", table_id(&ta, SPEC))),
        "{o}"
    );
    cast(&[
        "cover",
        "bundle",
        "--table",
        s(&fb),
        "--profiles",
        s(&pb),
        "-o",
        s(&bb),
    ])
    .unwrap();
    // genome 3 is in snapshot 2 (index 1): two bundles differ first there
    let o = cast(&["cover", "verify", s(&ba), s(&bb)]).unwrap();
    assert!(o.contains("result\tdiffer"), "{o}");
    assert!(o.contains("first_differing_snapshot_index\t1"), "{o}");
    // a damaged bundle fails the command
    let f = founder_accessions(&ta)[0].to_string();
    let p = ba.join("profiles").join(format!("{f}.castp"));
    let mut b = fs::read(&p).unwrap();
    let k = b.len() / 3;
    b[k] ^= 1;
    fs::write(&p, b).unwrap();
    let e = cast(&["cover", "verify", s(&ba)]).unwrap_err();
    assert!(e.contains("problem\t"), "{e}");
    assert!(e.contains("failed"), "{e}");
    // one table file alone is not a comparison
    assert!(cast(&["cover", "verify", s(&fa)]).is_err());
}

/// The alias log travels in the bundle (record 0022, draft): pinned by the manifest, read
/// against the table, one head for table and log; each kind of damage is seen.
#[test]
fn the_alias_log_is_in_the_bundle_and_every_damage_to_it_is_seen() {
    let d = work("log");
    let pdir = d.join("profiles_in");
    let (accs, hashes) = make_profiles(&pdir, false);
    let t = table(&accs, &hashes);
    let ttext = table_text(&t, SPEC);
    let id = table_id(&t, SPEC);
    let al = |level: u32, old: &str, new: &str| cast::cluster::Alias {
        level,
        old: old.into(),
        new: new.into(),
        date: "2026-01-01".into(),
        bridge: accs[5].clone(),
    };
    let log = vec![al(25, &accs[3], &accs[1]), al(25, &accs[1], &accs[0])];
    let ltext = cast::cluster::log_text(&log, SPEC, &id);
    let make = |name: &str, l: Option<&str>| {
        let out = d.join(name);
        make_bundle_with_log(&ttext, l, &pdir, &out).map(|_| out)
    };
    // a good bundle carries the head over table and log, and the CLI says so
    let out = make("good", Some(&ltext)).unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(r.integrity_ok(), "{:?}", r.problems);
    assert_eq!(r.log_rows, Some(2));
    assert_eq!(
        r.head.as_deref(),
        Some(cast::cluster::head(&id, &log).as_str())
    );
    let o = cast(&["cover", "verify", s(&out)]).unwrap();
    assert!(
        o.contains("log_rows\t2") && o.contains("bundle_result\tintegrity_ok"),
        "{o}"
    );
    // no log: still fine, no head
    let r0 = verify_bundle(&make("nolog", None).unwrap()).unwrap();
    assert!(r0.integrity_ok() && r0.head.is_none() && r0.log_rows.is_none());
    // a log of another table, or one whose names are in the wrong order, is not bundled
    let other = cast::cluster::log_text(&log, SPEC, &"0".repeat(64));
    assert!(make("other", Some(&other)).is_err());
    let wrong = cast::cluster::log_text(&[al(25, &accs[0], &accs[1])], SPEC, &id);
    assert!(make("wrong", Some(&wrong)).is_err());
    // damage after the fact
    let bad = |name: &str, edit: &dyn Fn(&Path)| {
        let out = make(name, Some(&ltext)).unwrap();
        edit(&out);
        let r = verify_bundle(&out).unwrap();
        assert!(!r.integrity_ok(), "{name} was not seen");
        assert!(cast(&["cover", "verify", s(&out)]).is_err(), "{name}");
    };
    bad("edit_row", &|o| {
        let p = o.join("log.tsv");
        let t = fs::read_to_string(&p)
            .unwrap()
            .replace("2026-01-01", "2026-02-02");
        fs::write(p, t).unwrap();
    });
    bad("drop_row", &|o| {
        let p = o.join("log.tsv");
        let t = fs::read_to_string(&p).unwrap();
        let k = t.trim_end().rfind('\n').unwrap();
        fs::write(p, &t[..=k]).unwrap();
    });
    bad("remove_log", &|o| {
        fs::remove_file(o.join("log.tsv")).unwrap()
    });
    bad("swap_log", &|o| {
        fs::write(o.join("log.tsv"), &other).unwrap();
    });
    // a log slipped into a bundle that never named one
    let out = make("slipped", None).unwrap();
    fs::write(out.join("log.tsv"), &ltext).unwrap();
    assert!(!verify_bundle(&out).unwrap().integrity_ok());
}

/// Review findings on the bundle check: accessions that name paths, a loose path test,
/// symbolic links, duplicates, read errors read as "missing", unlisted files and a signature
/// that reads as verified.
#[test]
fn bundle_check_refuses_paths_links_duplicates_unlisted_files_and_never_reads_as_authentic() {
    // an accession that is a path is refused when the bundle is made
    let d = work("review_make");
    let pdir = d.join("profiles_in");
    let (accs, hashes) = make_profiles(&pdir, false);
    for evil in ["../evil", "a/b", "a\\b", "..", ".hidden", "x y", ""] {
        let mut a = accs.clone();
        a[0] = evil.to_string();
        let t = table(&a, &hashes);
        let r = make_bundle(&table_text(&t, SPEC), &pdir, &d.join("never"));
        assert!(r.is_err(), "accession {evil:?} was accepted");
        assert!(!d.join("never").exists());
    }
    assert!(valid_accession("GCA_000000100.1") && valid_accession("NC_000913.3"));
    assert!(!valid_accession("a..b"));

    let first = |t: &Table| founder_accessions(t)[0].to_string();
    // the manifest path must be exactly profiles/<acc>.castp
    for (name, f) in [
        (
            "dot",
            (|a: &str| format!("./profiles/{a}.castp")) as fn(&str) -> String,
        ),
        ("up", |a: &str| format!("profiles/../profiles/{a}.castp")),
        ("abs", |a: &str| format!("/tmp/{a}.castp")),
        ("back", |a: &str| format!("profiles\\{a}.castp")),
        ("root", |_a: &str| "table.tsv".to_string()),
    ] {
        let (_, out, t) = bundle(&format!("path_{name}"), false);
        let a = first(&t);
        let m = fs::read_to_string(out.join("manifest.tsv")).unwrap();
        let from = format!("profiles/{a}.castp");
        fs::write(out.join("manifest.tsv"), m.replacen(&from, &f(&a), 1)).unwrap();
        let r = verify_bundle(&out).unwrap();
        assert!(!r.integrity_ok(), "path {name} was not seen");
    }

    // a symbolic link instead of a profile, a copy kept outside the bundle
    #[cfg(unix)]
    {
        let (d, out, t) = bundle("symlink", false);
        let f = out.join("profiles").join(format!("{}.castp", first(&t)));
        let outside = d.join("outside.castp");
        fs::copy(&f, &outside).unwrap();
        fs::remove_file(&f).unwrap();
        std::os::unix::fs::symlink(&outside, &f).unwrap();
        let r = verify_bundle(&out).unwrap();
        assert!(!r.integrity_ok());
        assert!(
            r.problems.iter().any(|p| p.contains("symbolic link")),
            "{:?}",
            r.problems
        );
        // a symlinked log or table is refused as well
        let (d, out, _) = bundle("symlink_table", false);
        let tt = out.join("table.tsv");
        let copy = d.join("table_copy.tsv");
        fs::copy(&tt, &copy).unwrap();
        fs::remove_file(&tt).unwrap();
        std::os::unix::fs::symlink(&copy, &tt).unwrap();
        assert!(verify_bundle(&out).is_err());
    }

    // a duplicated header key is an error, a duplicated row a problem
    let (_, out, _) = bundle("dup_key", false);
    let m = fs::read_to_string(out.join("manifest.tsv")).unwrap();
    fs::write(
        out.join("manifest.tsv"),
        m.replacen("species\t", "species\tX\nspecies\t", 1),
    )
    .unwrap();
    assert!(verify_bundle(&out).is_err());
    let (_, out, _) = bundle("dup_row", false);
    let m = fs::read_to_string(out.join("manifest.tsv")).unwrap();
    let row = m.lines().last().unwrap().to_string();
    fs::write(out.join("manifest.tsv"), format!("{m}{row}\n")).unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("twice")),
        "{:?}",
        r.problems
    );

    // an unreadable log is an error, not "missing"
    let (_, out, _) = bundle("log_unreadable", false);
    fs::create_dir(out.join("log.tsv")).unwrap();
    assert!(
        verify_bundle(&out).is_err(),
        "a log that cannot be read is not a missing log"
    );
    let (_, out, _) = bundle("log_binary", false);
    fs::write(out.join("log.tsv"), [0xffu8, 0xfe, 0x00]).unwrap();
    assert!(verify_bundle(&out).is_err());

    // an unlisted file at the root
    let (_, out, _) = bundle("extra_root", false);
    fs::write(out.join("README.txt"), "not part of a bundle").unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(
        r.problems.iter().any(|p| p.contains("README.txt")),
        "{:?}",
        r.problems
    );

    // a corrupt signature file: integrity can pass, authenticity never does
    let (_, out, _) = bundle("sig_garbage", false);
    fs::write(out.join("manifest.sig"), "garbage").unwrap();
    let r = verify_bundle(&out).unwrap();
    assert!(r.integrity_ok());
    assert_eq!(r.signature, Signature::PresentNotVerified);
    assert!(!r.authenticated());
    let o = cast(&["cover", "verify", s(&out)]).unwrap();
    assert!(o.contains("bundle_result\tintegrity_ok"), "{o}");
    assert!(o.contains("authenticated\tno"), "{o}");
    assert!(o.contains("present, not verified"), "{o}");
}
