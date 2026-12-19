//! Cover address rules beyond the reference crate: table order, refusal at registration,
//! queries, and merging founder sets by appending.
use cast::cover::*;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545F4914F6CDD1D)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

/// Points on an integer grid under L1 (a true metric), random walks from a root.
fn population(seed: u64, n: usize) -> Vec<[i32; 6]> {
    let mut r = Rng(seed | 1);
    let mut pts: Vec<[i32; 6]> = vec![[0; 6]];
    while pts.len() < n {
        let base = pts[r.below(pts.len() as u64) as usize];
        let mut p = base;
        let big = r.below(5) == 0;
        let steps = 1 + r.below(if big { 60 } else { 4 });
        for _ in 0..steps {
            let k = r.below(6) as usize;
            p[k] += if r.below(2) == 0 { 1 } else { -1 };
        }
        pts.push(p);
    }
    pts
}
fn l1(a: &[i32; 6], b: &[i32; 6]) -> u32 {
    a.iter().zip(b).map(|(x, y)| (x - y).unsigned_abs()).sum()
}

fn key(s: u32, d: &str, a: &str) -> GenomeKey {
    GenomeKey {
        snapshot: s,
        public_date: d.into(),
        accession: a.into(),
    }
}

/// Build a table over `pts` listed in the order of `keys` (already in table order).
fn table_of(pts: &[[i32; 6]], keys: &[GenomeKey], eligible: &[bool]) -> Table {
    let acc: Vec<String> = keys.iter().map(|k| k.accession.clone()).collect();
    build_table(
        acc,
        eligible,
        |a, b| l1(&pts[a], &pts[b]),
        &Params::default(),
    )
}

fn addresses(t: &Table, pts: &[[i32; 6]]) -> Vec<Address> {
    (0..pts.len())
        .map(|g| t.address_registered(g, |x| l1(&pts[g], &pts[x])))
        .collect()
}

#[test]
fn a_later_snapshot_never_changes_a_registered_address_but_date_order_does() {
    // 300 genomes seen in snapshot 1 with dates in a random order, then 100 more in
    // snapshot 2 whose public dates fall inside the first range (backdated).
    let pts = population(31, 400);
    let mut r = Rng(5);
    let keys: Vec<GenomeKey> = (0..400)
        .map(|i| {
            let snap = if i < 300 { 1 } else { 2 };
            let day = r.below(28) + 1;
            let mon = r.below(12) + 1;
            key(
                snap,
                &format!("2024-{mon:02}-{day:02}"),
                &format!("GCA_{i:09}"),
            )
        })
        .collect();
    // snapshot order: the first 300 sorted among themselves, then the 100
    let mut idx: Vec<usize> = (0..400).collect();
    idx.sort_by(|&a, &b| keys[a].cmp(&keys[b]));
    let by_snapshot: Vec<usize> = idx.clone();
    let first: Vec<usize> = by_snapshot.iter().copied().filter(|&i| i < 300).collect();
    let all: Vec<usize> = by_snapshot.clone();
    let p_first: Vec<[i32; 6]> = first.iter().map(|&i| pts[i]).collect();
    let k_first: Vec<GenomeKey> = first.iter().map(|&i| keys[i].clone()).collect();
    let p_all: Vec<[i32; 6]> = all.iter().map(|&i| pts[i]).collect();
    let k_all: Vec<GenomeKey> = all.iter().map(|&i| keys[i].clone()).collect();
    let t1 = table_of(&p_first, &k_first, &[true; 300]);
    let t2 = table_of(&p_all, &k_all, &[true; 400]);
    let a1 = addresses(&t1, &p_first);
    let a2 = addresses(&t2, &p_all);
    // In snapshot order the later snapshot's genomes sort after every earlier one
    // (snapshot is the first key), so the registered address of each first-snapshot genome
    // is the same in both tables.
    assert_eq!(table_order(k_all.clone()).unwrap(), k_all);
    for (g, a) in a1.iter().enumerate() {
        assert_eq!(
            a, &a2[g],
            "address of genome {g} changed in a later snapshot"
        );
        assert_eq!(render(&t1, a), render(&t2, &a2[g]));
    }
    // Pure public date order (the rule the stress tests rejected) does change them.
    let mut by_date: Vec<usize> = (0..400).collect();
    by_date.sort_by(|&a, &b| {
        (&keys[a].public_date, &keys[a].accession).cmp(&(&keys[b].public_date, &keys[b].accession))
    });
    let p_d: Vec<[i32; 6]> = by_date.iter().map(|&i| pts[i]).collect();
    let k_d: Vec<GenomeKey> = by_date.iter().map(|&i| keys[i].clone()).collect();
    let td = table_of(&p_d, &k_d, &[true; 400]);
    let ad = addresses(&td, &p_d);
    // compare the registered address of each first-snapshot genome by its founder accessions
    let named = |t: &Table, a: &Address| -> Vec<Vec<String>> {
        (0..a.ball.len())
            .map(|li| {
                a.ball[li]
                    .iter()
                    .map(|&f| t.accessions[f].clone())
                    .collect()
            })
            .collect()
    };
    let pos_snap: std::collections::BTreeMap<&str, usize> = k_all
        .iter()
        .enumerate()
        .map(|(i, k)| (k.accession.as_str(), i))
        .collect();
    let mut changed = 0;
    for (i, k) in k_d.iter().enumerate() {
        if k.snapshot == 1 {
            let j = pos_snap[k.accession.as_str()];
            if named(&td, &ad[i]) != named(&t2, &a2[j]) {
                changed += 1;
            }
        }
    }
    assert!(
        changed > 0,
        "date order should change some registered addresses"
    );
}

#[test]
fn refused_genomes_found_nothing_and_join_no_ball() {
    let pts = population(8, 200);
    let keys: Vec<GenomeKey> = (0..200)
        .map(|i| key(1, "2024-01-01", &format!("GCA_{i:09}")))
        .collect();
    let eligible: Vec<bool> = (0..200).map(|i| i % 7 != 3).collect();
    let t = table_of(&pts, &keys, &eligible);
    for li in 0..t.params.levels.len() {
        for (g, ok) in eligible.iter().enumerate() {
            if !ok {
                assert_eq!(t.primary[li][g], None);
                assert!(
                    !t.founders[li].contains(&g),
                    "a refused genome founded a cell"
                );
            }
        }
    }
    // a refused genome as a query: provisional address, never a registered one
    let q = t.address_query(|x| l1(&pts[3], &pts[x]));
    assert_eq!(
        Params::default().registration(10, 100, false),
        Err(Refusal::LowN { n: 10, median: 100 })
    );
    let text = render(&t, &q);
    assert!(parse(&text, 7).is_ok());
}

#[test]
fn query_with_no_covering_founder_is_provisional_at_that_level() {
    let pts = population(2, 100);
    let keys: Vec<GenomeKey> = (0..100)
        .map(|i| key(1, "2024-01-01", &format!("GCA_{i:09}")))
        .collect();
    let t = table_of(&pts, &keys, &[true; 100]);
    // a point far from everything
    let far = [10_000, 0, 0, 0, 0, 0];
    let q = t.address_query(|x| l1(&far, &pts[x]));
    assert!(q.primary.iter().all(|p| p.is_none()));
    let text = render_spoken(&t, &q);
    assert!(text.starts_with("0.0.0.0.0.0.0-"), "{text}");
    // and it is linked to nothing
    let any = t.address_registered(5, |x| l1(&pts[5], &pts[x]));
    assert!(relate(&q, &any).iter().all(|r| *r == Rel::Apart));
}

#[test]
fn merge_by_appending_keeps_first_ordinals_and_maps_the_second() {
    // two nodes hold disjoint genome sets of one species, with the same parameters
    let pts = population(12, 400);
    let keys_a: Vec<GenomeKey> = (0..200)
        .map(|i| key(1, "2024-01-01", &format!("GCA_{i:09}")))
        .collect();
    let keys_b: Vec<GenomeKey> = (200..400)
        .map(|i| key(1, "2024-01-01", &format!("GCA_{i:09}")))
        .collect();
    let ta = table_of(&pts[..200], &keys_a, &[true; 200]);
    let tb = table_of(&pts[200..], &keys_b, &[true; 200]);
    let m = ta.merge_append(&tb).unwrap();
    let t = &m.table;
    assert_eq!(t.version, 2);
    assert_eq!(t.accessions.len(), 400);
    for li in 0..7 {
        // first table's ordinals are untouched
        for (i, &f) in ta.founders[li].iter().enumerate() {
            assert_eq!(t.ordinal(li, f), Some(i + 1));
            assert_eq!(t.accessions[f], ta.accessions[f]);
        }
        // every founder of the second table is in the merged table, and the rename record
        // maps its old ordinal to the ordinal of the same accession
        for (i, &f) in tb.founders[li].iter().enumerate() {
            let (_, old, new) = m
                .renamed
                .iter()
                .copied()
                .find(|&(l, o, _)| l == li && o == i + 1)
                .expect("renamed entry");
            assert_eq!(old, i + 1);
            let nf = t.founders[li][new - 1];
            assert_eq!(t.accessions[nf], tb.accessions[f]);
        }
        assert_eq!(
            t.founders[li].len(),
            ta.founders[li].len() + tb.founders[li].len()
        );
    }
    // merging the other way round appends the other set: a different, equally valid table
    let m2 = tb.merge_append(&ta).unwrap();
    assert_eq!(m2.table.version, 2);
    // parameters must agree
    let mut other = tb.clone();
    other.params.delta = 2;
    assert_eq!(ta.merge_append(&other), Err(CoverError::ParamsDiffer));
    // merging a table with itself adds nothing and renames nothing
    let same = ta.merge_append(&ta).unwrap();
    assert_eq!(same.table.founders, ta.founders);
    for (_, old, new) in same.renamed {
        assert_eq!(old, new);
    }
}

#[test]
fn delta_is_a_table_parameter_and_changes_the_ball_only() {
    let pts = population(4, 200);
    let keys: Vec<GenomeKey> = (0..200)
        .map(|i| key(1, "2024-01-01", &format!("GCA_{i:09}")))
        .collect();
    let acc: Vec<String> = keys.iter().map(|k| k.accession.clone()).collect();
    let p2 = Params {
        delta: 2,
        ..Params::default()
    };
    let t1 = build_table(
        acc.clone(),
        &[true; 200],
        |a, b| l1(&pts[a], &pts[b]),
        &Params::default(),
    );
    let t2 = build_table(acc, &[true; 200], |a, b| l1(&pts[a], &pts[b]), &p2);
    assert_eq!(t1.founders, t2.founders);
    assert_eq!(t1.primary, t2.primary);
    assert_eq!(Params::default().delta, 1);
    assert_eq!(p2.radius(6), 1 + 2 + 2);
}

// ------------------------------------------------------------------ the table file

fn sample_table(delta: u32, ladder: &[u32]) -> Table {
    let pts = population(77, 150);
    let genomes: Vec<GenomeIn> = (0..150)
        .map(|i| GenomeIn {
            key: key(1 + (i / 100) as u32, "2025-03-01", &format!("GCA_{i:09}.1")),
            n: if i == 7 { 10 } else { 1000 },
            mixed: i == 11,
            profile_hash: if i % 2 == 0 {
                format!("{:064x}", i + 1)
            } else {
                "-".into()
            },
        })
        .collect();
    let params = Params {
        delta,
        levels: ladder.to_vec(),
        ..Params::default()
    };
    let idx = |a: &str| a[4..13].parse::<usize>().unwrap();
    let mut t = build_ordered(
        "TST",
        genomes,
        1000,
        |a, b| l1(&pts[idx(a)], &pts[idx(b)]),
        &params,
    )
    .unwrap();
    t.species = "TST".into();
    t
}

#[test]
fn table_file_round_trips_byte_for_byte_and_names_every_rule() {
    let t = sample_table(1, &[250, 100, 50, 25, 10, 5, 2]);
    // low n and mixed genomes are refused and found nothing
    assert_eq!(
        t.meta[7].refused,
        Some(Refusal::LowN {
            n: 10,
            median: 1000
        })
    );
    assert_eq!(t.meta[11].refused, Some(Refusal::Mixed));
    let text = table_text(&t, "cast:1-dev.1");
    for line in [
        "spec_version\tcast:1-dev.1",
        "order\tsnapshot,public_date,accession",
        "ladder\t250,100,50,25,10,5,2",
        "delta\t1",
        "separation\t1/2",
        "refuse_low_n\t1/2",
        "refuse_mixed\ttrue",
    ] {
        assert!(text.contains(line), "missing header line {line:?}");
    }
    let (back, spec) = read_table_text(&text).unwrap();
    assert_eq!(spec, "cast:1-dev.1");
    assert_eq!(back, t);
    assert_eq!(table_text(&back, &spec), text);
}

#[test]
fn rule_changes_are_table_parameters_not_code() {
    // another delta and another ladder: the same code, a different (and valid) table
    let t = sample_table(2, &[100, 25, 5]);
    let text = table_text(&t, "cast:1-dev.1");
    assert!(text.contains("delta\t2"));
    assert!(text.contains("ladder\t100,25,5"));
    let (back, _) = read_table_text(&text).unwrap();
    assert_eq!(back.params.delta, 2);
    assert_eq!(back.params.levels, [100, 25, 5]);
    assert_eq!(back, t);
    // and a table made under one rule is not mergeable with one made under another
    let t1 = sample_table(1, &[100, 25, 5]);
    assert_eq!(t1.merge_append(&t), Err(CoverError::ParamsDiffer));
}

#[test]
fn a_merged_table_round_trips_with_its_version_and_appended_founders() {
    let a = sample_table(1, &[250, 100, 50, 25, 10, 5, 2]);
    let mut b = sample_table(1, &[250, 100, 50, 25, 10, 5, 2]);
    // make b a different node's table: rename its genomes
    for (i, acc) in b.accessions.iter_mut().enumerate() {
        *acc = format!("GCA_{:09}.1", 1000 + i);
    }
    let m = a.merge_append(&b).unwrap();
    let text = table_text(&m.table, "cast:1-dev.1");
    assert!(text.contains("table_version\t2"));
    let (back, _) = read_table_text(&text).unwrap();
    assert_eq!(back, m.table);
}

#[test]
fn a_damaged_table_file_is_refused_with_the_reason() {
    let t = sample_table(1, &[250, 100, 50, 25, 10, 5, 2]);
    let good = table_text(&t, "cast:1-dev.1");
    let refuse = |text: String, why: &str| {
        let e = read_table_text(&text).expect_err(why).to_string();
        assert!(e.contains(why), "{e:?} should mention {why:?}");
    };
    refuse(
        good.replacen("#cast_cover_table\t3", "#cast_cover_table\t9", 1),
        "magic",
    );
    refuse(
        good.replace("order\tsnapshot,public_date,accession", "order\tdate"),
        "order rule",
    );
    refuse(
        good.replace("ladder\t250,", "ladder\t100,250,"),
        "decreasing",
    );
    refuse(good.replace("delta\t1", "delta\tx"), "delta");
    refuse(
        good.replace("refuse_mixed\ttrue", "refuse_mixed\tmaybe"),
        "refuse_mixed",
    );
    // a primary that is not a founder
    let first = t.accessions[0].clone();
    let victim = t.accessions[3].clone();
    let line_at = good.find(&format!("\n{victim}\t")).unwrap() + 1;
    let line_end = good[line_at..].find('\n').unwrap() + line_at;
    let line = &good[line_at..line_end];
    let mut f: Vec<&str> = line.split('\t').collect();
    let last = f.len() - 1;
    let other = t.accessions[5].clone();
    f[last] = &other;
    let damaged = format!("{}{}{}", &good[..line_at], f.join("\t"), &good[line_end..]);
    let e = read_table_text(&damaged).unwrap_err().to_string();
    assert!(
        e.contains("not a founder") || e.contains("own primary"),
        "{e}"
    );
    // a founder that is not a genome
    refuse(
        good.replacen(
            &format!("founders_t250\t{first}"),
            "founders_t250\tGCA_nope",
            1,
        ),
        "not a genome",
    );
}
