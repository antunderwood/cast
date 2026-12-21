//! The triangle check of a single-linkage cluster report (`cast name triangle`
//! and `cast name diffs`; docs/SPEC.md 7.10, decision record 0024).
//!
//! A merged group at level `t` is single linkage: two genomes A and C can sit
//! in one group, joined by a chain of genomes A, B1, ..., C where each step is
//! at most `t` SNPs, while the direct distance `d(A, C)` is above `t`. The
//! check says whether that gap comes from differences the chain cannot see.
//!
//! For a chain with links `L1 .. Lm` write `K(X, Y)` for the set of kept
//! differences of a pair: the shared sites with different alleles that the
//! recombination filter does not remove (SPEC 4), so `|K(X, Y)|` is the
//! filtered `d`. Let `W` be the union of the `K` of the links and
//! `U = |K(A, C) \ W|`. Then
//!
//! ```text
//! d(A, C) = |K(A, C) & W| + U        and        |W| <= sum of the link d,
//! so   v = d(A, C) - sum of the link d  <=  U.
//! ```
//!
//! `U` is the cap: the A to C differences that no link of the chain reports,
//! because a chain genome lacks the site or the filter removed it from every
//! link that differs there. `v` is the break of the triangle (positive: the
//! direct distance is longer than the chain). `U - v` is the slack. For one
//! middle genome B this is the lemma of 20 December 2026 (hidden differences
//! of the middle genome); the chain form follows from the same set arithmetic.
//! The cap needs the identifiers of the differences, not only the distances.
//!
//! The report gives, for every pair above `t` in a group: the chain used (the
//! path of smallest sum of link `d`, then fewest links, from the records), the
//! direct `d`, the sum of the link `d`, `v`, the cap `U` and the slack. A pair
//! is `hidden` when `d - U <= t`: the differences the chain can see are within
//! `t`, and only sites the chain cannot see put the pair above `t`. It is
//! `drift` when `d - U > t`: the visible differences alone are above `t`, so
//! the cluster has grown by chaining and no site-set effect is needed to
//! explain it. Evidence is `exact` when the identifiers of the direct pair and
//! of every link are known; otherwise the cap is not given (`NA`) and, if a
//! hole rate is given, an estimate is printed under its own column. The
//! estimate is not a bound (the hole rate depends on species and lineage, and
//! the Poisson tail is too light).
//!
//! Records and profiles only; nothing here changes a label or a distance.

use crate::distance::Comparison;
use crate::io::read_profile;
use crate::name::{read_founder_table, write_atomic, NameError, LADDER};
use crate::name_merged::{merge, read_record_links};
use crate::name_records::{json_list, json_string, json_u64, read_json_lines, record_held, Json};
use crate::profile::Profile;
use crate::recomb::{filtered_distance_with_ids, FilterParams};
use std::cmp::Reverse;
use std::collections::{BTreeMap, BTreeSet, BinaryHeap, HashMap, HashSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};

const PAIRS_MAGIC: &str = "#cast_triangle\t1";
const PAIRS_HEADER: &str = "t\tgroup\ta\tc\thops\tvia\td_ac\tn_ac\tsum_links\tv\tcap_u\tslack\t\
                            seen\tb_lacks\tfilter_term\tverdict\tevidence\test_hidden";
const GROUPS_MAGIC: &str = "#cast_triangle_groups\t1";
const GROUPS_HEADER: &str = "t\tgroup\tgenomes\tpairs_over_t\texact\thidden\tdrift\tbreaks\t\
                             unchecked\tmax_d\tmax_v\tmax_cap\tflag";
const DIFFS_MAGIC: &str = "#cast_diffs\t1";

/// The kept differences of one pair: `d` and `n` are the filtered values, `ids`
/// the identifiers of the kept differences, ascending, when known.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PairK {
    pub d: u64,
    pub n: u64,
    pub ids: Option<Vec<u64>>,
}

fn err(s: impl Into<String>) -> NameError {
    NameError::Triangle(s.into())
}

fn io_err(path: &Path, source: std::io::Error) -> NameError {
    NameError::Io {
        path: path.to_path_buf(),
        source,
    }
}

fn profile_err(accession: &str, source: crate::io::CastIoError) -> NameError {
    NameError::Profile {
        accession: accession.to_string(),
        source,
    }
}

// ---------------------------------------------------------------- diffs file

/// Write the kept differences of one pair of profiles (`cast name diffs`).
/// The file holds the spec version, both accessions with their profile
/// hashes, the filtered `d` and `n`, and one identifier per line (hex). An
/// identifier is the two 15-base flanks of a site, so the file shows the
/// sequence around each difference (SPEC 7.10). The pair is written in
/// accession order, so the file does not depend on the order of the two names.
pub fn write_diffs(
    out: &Path,
    a: (&str, &Profile),
    b: (&str, &Profile),
    params: &FilterParams,
) -> Result<Comparison, NameError> {
    let (a, b) = if a.0 <= b.0 { (a, b) } else { (b, a) };
    let (fc, ids) = filtered_distance_with_ids(a.1, b.1, params)?;
    let mut s = String::new();
    writeln!(s, "{DIFFS_MAGIC}").unwrap();
    writeln!(s, "#spec_version\t{}", a.1.spec_version()).unwrap();
    writeln!(s, "#a\t{}\t{}", a.0, a.1.hash()).unwrap();
    writeln!(s, "#b\t{}\t{}", b.0, b.1.hash()).unwrap();
    writeln!(s, "#d\t{}", fc.filtered.d).unwrap();
    writeln!(s, "#n\t{}", fc.filtered.n).unwrap();
    writeln!(s, "#w\t{}", params.window()).unwrap();
    writeln!(s, "#alpha\t{}", params.alpha()).unwrap();
    for id in ids {
        writeln!(s, "{id:015x}").unwrap();
    }
    write_atomic(out, s.as_bytes())?;
    Ok(fc.filtered)
}

/// A diffs file, read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Diffs {
    pub a: String,
    pub a_hash: String,
    pub b: String,
    pub b_hash: String,
    pub k: PairK,
}

/// Read a diffs file. Refused: another spec version (SPEC 1), a header out of
/// order, a count that differs from `#d`, identifiers not ascending.
pub fn read_diffs(path: &Path) -> Result<Diffs, NameError> {
    let text = std::fs::read_to_string(path).map_err(|e| io_err(path, e))?;
    let bad = |line: usize, why: &str| NameError::Format {
        path: path.to_path_buf(),
        line,
        reason: why.to_string(),
    };
    let all: Vec<&str> = text.lines().collect();
    let mut pos = 1usize; // line 0 is the magic line
    let mut head = |want: &str| -> Result<(usize, Vec<String>), NameError> {
        let l = all.get(pos).ok_or_else(|| bad(0, "file is cut short"))?;
        pos += 1;
        let f: Vec<String> = l.split('\t').map(str::to_string).collect();
        if f.first().map(String::as_str) != Some(want) {
            return Err(bad(pos, &format!("expected a line starting {want}")));
        }
        Ok((pos, f))
    };
    if all.first().copied() != Some(DIFFS_MAGIC) {
        return Err(bad(
            1,
            "not a cast diffs file (magic line #cast_diffs<TAB>1)",
        ));
    }
    let (i, v) = head("#spec_version")?;
    let spec = v.get(1).cloned().unwrap_or_default();
    if spec != crate::SPEC_VERSION {
        return Err(NameError::SpecVersion {
            what: format!("{} (line {i})", path.display()),
            found: spec,
            expected: crate::SPEC_VERSION.to_string(),
        });
    }
    let (i, a) = head("#a")?;
    let (_, b) = head("#b")?;
    if a.len() != 3 || b.len() != 3 || a[1] >= b[1] {
        return Err(bad(i, "#a and #b need an accession and a hash, a before b"));
    }
    let num = |l: (usize, Vec<String>)| -> Result<u64, NameError> {
        l.1.get(1)
            .and_then(|x| x.parse().ok())
            .ok_or_else(|| bad(l.0, "a whole number is needed"))
    };
    let d = num(head("#d")?)?;
    let n = num(head("#n")?)?;
    let w = num(head("#w")?)?;
    let alpha = head("#alpha")?.1.get(1).cloned().unwrap_or_default();
    let p = FilterParams::default();
    if w != p.window() || alpha != p.alpha().to_string() {
        return Err(bad(
            i,
            "w and alpha are not the defaults: a check compares sets made with the same filter",
        ));
    }
    let mut ids: Vec<u64> = Vec::new();
    for (i, l) in all.iter().enumerate().skip(pos) {
        let id = u64::from_str_radix(l, 16).map_err(|_| bad(i + 1, "an identifier in hex"))?;
        if ids.last().is_some_and(|&x| x >= id) {
            return Err(bad(i + 1, "identifiers must ascend"));
        }
        ids.push(id);
    }
    if ids.len() as u64 != d {
        return Err(bad(0, &format!("{} identifiers, #d says {d}", ids.len())));
    }
    Ok(Diffs {
        a: a[1].clone(),
        a_hash: a[2].clone(),
        b: b[1].clone(),
        b_hash: b[2].clone(),
        k: PairK {
            d,
            n,
            ids: Some(ids),
        },
    })
}

// ------------------------------------------------------------------ records

/// One pair listed in a record at one level: the genomes, filtered d and n.
struct Listed {
    later: String,
    earlier: String,
    d: u64,
    entry_mixed: bool,
}

#[derive(Default)]
struct RecordData {
    hash: HashMap<String, String>,
    held: HashSet<String>,
    /// Per level index of the ladder.
    listed: BTreeMap<usize, Vec<Listed>>,
    /// (level index, genome) -> founder at that level.
    founder: HashMap<(usize, String), String>,
}

fn read_record_data(files: &[PathBuf], levels: &[usize]) -> Result<RecordData, NameError> {
    let mut out = RecordData::default();
    for path in files {
        read_json_lines(path, |line, v| {
            let fmt = |reason: String| NameError::Format {
                path: path.clone(),
                line,
                reason,
            };
            let acc = json_string(&v, "accession").map_err(&fmt)?;
            let hash = json_string(&v, "profile_hash").map_err(&fmt)?;
            if record_held(&v).map_err(&fmt)? {
                out.held.insert(acc.clone());
            }
            out.hash.insert(acc.clone(), hash);
            let raw = json_list(&v, "levels").map_err(&fmt)?;
            for &li in levels {
                let Some(l) = raw.get(li) else { continue };
                if let Some(Json::Str(f)) = l.get("founder") {
                    out.founder.insert((li, acc.clone()), f.clone());
                }
                for w in json_list(l, "within_t").map_err(&fmt)? {
                    let other = json_string(w, "accession").map_err(&fmt)?;
                    out.hash
                        .insert(other.clone(), json_string(w, "profile_hash").map_err(&fmt)?);
                    if let Some(Json::Str(f)) = w.get("founder") {
                        out.founder.insert((li, other.clone()), f.clone());
                    }
                    let d = json_u64(w, "d_filtered").map_err(&fmt)?;
                    let entry_mixed = matches!(w.get("mixed"), Some(Json::Bool(true)));
                    out.listed.entry(li).or_default().push(Listed {
                        later: acc.clone(),
                        earlier: other,
                        d,
                        entry_mixed,
                    });
                }
            }
            Ok(())
        })?;
    }
    Ok(out)
}

// ------------------------------------------------------------------ options

/// Options of `cast name triangle`.
pub struct Options<'a> {
    pub table: &'a Path,
    pub records: &'a [PathBuf],
    /// Folder of `<accession>.castp`. With it, the kept differences of every
    /// pair in a group are computed here.
    pub profiles: Option<&'a Path>,
    /// Diffs files (`cast name diffs`), or folders of them, from other labs.
    pub diffs: &'a [PathBuf],
    /// TSV `a<TAB>c<TAB>d_filtered<TAB>n_filtered` of direct comparisons whose
    /// identifiers are not shared.
    pub pairs: Option<&'a Path>,
    pub levels: Vec<u64>,
    /// Share of the A to C differences that a middle genome cannot see, for the
    /// estimate column. Not a bound.
    pub hole_rate: Option<f64>,
    pub threads: usize,
    /// Profiles held in memory per tile (two tiles at a time).
    pub tile: usize,
    /// Groups above this many genomes are listed and not checked.
    pub max_group: usize,
    pub output: &'a Path,
    pub groups: &'a Path,
}

/// What a run reports.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Summary {
    /// Rows written (pairs above t).
    pub pairs_over_t: usize,
    /// Pairs in a group, not listed, with no direct d known: not checked.
    pub pairs_unknown: usize,
    /// Pairs the cap was computed for (evidence exact).
    pub exact: usize,
    /// Times `v <= U` failed: must be 0.
    pub bound_violations: usize,
    /// Listed links whose recomputed filtered d differs from the record: must be 0.
    pub record_mismatches: usize,
    /// Groups of two or more genomes, per level, with a flag, as (t, groups,
    /// flagged any, hidden, drift, break).
    pub per_level: Vec<LevelSummary>,
    pub skipped_groups: usize,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LevelSummary {
    pub t: u64,
    pub groups: usize,
    pub with_pairs_over_t: usize,
    pub with_hidden: usize,
    pub with_drift_only: usize,
    pub with_break: usize,
    pub unchecked: usize,
    pub skipped: usize,
}

// -------------------------------------------------------------------- graph

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

struct Level {
    t: u64,
    /// Components of two or more genomes, each sorted; keyed by the smallest
    /// genome index.
    comps: Vec<Vec<usize>>,
    adj: HashMap<usize, Vec<(usize, u64)>>,
    group_of: HashMap<usize, String>,
}

struct Row {
    t: u64,
    group: String,
    a: usize,
    c: usize,
    path: Vec<usize>,
    d: u64,
    n: u64,
    sum: u64,
    cap: Option<u64>,
    b_lacks: Option<u64>,
    exact: bool,
    est: Option<f64>,
}

/// Run `cast name triangle`.
pub fn run(o: &Options) -> Result<Summary, NameError> {
    let level_idx: Vec<usize> = o
        .levels
        .iter()
        .map(|&t| {
            LADDER
                .iter()
                .position(|&x| x == t)
                .ok_or_else(|| err(format!("level {t} is not on the ladder")))
        })
        .collect::<Result<_, _>>()?;
    for p in [o.output, o.groups] {
        let dir = p.parent().filter(|d| !d.as_os_str().is_empty());
        if dir.is_some_and(|d| !d.is_dir()) {
            return Err(NameError::OutputFolder {
                path: p.to_path_buf(),
            });
        }
    }
    // Groups as the merged view makes them (SPEC 7.4), so the report names the
    // same groups; this also refuses records of another spec version.
    let table = read_founder_table(o.table)?;
    let mut links = Vec::new();
    for f in o.records {
        links.extend(read_record_links(f)?);
    }
    let merged = merge(table, &links)?;
    let group_name: HashMap<(u64, &str), &str> = merged
        .view
        .iter()
        .map(|r| ((r.t, r.founder.as_str()), r.group.as_str()))
        .collect();
    let data = read_record_data(o.records, &level_idx)?;
    // Genome names, in accession order.
    let mut names: BTreeSet<&str> = BTreeSet::new();
    for l in data.listed.values().flatten() {
        names.insert(&l.later);
        names.insert(&l.earlier);
    }
    let names: Vec<String> = names.into_iter().map(str::to_string).collect();
    let index: HashMap<&str, usize> = names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect();
    // Graph per level: a pair the record lists is a link, unless a genome at
    // either end is held (flagged mixed or low-n): it bridges nothing (7.4).
    let mut levels: Vec<Level> = Vec::new();
    for (&t, &li) in o.levels.iter().zip(&level_idx) {
        let mut adj: HashMap<usize, Vec<(usize, u64)>> = HashMap::new();
        let mut parent: Vec<usize> = (0..names.len()).collect();
        for l in data.listed.get(&li).map(Vec::as_slice).unwrap_or(&[]) {
            if l.entry_mixed || data.held.contains(&l.later) || data.held.contains(&l.earlier) {
                continue;
            }
            let (x, y) = (index[l.later.as_str()], index[l.earlier.as_str()]);
            let (ra, rb) = (find(&mut parent, x), find(&mut parent, y));
            if ra != rb {
                parent[ra.max(rb)] = ra.min(rb);
            }
            adj.entry(x).or_default().push((y, l.d));
            adj.entry(y).or_default().push((x, l.d));
        }
        let mut by_root: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        let ids: Vec<usize> = adj.keys().copied().collect();
        for g in ids {
            by_root.entry(find(&mut parent, g)).or_default().push(g);
        }
        let mut comps: Vec<Vec<usize>> = by_root.into_values().collect();
        for c in &mut comps {
            c.sort_unstable();
        }
        comps.sort();
        for v in adj.values_mut() {
            v.sort_unstable();
            v.dedup();
        }
        let mut group_of = HashMap::new();
        for c in &comps {
            let g = c
                .iter()
                .find_map(|&x| {
                    data.founder
                        .get(&(li, names[x].clone()))
                        .and_then(|f| group_name.get(&(t, f.as_str())))
                })
                .map(|s| s.to_string())
                .unwrap_or_else(|| names[c[0]].clone());
            for &x in c {
                group_of.insert(x, g.clone());
            }
        }
        levels.push(Level {
            t,
            comps,
            adj,
            group_of,
        });
    }
    // Pairs known without profiles: diffs files, then the pairs table.
    let mut known: HashMap<(usize, usize), PairK> = HashMap::new();
    let mut files: Vec<PathBuf> = Vec::new();
    for p in o.diffs {
        if p.is_dir() {
            let mut inner: Vec<PathBuf> = std::fs::read_dir(p)
                .map_err(|e| io_err(p, e))?
                .filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|q| q.extension().is_some_and(|x| x == "diffs"))
                .collect();
            inner.sort();
            files.extend(inner);
        } else {
            files.push(p.clone());
        }
    }
    for f in &files {
        let d = read_diffs(f)?;
        for (acc, hash) in [(&d.a, &d.a_hash), (&d.b, &d.b_hash)] {
            if let Some(h) = data.hash.get(acc) {
                if h != hash {
                    return Err(NameError::HashMismatch {
                        accession: acc.clone(),
                        found: hash.clone(),
                        expected: format!("{h} (the records); {}", f.display()),
                    });
                }
            }
        }
        if let (Some(&x), Some(&y)) = (index.get(d.a.as_str()), index.get(d.b.as_str())) {
            known.insert((x, y), d.k);
        }
    }
    if let Some(p) = o.pairs {
        let text = std::fs::read_to_string(p).map_err(|e| io_err(p, e))?;
        for (i, l) in text.lines().enumerate() {
            if l.starts_with('#') || l.trim().is_empty() || l.starts_with("a\t") {
                continue;
            }
            let f: Vec<&str> = l.split('\t').collect();
            let bad = |why: &str| NameError::Format {
                path: p.to_path_buf(),
                line: i + 1,
                reason: why.to_string(),
            };
            if f.len() < 4 {
                return Err(bad("a, c, d_filtered, n_filtered"));
            }
            let d = f[2].parse().map_err(|_| bad("d_filtered"))?;
            let n = f[3].parse().map_err(|_| bad("n_filtered"))?;
            if let (Some(&x), Some(&y)) = (index.get(f[0]), index.get(f[1])) {
                let key = (x.min(y), x.max(y));
                known.entry(key).or_insert(PairK { d, n, ids: None });
            }
        }
    }
    // Pairs to compute from profiles: every pair of a group that is no known pair.
    let mut summary = Summary::default();
    if let Some(dir) = o.profiles {
        let mut need: BTreeSet<(usize, usize)> = BTreeSet::new();
        let have = |g: usize| dir.join(format!("{}.castp", names[g])).is_file();
        for lv in &levels {
            for c in &lv.comps {
                if c.len() > o.max_group {
                    continue;
                }
                for (i, &x) in c.iter().enumerate() {
                    for &y in &c[i + 1..] {
                        // A lab that holds only some of the profiles checks the
                        // pairs it can; the others need a diffs file.
                        if have(x)
                            && have(y)
                            && known.get(&(x, y)).map_or(true, |k| k.ids.is_none())
                        {
                            need.insert((x, y));
                        }
                    }
                }
            }
        }
        compute_pairs(&need, &names, &data, dir, o, &mut known)?;
        // The recomputed d of every listed link must equal the record's.
        for lv in &levels {
            for (&x, v) in &lv.adj {
                for &(y, d) in v {
                    if x < y {
                        if let Some(k) = known.get(&(x, y)) {
                            if k.ids.is_some() && k.d != d {
                                summary.record_mismatches += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    // Evaluate.
    let mut rows: Vec<Row> = Vec::new();
    let mut ls: Vec<LevelSummary> = Vec::new();
    let mut skipped_groups: HashSet<(u64, String)> = HashSet::new();
    for lv in &levels {
        let mut lsum = LevelSummary {
            t: lv.t,
            ..Default::default()
        };
        for c in &lv.comps {
            let group = lv.group_of[&c[0]].clone();
            lsum.groups += 1;
            if c.len() > o.max_group {
                lsum.skipped += 1;
                skipped_groups.insert((lv.t, group));
                continue;
            }
            let mut unknown = 0usize;
            for &a in c {
                let (sum, hops, prev) = dijkstra(a, c, &lv.adj);
                for &z in c.iter().filter(|&&z| z > a) {
                    if lv.adj[&a].binary_search_by_key(&z, |&(y, _)| y).is_ok() {
                        continue;
                    }
                    let Some(ac) = known.get(&(a, z)) else {
                        unknown += 1;
                        continue;
                    };
                    if ac.d <= lv.t {
                        continue; // within t, but not listed (held genome or the 90% rule)
                    }
                    let mut path = vec![z];
                    while *path.last().unwrap() != a {
                        path.push(prev[path.last().unwrap()]);
                    }
                    path.reverse();
                    debug_assert_eq!(hops[&z], path.len() - 1);
                    let sum = sum[&z];
                    rows.push(evaluate(lv.t, &group, &path, sum, ac, &known, o.hole_rate));
                }
            }
            summary.pairs_unknown += unknown;
        }
        ls.push(lsum);
    }
    // Middle genome lacks: for chains of two links, with the profile of B.
    if let Some(dir) = o.profiles {
        let mut by_b: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (i, r) in rows.iter().enumerate() {
            if r.exact && r.path.len() == 3 {
                by_b.entry(r.path[1]).or_default().push(i);
            }
        }
        for (b, idx) in by_b {
            let acc = &names[b];
            let p = dir.join(format!("{acc}.castp"));
            if !p.is_file() {
                continue;
            }
            let prof = read_profile(&p).map_err(|e| profile_err(acc, e))?;
            for i in idx {
                let (a, c) = (rows[i].a, rows[i].c);
                let ids = known[&(a, c)].ids.as_ref().unwrap();
                let lacks = ids
                    .iter()
                    .filter(|&&id| prof.sites().binary_search_by_key(&id, |s| s.id).is_err())
                    .count() as u64;
                rows[i].b_lacks = Some(lacks);
            }
        }
    }
    // Totals; bound check.
    for r in &rows {
        if r.exact {
            summary.exact += 1;
            let v = r.d as i64 - r.sum as i64;
            if v > r.cap.unwrap() as i64 {
                summary.bound_violations += 1;
            }
        }
    }
    summary.pairs_over_t = rows.len();
    // Group flags. A component is a group of the merged view only when it is
    // joined through the same links, so its rows are those with a member of
    // the component at one end.
    let mut group_rows: Vec<GroupAcc> = Vec::new();
    for lv in &levels {
        for c in &lv.comps {
            let group = &lv.group_of[&c[0]];
            let members: HashSet<usize> = c.iter().copied().collect();
            let mine: Vec<&Row> = rows
                .iter()
                .filter(|r| r.t == lv.t && members.contains(&r.a))
                .collect();
            let skipped = skipped_groups.contains(&(lv.t, group.clone()));
            group_rows.push(GroupAcc::of_refs(lv.t, group, c.len(), &mine, skipped));
        }
    }
    for ls in &mut ls {
        for g in group_rows.iter().filter(|g| g.t == ls.t) {
            if g.skipped {
                continue;
            }
            match g.flag() {
                "none" => {}
                "break" => {
                    ls.with_pairs_over_t += 1;
                    ls.with_break += 1;
                    if g.hidden > 0 {
                        ls.with_hidden += 1;
                    }
                }
                "hidden" => {
                    ls.with_pairs_over_t += 1;
                    ls.with_hidden += 1;
                }
                "drift" => {
                    ls.with_pairs_over_t += 1;
                    ls.with_drift_only += 1;
                }
                _ => {
                    ls.with_pairs_over_t += 1;
                    ls.unchecked += 1;
                }
            }
        }
    }
    summary.skipped_groups = ls.iter().map(|l| l.skipped).sum();
    summary.per_level = ls;
    // Output.
    let spec = crate::SPEC_VERSION;
    let mut s = format!(
        "{PAIRS_MAGIC}\n#spec_version\t{spec}\n#species\t{}\n#levels\t{}\n",
        links.first().map(|r| r.species.as_str()).unwrap_or("-"),
        o.levels
            .iter()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(",")
    );
    writeln!(
        s,
        "#note\tcap_u is exact only where evidence is exact; est_hidden is an estimate (hole rate {}), not a bound",
        o.hole_rate.map_or("not given".to_string(), |q| q.to_string())
    )
    .unwrap();
    writeln!(s, "{PAIRS_HEADER}").unwrap();
    rows.sort_by(|x, y| {
        (std::cmp::Reverse(x.t), &x.group, x.a, x.c).cmp(&(
            std::cmp::Reverse(y.t),
            &y.group,
            y.a,
            y.c,
        ))
    });
    for r in &rows {
        let v = r.d as i64 - r.sum as i64;
        let via = r.path[1..r.path.len() - 1]
            .iter()
            .map(|&x| names[x].as_str())
            .collect::<Vec<_>>()
            .join(",");
        let na = |x: Option<u64>| x.map_or("NA".to_string(), |y| y.to_string());
        let (slack, seen, verdict) = match r.cap {
            Some(u) => (
                (u as i64 - v).to_string(),
                (r.d - u).to_string(),
                if r.d - u <= r.t { "hidden" } else { "drift" },
            ),
            None => ("NA".into(), "NA".into(), "unchecked"),
        };
        let filter_term = match (r.cap, r.b_lacks) {
            (Some(u), Some(b)) => (u - b).to_string(),
            _ => "NA".into(),
        };
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.t,
            r.group,
            names[r.a],
            names[r.c],
            r.path.len() - 1,
            if via.is_empty() { "-" } else { &via },
            r.d,
            r.n,
            r.sum,
            v,
            na(r.cap),
            slack,
            seen,
            na(r.b_lacks),
            filter_term,
            verdict,
            if r.exact { "exact" } else { "estimate" },
            r.est.map_or("NA".to_string(), |e| format!("{e:.1}")),
        )
        .unwrap();
    }
    write_atomic(o.output, s.as_bytes())?;
    let mut g = format!(
        "{GROUPS_MAGIC}\n#spec_version\t{spec}\n#levels\t{}\n{GROUPS_HEADER}\n",
        o.levels
            .iter()
            .map(u64::to_string)
            .collect::<Vec<_>>()
            .join(",")
    );
    group_rows.sort_by(|x, y| (Reverse(x.t), &x.group).cmp(&(Reverse(y.t), &y.group)));
    for r in &group_rows {
        writeln!(
            g,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.t,
            r.group,
            r.genomes,
            r.pairs_over_t,
            r.exact,
            r.hidden,
            r.drift,
            r.breaks,
            r.unchecked,
            r.max_d,
            r.max_v,
            r.max_cap,
            if r.skipped { "skipped" } else { r.flag() },
        )
        .unwrap();
    }
    write_atomic(o.groups, g.as_bytes())?;
    Ok(summary)
}

#[derive(Default)]
struct GroupAcc {
    t: u64,
    group: String,
    genomes: usize,
    pairs_over_t: usize,
    exact: usize,
    hidden: usize,
    drift: usize,
    breaks: usize,
    unchecked: usize,
    max_d: u64,
    max_v: i64,
    max_cap: u64,
    skipped: bool,
}

impl GroupAcc {
    fn of_refs(t: u64, group: &str, genomes: usize, rows: &[&Row], skipped: bool) -> GroupAcc {
        let mut g = GroupAcc {
            t,
            group: group.to_string(),
            genomes,
            skipped,
            max_v: i64::MIN,
            ..Default::default()
        };
        for r in rows {
            g.pairs_over_t += 1;
            g.max_d = g.max_d.max(r.d);
            g.max_v = g.max_v.max(r.d as i64 - r.sum as i64);
            match r.cap {
                Some(u) => {
                    g.exact += 1;
                    g.max_cap = g.max_cap.max(u);
                    if r.d - u <= t {
                        g.hidden += 1;
                    } else {
                        g.drift += 1;
                    }
                    if r.d > r.sum {
                        g.breaks += 1;
                    }
                }
                None => g.unchecked += 1,
            }
        }
        if g.max_v == i64::MIN {
            g.max_v = 0;
        }
        g
    }
    fn flag(&self) -> &'static str {
        if self.pairs_over_t == 0 {
            "none"
        } else if self.breaks > 0 {
            "break"
        } else if self.hidden > 0 {
            "hidden"
        } else if self.drift > 0 {
            "drift"
        } else {
            "unchecked"
        }
    }
}

/// Dijkstra from `src` over the links of one group: smallest sum of d, then
/// fewest links, then the smaller predecessor, so the path is the same on
/// every run.
type Paths = (
    HashMap<usize, u64>,
    HashMap<usize, usize>,
    HashMap<usize, usize>,
);

fn dijkstra(src: usize, comp: &[usize], adj: &HashMap<usize, Vec<(usize, u64)>>) -> Paths {
    let mut sum: HashMap<usize, u64> = HashMap::new();
    let mut hops: HashMap<usize, usize> = HashMap::new();
    let mut prev: HashMap<usize, usize> = HashMap::new();
    let mut heap = BinaryHeap::new();
    sum.insert(src, 0);
    hops.insert(src, 0);
    heap.push(Reverse((0u64, 0usize, src)));
    let mut done: HashSet<usize> = HashSet::new();
    while let Some(Reverse((s, h, x))) = heap.pop() {
        if !done.insert(x) {
            continue;
        }
        for &(y, d) in &adj[&x] {
            let cand = (s + d, h + 1, x);
            let better = match (sum.get(&y), hops.get(&y), prev.get(&y)) {
                (Some(&s0), Some(&h0), Some(&p0)) => cand < (s0, h0, p0),
                _ => true,
            };
            if better && !done.contains(&y) {
                sum.insert(y, cand.0);
                hops.insert(y, cand.1);
                prev.insert(y, cand.2);
                heap.push(Reverse((cand.0, cand.1, y)));
            }
        }
    }
    debug_assert!(comp.iter().all(|x| sum.contains_key(x)));
    (sum, hops, prev)
}

fn evaluate(
    t: u64,
    group: &str,
    path: &[usize],
    sum: u64,
    ac: &PairK,
    known: &HashMap<(usize, usize), PairK>,
    hole_rate: Option<f64>,
) -> Row {
    let (a, c) = (path[0], *path.last().unwrap());
    let links: Vec<Option<&Vec<u64>>> = path
        .windows(2)
        .map(|w| {
            known
                .get(&(w[0].min(w[1]), w[0].max(w[1])))
                .and_then(|k| k.ids.as_ref())
        })
        .collect();
    let mut cap = None;
    let mut exact = false;
    if let (Some(kac), true) = (ac.ids.as_ref(), links.iter().all(Option::is_some)) {
        let w: HashSet<u64> = links
            .iter()
            .flat_map(|l| l.unwrap().iter().copied())
            .collect();
        cap = Some(kac.iter().filter(|id| !w.contains(id)).count() as u64);
        exact = true;
    }
    Row {
        t,
        group: group.to_string(),
        a,
        c,
        path: path.to_vec(),
        d: ac.d,
        n: ac.n,
        sum,
        cap,
        b_lacks: None,
        exact,
        est: hole_rate.map(|q| q * ac.d as f64),
    }
}

// ------------------------------------------------------------ computation

type PairResult = ((usize, usize), PairK);

fn load(dir: &Path, name: &str) -> Result<Profile, NameError> {
    read_profile(&dir.join(format!("{name}.castp"))).map_err(|e| profile_err(name, e))
}

/// Compute the filtered d and kept differences of every pair in `need`, tile by
/// tile: a tile is `o.tile` genomes held in memory, and two tiles are held at a
/// time. The result does not depend on the thread count.
fn compute_pairs(
    need: &BTreeSet<(usize, usize)>,
    names: &[String],
    data: &RecordData,
    dir: &Path,
    o: &Options,
    known: &mut HashMap<(usize, usize), PairK>,
) -> Result<(), NameError> {
    if need.is_empty() {
        return Ok(());
    }
    // Genomes in the order of first use, so that tiles follow the groups.
    let mut order: Vec<usize> = Vec::new();
    let mut seen: HashSet<usize> = HashSet::new();
    for &(x, y) in need {
        for g in [x, y] {
            if seen.insert(g) {
                order.push(g);
            }
        }
    }
    let tile_of: HashMap<usize, usize> = order
        .iter()
        .enumerate()
        .map(|(i, &g)| (g, i / o.tile.max(1)))
        .collect();
    let mut buckets: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
    for &(x, y) in need {
        let (tx, ty) = (tile_of[&x], tile_of[&y]);
        let (tx, ty) = (tx.min(ty), tx.max(ty));
        buckets.entry((tx, ty)).or_default().push((x, y));
    }
    let params = FilterParams::default();
    let mut cache: HashMap<usize, Profile> = HashMap::new();
    let mut loaded_tiles: BTreeSet<usize> = BTreeSet::new();
    for ((tx, ty), pairs) in buckets {
        let want: BTreeSet<usize> = [tx, ty].into_iter().collect();
        if loaded_tiles != want {
            cache.clear();
            let members: Vec<usize> = order
                .iter()
                .copied()
                .filter(|g| want.contains(&tile_of[g]))
                .collect();
            let next = AtomicUsize::new(0);
            let results: Vec<Result<(usize, Profile), NameError>> = std::thread::scope(|sc| {
                let hs: Vec<_> = (0..o.threads.max(1))
                    .map(|_| {
                        sc.spawn(|| {
                            let mut out = Vec::new();
                            loop {
                                let i = next.fetch_add(1, Ordering::Relaxed);
                                let Some(&g) = members.get(i) else { break };
                                out.push(load(dir, &names[g]).map(|p| (g, p)));
                            }
                            out
                        })
                    })
                    .collect();
                hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
            });
            for r in results {
                let (g, p) = r?;
                if let Some(h) = data.hash.get(&names[g]) {
                    if &p.hash() != h {
                        return Err(NameError::HashMismatch {
                            accession: names[g].clone(),
                            found: p.hash(),
                            expected: format!("{h} (the records)"),
                        });
                    }
                }
                cache.insert(g, p);
            }
            loaded_tiles = want;
        }
        let next = AtomicUsize::new(0);
        let done: Vec<Result<PairResult, NameError>> = std::thread::scope(|sc| {
            let hs: Vec<_> = (0..o.threads.max(1))
                .map(|_| {
                    sc.spawn(|| {
                        let mut out = Vec::new();
                        loop {
                            let i = next.fetch_add(1, Ordering::Relaxed);
                            let Some(&(x, y)) = pairs.get(i) else { break };
                            let r = filtered_distance_with_ids(&cache[&x], &cache[&y], &params)
                                .map(|(fc, ids)| {
                                    (
                                        (x, y),
                                        PairK {
                                            d: fc.filtered.d,
                                            n: fc.filtered.n,
                                            ids: Some(ids),
                                        },
                                    )
                                })
                                .map_err(NameError::from);
                            out.push(r);
                        }
                        out
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        for r in done {
            let (k, v) = r?;
            known.insert(k, v);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::{InputType, Site, SitePosition};
    use proptest::prelude::*;

    /// A profile over ids 0..M: `cells[i]` is None (site absent) or an allele
    /// 0..4; sites sit in the order of `perm` on one contig.
    fn profile(cells: &[Option<u8>], perm: &[u32]) -> Profile {
        let mut sites = Vec::new();
        let mut positions = Vec::new();
        for (i, c) in cells.iter().enumerate() {
            if let Some(a) = c {
                sites.push(Site {
                    id: i as u64,
                    allele: b"ACGT"[*a as usize],
                });
                positions.push(SitePosition {
                    contig: 0,
                    offset: perm[i],
                });
            }
        }
        Profile {
            spec_version: crate::SPEC_VERSION.to_string(),
            k: 31,
            input_type: InputType::Assembly,
            sites,
            positions,
            by_position: Default::default(),
        }
    }

    const M: usize = 48;

    fn cells() -> impl Strategy<Value = Vec<Option<u8>>> {
        // About one site in six absent; two alleles mostly, so differences recur.
        proptest::collection::vec(
            (0u8..6, 0u8..3).prop_map(|(gone, a)| if gone == 0 { None } else { Some(a) }),
            M,
        )
    }

    fn perm() -> impl Strategy<Value = Vec<u32>> {
        Just((0..M as u32).collect::<Vec<_>>()).prop_shuffle()
    }

    fn pair(
        x: &Profile,
        y: &Profile,
        params: &FilterParams,
    ) -> ((usize, usize), PairK, crate::recomb::FilteredComparison) {
        let (fc, ids) = filtered_distance_with_ids(x, y, params).unwrap();
        (
            (0, 0),
            PairK {
                d: fc.filtered.d,
                n: fc.filtered.n,
                ids: Some(ids),
            },
            fc,
        )
    }

    proptest! {
        /// For any three profiles and any filter setting: the kept identifiers
        /// number the filtered d, are shared sites with different alleles, and
        /// v <= U, where U counts the A to C differences that neither link keeps
        /// (the lemma of 20 December 2026). The slack U - v is never negative.
        #[test]
        fn the_break_is_never_above_the_cap(
            ca in cells(), cb in cells(), cc in cells(),
            pa in perm(), pb in perm(), pc in perm(),
            w in 2u64..12, alpha in 0.01f64..0.9,
        ) {
            let params = FilterParams::new(w, alpha).unwrap();
            let (a, b, c) = (profile(&ca, &pa), profile(&cb, &pb), profile(&cc, &pc));
            let (_, ab, fab) = pair(&a, &b, &params);
            let (_, bc, fbc) = pair(&b, &c, &params);
            let (_, ac, fac) = pair(&a, &c, &params);
            for (k, fc, x, y) in [(&ab, &fab, &a, &b), (&bc, &fbc, &b, &c), (&ac, &fac, &a, &c)] {
                let ids = k.ids.as_ref().unwrap();
                prop_assert_eq!(ids.len() as u64, fc.filtered.d);
                prop_assert!(ids.windows(2).all(|w| w[0] < w[1]));
                for id in ids {
                    let sx = x.sites().iter().find(|s| s.id == *id).unwrap();
                    let sy = y.sites().iter().find(|s| s.id == *id).unwrap();
                    prop_assert!(sx.allele != sy.allele);
                }
            }
            let mut known = HashMap::new();
            known.insert((0usize, 1usize), ab.clone());
            known.insert((1, 2), bc.clone());
            known.insert((0, 2), ac.clone());
            let sum = ab.d + bc.d;
            let row = evaluate(5, "g", &[0, 1, 2], sum, &ac, &known, None);
            let u = row.cap.unwrap();
            let v = ac.d as i64 - sum as i64;
            prop_assert!(v <= u as i64, "v {v} above cap {u}");
            // Lemma 2: with no filter, U is the A to C differences at sites B lacks
            // plus the A to C differences B holds and both links drop; U >= mask term.
            let b_ids: std::collections::HashSet<u64> = b.sites().iter().map(|s| s.id).collect();
            let mask_term = ac.ids.as_ref().unwrap().iter().filter(|i| !b_ids.contains(i)).count() as u64;
            prop_assert!(mask_term <= u);
            prop_assert!(u <= ac.d);
        }

        /// The cap of a chain does not depend on which end is named first.
        #[test]
        fn the_cap_is_the_same_from_either_end(
            ca in cells(), cb in cells(), cc in cells(),
            pa in perm(), pb in perm(), pc in perm(),
        ) {
            let params = FilterParams::new(4, 0.3).unwrap();
            let (a, b, c) = (profile(&ca, &pa), profile(&cb, &pb), profile(&cc, &pc));
            let (_, ab, _) = pair(&a, &b, &params);
            let (_, bc, _) = pair(&b, &c, &params);
            let (_, ac, _) = pair(&a, &c, &params);
            let mut known = HashMap::new();
            known.insert((0usize, 1usize), ab.clone());
            known.insert((1, 2), bc.clone());
            known.insert((0, 2), ac.clone());
            let sum = ab.d + bc.d;
            let fwd = evaluate(5, "g", &[0, 1, 2], sum, &ac, &known, None).cap;
            let back = evaluate(5, "g", &[2, 1, 0], sum, &ac, &known, None).cap;
            prop_assert_eq!(fwd, back);
        }
    }
}
