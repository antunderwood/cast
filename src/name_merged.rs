//! The merged view through bridging genomes (`cast name merged`; issue 64,
//! docs/SPEC.md 7.4 and 7.9, decision record 0013).
//!
//! At each level, the record of a genome lists every earlier genome (founder
//! or not) within `t` of it, with the cluster of that genome. The merged view
//! joins the cluster of each genome with the cluster of every genome in that
//! list, by union-find. A cluster is named by its founder. A group is named by
//! its earliest founder in the order key, which is the founder with the
//! smallest number at that level. The view only merges: it never renames a
//! cluster and never changes a label. It is a derived set of label names, and
//! it grows as records are added.
//!
//! Every pair within `t` is listed by the later genome of the pair, so with
//! all records given, no pair within `t` is in two groups. This is single
//! linkage over the label clusters, so it can chain. The chaining report gives,
//! per group, the number of clusters and genomes and the longest chain, and per
//! join between two clusters, the number of links that hold it.
//!
//! The founder table gives the numbers at every level (the label has none for
//! t250 and t100) and the order of the founders, so it is an input.

use crate::name::{
    check_spec, check_table, read_founder_table, write_atomic, FounderTable, NameError, State,
    LADDER,
};
use crate::name_records::{check_level_ts, json_list, json_string, read_json_lines, Json};
use std::collections::{BTreeMap, BTreeSet, HashMap, VecDeque};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const MERGED_MAGIC: &str = "#cast_merged_view\t1";
const MERGED_HEADER: &str = "t\tfounder\tnumber\tgroup\tgroup_number";
const GROUPS_MAGIC: &str = "#cast_merged_groups\t1";
const GROUPS_HEADER: &str = "t\tgroup\tgroup_number\tclusters\tgenomes\tlongest_chain";
const JOINS_MAGIC: &str = "#cast_merged_joins\t1";
const JOINS_HEADER: &str = "t\tcluster_a\tnumber_a\tcluster_b\tnumber_b\tlinks\tgenomes_a\t\
                            genomes_b\tbridge\tgroup\tgroup_number";

/// A genome named in a record: accession and profile hash.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenomeRef {
    pub accession: String,
    pub profile_hash: String,
}

/// One entry of a `within_t` list: a genome and its founder (its cluster) at
/// that level.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Link {
    pub accession: String,
    pub profile_hash: String,
    pub founder: String,
}

/// What the merged view reads from one record.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RecordLinks {
    /// The records file and the line of the record (from 1), for errors.
    pub source: Source,
    pub accession: String,
    pub profile_hash: String,
    pub spec_version: String,
    pub species: String,
    /// `levels[i]` is the level `LADDER[i]`: 8 levels for a public record,
    /// the levels joined for a private one.
    pub levels: Vec<LevelLinks>,
}

/// One level of a record, as the merged view reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LevelLinks {
    pub t: u64,
    /// The founder (cluster) of the genome at this level.
    pub founder: GenomeRef,
    /// The earlier genomes within `t`.
    pub within_t: Vec<Link>,
}

/// One row of the merged view.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MergedRow {
    pub t: u64,
    pub founder: String,
    /// Number of the founder at this level (SPEC 7.5).
    pub number: usize,
    /// The earliest founder of the group, and its number.
    pub group: String,
    pub group_number: usize,
}

/// One group of the chaining report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GroupRow {
    pub t: u64,
    pub group: String,
    pub group_number: usize,
    /// Label clusters in the group.
    pub clusters: usize,
    /// Genomes named by the records (as a record or in a list) in the group.
    pub genomes: usize,
    /// The largest number of joins on a shortest path between two clusters of
    /// the group, in the graph of clusters and joins. 0 for one cluster. It
    /// counts joins, not SNPs.
    pub longest_chain: usize,
}

/// One join between two clusters of the chaining report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JoinRow {
    pub t: u64,
    /// The cluster with the smaller number first.
    pub cluster_a: String,
    pub number_a: usize,
    pub cluster_b: String,
    pub number_b: usize,
    /// Distinct pairs of genomes, one in each cluster, that a record lists.
    pub links: usize,
    /// Distinct genomes of cluster a, and of cluster b, in those links.
    pub genomes_a: usize,
    pub genomes_b: usize,
    pub group: String,
    pub group_number: usize,
}

impl JoinRow {
    /// A join that one genome holds: one side of the links has exactly one
    /// genome. One genome can hold two or more links, so `links` alone does
    /// not tell this.
    pub fn bridge(&self) -> bool {
        self.genomes_a == 1 || self.genomes_b == 1
    }
}

/// The merged view and its chaining report.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Merged {
    pub view: Vec<MergedRow>,
    pub groups: Vec<GroupRow>,
    pub joins: Vec<JoinRow>,
    /// Genomes listed in a `within_t` list that have no record of their own
    /// in the records given.
    pub unrecorded: usize,
}

fn find(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

/// A records file and the line of one record in it (from 1).
pub type Source = (PathBuf, usize);

/// `e` as an error of the record at `src`.
fn at(src: &Source, e: NameError) -> NameError {
    NameError::InRecord {
        path: src.0.clone(),
        line: src.1,
        source: Box::new(e),
    }
}

fn place(src: &Source) -> String {
    format!("{}, line {}", src.0.display(), src.1)
}

/// The links between two clusters at one level.
#[derive(Default)]
struct JoinLinks<'a> {
    pairs: BTreeSet<(&'a str, &'a str)>,
    /// Genomes of the cluster with the smaller row, and of the other one.
    a: BTreeSet<&'a str>,
    b: BTreeSet<&'a str>,
}

/// Join the clusters linked by the records (union-find per level). The rows
/// of the view are one per founder per level, coarse to fine, then by number;
/// the groups and joins are sorted the same way. The result does not depend
/// on the order of the records.
///
/// Refused, with the file and line of the record: a record of another spec
/// version or species; an accession with two records; a genome named with two
/// profile hashes (in two records, or against the table); a cluster that is
/// not a founder of that level in the table; a genome put in two clusters at
/// one level.
///
/// Memory: one entry per genome named, and per level the cluster of each
/// genome and the links between two different clusters only.
pub fn merge(table: FounderTable, records: &[RecordLinks]) -> Result<Merged, NameError> {
    let spec_version = crate::SPEC_VERSION;
    check_table(&table, None)?;
    let species = table.species.clone();
    let (state, _) = State::from_table(table, &species, spec_version)?;
    let row_of: HashMap<&str, usize> = state
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();
    // Checks over all records: version, species, one record per accession, one
    // profile hash per genome.
    let mut record_at: HashMap<&str, &Source> = HashMap::new();
    let mut hash_of: HashMap<&str, (&str, Option<&Source>)> = state
        .rows
        .iter()
        .map(|r| (r.accession.as_str(), (r.profile_hash.as_str(), None)))
        .collect();
    let mut listed: BTreeSet<&str> = BTreeSet::new();
    for rec in records {
        let src = &rec.source;
        let what = format!("record of {}", rec.accession);
        check_spec(what.clone(), &rec.spec_version).map_err(|e| at(src, e))?;
        if rec.species != species {
            return Err(at(
                src,
                NameError::SpeciesMismatch {
                    what,
                    found: rec.species.clone(),
                    expected: species.clone(),
                },
            ));
        }
        if let Some(first) = record_at.insert(&rec.accession, src) {
            return Err(at(
                src,
                NameError::Merged(format!(
                    "{} has a record here and in {}",
                    rec.accession,
                    place(first)
                )),
            ));
        }
        let mut genomes = vec![(rec.accession.as_str(), rec.profile_hash.as_str())];
        for l in &rec.levels {
            genomes.push((&l.founder.accession, &l.founder.profile_hash));
            for w in &l.within_t {
                genomes.push((&w.accession, &w.profile_hash));
                listed.insert(&w.accession);
            }
        }
        for (acc, hash) in genomes {
            match hash_of.get(acc) {
                Some(&(h, _)) if h == hash => {}
                Some(&(h, first)) => {
                    let e = match first {
                        None => NameError::HashMismatch {
                            accession: acc.to_string(),
                            found: hash.to_string(),
                            expected: format!("{h} (the founder table)"),
                        },
                        Some(f) => NameError::HashMismatch {
                            accession: acc.to_string(),
                            found: hash.to_string(),
                            expected: format!("{h} ({})", place(f)),
                        },
                    };
                    return Err(at(src, e));
                }
                None => {
                    hash_of.insert(acc, (hash, Some(src)));
                }
            }
        }
    }
    let unrecorded = listed
        .iter()
        .filter(|a| !record_at.contains_key(*a))
        .count();
    let mut out = Merged {
        view: Vec::new(),
        groups: Vec::new(),
        joins: Vec::new(),
        unrecorded,
    };
    let n = state.rows.len();
    for (level, &t) in LADDER.iter().enumerate() {
        // The founders of this level, and the number of each (SPEC 7.5).
        let members: Vec<usize> = (0..n)
            .filter(|&r| state.rows[r].founds_at <= level)
            .collect();
        let mut number = vec![0; n];
        for &r in &members {
            number[r] = state.number[&(level, state.rows[r].accession.clone())];
        }
        // A founder of this level in the table, by accession.
        let cluster = |rec: &RecordLinks, acc: &str| -> Result<usize, NameError> {
            let r = *row_of.get(acc).ok_or_else(|| {
                at(
                    &rec.source,
                    NameError::Merged(format!(
                        "record of {}: founder {acc} is not in the founder table; give the \
                         table of the run that made the record, or a later one",
                        rec.accession
                    )),
                )
            })?;
            if state.rows[r].founds_at > level {
                return Err(at(
                    &rec.source,
                    NameError::Merged(format!(
                        "record of {}: {acc} is not a founder at t{t} in the founder table",
                        rec.accession
                    )),
                ));
            }
            Ok(r)
        };
        // Genome -> cluster (row), and the links between two different
        // clusters (smaller row first).
        let mut cluster_of: HashMap<&str, (usize, &Source)> = HashMap::new();
        let mut joins: BTreeMap<(usize, usize), JoinLinks> = BTreeMap::new();
        for rec in records {
            let Some(l) = rec.levels.get(level) else {
                continue;
            };
            let own = cluster(rec, &l.founder.accession)?;
            put(&mut cluster_of, &rec.accession, own, rec, &state, t)?;
            for w in &l.within_t {
                let c = cluster(rec, &w.founder)?;
                put(&mut cluster_of, &w.accession, c, rec, &state, t)?;
                if c == own {
                    continue;
                }
                let (x, y) = (rec.accession.as_str(), w.accession.as_str());
                let j = joins.entry((own.min(c), own.max(c))).or_default();
                j.pairs.insert((x.min(y), x.max(y)));
                let (side_own, side_c) = if own < c {
                    (&mut j.a, &mut j.b)
                } else {
                    (&mut j.b, &mut j.a)
                };
                side_own.insert(x);
                side_c.insert(y);
            }
        }
        let mut parent: Vec<usize> = (0..n).collect();
        for &(a, b) in joins.keys() {
            let (ra, rb) = (find(&mut parent, a), find(&mut parent, b));
            if ra != rb {
                parent[ra.max(rb)] = ra.min(rb);
            }
        }
        for &r in &members {
            let g = find(&mut parent, r);
            out.view.push(MergedRow {
                t,
                founder: state.rows[r].accession.clone(),
                number: number[r],
                group: state.rows[g].accession.clone(),
                group_number: number[g],
            });
        }
        // Chaining report.
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for &(a, b) in joins.keys() {
            adj[a].push(b);
            adj[b].push(a);
        }
        let mut genomes = vec![0usize; n];
        for &(c, _) in cluster_of.values() {
            genomes[find(&mut parent, c)] += 1;
        }
        let mut in_group: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &r in &members {
            in_group.entry(find(&mut parent, r)).or_default().push(r);
        }
        let mut dist = vec![usize::MAX; n];
        for (&g, clusters) in &in_group {
            out.groups.push(GroupRow {
                t,
                group: state.rows[g].accession.clone(),
                group_number: number[g],
                clusters: clusters.len(),
                genomes: genomes[g],
                longest_chain: diameter(clusters, &adj, &mut dist),
            });
        }
        for (&(a, b), j) in &joins {
            let g = find(&mut parent, a);
            out.joins.push(JoinRow {
                t,
                cluster_a: state.rows[a].accession.clone(),
                number_a: number[a],
                cluster_b: state.rows[b].accession.clone(),
                number_b: number[b],
                links: j.pairs.len(),
                genomes_a: j.a.len(),
                genomes_b: j.b.len(),
                group: state.rows[g].accession.clone(),
                group_number: number[g],
            });
        }
    }
    Ok(out)
}

/// Note the cluster of a genome; refuse a genome named in two clusters.
fn put<'a>(
    map: &mut HashMap<&'a str, (usize, &'a Source)>,
    acc: &'a str,
    c: usize,
    rec: &'a RecordLinks,
    state: &State,
    t: u64,
) -> Result<(), NameError> {
    match map.get(acc) {
        Some(&(x, first)) if x != c => Err(at(
            &rec.source,
            NameError::Merged(format!(
                "{acc} is in two clusters at t{t}: {} here and {} in {}",
                state.rows[c].accession,
                state.rows[x].accession,
                place(first)
            )),
        )),
        Some(_) => Ok(()),
        None => {
            map.insert(acc, (c, &rec.source));
            Ok(())
        }
    }
}

/// The largest number of edges on a shortest path between two of `nodes`
/// (one connected group), by a breadth-first search from each node. `dist`
/// holds `usize::MAX` for every node on entry and on return.
fn diameter(nodes: &[usize], adj: &[Vec<usize>], dist: &mut [usize]) -> usize {
    let mut best = 0;
    let mut seen: Vec<usize> = Vec::new();
    for &start in nodes {
        dist[start] = 0;
        seen.push(start);
        let mut queue = VecDeque::from([start]);
        while let Some(x) = queue.pop_front() {
            let dx = dist[x];
            best = best.max(dx);
            for &y in &adj[x] {
                if dist[y] == usize::MAX {
                    dist[y] = dx + 1;
                    seen.push(y);
                    queue.push_back(y);
                }
            }
        }
        for x in seen.drain(..) {
            dist[x] = usize::MAX;
        }
    }
    best
}

fn header(magic: &str, spec_version: &str, species: &str, snapshots: &[String]) -> String {
    format!(
        "{magic}\n#spec_version\t{spec_version}\n#species\t{species}\n#snapshots\t{}\n",
        snapshots.join(",")
    )
}

/// The merged view as text (TSV with header lines).
pub fn merged_text(
    spec_version: &str,
    species: &str,
    snapshots: &[String],
    rows: &[MergedRow],
) -> String {
    let mut s = header(MERGED_MAGIC, spec_version, species, snapshots);
    writeln!(s, "{MERGED_HEADER}").unwrap();
    for r in rows {
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}",
            r.t, r.founder, r.number, r.group, r.group_number
        )
        .unwrap();
    }
    s
}

/// The groups of the chaining report as text.
pub fn groups_text(
    spec_version: &str,
    species: &str,
    snapshots: &[String],
    rows: &[GroupRow],
) -> String {
    let mut s = header(GROUPS_MAGIC, spec_version, species, snapshots);
    writeln!(s, "{GROUPS_HEADER}").unwrap();
    for r in rows {
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}",
            r.t, r.group, r.group_number, r.clusters, r.genomes, r.longest_chain
        )
        .unwrap();
    }
    s
}

/// The joins of the chaining report as text.
pub fn joins_text(
    spec_version: &str,
    species: &str,
    snapshots: &[String],
    rows: &[JoinRow],
) -> String {
    let mut s = header(JOINS_MAGIC, spec_version, species, snapshots);
    writeln!(s, "{JOINS_HEADER}").unwrap();
    for r in rows {
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.t,
            r.cluster_a,
            r.number_a,
            r.cluster_b,
            r.number_b,
            r.links,
            r.genomes_a,
            r.genomes_b,
            if r.bridge() { "bridge" } else { "-" },
            r.group,
            r.group_number
        )
        .unwrap();
    }
    s
}

/// Read the links of every record in a records file (JSON lines, record
/// 0013). Blank lines are skipped.
pub fn read_record_links(path: &Path) -> Result<Vec<RecordLinks>, NameError> {
    let mut out = Vec::new();
    read_json_lines(path, |line, v| {
        let source = (path.to_path_buf(), line);
        let r = links_of(&v, source).map_err(|reason| NameError::Format {
            path: path.to_path_buf(),
            line,
            reason,
        })?;
        out.push(r);
        Ok(())
    })?;
    Ok(out)
}

/// The number of levels a record must have: 8 for a public record; for a
/// private record, the levels before `provisional_at` (8 if it is null).
fn levels_expected(v: &Json) -> Result<usize, String> {
    if v.get("private").is_none() {
        return Ok(LADDER.len());
    }
    match v.get("provisional_at") {
        Some(Json::Null) => Ok(LADDER.len()),
        Some(Json::Num(_)) => {
            let t = crate::name_records::json_u64(v, "provisional_at")?;
            LADDER
                .iter()
                .position(|&x| x == t)
                .ok_or_else(|| format!("provisional_at {t} is not a level of the ladder"))
        }
        _ => Err("a private record needs provisional_at".into()),
    }
}

fn links_of(v: &Json, source: Source) -> Result<RecordLinks, String> {
    let raw = json_list(v, "levels")?;
    let want = levels_expected(v)?;
    if raw.len() != want {
        return Err(format!(
            "{} levels, expected {want} (t {} first): the record is cut short",
            raw.len(),
            LADDER[0]
        ));
    }
    check_level_ts(raw)?;
    let mut levels = Vec::with_capacity(raw.len());
    for (l, &t) in raw.iter().zip(&LADDER) {
        if l.get("within_t").is_none() {
            return Err(format!(
                "level t{t} has no within_t: the record was made before issue 64; make it again"
            ));
        }
        let mut within_t = Vec::new();
        for w in json_list(l, "within_t")? {
            if w.get("founder").is_none() {
                return Err(format!(
                    "level t{t}: an entry of within_t has no founder: the record was made \
                     before issue 64 was changed to list every genome; make it again"
                ));
            }
            within_t.push(Link {
                accession: json_string(w, "accession")?,
                profile_hash: json_string(w, "profile_hash")?,
                founder: json_string(w, "founder")?,
            });
        }
        levels.push(LevelLinks {
            t,
            founder: GenomeRef {
                accession: json_string(l, "founder")?,
                profile_hash: json_string(l, "founder_profile_hash")?,
            },
            within_t,
        });
    }
    Ok(RecordLinks {
        source,
        accession: json_string(v, "accession")?,
        profile_hash: json_string(v, "profile_hash")?,
        spec_version: json_string(v, "spec_version")?,
        species: json_string(v, "species")?,
        levels,
    })
}

/// Options of `cast name merged`.
pub struct Options<'a> {
    pub table: &'a Path,
    pub records: &'a [PathBuf],
    pub output: &'a Path,
    /// Chaining report, per group (optional).
    pub groups: Option<&'a Path>,
    /// Chaining report, per join (optional).
    pub joins: Option<&'a Path>,
}

/// What a run of `cast name merged` reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Summary {
    /// Rows of the view: founders summed over the levels.
    pub clusters: usize,
    /// Groups summed over the levels.
    pub groups: usize,
    /// Genomes listed in a `within_t` list without a record of their own in
    /// the records given. Above 0, the records are not complete, and a pair
    /// within `t` can be split.
    pub unrecorded: usize,
}

/// Run `cast name merged`: read the table and the records, write the view
/// and the reports asked for.
pub fn run(o: &Options) -> Result<Summary, NameError> {
    let table = read_founder_table(o.table)?;
    for p in [Some(o.output), o.groups, o.joins].into_iter().flatten() {
        let dir = p.parent().filter(|d| !d.as_os_str().is_empty());
        if dir.is_some_and(|d| !d.is_dir()) {
            return Err(NameError::OutputFolder {
                path: p.to_path_buf(),
            });
        }
    }
    let mut links = Vec::new();
    for p in o.records {
        links.extend(read_record_links(p)?);
    }
    let (spec, species, snapshots) = (
        table.spec_version.clone(),
        table.species.clone(),
        table.snapshots.clone(),
    );
    let m = merge(table, &links)?;
    write_atomic(
        o.output,
        merged_text(&spec, &species, &snapshots, &m.view).as_bytes(),
    )?;
    if let Some(p) = o.groups {
        write_atomic(
            p,
            groups_text(&spec, &species, &snapshots, &m.groups).as_bytes(),
        )?;
    }
    if let Some(p) = o.joins {
        write_atomic(
            p,
            joins_text(&spec, &species, &snapshots, &m.joins).as_bytes(),
        )?;
    }
    Ok(Summary {
        clusters: m.view.len(),
        groups: m.groups.len(),
        unrecorded: m.unrecorded,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The founder table of tests/expected/m4 (hand-built set).
    fn m4_table() -> FounderTable {
        let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/expected/m4/founder_table.tsv");
        read_founder_table(&p).unwrap()
    }

    fn hash_of(t: &FounderTable, acc: &str) -> String {
        t.rows
            .iter()
            .find(|r| r.accession == acc)
            .unwrap()
            .profile_hash
            .clone()
    }

    /// A public record of a genome in G's clusters (A at t250 to t50, G
    /// below), listing `t50` at t50 as (accession, hash, founder).
    fn record(t: &FounderTable, acc: &str, line: usize, t50: &[(&str, &str, &str)]) -> RecordLinks {
        let founders = ["A", "A", "A", "G", "G", "G", "G", "G"].map(|f| format!("TEST_{f}.1"));
        RecordLinks {
            source: (PathBuf::from("hand.jsonl"), line),
            accession: acc.into(),
            profile_hash: format!("hash-{acc}"),
            spec_version: crate::SPEC_VERSION.into(),
            species: "TST".into(),
            levels: LADDER
                .iter()
                .zip(&founders)
                .enumerate()
                .map(|(i, (&lt, f))| LevelLinks {
                    t: lt,
                    founder: GenomeRef {
                        accession: f.clone(),
                        profile_hash: hash_of(t, f),
                    },
                    within_t: if i == 2 {
                        t50.iter()
                            .map(|&(a, h, f)| Link {
                                accession: a.into(),
                                profile_hash: h.into(),
                                founder: f.into(),
                            })
                            .collect()
                    } else {
                        Vec::new()
                    },
                })
                .collect(),
        }
    }

    /// Worked out by hand: at t50, cluster A (number 1) and cluster F
    /// (number 4). X1 is in A; F and Y1 are in F.
    #[test]
    fn bridge_counts_genomes_per_side() {
        let t = m4_table();
        let f_hash = hash_of(&t, "TEST_F.1");
        let f = ("TEST_F.1", f_hash.as_str(), "TEST_F.1");
        let y1 = ("Y1", "hash-Y1", "TEST_F.1");
        let x2_to_y1 = ("Y1", "hash-Y1", "TEST_F.1");
        // X1 alone lists F and Y1: 2 links, but one genome on the A side holds
        // both, so the join is a bridge.
        let one = merge(t.clone(), &[record(&t, "X1", 1, &[f, y1])]).unwrap();
        let j: Vec<_> = one
            .joins
            .iter()
            .map(|j| (j.t, j.links, j.genomes_a, j.genomes_b, j.bridge()))
            .collect();
        assert_eq!(j, [(50, 2, 1, 2, true)]);
        assert_eq!(one.unrecorded, 2, "F and Y1 have no record here");
        // X1 lists F and X2 lists Y1: 2 links, 2 genomes on each side: not a
        // bridge.
        let two = merge(
            t.clone(),
            &[record(&t, "X1", 1, &[f]), record(&t, "X2", 2, &[x2_to_y1])],
        )
        .unwrap();
        let j: Vec<_> = two
            .joins
            .iter()
            .map(|j| (j.t, j.links, j.genomes_a, j.genomes_b, j.bridge()))
            .collect();
        assert_eq!(j, [(50, 2, 2, 2, false)]);
        let text = joins_text("v", "TST", &[], &two.joins);
        assert!(
            text.ends_with("\n50\tTEST_A.1\t1\tTEST_F.1\t4\t2\t2\t2\t-\tTEST_A.1\t1\n"),
            "{text}"
        );
    }
}
