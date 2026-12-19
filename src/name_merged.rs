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
//!
//! A genome flagged `mixed` (record 0017, issue 85) never bridges: a link with
//! a flagged genome at either end joins nothing. A join between two clusters
//! that only such links hold is not made; the joins report lists it with
//! `bridge` = `mixed-not-joined`. A listed genome is flagged when its entry
//! says `"mixed":true` or its own record has the flag, so a flagged genome
//! never bridges even when its own record is not given.

use crate::name::{
    check_spec, check_table, read_founder_table, write_atomic, FounderTable, NameError, State,
    LADDER,
};
use crate::name_records::{
    check_level_ts, json_list, json_string, read_json_lines, record_held, Json,
};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const MERGED_MAGIC: &str = "#cast_merged_view\t2";
const MERGED_HEADER: &str = "t\tfounder\tnumber\tgroup\tgroup_number\tbridge_joins";
/// One line under the header of the merged view (issue 101, SPEC 7.9).
pub(crate) const BRIDGE_NOTE: &str =
    "#note\ta bridge hangs on one genome; a close mixed culture can make \
                           one; confirm by a direct comparison of reads before an outbreak call \
                           (SPEC 7.9, 7.7)";
const GROUPS_MAGIC: &str = "#cast_merged_groups\t1";
const GROUPS_HEADER: &str = "t\tgroup\tgroup_number\tclusters\tgenomes\tlongest_chain";
const JOINS_MAGIC: &str = "#cast_merged_joins\t2";
const JOINS_HEADER: &str = "t\tcluster_a\tnumber_a\tcluster_b\tnumber_b\tlinks\tgenomes_a\t\
                            genomes_b\tbridge\tgroup\tgroup_number\tbridge_genomes";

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
    /// Empty where the record says `null`: a genome flagged `mixed` that has
    /// no cluster at this level (issue 85). Such an entry joins nothing.
    pub founder: String,
    /// The entry says `"mixed":true`: the listed genome is flagged (issue 85).
    pub mixed: bool,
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
    /// The record has the flag `mixed` (record 0017, issue 85).
    pub mixed: bool,
    /// `levels[i]` is the level `LADDER[i]`: 8 levels for a public record,
    /// the levels joined for a private one.
    pub levels: Vec<LevelLinks>,
}

/// One level of a record, as the merged view reads it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LevelLinks {
    pub t: u64,
    /// The founder (cluster) of the genome at this level. Empty accession
    /// and hash where the record says null: a genome flagged `mixed` below
    /// the last level it joined (issue 85); it then has no cluster here.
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
    /// Joins made, at this level, that make a bridge and that this cluster
    /// is one side of (issue 101).
    pub bridge_joins: usize,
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
    /// The join is made. `false`: every link between the two clusters has a
    /// genome flagged `mixed` at one end (issue 85), so the join is not made;
    /// `links` and the genomes then count those links.
    pub joined: bool,
    /// The links that hold the join (or, for a join not made, the links with
    /// a flagged genome), each as (genome of cluster a, genome of cluster b),
    /// sorted. Used by the outbreak query for its paths (issue 86).
    pub pairs: Vec<(String, String)>,
    /// The group of the join; for a join not made, the group of cluster a
    /// (the text writes `NA`).
    pub group: String,
    pub group_number: usize,
    /// The genome that holds the bridge: the one genome on the side that has
    /// one; both, sorted, if both sides have one. Empty for a join that is no
    /// bridge, and for a join not made (issue 101).
    pub bridge_genomes: Vec<String>,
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
    /// The same links, each as (genome of cluster a, genome of cluster b).
    sided: BTreeSet<(&'a str, &'a str)>,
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
/// A link with a genome flagged `mixed` at either end (issue 85) joins
/// nothing; a pair of clusters that only such links connect is reported as
/// not joined ([`JoinRow::joined`]).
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
            if !l.founder.accession.is_empty() {
                genomes.push((&l.founder.accession, &l.founder.profile_hash));
            }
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
    // Genomes flagged `mixed` in their own record (issue 85).
    let flagged: HashSet<&str> = records
        .iter()
        .filter(|r| r.mixed)
        .map(|r| r.accession.as_str())
        .collect();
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
        // Links with a flagged genome at one end: they join nothing.
        let mut mixed_joins: BTreeMap<(usize, usize), JoinLinks> = BTreeMap::new();
        for rec in records {
            let Some(l) = rec.levels.get(level) else {
                continue;
            };
            // A flagged genome below its cut has no cluster: its listed
            // genomes are placed, but it links nothing (issue 85).
            let own = if l.founder.accession.is_empty() {
                None
            } else {
                let own = cluster(rec, &l.founder.accession)?;
                put(&mut cluster_of, &rec.accession, own, rec, &state, t)?;
                Some(own)
            };
            for w in &l.within_t {
                // A flagged genome with no cluster at this level: no link.
                if w.founder.is_empty() {
                    continue;
                }
                let c = cluster(rec, &w.founder)?;
                put(&mut cluster_of, &w.accession, c, rec, &state, t)?;
                let Some(own) = own else {
                    continue;
                };
                if c == own {
                    continue;
                }
                let (x, y) = (rec.accession.as_str(), w.accession.as_str());
                let held = if rec.mixed || w.mixed || flagged.contains(y) {
                    &mut mixed_joins
                } else {
                    &mut joins
                };
                let j = held.entry((own.min(c), own.max(c))).or_default();
                j.pairs.insert((x.min(y), x.max(y)));
                j.sided.insert(if own < c { (x, y) } else { (y, x) });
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
        // Bridge joins per cluster: joins made with one genome on a side.
        let mut bridge_joins = vec![0usize; n];
        for (&(a, b), j) in &joins {
            if j.a.len() == 1 || j.b.len() == 1 {
                bridge_joins[a] += 1;
                bridge_joins[b] += 1;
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
                bridge_joins: bridge_joins[r],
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
        // Joins made, and pairs that only flagged links hold, by the two rows.
        // A pair with both kinds of link is a made join: `joins` comes last in
        // the chain, so its entry replaces the `mixed-not-joined` one.
        let rows: BTreeMap<(usize, usize), (&JoinLinks, bool)> = mixed_joins
            .iter()
            .map(|(k, j)| (*k, (j, false)))
            .chain(joins.iter().map(|(k, j)| (*k, (j, true))))
            .collect();
        for (&(a, b), &(j, joined)) in &rows {
            let g = find(&mut parent, a);
            // The genome on a side that has exactly one; both if both do.
            let mut bridge_genomes: Vec<String> = Vec::new();
            if joined {
                if j.a.len() == 1 {
                    bridge_genomes.extend(j.a.iter().map(|x| x.to_string()));
                }
                if j.b.len() == 1 {
                    bridge_genomes.extend(j.b.iter().map(|x| x.to_string()));
                }
                bridge_genomes.sort();
            }
            out.joins.push(JoinRow {
                t,
                cluster_a: state.rows[a].accession.clone(),
                number_a: number[a],
                cluster_b: state.rows[b].accession.clone(),
                number_b: number[b],
                links: j.pairs.len(),
                genomes_a: j.a.len(),
                genomes_b: j.b.len(),
                joined,
                pairs: j
                    .sided
                    .iter()
                    .map(|&(x, y)| (x.to_string(), y.to_string()))
                    .collect(),
                group: state.rows[g].accession.clone(),
                group_number: number[g],
                bridge_genomes,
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
    writeln!(s, "{BRIDGE_NOTE}").unwrap();
    writeln!(s, "{MERGED_HEADER}").unwrap();
    for r in rows {
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}",
            r.t, r.founder, r.number, r.group, r.group_number, r.bridge_joins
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
        let (bridge, group, number) = match (r.joined, r.bridge()) {
            (false, _) => ("mixed-not-joined", "NA".to_string(), "NA".to_string()),
            (true, b) => (
                if b { "bridge" } else { "-" },
                r.group.clone(),
                r.group_number.to_string(),
            ),
        };
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{bridge}\t{group}\t{number}\t{genomes}",
            r.t,
            r.cluster_a,
            r.number_a,
            r.cluster_b,
            r.number_b,
            r.links,
            r.genomes_a,
            r.genomes_b,
            genomes = if r.bridge_genomes.is_empty() {
                "-".to_string()
            } else {
                r.bridge_genomes.join(",")
            },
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
    levels_expected_private(v)
}

fn levels_expected_private(v: &Json) -> Result<usize, String> {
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

pub(crate) fn links_of(v: &Json, source: Source) -> Result<RecordLinks, String> {
    let raw = json_list(v, "levels")?;
    let want = levels_expected(v)?;
    // Held: flagged `mixed` or `low-n`; the join is not made through it.
    let mixed = record_held(v)?;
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
            // null: a flagged genome with no cluster at this level (issue 85).
            let founder = match w.get("founder") {
                Some(Json::Null) => String::new(),
                _ => json_string(w, "founder")?,
            };
            let entry_mixed = match w.get("mixed") {
                None => false,
                Some(Json::Bool(true)) => true,
                _ => {
                    return Err(format!(
                        "level t{t}: mixed in within_t must be true or absent"
                    ))
                }
            };
            within_t.push(Link {
                accession: json_string(w, "accession")?,
                profile_hash: json_string(w, "profile_hash")?,
                founder,
                mixed: entry_mixed,
            });
        }
        // null founder: only in a record flagged mixed, below its cut (issue 85).
        let founder = match l.get("founder") {
            Some(Json::Null) if mixed && v.get("private").is_none() => GenomeRef {
                accession: String::new(),
                profile_hash: String::new(),
            },
            _ => GenomeRef {
                accession: json_string(l, "founder")?,
                profile_hash: json_string(l, "founder_profile_hash")?,
            },
        };
        if let (Some(prev), false) = (levels.last(), founder.accession.is_empty()) {
            let prev: &LevelLinks = prev;
            if prev.founder.accession.is_empty() {
                return Err(format!("level t{t}: a founder after a level with none"));
            }
        }
        levels.push(LevelLinks {
            t,
            founder,
            within_t,
        });
    }
    Ok(RecordLinks {
        source,
        accession: json_string(v, "accession")?,
        profile_hash: json_string(v, "profile_hash")?,
        spec_version: json_string(v, "spec_version")?,
        species: json_string(v, "species")?,
        mixed,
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
            mixed: false,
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
                                mixed: false,
                            })
                            .collect()
                    } else {
                        Vec::new()
                    },
                })
                .collect(),
        }
    }

    /// Issue 85, worked out by hand: at t50, X1 (cluster A, not flagged)
    /// lists F and M1 (cluster A, flagged `mixed`) lists Y1 (cluster F). The
    /// pair A-F has both kinds of link: the join is made, and only X1's link
    /// counts. With M1 alone, the join is not made and the text says
    /// `mixed-not-joined`, with no group.
    #[test]
    fn made_join_wins_over_mixed_links() {
        let t = m4_table();
        let f_hash = hash_of(&t, "TEST_F.1");
        let f = ("TEST_F.1", f_hash.as_str(), "TEST_F.1");
        let y1 = ("Y1", "hash-Y1", "TEST_F.1");
        let mut m1 = record(&t, "M1", 2, &[y1]);
        m1.mixed = true;
        let both = merge(t.clone(), &[record(&t, "X1", 1, &[f]), m1.clone()]).unwrap();
        let j: Vec<_> = both
            .joins
            .iter()
            .map(|j| (j.t, j.links, j.genomes_a, j.genomes_b, j.joined))
            .collect();
        assert_eq!(j, [(50, 1, 1, 1, true)]);
        // Issue 102: X1 (side A) and F (side F) each hold the one link.
        assert_eq!(both.joins[0].bridge_genomes, ["TEST_F.1", "X1"]);
        let g: Vec<_> = both
            .view
            .iter()
            .filter(|r| r.t == 50 && r.founder == "TEST_F.1")
            .map(|r| r.group.as_str())
            .collect();
        assert_eq!(g, ["TEST_A.1"], "A and F are one group");
        let alone = merge(t.clone(), &[m1]).unwrap();
        let j: Vec<_> = alone
            .joins
            .iter()
            .map(|j| (j.t, j.links, j.genomes_a, j.genomes_b, j.joined))
            .collect();
        assert_eq!(j, [(50, 1, 1, 1, false)]);
        assert!(
            alone.joins[0].bridge_genomes.is_empty(),
            "not made: no mark"
        );
        assert!(alone.view.iter().all(|r| r.bridge_joins == 0));
        let text = joins_text("v", "TST", &[], &alone.joins);
        assert!(
            text.ends_with(
                "\n50\tTEST_A.1\t1\tTEST_F.1\t4\t1\t1\t1\tmixed-not-joined\tNA\tNA\t-\n"
            ),
            "{text}"
        );
        assert!(alone
            .view
            .iter()
            .filter(|r| r.t == 50 && r.founder == "TEST_F.1")
            .all(|r| r.group == "TEST_F.1"));
        // The flag in the list entry alone (no record of the flagged genome
        // given): X2 lists Y1 with "mixed":true. Not joined.
        let mut x2 = record(&t, "X2", 3, &[y1]);
        x2.levels[2].within_t[0].mixed = true;
        let entry = merge(t.clone(), &[x2]).unwrap();
        let j: Vec<_> = entry.joins.iter().map(|j| (j.t, j.joined)).collect();
        assert_eq!(j, [(50, false)]);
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
        // Issue 102: X1 holds both links alone; F and Y1 are two on a side.
        assert_eq!(one.joins[0].bridge_genomes, ["X1"]);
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
        assert!(two.joins[0].bridge_genomes.is_empty());
        let text = joins_text("v", "TST", &[], &two.joins);
        assert!(
            text.ends_with("\n50\tTEST_A.1\t1\tTEST_F.1\t4\t2\t2\t2\t-\tTEST_A.1\t1\t-\n"),
            "{text}"
        );
    }
}
