//! The outbreak query (`cast name query`; issue 86, spec issue 81 sections
//! 3.2 to 3.4).
//!
//! The question: "which genomes are candidates for the same outbreak as this
//! isolate at level t?". A genome B is a candidate for isolate A at level t
//! when any of these holds (spec issue 81, section 3.4):
//!
//! 1. A and B have the same founder at t (`same_cluster`);
//! 2. B is in the `within_t` list of A's record at t, or A is in B's
//!    (`listed_within_t`);
//! 3. B is in the same merged group as A at t (`merged_group`), with joins
//!    held only by genomes not flagged `mixed` (the merged view of
//!    [`crate::name_merged`], which this module runs).
//!
//! Each genome is given once per level, with the first relation in that
//! order that holds. Every result is a candidate only (SPEC 7.7): a genome
//! absent from the output carries no claim, and a candidate is confirmed only
//! by a direct `d` after a private exchange. The output never rules a genome
//! out.
//!
//! A query by label names one cluster at each level the label numbers, and
//! at each coarser level through the founder table (the cluster of the
//! label's finest founder there). It returns the members of that cluster
//! (`same_cluster`), every genome outside it that a list pairs with a member
//! (`listed_within_t`, with that member in `path`), and its merged group.
//!
//! A private isolate has no list at a level where it would found. Its finest
//! list holds every public genome that passes the n rule within a larger t,
//! so its candidates there are the genomes of that list with filtered
//! `d <= t` (`listed_within_t`).
//!
//! Not searched: pairs that fail the n rule (in no list), pairs of two
//! private isolates of different labs, genomes without records.
//!
//! The output depends only on the founder table, the records and the query,
//! not on the order of the records files or of the lines in them.

use crate::name::{
    read_founder_table, spec_major, write_atomic, FounderTable, NameError, LADDER, T50,
};
use crate::name_merged::{links_of, merge, Merged, RecordLinks, Source};
use crate::name_records::{json_list, json_string, json_u64, read_json_lines, record_flags, Json};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const QUERY_MAGIC: &str = "#cast_query\t2";
const QUERY_HEADER: &str = "t\taccession\tlabel\trelation\td_filtered\td_unfiltered\t\
                            n_before_filter\tn_after_filter\tpath\tflags\tconfirm";
/// The note in the header of every query output (spec issue 81, rule 2).
pub const QUERY_NOTE: &str = "candidates only; confirm by direct d (SPEC 7.7)";
/// What the query does not search, in the header of every output (review of
/// issue 86): a genome absent from the output carries no claim.
pub const QUERY_NOT_SEARCHED: &str = "absence is no claim. Not searched: pairs that share \
    under 90% of the smaller profile's sites (in no list, SPEC 7.3); pairs of two private \
    isolates of different labs (SPEC 7.9); levels not answered; genomes without records. A pair is \
    in the record of the later genome only (SPEC 7.4), so a lab that does not hold the record of \
    a later genome gets no sign of its pairs with the genomes it holds (SPEC 7.9, issue 100)";
/// What `d` means in the output.
pub const QUERY_D_NOTE: &str = "d and n are given only where a record lists the pair within t; \
    a same_cluster or merged_group row with d NA can be more than t apart (SPEC 7.9)";

/// What a query asks about.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Target {
    /// A genome with a record (public or private).
    Accession(String),
    /// A label, full or cut (SPEC 7.5), without a provisional part.
    Label(String),
}

/// Why a genome is a candidate, in the order of the output.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Relation {
    /// The genome asked about.
    Query,
    SameCluster,
    ListedWithinT,
    MergedGroup,
}

impl Relation {
    pub fn as_str(self) -> &'static str {
        match self {
            Relation::Query => "query",
            Relation::SameCluster => "same_cluster",
            Relation::ListedWithinT => "listed_within_t",
            Relation::MergedGroup => "merged_group",
        }
    }
}

/// `d` and `n` of a pair, from the record that lists the pair.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PairDistance {
    pub d_filtered: u64,
    pub d_unfiltered: u64,
    pub n_before_filter: u64,
    pub n_after_filter: u64,
}

/// One row of a query.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryRow {
    pub t: u64,
    pub accession: String,
    /// From the genome's record, else from the founder table; `None` for a
    /// genome only named in a list.
    pub label: Option<String>,
    pub relation: Relation,
    /// `None` where no record lists the pair (and for a query by label).
    pub distance: Option<PairDistance>,
    /// For `merged_group`: the genomes that hold the joins on a shortest
    /// path from the cluster asked about to the genome's cluster, two per
    /// join (the genome on the near side, then the one on the far side).
    pub path: Option<Vec<String>>,
    /// Flags of the genome (record 0013): from its record, and `mixed` where
    /// an entry of a list says so.
    pub flags: Vec<String>,
    /// The row needs a direct comparison of reads before an outbreak call
    /// (issue 103, spec issue 101 section 3.2 item 3): a bridge join is on
    /// its path, or the genome of the row or the genome asked about holds a
    /// bridge at this level.
    pub confirm: bool,
}

/// The answer to a query.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryResult {
    /// Rows, sorted by level coarse to fine, then relation, then the order key
    /// of SPEC 7.3 (snapshot, first-public date, accession; genomes without a
    /// snapshot of the table, such as private isolates, after the others by
    /// accession).
    pub rows: Vec<QueryRow>,
    /// Levels asked that the query cannot answer: finer than a cut label, or
    /// levels a private record does not have (where it would found).
    pub not_answered: Vec<u64>,
    /// Records read (public and private). The lab compares it with the number
    /// of records published: a pair is in the record of the later genome only
    /// (SPEC 7.4), so a missing record hides pairs and nothing else shows it
    /// (issue 100).
    pub records_read: usize,
    /// Genomes listed in a `within_t` list without a record of their own
    /// (above 0, the records are not complete).
    pub unrecorded: usize,
    /// Founders of the table without a record in the records given (above 0,
    /// the records of a whole run can be missing; genomes of that run that
    /// found nowhere then cannot be seen at all).
    pub founders_without_record: usize,
}

/// What the query reads from one record beyond what the merged view reads
/// ([`RecordLinks`]); `meta[i]` goes with `links[i]`.
#[derive(Debug, Clone)]
pub(crate) struct RecordMeta {
    pub label: String,
    pub snapshot_id: String,
    pub first_public_date: Option<String>,
    pub private: bool,
    pub flags: Vec<String>,
    /// Per level (as `links.levels`), `d` and `n` of each `within_t` entry.
    pub distances: Vec<Vec<PairDistance>>,
}

/// Read every record of a records file for a query, adding to `links` and
/// `meta` (one entry each per record).
pub(crate) fn read_query_records(
    path: &Path,
    links: &mut Vec<RecordLinks>,
    meta: &mut Vec<RecordMeta>,
) -> Result<(), NameError> {
    read_json_lines(path, |line, v| {
        let source: Source = (path.to_path_buf(), line);
        let (l, m) = query_record(&v, source).map_err(|reason| NameError::Format {
            path: path.to_path_buf(),
            line,
            reason,
        })?;
        links.push(l);
        meta.push(m);
        Ok(())
    })
}

fn query_record(v: &Json, source: Source) -> Result<(RecordLinks, RecordMeta), String> {
    let links = links_of(v, source)?;
    let mut distances = Vec::with_capacity(links.levels.len());
    for (l, t) in json_list(v, "levels")?.iter().zip(&LADDER) {
        let mut d = Vec::new();
        for w in json_list(l, "within_t")? {
            let num = |k: &str| json_u64(w, k).map_err(|e| format!("level t{t}, within_t: {e}"));
            d.push(PairDistance {
                d_filtered: num("d_filtered")?,
                d_unfiltered: num("d")?,
                n_before_filter: num("n")?,
                n_after_filter: num("n_filtered")?,
            });
        }
        distances.push(d);
    }
    let first_public_date = match v.get("first_public_date") {
        Some(Json::Str(x)) => Some(x.clone()),
        _ => None,
    };
    let meta = RecordMeta {
        label: json_string(v, "label")?,
        snapshot_id: json_string(v, "snapshot_id")?,
        first_public_date,
        private: v.get("private").is_some(),
        flags: record_flags(v)?,
        distances,
    };
    Ok((links, meta))
}

/// What the query knows of one genome.
#[derive(Default)]
struct Genome {
    label: Option<String>,
    /// (snapshot index, first-public date); `None`: no snapshot of the table
    /// (a private isolate, or a genome only named in a list).
    order: Option<(usize, String)>,
    flags: BTreeSet<String>,
    /// The founder (cluster) at each level, and where it was read; `None`
    /// where unknown or null.
    cluster: [Option<(String, String)>; 8],
}

fn qerr(msg: impl Into<String>) -> NameError {
    NameError::Query(msg.into())
}

/// Parse `--levels`: levels of the ladder, comma separated. Returns them
/// coarse to fine, each once.
pub fn parse_levels(text: &str) -> Result<Vec<u64>, NameError> {
    let mut want = BTreeSet::new();
    for part in text.split(',') {
        let t: u64 = part.trim().parse().map_err(|_| {
            qerr(format!(
                "--levels {text:?}: {part:?} is not a level of the ladder"
            ))
        })?;
        let i = LADDER.iter().position(|&x| x == t).ok_or_else(|| {
            qerr(format!(
                "--levels {text:?}: {t} is not a level of the ladder ({})",
                LADDER.map(|x| x.to_string()).join(",")
            ))
        })?;
        want.insert(i);
    }
    Ok(want.into_iter().map(|i| LADDER[i]).collect())
}

/// The founder at each label level that a label names, checked against the
/// table: `founders[p]` is the founder at level `T50 + p`.
fn label_founders(
    label: &str,
    table: &FounderTable,
    number_of: &NumberIndex,
) -> Result<Vec<usize>, NameError> {
    // A lab may add free text after the label, such as "(Enteritidis)";
    // matching never uses it (SPEC 7.5).
    let label = label.split(' ').next().unwrap_or(label);
    if let Some(i) = label.find(".P-").or_else(|| label.find("-P-")) {
        return Err(qerr(format!(
            "label {label:?} has a provisional part, which names no public cluster (SPEC \
             7.5): give the numbered part only, {:?}, or query the isolate by accession",
            &label[..i]
        )));
    }
    let (species, major) = label
        .find(|c: char| c.is_ascii_digit())
        .map(|i| label.split_at(i))
        .map(|(s, rest)| (s, rest.split('-').next().unwrap_or(rest)))
        .ok_or_else(|| qerr(format!("{label:?} is not a label")))?;
    if species != table.species {
        return Err(qerr(format!(
            "label {label:?} is of species {species}, the founder table of species {}",
            table.species
        )));
    }
    let want_major = spec_major(&table.spec_version);
    if major != want_major {
        return Err(qerr(format!(
            "label {label:?} has spec major version {major}, the founder table version \
             {want_major}; labels of different spec versions name different clusters"
        )));
    }
    // A bare species label (`TST1`): a genome that joined no level from t50.
    let forms = if label.contains('-') {
        crate::spoken::spoken_forms(label).map_err(|e| qerr(e.to_string()))?
    } else {
        Vec::new()
    };
    if forms.is_empty() {
        return Err(qerr(format!(
            "label {label:?} names no cluster: it numbers no level (a genome that joined no \
             level from t50 down)"
        )));
    }
    let mut out: Vec<usize> = Vec::new();
    for (p, f) in forms.iter().enumerate() {
        let level = T50 + p;
        let r = *number_of
            .get(&(level, f.number() as usize))
            .ok_or_else(|| {
                qerr(format!(
                    "label {label:?}: no founder has number {} at t{} in the founder table",
                    f.number(),
                    LADDER[level]
                ))
            })?;
        if let Some(&up) = out.last() {
            if table.rows[r].founders[level - 1] != table.rows[up].accession {
                return Err(qerr(format!(
                    "label {label:?}: t{} cluster {} ({}) is not inside t{} cluster {} ({})",
                    LADDER[level],
                    f.number(),
                    table.rows[r].accession,
                    LADDER[level - 1],
                    forms[p - 1].number(),
                    table.rows[up].accession
                )));
            }
        }
        out.push(r);
    }
    Ok(out)
}

/// (level, number) -> founder row.
type NumberIndex = HashMap<(usize, usize), usize>;

/// Answer a query from a founder table and records (spec issue 81, section
/// 3.4). `levels` must be levels of the ladder.
///
/// Refused: everything the merged view refuses ([`merge`]); a genome whose
/// cluster at a level differs between two sources (the founder table, its
/// record, an entry of a list); a public record whose label differs from the
/// table or whose snapshot is not in the table; a pair that two records list
/// with different `d` or `n`; an accession without a record; a label that
/// names no cluster of the table.
pub(crate) fn query(
    table: &FounderTable,
    links: &[RecordLinks],
    meta: &[RecordMeta],
    target: &Target,
    levels: &[u64],
) -> Result<QueryResult, NameError> {
    // Levels: on the ladder, each once, coarse to fine.
    let mut sorted = Vec::new();
    for (i, &t) in LADDER.iter().enumerate() {
        if levels.contains(&t) {
            sorted.push(i);
        }
    }
    if sorted.len() != levels.len() || levels.windows(2).any(|w| w[0] <= w[1]) {
        return Err(qerr(format!(
            "levels {levels:?}: give levels of the ladder, each once, coarse to fine"
        )));
    }
    let merged: Merged = merge(table.clone(), links)?;
    let snap_index: HashMap<&str, usize> = table
        .snapshots
        .iter()
        .enumerate()
        .map(|(i, s)| (s.as_str(), i))
        .collect();
    // Numbers of founders per level, from the merged view (one row per
    // founder per level).
    let row_of: HashMap<&str, usize> = table
        .rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.accession.as_str(), i))
        .collect();
    let mut number_of: NumberIndex = HashMap::new();
    let mut group_of: HashMap<(u64, &str), &str> = HashMap::new();
    for v in &merged.view {
        let level = LADDER.iter().position(|&x| x == v.t).unwrap();
        number_of.insert((level, v.number), row_of[v.founder.as_str()]);
        group_of.insert((v.t, &v.founder), &v.group);
    }

    // Every genome named: table rows, records, list entries.
    let mut genomes: BTreeMap<String, Genome> = BTreeMap::new();
    let set_cluster =
        |g: &mut Genome, acc: &str, level: usize, f: &str, from: String| -> Result<(), NameError> {
            match &g.cluster[level] {
                Some((x, first)) if x != f => Err(qerr(format!(
                    "{acc} is in two clusters at t{}: {x} ({first}) and {f} ({from}); give the \
                 founder table of the run that made the records",
                    LADDER[level]
                ))),
                Some(_) => Ok(()),
                None => {
                    g.cluster[level] = Some((f.to_string(), from));
                    Ok(())
                }
            }
        };
    for r in &table.rows {
        let g = genomes.entry(r.accession.clone()).or_default();
        g.label = Some(r.label.clone());
        g.order = snap_index
            .get(r.snapshot_id.as_str())
            .map(|&i| (i, r.first_public_date.clone()));
        for (level, f) in r.founders.iter().enumerate() {
            set_cluster(g, &r.accession, level, f, "founder table".into())?;
        }
    }
    let place = |src: &Source| format!("{}, line {}", src.0.display(), src.1);
    for (l, m) in links.iter().zip(meta) {
        let g = genomes.entry(l.accession.clone()).or_default();
        if !m.private {
            if let Some(tl) = &g.label {
                if *tl != m.label {
                    return Err(qerr(format!(
                        "{}: the record of {} has label {}, the founder table {tl}; give the \
                         founder table of the run that made the records",
                        place(&l.source),
                        l.accession,
                        m.label
                    )));
                }
            }
            let i = *snap_index.get(m.snapshot_id.as_str()).ok_or_else(|| {
                qerr(format!(
                    "{}: the record of {} is of snapshot {}, which is not in the founder table",
                    place(&l.source),
                    l.accession,
                    m.snapshot_id
                ))
            })?;
            if let Some(date) = &m.first_public_date {
                g.order = Some((i, date.clone()));
            }
        }
        g.label = Some(m.label.clone());
        g.flags.extend(m.flags.iter().cloned());
        for (level, lv) in l.levels.iter().enumerate() {
            if !lv.founder.accession.is_empty() {
                set_cluster(
                    g,
                    &l.accession,
                    level,
                    &lv.founder.accession,
                    place(&l.source),
                )?;
            }
        }
    }
    for l in links {
        for (level, lv) in l.levels.iter().enumerate() {
            for w in &lv.within_t {
                if !genomes.contains_key(&w.accession) {
                    genomes.insert(w.accession.clone(), Genome::default());
                }
                let g = genomes.get_mut(&w.accession).unwrap();
                if w.mixed {
                    g.flags.insert("mixed".into());
                }
                if !w.founder.is_empty() {
                    let from = format!("list of {}, {}", l.accession, place(&l.source));
                    set_cluster(g, &w.accession, level, &w.founder, from)?;
                }
            }
        }
    }
    // The pairs listed at each level asked, both ways: genome -> (listed
    // genome, d and n, record that lists the pair). A pair that two records
    // list must have the same d and n in both.
    type Nbr<'a> = HashMap<(usize, &'a str), Vec<(&'a str, PairDistance)>>;
    let mut nbr: Nbr = HashMap::new();
    let mut seen: HashMap<(usize, &str, &str), (PairDistance, &Source)> = HashMap::new();
    for (l, m) in links.iter().zip(meta) {
        for &level in &sorted {
            let Some(lv) = l.levels.get(level) else {
                continue;
            };
            for (w, d) in lv.within_t.iter().zip(&m.distances[level]) {
                let (a, b) = (l.accession.as_str(), w.accession.as_str());
                let key = (level, a.min(b), a.max(b));
                if let Some((d0, s0)) = seen.insert(key, (*d, &l.source)) {
                    if d0 != *d {
                        return Err(qerr(format!(
                            "{a} and {b} at t{}: two records list the pair with different d \
                             or n ({} and {})",
                            LADDER[level],
                            place(s0),
                            place(&l.source)
                        )));
                    }
                    continue;
                }
                nbr.entry((level, a)).or_default().push((b, *d));
                nbr.entry((level, b)).or_default().push((a, *d));
            }
        }
    }
    drop(seen);

    // Join graph per level (joins made only), with the links that hold them,
    // each as (genome in cluster a, genome in cluster b).
    let mut adj: HashMap<(u64, &str), Vec<(usize, &str)>> = HashMap::new();
    let mut hold: HashMap<(u64, &str, &str), (&str, &str)> = HashMap::new();
    for j in merged.joins.iter().filter(|j| j.joined) {
        adj.entry((j.t, &j.cluster_a))
            .or_default()
            .push((j.number_b, &j.cluster_b));
        adj.entry((j.t, &j.cluster_b))
            .or_default()
            .push((j.number_a, &j.cluster_a));
        let (x, y) = j
            .pairs
            .first()
            .map(|(x, y)| (x.as_str(), y.as_str()))
            .expect("a join made has a link");
        hold.insert((j.t, &j.cluster_a, &j.cluster_b), (x, y));
        hold.insert((j.t, &j.cluster_b, &j.cluster_a), (y, x));
    }
    for v in adj.values_mut() {
        v.sort();
    }
    // Bridges (issue 103): per join made, whether one genome holds it; per
    // level, the genomes that hold a bridge, and per cluster those of the
    // joins that touch it.
    let mut join_is_bridge: HashMap<(u64, &str, &str), bool> = HashMap::new();
    let mut bridge_genomes_at: HashMap<u64, HashSet<&str>> = HashMap::new();
    let mut bridge_genomes_of: HashMap<(u64, &str), HashSet<&str>> = HashMap::new();
    for j in merged.joins.iter().filter(|j| j.joined) {
        let b = !j.bridge_genomes.is_empty();
        join_is_bridge.insert((j.t, &j.cluster_a, &j.cluster_b), b);
        join_is_bridge.insert((j.t, &j.cluster_b, &j.cluster_a), b);
        for g in &j.bridge_genomes {
            bridge_genomes_at.entry(j.t).or_default().insert(g);
            for c in [&j.cluster_a, &j.cluster_b] {
                bridge_genomes_of.entry((j.t, c)).or_default().insert(g);
            }
        }
    }
    let no_genomes: HashSet<&str> = HashSet::new();

    // The query: genome or cluster at each level.
    let (query_acc, label_founders) = match target {
        Target::Accession(a) => {
            if !links.iter().any(|r| &r.accession == a) {
                return Err(qerr(format!(
                    "{a} has no record in the records given (a genome only named in a list, \
                     or not named at all)"
                )));
            }
            (Some(a.as_str()), Vec::new())
        }
        Target::Label(l) => (None, label_founders(l, table, &number_of)?),
    };
    let mut rows = Vec::new();
    let mut not_answered = Vec::new();
    for &level in &sorted {
        let t = LADDER[level];
        // The cluster asked about at this level, if any.
        let cluster: Option<String> = match query_acc {
            Some(a) => {
                let (ri, rec) = links
                    .iter()
                    .enumerate()
                    .find(|(_, r)| r.accession == a)
                    .unwrap();
                if level >= rec.levels.len() {
                    // A private isolate that would found at this level: its
                    // record has no list here. The list of its finest level
                    // holds every public genome that passes the n rule within
                    // a larger t, so the genomes within t are those of that
                    // list with filtered d <= t (rows listed_within_t only;
                    // it has no cluster here).
                    let Some(finest) = rec.levels.len().checked_sub(1) else {
                        not_answered.push(t);
                        continue;
                    };
                    let derived = rec.levels[finest]
                        .within_t
                        .iter()
                        .zip(&meta[ri].distances[finest])
                        .filter(|(_, d)| d.d_filtered <= t)
                        .map(|(w, d)| (w.accession.as_str(), *d));
                    nbr.entry((level, a)).or_default().extend(derived);
                }
                let g = &genomes[a];
                rows.push(QueryRow {
                    t,
                    accession: a.to_string(),
                    label: g.label.clone(),
                    relation: Relation::Query,
                    distance: None,
                    path: None,
                    flags: g.flags.iter().cloned().collect(),
                    confirm: bridge_genomes_at.get(&t).is_some_and(|s| s.contains(a)),
                });
                g.cluster[level].as_ref().map(|(c, _)| c.clone())
            }
            None => {
                let finest = T50 + label_founders.len() - 1;
                if level > finest {
                    not_answered.push(t);
                    continue;
                }
                let f = &table.rows[*label_founders.last().unwrap()];
                Some(f.founders[level].clone())
            }
        };
        // The clusters of the merged group, with a shortest path to each.
        let mut paths: HashMap<&str, Vec<String>> = HashMap::new();
        // Whether a join on the path to each cluster is a bridge.
        let mut path_bridge: HashMap<&str, bool> = HashMap::new();
        if let Some(c) = &cluster {
            let start = merged
                .view
                .iter()
                .find(|v| v.t == t && &v.founder == c)
                .map(|v| v.founder.as_str())
                .ok_or_else(|| {
                    qerr(format!("{c} is not a founder at t{t} in the founder table"))
                })?;
            paths.insert(start, Vec::new());
            path_bridge.insert(start, false);
            let mut queue = VecDeque::from([start]);
            while let Some(x) = queue.pop_front() {
                for &(_, y) in adj.get(&(t, x)).map(Vec::as_slice).unwrap_or(&[]) {
                    if !paths.contains_key(y) {
                        let (gx, gy) = hold[&(t, x, y)];
                        let mut p = paths[x].clone();
                        p.extend([gx.to_string(), gy.to_string()]);
                        paths.insert(y, p);
                        path_bridge.insert(y, path_bridge[x] || join_is_bridge[&(t, x, y)]);
                        queue.push_back(y);
                    }
                }
            }
            debug_assert!(paths
                .keys()
                .all(|k| group_of[&(t, *k)] == group_of[&(t, start)]));
        }
        // Genomes that hold a bridge at a join touching the cluster asked
        // about.
        let touching = cluster
            .as_deref()
            .and_then(|c| bridge_genomes_of.get(&(t, c)))
            .unwrap_or(&no_genomes);
        // Genomes listed with the query (accession), or with a member of the
        // cluster (label; the closest member, then the first in order).
        let mut mine: BTreeMap<&str, (PairDistance, Option<&str>)> = BTreeMap::new();
        match query_acc {
            Some(a) => {
                for &(b, d) in nbr.get(&(level, a)).map(Vec::as_slice).unwrap_or(&[]) {
                    mine.insert(b, (d, None));
                }
            }
            None => {
                for (acc, g) in &genomes {
                    if g.cluster[level].as_ref().map(|(c, _)| c) != cluster.as_ref() {
                        continue;
                    }
                    for &(b, d) in nbr
                        .get(&(level, acc.as_str()))
                        .map(Vec::as_slice)
                        .unwrap_or(&[])
                    {
                        // A member of the cluster is not a listed candidate.
                        let in_cluster = genomes
                            .get(b)
                            .and_then(|g| g.cluster[level].as_ref())
                            .map(|(c, _)| c)
                            == cluster.as_ref();
                        if in_cluster {
                            continue;
                        }
                        let better = mine
                            .get(b)
                            .map_or(true, |(d0, _)| d.d_filtered < d0.d_filtered);
                        if better {
                            mine.insert(b, (d, Some(acc.as_str())));
                        }
                    }
                }
            }
        }
        for (acc, g) in &genomes {
            if Some(acc.as_str()) == query_acc {
                continue;
            }
            let gc = g.cluster[level].as_ref().map(|(c, _)| c.as_str());
            let (relation, path) = if cluster.is_some() && gc == cluster.as_deref() {
                (Relation::SameCluster, None)
            } else if let Some((_, via)) = mine.get(acc.as_str()) {
                (Relation::ListedWithinT, via.map(|m| vec![m.to_string()]))
            } else if let Some(p) = gc.and_then(|c| paths.get(c)) {
                (Relation::MergedGroup, Some(p.clone()))
            } else {
                continue;
            };
            let distance = mine.get(acc.as_str()).map(|(d, _)| *d);
            let confirm = match relation {
                Relation::MergedGroup => gc.is_some_and(|c| path_bridge[c]),
                _ => {
                    touching.contains(acc.as_str())
                        || query_acc.is_some_and(|a| touching.contains(a))
                }
            };
            rows.push(QueryRow {
                t,
                accession: acc.clone(),
                label: g.label.clone(),
                relation,
                distance,
                path,
                flags: g.flags.iter().cloned().collect(),
                confirm,
            });
        }
    }
    // Sort: level coarse to fine (the order of `levels`), relation, order key.
    let key = |r: &QueryRow| {
        let g = &genomes[&r.accession];
        let (has, snap, date) = match &g.order {
            Some((i, d)) => (0, *i, d.clone()),
            None => (1, 0, String::new()),
        };
        (
            std::cmp::Reverse(r.t),
            r.relation,
            has,
            snap,
            date,
            r.accession.clone(),
        )
    };
    rows.sort_by_cached_key(key);
    Ok(QueryResult {
        rows,
        not_answered,
        records_read: links.len(),
        unrecorded: merged.unrecorded,
        founders_without_record: table
            .rows
            .iter()
            .filter(|r| !links.iter().any(|l| l.accession == r.accession))
            .count(),
    })
}

/// The query as text (TSV with header lines; spec issue 81 section 3.2).
pub(crate) fn query_text(
    table: &FounderTable,
    target: &Target,
    levels: &[u64],
    q: &QueryResult,
) -> String {
    let join = |v: &[u64]| {
        if v.is_empty() {
            "-".to_string()
        } else {
            v.iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(",")
        }
    };
    let (kind, what) = match target {
        Target::Accession(a) => ("accession", a),
        Target::Label(l) => ("label", l),
    };
    let mut s = String::new();
    writeln!(s, "{QUERY_MAGIC}").unwrap();
    writeln!(s, "#spec_version\t{}", table.spec_version).unwrap();
    writeln!(s, "#species\t{}", table.species).unwrap();
    writeln!(s, "#snapshots\t{}", table.snapshots.join(",")).unwrap();
    writeln!(s, "#note\t{QUERY_NOTE}").unwrap();
    writeln!(s, "{}", crate::name_merged::BRIDGE_NOTE).unwrap();
    writeln!(s, "#not_searched\t{QUERY_NOT_SEARCHED}").unwrap();
    writeln!(s, "#d\t{QUERY_D_NOTE}").unwrap();
    writeln!(s, "#query\t{kind}\t{what}").unwrap();
    writeln!(s, "#levels\t{}", join(levels)).unwrap();
    writeln!(s, "#levels_not_answered\t{}", join(&q.not_answered)).unwrap();
    writeln!(s, "#records_read\t{}", q.records_read).unwrap();
    writeln!(s, "#listed_without_record\t{}", q.unrecorded).unwrap();
    writeln!(s, "#founders_without_record\t{}", q.founders_without_record).unwrap();
    writeln!(s, "{QUERY_HEADER}").unwrap();
    let na = || "NA".to_string();
    for r in &q.rows {
        let (df, du, nb, nf) = match r.distance {
            Some(d) => (
                d.d_filtered.to_string(),
                d.d_unfiltered.to_string(),
                d.n_before_filter.to_string(),
                d.n_after_filter.to_string(),
            ),
            None => (na(), na(), na(), na()),
        };
        let path = r.path.as_ref().map_or_else(na, |p| p.join(","));
        let flags = if r.flags.is_empty() {
            "-".to_string()
        } else {
            r.flags.join(",")
        };
        writeln!(
            s,
            "{}\t{}\t{}\t{}\t{df}\t{du}\t{nb}\t{nf}\t{path}\t{flags}\t{confirm}",
            r.t,
            r.accession,
            r.label.clone().unwrap_or_else(na),
            r.relation.as_str(),
            confirm = if r.confirm { "bridge" } else { "-" },
        )
        .unwrap();
    }
    s
}

/// Options of `cast name query`.
pub struct Options<'a> {
    pub table: &'a Path,
    pub records: &'a [PathBuf],
    pub target: Target,
    pub levels: Vec<u64>,
    pub output: &'a Path,
}

/// Run `cast name query`: read the table and the records, write the answer.
pub fn run(o: &Options) -> Result<QueryResult, NameError> {
    let dir = o.output.parent().filter(|d| !d.as_os_str().is_empty());
    if dir.is_some_and(|d| !d.is_dir()) {
        return Err(NameError::OutputFolder {
            path: o.output.to_path_buf(),
        });
    }
    let table = read_founder_table(o.table)?;
    let (mut links, mut meta) = (Vec::new(), Vec::new());
    for p in o.records {
        read_query_records(p, &mut links, &mut meta)?;
    }
    let q = query(&table, &links, &meta, &o.target, &o.levels)?;
    write_atomic(
        o.output,
        query_text(&table, &o.target, &o.levels, &q).as_bytes(),
    )?;
    Ok(q)
}
