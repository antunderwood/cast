//! Single-linkage cluster names with an append-only alias log (record 0022, draft).
//!
//! The recommended label design of the labels synthesis (`manuscript/workflow_labels/
//! SYNTHESIS.md`, section 6): one pinned founder table at the coarse level t250 (the region
//! and the anchor of the signature shortlist, `crate::cover` with a ladder of `[250]`), and,
//! at the levels t50, t25, t10 and t5, the connected components of the graph "d at most t".
//!
//! * A cluster is named by its earliest member in table order (snapshot, public date,
//!   accession). A new genome never takes an existing name; a name changes only when two
//!   clusters merge, and then the later name becomes an alias of the earlier one.
//! * A private isolate that is not yet public has a provisional key `~LAB-id`. Provisional
//!   keys sort after every registered one, so a registered member always names a cluster that
//!   holds one. A cluster of provisional keys only is named by the smallest key. When an
//!   isolate is deposited its key is replaced by its accession (`deposit`).
//! * The alias log is append-only: `(level, old name, new name, date, bridging isolate)`. The
//!   new name always ranks before the old one, so a forward lookup ends. An old name is
//!   resolved by following the log (`resolve`); nothing is ever edited.
//! * One chain head covers the table and the log (`head`), so two labs compare two hashes
//!   and, if they differ, find the first differing snapshot (table) or log row.
//!
//! A name never excludes a case: it reads as "joined by a chain of links at most t apart".
//! The width of a cluster is not bounded by t (single linkage chains) and is published with
//! the table, not promised by the name. A genome that was refused at registration (low n or
//! the mixture flag, `crate::cover::Refusal`) is never a member and never bridges.
//!
//! Completeness: a name is exact over the edges that were found. The caller supplies the
//! distance; a missed edge delays a merge, it never creates a false claim.
//!
//! No-false-split needs every edge. `cluster_table_by_region` skips the pairs whose t250
//! regions are not linked. That loses no edge on a metric, but filtered d is not a metric:
//! an independent review counted triangle-inequality violations on about 17 to 32 percent of
//! the triples of the real sets (a figure still being recomputed by the labels work). The
//! guarantee that no close pair is ever split therefore holds only for `cluster_table` over
//! all pairs (`cast cover names --all-pairs`); the region shortcut is measured, not proven:
//! it lost no name on the two real sets of `tests/cluster_names.rs`.

use std::collections::BTreeMap;

use sha2::{Digest, Sha256};
use thiserror::Error;

use crate::cover::Table;

/// The levels that are named, coarse to fine.
pub const NAMED_LEVELS: [u32; 4] = [50, 25, 10, 5];

/// The first line of a log file written now: version 2 hashes every field of a row with its
/// own length prefix (version 1 hashed the tab-joined row, so a tab inside a name could make
/// two different rows hash alike). Version 1 files are still read and checked as before.
pub const LOG_MAGIC: &str = "#cast_cover_log\t2";
/// The first line of a version 1 log file (read only).
pub const LOG_MAGIC_1: &str = "#cast_cover_log\t1";

/// A key (accession or provisional `~LAB-id`) may not hold whitespace or control characters:
/// the log file is tab separated and one row to a line.
pub fn valid_key(k: &str) -> bool {
    !k.is_empty() && k.chars().all(|c| !c.is_whitespace() && !c.is_control())
}

#[derive(Debug, Error, PartialEq, Eq)]
pub enum ClusterError {
    #[error("{0:?} is already a member")]
    Duplicate(String),
    #[error("provisional keys start with '~', registered ones never do: {0:?}")]
    BadKey(String),
    #[error("{0:?} is not a provisional member")]
    NotProvisional(String),
    #[error("{accession:?} is not later in the table than every registered member ({later:?} is)")]
    NotLater { accession: String, later: String },
    #[error("alias log: {0}")]
    Log(String),
}

/// One row of the alias log.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Alias {
    pub level: u32,
    pub old: String,
    pub new: String,
    /// The public date of the arrival that caused it.
    pub date: String,
    /// The isolate whose arrival joined the two clusters (or the deposit).
    pub bridge: String,
}

struct Cluster {
    members: Vec<String>,
    name: String,
}

struct Level {
    t: u32,
    clusters: Vec<Option<Cluster>>,
    of: BTreeMap<String, usize>,
}

/// The cluster names of every level, built by adding members one at a time in table order.
pub struct Names {
    /// Table position of each registered accession; a provisional key has none.
    order: BTreeMap<String, usize>,
    members: Vec<String>,
    levels: Vec<Level>,
    /// The alias log, in the order the rows were made.
    pub log: Vec<Alias>,
}

impl Names {
    /// An empty set of names for the table's order and the given levels (coarse to fine).
    pub fn new(levels: &[u32], table: &Table) -> Names {
        Names {
            order: table
                .accessions
                .iter()
                .enumerate()
                .map(|(i, a)| (a.clone(), i))
                .collect(),
            members: Vec::new(),
            levels: levels
                .iter()
                .map(|&t| Level {
                    t,
                    clusters: Vec::new(),
                    of: BTreeMap::new(),
                })
                .collect(),
            log: Vec::new(),
        }
    }

    /// The rank of a key: registered keys by table position, then provisional keys by text.
    fn rank(&self, key: &str) -> (u8, usize, String) {
        match self.order.get(key) {
            Some(&p) => (0, p, String::new()),
            None => (1, 0, key.to_string()),
        }
    }

    /// The levels, coarse to fine.
    pub fn level_values(&self) -> Vec<u32> {
        self.levels.iter().map(|l| l.t).collect()
    }

    /// Add a member. `key` is a registered accession of the table or a provisional `~LAB-id`.
    /// `date` is its public date (or the date of registration for a provisional key).
    /// `dist(other)` is the distance to an existing member. A member within `t` of a member
    /// of a cluster joins it, and the clusters it touches are merged under the earliest name.
    pub fn add<F: Fn(&str) -> u32>(
        &mut self,
        key: &str,
        date: &str,
        dist: F,
    ) -> Result<(), ClusterError> {
        let registered = self.order.contains_key(key);
        if !valid_key(key) || date.contains(['\t', '\n', '\r']) {
            return Err(ClusterError::BadKey(key.into()));
        }
        if !registered && !key.starts_with('~') {
            return Err(ClusterError::BadKey(key.into()));
        }
        if registered && key.starts_with('~') {
            return Err(ClusterError::BadKey(key.into()));
        }
        if self.members.iter().any(|m| m == key) {
            return Err(ClusterError::Duplicate(key.into()));
        }
        let near: Vec<(String, u32)> = self.members.iter().map(|m| (m.clone(), dist(m))).collect();
        self.members.push(key.to_string());
        for li in 0..self.levels.len() {
            let t = self.levels[li].t;
            // the clusters touched
            let mut touched: Vec<usize> = near
                .iter()
                .filter(|(_, d)| *d <= t)
                .map(|(m, _)| self.levels[li].of[m])
                .collect();
            touched.sort_unstable();
            touched.dedup();
            // the new member's own cluster first, then merge the touched ones into the
            // cluster with the earliest name
            let mut all: Vec<(usize, String)> = touched
                .iter()
                .map(|&c| {
                    (
                        c,
                        self.levels[li].clusters[c]
                            .as_ref()
                            .expect("live")
                            .name
                            .clone(),
                    )
                })
                .collect();
            all.sort_by_key(|(_, n)| self.rank(n));
            match all.first().cloned() {
                None => {
                    let id = self.levels[li].clusters.len();
                    self.levels[li].clusters.push(Some(Cluster {
                        members: vec![key.to_string()],
                        name: key.to_string(),
                    }));
                    self.levels[li].of.insert(key.to_string(), id);
                }
                Some((keep, keep_name)) => {
                    let new_rank_key = self.rank(key);
                    // the member joins the first cluster; the name is the earliest rank
                    for (c, old_name) in all.iter().skip(1) {
                        let moved = self.levels[li].clusters[*c].take().expect("live");
                        for m in &moved.members {
                            self.levels[li].of.insert(m.clone(), keep);
                        }
                        self.levels[li].clusters[keep]
                            .as_mut()
                            .expect("live")
                            .members
                            .extend(moved.members);
                        self.log.push(Alias {
                            level: t,
                            old: old_name.clone(),
                            new: keep_name.clone(),
                            date: date.to_string(),
                            bridge: key.to_string(),
                        });
                    }
                    self.levels[li].of.insert(key.to_string(), keep);
                    let cl = self.levels[li].clusters[keep].as_mut().expect("live");
                    cl.members.push(key.to_string());
                    // a registered key can only be the earliest if the cluster held only
                    // provisional keys; keep the name rule exact
                    let cur = cl.name.clone();
                    let cur_rank = match self.order.get(&cur) {
                        Some(&p) => (0u8, p, String::new()),
                        None => (1, 0, cur.clone()),
                    };
                    if new_rank_key < cur_rank {
                        let cl = self.levels[li].clusters[keep].as_mut().expect("live");
                        cl.name = key.to_string();
                        self.log.push(Alias {
                            level: t,
                            old: cur,
                            new: key.to_string(),
                            date: date.to_string(),
                            bridge: key.to_string(),
                        });
                    }
                }
            }
        }
        Ok(())
    }

    /// The current name of a member's cluster at level index `li`, or `None` if it is not a member.
    pub fn name_of(&self, li: usize, key: &str) -> Option<&str> {
        let c = *self.levels[li].of.get(key)?;
        Some(self.levels[li].clusters[c].as_ref()?.name.as_str())
    }

    /// The members of the cluster named `name` at level index `li`, in arrival order.
    pub fn members_of(&self, li: usize, name: &str) -> Vec<&str> {
        self.members
            .iter()
            .filter(|m| self.name_of(li, m) == Some(name))
            .map(String::as_str)
            .collect()
    }

    /// The number of live clusters at level index `li`.
    pub fn cluster_count(&self, li: usize) -> usize {
        self.levels[li].clusters.iter().flatten().count()
    }

    /// Replace a provisional key by the accession it was deposited under. The accession must
    /// be one of the table's (registered later than every earlier genome). If the isolate's
    /// cluster held only provisional keys, its name becomes the accession and an alias is
    /// logged; if it held an earlier registered member, no name changes.
    pub fn deposit(
        &mut self,
        lab_id: &str,
        accession: &str,
        date: &str,
    ) -> Result<(), ClusterError> {
        if !lab_id.starts_with('~') || !self.members.iter().any(|m| m == lab_id) {
            return Err(ClusterError::NotProvisional(lab_id.into()));
        }
        if !self.order.contains_key(accession) {
            return Err(ClusterError::BadKey(accession.into()));
        }
        if self.members.iter().any(|m| m == accession) {
            return Err(ClusterError::Duplicate(accession.into()));
        }
        if date.contains(['\t', '\n', '\r']) {
            return Err(ClusterError::BadKey(accession.into()));
        }
        // the accession must come after every registered member in table order, or the
        // name it takes could rank before a name that is already in use
        let mine = self.order[accession];
        if let Some((later, _)) = self
            .members
            .iter()
            .filter_map(|m| self.order.get(m).map(|&p| (m, p)))
            .find(|&(_, p)| p > mine)
        {
            return Err(ClusterError::NotLater {
                accession: accession.into(),
                later: later.clone(),
            });
        }
        for m in &mut self.members {
            if m == lab_id {
                *m = accession.to_string();
            }
        }
        for li in 0..self.levels.len() {
            let t = self.levels[li].t;
            let c = self.levels[li].of.remove(lab_id).expect("member");
            self.levels[li].of.insert(accession.to_string(), c);
            let mut name = String::new();
            let mut best = None;
            let ms: Vec<String> = {
                let cl = self.levels[li].clusters[c].as_mut().expect("live");
                for m in &mut cl.members {
                    if m == lab_id {
                        *m = accession.to_string();
                    }
                }
                cl.members.clone()
            };
            for m in &ms {
                let r = self.rank(m);
                if best.as_ref().map_or(true, |b| &r < b) {
                    best = Some(r);
                    name = m.clone();
                }
            }
            let cl = self.levels[li].clusters[c].as_mut().expect("live");
            if cl.name != name {
                let old = std::mem::replace(&mut cl.name, name.clone());
                self.log.push(Alias {
                    level: t,
                    old,
                    new: name,
                    date: date.to_string(),
                    bridge: accession.to_string(),
                });
            }
        }
        Ok(())
    }
}

/// Name every registered genome of a table, in table order. A genome that the table refused
/// is not a member. `dist` gives the distance between two accessions.
pub fn cluster_table<F: Fn(&str, &str) -> u32>(table: &Table, levels: &[u32], dist: F) -> Names {
    let mut n = Names::new(levels, table);
    for (g, acc) in table.accessions.iter().enumerate() {
        if table.meta[g].refused.is_some() {
            continue;
        }
        n.add(acc, &table.meta[g].public_date, |o| dist(acc, o))
            .expect("table accessions are unique registered keys");
    }
    n
}

/// How many exact distances `cluster_table_by_region` asked for, against all pairs.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EdgeCost {
    /// Distinct exact distances computed: each genome to the founders at or before it, and to
    /// the earlier genomes of its candidate regions (a founder that is also a candidate is
    /// computed once).
    pub computed: u64,
    /// Distances to earlier genomes that were skipped because their region is not in the ball.
    pub skipped: u64,
    /// Earlier genomes in all (the all-pairs count).
    pub all_pairs: u64,
}

/// Name every registered genome like `cluster_table`, but take the candidate edges of a new
/// genome from exact distances to every earlier genome whose t250 primary (level 0 of the
/// table, the region) lies in the new genome's t250 ball (record 0022, SYNTHESIS section 11).
/// No signature index is involved: a skipped pair is one whose regions are not linked.
///
/// On a metric this loses no edge of at most `t` for `t` at most the ball radius minus the
/// founder separation; filtered d is not a metric, so what is lost on real data is measured
/// by comparing with `cluster_table`, not assumed. A missed edge delays a merge, it never
/// makes a false one.
pub fn cluster_table_by_region<F: Fn(&str, &str) -> u32>(
    table: &Table,
    levels: &[u32],
    dist: F,
) -> (Names, EdgeCost) {
    assert!(
        !table.params.levels.is_empty(),
        "the table needs a region level"
    );
    let mut n = Names::new(levels, table);
    let (mut computed, mut skipped, mut all) = (0u64, 0u64, 0u64);
    for (g, acc) in table.accessions.iter().enumerate() {
        if table.meta[g].refused.is_some() {
            continue;
        }
        let a = &table.accessions[g];
        // every exact distance is computed once: the founders' distances are kept and reused
        // when a founder is also a candidate
        let memo = std::cell::RefCell::new(std::collections::BTreeMap::<usize, u32>::new());
        let d_to = |h: usize| -> u32 {
            if let Some(&d) = memo.borrow().get(&h) {
                return d;
            }
            let d = dist(a, &table.accessions[h]);
            memo.borrow_mut().insert(h, d);
            d
        };
        let addr = table.address_registered(g, d_to);
        let ball = &addr.ball[0];
        let mut cand = std::collections::BTreeMap::new();
        for h in 0..g {
            if table.meta[h].refused.is_some() {
                continue;
            }
            all += 1;
            let Some(p) = table.primary[0][h] else {
                continue;
            };
            if ball.binary_search(&p).is_ok() {
                cand.insert(table.accessions[h].as_str(), d_to(h));
            } else {
                skipped += 1;
            }
        }
        computed += memo.borrow().len() as u64;
        n.add(acc, &table.meta[g].public_date, |o| {
            cand.get(o).copied().unwrap_or(u32::MAX)
        })
        .expect("table accessions are unique registered keys");
    }
    (
        n,
        EdgeCost {
            computed,
            skipped,
            all_pairs: all,
        },
    )
}

// ------------------------------------------------------------------ log, resolution, head

/// Resolve an old name at a level: follow the log forward while a row has the name as `old`.
/// The log is append-only and each row moves to an earlier-ranking name, so this ends.
pub fn resolve(log: &[Alias], level: u32, name: &str) -> String {
    match try_resolve(log, level, name) {
        Ok(n) => n,
        // a log with a cycle is refused by `check_rows`; if one is resolved anyway, stop at
        // the name that repeats instead of looping
        Err(n) => n,
    }
}

/// As `resolve`, but `Err(name)` carries the name at which a cycle was found.
pub fn try_resolve(log: &[Alias], level: u32, name: &str) -> Result<String, String> {
    let mut cur = name.to_string();
    let mut seen = std::collections::BTreeSet::new();
    seen.insert(cur.clone());
    // rows are in order of making; a name can only be aliased after it exists, so one forward
    // pass is enough, but a deposit may alias a name that an earlier row produced: loop
    let mut changed = true;
    while changed {
        changed = false;
        for a in log {
            if a.level == level && a.old == cur {
                cur = a.new.clone();
                if !seen.insert(cur.clone()) {
                    return Err(cur);
                }
                changed = true;
            }
        }
    }
    Ok(cur)
}

fn row_text(a: &Alias) -> String {
    format!(
        "{}\t{}\t{}\t{}\t{}",
        a.level, a.old, a.new, a.date, a.bridge
    )
}

/// The chain of the log: `l_j = SHA-256(l_(j-1) || row j)`, `l_0` of 32 zero bytes, rows as
/// length-prefixed text. Returns the lowercase hex of `l_j` for every row.
pub fn log_chain(log: &[Alias]) -> Vec<String> {
    log_chain_v(log, 2)
}

/// The chain of a log of the given file version (1: tab-joined row; 2: each field length
/// prefixed, the level as 4 bytes).
pub fn log_chain_v(log: &[Alias], version: u32) -> Vec<String> {
    let mut prev = [0u8; 32];
    let mut out = Vec::new();
    for a in log {
        let mut h = Sha256::new();
        if version >= 2 {
            h.update(b"cast-cover-log-2\0");
            h.update(prev);
            h.update(a.level.to_be_bytes());
            for f in [&a.old, &a.new, &a.date, &a.bridge] {
                h.update((f.len() as u32).to_be_bytes());
                h.update(f.as_bytes());
            }
        } else {
            let t = row_text(a);
            h.update(b"cast-cover-log-1\0");
            h.update(prev);
            h.update((t.len() as u32).to_be_bytes());
            h.update(t.as_bytes());
        }
        prev = h.finalize().into();
        out.push(prev.iter().map(|x| format!("{x:02x}")).collect());
    }
    out
}

/// The chain head over the table and the log: `SHA-256(tag || table id || log row count ||
/// last log chain hash)`. Two labs with the same head have the same table and the same log.
pub fn head(table_id: &str, log: &[Alias]) -> String {
    head_v(table_id, log, 2)
}

/// The head of a log of the given file version.
pub fn head_v(table_id: &str, log: &[Alias], version: u32) -> String {
    let last = log_chain_v(log, version).pop().unwrap_or_default();
    let mut h = Sha256::new();
    h.update(b"cast-cover-head-1\0");
    h.update((table_id.len() as u32).to_be_bytes());
    h.update(table_id.as_bytes());
    h.update((log.len() as u64).to_be_bytes());
    h.update(last.as_bytes());
    h.finalize().iter().map(|x| format!("{x:02x}")).collect()
}

/// The text of a log file. The table it extends (`table_id`) and the spec version are named,
/// so a log is only read against the table it belongs to.
pub fn log_text(log: &[Alias], spec_version: &str, table_id: &str) -> String {
    let mut s = format!("{LOG_MAGIC}\nspec_version\t{spec_version}\ntable_id\t{table_id}\n");
    s.push_str(&format!("rows\t{}\n", log.len()));
    s.push_str(&format!("head\t{}\n", head(table_id, log)));
    s.push_str("level\told\tnew\tdate\tbridge\n");
    for a in log {
        s.push_str(&row_text(a));
        s.push('\n');
    }
    s
}

/// Read and check a log file. Returns the rows, the spec version and the table id. The head
/// and the row count are recomputed, so an edited, dropped or reordered row is refused.
pub fn read_log_text(text: &str) -> Result<(Vec<Alias>, String, String), ClusterError> {
    let bad = |m: &str| ClusterError::Log(m.into());
    let mut lines = text.lines();
    let version = match lines.next() {
        Some(LOG_MAGIC) => 2,
        Some(LOG_MAGIC_1) => 1,
        _ => return Err(bad("expected the magic line #cast_cover_log<TAB>2 (or 1)")),
    };
    let mut kv = BTreeMap::new();
    let mut rows = Vec::new();
    let mut in_rows = false;
    for l in lines.filter(|l| !l.is_empty()) {
        if in_rows {
            let f: Vec<&str> = l.split('\t').collect();
            if f.len() != 5 {
                return Err(ClusterError::Log(format!("row {l:?}: expected 5 fields")));
            }
            rows.push(Alias {
                level: f[0]
                    .parse()
                    .map_err(|_| ClusterError::Log(format!("row {l:?}: bad level")))?,
                old: f[1].into(),
                new: f[2].into(),
                date: f[3].into(),
                bridge: f[4].into(),
            });
        } else if l == "level\told\tnew\tdate\tbridge" {
            in_rows = true;
        } else if let Some((k, v)) = l.split_once('\t') {
            if kv.insert(k, v).is_some() {
                return Err(ClusterError::Log(format!("{k} given twice")));
            }
        } else {
            return Err(ClusterError::Log(format!("bad line {l:?}")));
        }
    }
    let get = |k: &str| {
        kv.get(k)
            .copied()
            .ok_or_else(|| ClusterError::Log(format!("missing {k}")))
    };
    if get("rows")? != rows.len().to_string() {
        return Err(bad("row count does not match the rows"));
    }
    let table_id = get("table_id")?.to_string();
    if get("head")? != head_v(&table_id, &rows, version) {
        return Err(bad(
            "head does not match the rows: a row was edited, dropped or reordered",
        ));
    }
    // what can be checked without the table: levels, names, one alias per old name, no cycle
    check_rows(&rows)?;
    Ok((rows, get("spec_version")?.to_string(), table_id))
}

/// True when `new` is `old` with rows appended (the log only grows).
pub fn is_extension(old: &[Alias], new: &[Alias]) -> bool {
    new.len() >= old.len() && new[..old.len()] == *old
}

/// The checks on a log that need no table: a named level, usable names and date, a name
/// aliased at most once per level, an alias that changes the name, and no cycle (a name that
/// resolves forward to itself). `read_log_text` runs these; `check_log` adds the table's.
pub fn check_rows(log: &[Alias]) -> Result<(), ClusterError> {
    let err = |i: usize, m: String| ClusterError::Log(format!("row {}: {m}", i + 1));
    let mut once = std::collections::BTreeSet::new();
    for (i, a) in log.iter().enumerate() {
        if !NAMED_LEVELS.contains(&a.level) {
            return Err(err(i, format!("level {} is not a named level", a.level)));
        }
        for (what, v) in [
            ("old name", &a.old),
            ("new name", &a.new),
            ("bridge", &a.bridge),
        ] {
            if !valid_key(v) {
                return Err(err(i, format!("{what} {v:?} is not a usable name")));
            }
        }
        if a.date.contains(['\t', '\n', '\r']) {
            return Err(err(i, "the date holds a tab or a line break".into()));
        }
        if a.old == a.new {
            return Err(err(i, format!("{:?} is aliased to itself", a.old)));
        }
        if !once.insert((a.level, a.old.as_str())) {
            return Err(err(
                i,
                format!("{:?} is aliased twice at level {}", a.old, a.level),
            ));
        }
    }
    for a in log {
        if try_resolve(log, a.level, &a.old).is_err() {
            return Err(ClusterError::Log(format!(
                "{:?} resolves in a cycle at level {}",
                a.old, a.level
            )));
        }
    }
    Ok(())
}

/// Check a log against the table's order: every row's new name ranks before its old name.
/// Registered names rank by table position, provisional names (`~`) after all of them.
pub fn check_log(table: &Table, log: &[Alias]) -> Result<(), ClusterError> {
    check_rows(log)?;
    let pos: BTreeMap<&str, usize> = table
        .accessions
        .iter()
        .enumerate()
        .map(|(i, a)| (a.as_str(), i))
        .collect();
    let rank = |n: &str| match pos.get(n) {
        Some(&p) => (0u8, p, String::new()),
        None if n.starts_with('~') => (1, 0, n.to_string()),
        None => (2, 0, n.to_string()), // unknown accession: ranks after everything, refused below
    };
    for (i, a) in log.iter().enumerate() {
        for n in [&a.old, &a.new] {
            if rank(n).0 == 2 {
                return Err(ClusterError::Log(format!(
                    "row {}: {n:?} is neither a genome of the table nor a provisional key",
                    i + 1
                )));
            }
        }
        // the isolate that caused the row is a registered, unrefused genome or a provisional key
        let b = a.bridge.as_str();
        let known = match pos.get(b) {
            Some(&g) => table.meta[g].refused.is_none(),
            None => b.starts_with('~'),
        };
        if !known {
            return Err(ClusterError::Log(format!(
                "row {}: the bridge {b:?} is not a registered genome of the table or a provisional key",
                i + 1
            )));
        }
        if rank(&a.new) >= rank(&a.old) {
            return Err(ClusterError::Log(format!(
                "row {}: the new name {:?} does not rank before the old name {:?}",
                i + 1,
                a.new,
                a.old
            )));
        }
    }
    Ok(())
}
