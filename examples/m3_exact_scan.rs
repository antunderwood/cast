//! Exact `d` and `n` (unfiltered and filtered, SPEC 3 and 4) from every query
//! profile to every target assembly, for the dominant-clone measurement of
//! issue 52 (analysis/m3_dominant_clone/README.md).
//!
//! The full profiles of 3,000 Salmonella genomes would need about 230 GB, so
//! the targets are profiled again here, in memory, from their assemblies, with
//! the same library code as `cast profile` (k = 31). The query profiles are
//! read from the files that `cast profile` wrote, `batch` at a time.
//!
//! The recombination filter is run only when unfiltered `d` is at most
//! `--filter-max` (default 50; the filter is slow on a whole Salmonella pair).
//! The filter can only lower `d`, so a pair above that limit could be a true
//! neighbour (filtered `d` <= 25) only if the filter removed more than
//! `filter_max - 25` differences; such a pair is written with NA filtered
//! values and counted in the summary on stderr.
//!
//! There is no checkpoint: all rows are kept in memory and written at the end,
//! and each batch of queries profiles every target again.
//!
//! Usage:
//!   cargo run --release --example m3_exact_scan -- \
//!       QUERIES.tsv TARGETS.tsv OUT.tsv [--threads 4] [--batch 50] [--filter-max 50]
//! QUERIES.tsv: name <tab> profile path (no header).
//! TARGETS.tsv: name <tab> assembly path (no header).
//! OUT.tsv: query, target, d, n, d_filtered, n_filtered, sorted by query then
//! target, so the file is the same for every thread count.

use anyhow::{bail, Context, Result};
use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

fn pairs(path: &str) -> Result<Vec<(String, PathBuf)>> {
    let text = std::fs::read_to_string(path).with_context(|| path.to_string())?;
    text.lines()
        .filter(|l| !l.is_empty())
        .map(|l| {
            let (a, b) = l
                .split_once('\t')
                .with_context(|| format!("{path}: no tab in {l:?}"))?;
            Ok((a.to_string(), PathBuf::from(b)))
        })
        .collect()
}

fn main() -> Result<()> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        bail!("usage: m3_exact_scan QUERIES.tsv TARGETS.tsv OUT.tsv [--threads N] [--batch N] [--filter-max D]");
    }
    let (mut threads, mut batch, mut filter_max) = (4usize, 50usize, 50u64);
    let mut i = 4;
    while i < args.len() {
        let v = args.get(i + 1).context("option without a value")?;
        match args[i].as_str() {
            "--threads" => threads = v.parse()?,
            "--batch" => batch = v.parse()?,
            "--filter-max" => filter_max = v.parse()?,
            other => bail!("unknown option {other}"),
        }
        i += 2;
    }
    let queries = pairs(&args[1])?;
    let targets = pairs(&args[2])?;
    let params = cast::FilterParams::new(cast::DEFAULT_WINDOW, cast::DEFAULT_ALPHA)?;
    let rows: Mutex<Vec<(String, String, String)>> = Mutex::new(Vec::new());
    let (mut above_limit, start) = (0usize, std::time::Instant::now());
    let above = AtomicUsize::new(0);
    for (b, chunk) in queries.chunks(batch.max(1)).enumerate() {
        let loaded = chunk
            .iter()
            .map(|(n, p)| Ok((n.clone(), cast::read_profile(p)?)))
            .collect::<Result<Vec<_>>>()?;
        let next = AtomicUsize::new(0);
        std::thread::scope(|s| -> Result<()> {
            let handles: Vec<_> = (0..threads.max(1))
                .map(|_| {
                    s.spawn(|| -> Result<()> {
                        loop {
                            let t = next.fetch_add(1, Ordering::Relaxed);
                            let Some((tname, tpath)) = targets.get(t) else {
                                return Ok(());
                            };
                            let contigs = cast::read_assembly(tpath)?;
                            let seqs: Vec<Vec<u8>> = contigs.into_iter().map(|c| c.seq).collect();
                            let (tp, _) = cast::profile_assembly(&seqs, cast::DEFAULT_K)?;
                            let mut out = Vec::with_capacity(loaded.len());
                            for (qname, qp) in &loaded {
                                if qname == tname {
                                    continue;
                                }
                                let u = cast::distance(qp, &tp)?;
                                let f = if u.d <= filter_max {
                                    let r = cast::filtered_distance(qp, &tp, &params)?;
                                    format!("{}\t{}", r.filtered.d, r.filtered.n)
                                } else {
                                    above.fetch_add(1, Ordering::Relaxed);
                                    "NA\tNA".to_string()
                                };
                                out.push((
                                    qname.clone(),
                                    tname.clone(),
                                    format!("{}\t{}\t{f}", u.d, u.n),
                                ));
                            }
                            rows.lock().unwrap().extend(out);
                        }
                    })
                })
                .collect();
            for h in handles {
                h.join().expect("worker thread")?;
            }
            Ok(())
        })?;
        eprintln!(
            "batch {} of {} done, {:.0} s",
            b + 1,
            queries.len().div_ceil(batch.max(1)),
            start.elapsed().as_secs_f64()
        );
    }
    above_limit += above.load(Ordering::Relaxed);
    let mut rows = rows.into_inner().unwrap();
    rows.sort();
    let mut f = std::io::BufWriter::new(std::fs::File::create(&args[3])?);
    writeln!(f, "query\ttarget\td\tn\td_filtered\tn_filtered")?;
    for (q, t, v) in &rows {
        writeln!(f, "{q}\t{t}\t{v}")?;
    }
    f.flush()?;
    eprintln!(
        "pairs {}, filter not run (unfiltered d > {filter_max}) {above_limit}, {:.0} s",
        rows.len(),
        start.elapsed().as_secs_f64()
    );
    Ok(())
}
