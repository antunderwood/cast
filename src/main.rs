use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use std::io::{BufWriter, ErrorKind, Write};
use std::path::PathBuf;

/// CAST: reference-free SNP profiles and pairwise distances for bacterial assemblies.
#[derive(Parser)]
#[command(version, about)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Turn one assembly (FASTA, plain or gzip) into one profile file.
    ///
    /// Prints the profile hash and how every window was used.
    Profile {
        /// Assembly FASTA, one record per contig.
        assembly: PathBuf,
        /// Output profile file (for example isolate.castp).
        #[arg(short, long)]
        output: PathBuf,
        /// k-mer length (odd, 3 to 31). A non-default k cannot be compared with k = 31.
        #[arg(long, default_value_t = cast::DEFAULT_K)]
        k: usize,
        /// Threads; contigs are shared out among them. The output is the same for
        /// every thread count. Only the scan of the contigs runs in parallel, so
        /// the gain in speed is small.
        #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u16).range(1..))]
        threads: u16,
    },
    /// d and n for every pair of the given profiles, as TSV on stdout.
    ///
    /// d = shared sites with different alleles; n = shared sites;
    /// d_per_mb_shared = d / n * 1,000,000, SNPs per million shared sites (NA when n = 0).
    /// d_filtered and n_filtered = d and n after the recombination filter (SPEC 4):
    /// masked_sites were removed from n, masked_differences from d. w and alpha are
    /// the filter's window size and family-wise error rate (defaults 1000 and 0.001).
    /// With --recomb-filter off, these 6 columns read NA. Values of w and alpha
    /// other than the defaults are for study; names and clusters (milestones 3 to
    /// 5) are to use the defaults.
    Dist {
        /// Two or more profile files.
        #[arg(required = true, num_args = 2..)]
        profiles: Vec<PathBuf>,
        /// Recombination filter (SPEC 4). With off, the 6 filter columns read NA.
        #[arg(long, value_enum, default_value_t = OnOff::On)]
        recomb_filter: OnOff,
        /// Filter window, in shared sites (1 to 4294967295) [default: 1000].
        /// Refused with --recomb-filter off.
        #[arg(long)]
        window: Option<u64>,
        /// Filter family-wise error rate (1e-6 or more, less than 1)
        /// [default: 0.001]. Refused with --recomb-filter off.
        #[arg(long)]
        alpha: Option<f64>,
    },
    /// Make a site-keyed sketch (SPEC 5) from one profile file.
    ///
    /// The sketch keeps the profile's sites whose identifier hash is in the lowest
    /// 1/1000 of the hash range, with their alleles. It shortlists candidate
    /// relatives; it is not a distance. Prints the source profile hash and the
    /// number of entries.
    Sketch {
        /// Profile file (from `cast profile`).
        profile: PathBuf,
        /// Output sketch file (for example isolate.casts).
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Compare every pair of the given sketches, as TSV on stdout.
    ///
    /// shared = sites in both sketches; mismatches = shared sites with different
    /// alleles; site_jaccard = shared / sites in either sketch (NA when both are
    /// empty); mismatch_rate = mismatches / shared (NA when shared = 0);
    /// est_substitutions = mismatches * scale (NA when shared = 0). One mismatch stands for about 1,000
    /// SNPs, so this is a shortlist step, not an outbreak distance: confirm with
    /// `cast dist` on the full profiles. The recombination filter does not act on
    /// sketches, so a close relative with a large import (about 1,000 SNPs or
    /// more) can get 3 or more mismatches. Within one species only.
    SketchDist {
        /// Two or more sketch files.
        #[arg(required = true, num_args = 2..)]
        sketches: Vec<PathBuf>,
    },
}

#[derive(Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
enum OnOff {
    On,
    Off,
}

fn main() -> Result<()> {
    match run() {
        // A closed pipe (for example `cast dist ... | head`) is not an error.
        Err(e)
            if e.downcast_ref::<std::io::Error>()
                .is_some_and(|io| io.kind() == ErrorKind::BrokenPipe) =>
        {
            Ok(())
        }
        other => other,
    }
}

fn run() -> Result<()> {
    let mut out = BufWriter::new(std::io::stdout().lock());
    match Cli::parse().command {
        Command::Profile {
            assembly,
            output,
            k,
            threads,
        } => {
            let contigs = cast::read_assembly(&assembly)?;
            let seqs: Vec<Vec<u8>> = contigs.into_iter().map(|c| c.seq).collect();
            let (profile, counts) = cast::profile_assembly_threads(&seqs, k, threads as usize)
                .with_context(|| format!("profiling {}", assembly.display()))?;
            if counts.windows == 0 {
                eprintln!(
                    "warning: {}: no contig is {k} bases or longer, so the profile has no sites",
                    assembly.display()
                );
            }
            let hash = cast::write_profile(&output, &profile)?;
            writeln!(out, "profile_hash\t{hash}")?;
            writeln!(out, "windows\t{}", counts.windows)?;
            writeln!(out, "removed_non_acgt\t{}", counts.removed_non_acgt)?;
            writeln!(out, "removed_palindromic\t{}", counts.removed_palindromic)?;
            writeln!(
                out,
                "removed_not_single_copy\t{}",
                counts.removed_not_single_copy
            )?;
            writeln!(out, "sites\t{}", counts.sites)?;
        }
        Command::Dist {
            profiles,
            recomb_filter,
            window,
            alpha,
        } => {
            if recomb_filter == OnOff::Off && (window.is_some() || alpha.is_some()) {
                anyhow::bail!("--window and --alpha have no effect with --recomb-filter off");
            }
            let params = cast::FilterParams::new(
                window.unwrap_or(cast::DEFAULT_WINDOW),
                alpha.unwrap_or(cast::DEFAULT_ALPHA),
            )?;
            let loaded = profiles
                .iter()
                .map(|p| cast::read_profile(p).map(|x| (p, x.hash(), x)))
                .collect::<Result<Vec<_>, _>>()?;
            // Refuse before writing anything if any pair cannot be compared (SPEC 1).
            let (first_path, _, first) = &loaded[0];
            for (path, _, p) in &loaded[1..] {
                cast::distance(first, p).with_context(|| {
                    format!("comparing {} with {}", first_path.display(), path.display())
                })?;
            }
            writeln!(
                out,
                "spec_version\ta_hash\tb_hash\td\tn\td_per_mb_shared\t\
                 d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha"
            )?;
            for i in 0..loaded.len() {
                for j in i + 1..loaded.len() {
                    let (_, ha, a) = &loaded[i];
                    let (_, hb, b) = &loaded[j];
                    let (c, filter) = match recomb_filter {
                        OnOff::On => {
                            let r = cast::filtered_distance(a, b, &params).expect("checked above");
                            // `{}` on f64 prints the shortest text that reads back to
                            // the same value, the same on every platform (0.001 for 1e-3).
                            let f = [
                                r.filtered.d.to_string(),
                                r.filtered.n.to_string(),
                                r.masked_sites.to_string(),
                                r.masked_differences.to_string(),
                                r.params.window().to_string(),
                                r.params.alpha().to_string(),
                            ];
                            (r.unfiltered, f)
                        }
                        OnOff::Off => (
                            cast::distance(a, b).expect("checked above"),
                            std::array::from_fn(|_| "NA".to_string()),
                        ),
                    };
                    let per_mb = c
                        .d_per_mb_shared()
                        .map_or_else(|| "NA".to_string(), |x| format!("{x:.3}"));
                    writeln!(
                        out,
                        "{}\t{ha}\t{hb}\t{}\t{}\t{per_mb}\t{}",
                        a.spec_version(),
                        c.d,
                        c.n,
                        filter.join("\t")
                    )?;
                }
            }
        }
        Command::Sketch { profile, output } => {
            if output == profile
                || output
                    .canonicalize()
                    .ok()
                    .is_some_and(|o| profile.canonicalize().ok() == Some(o))
            {
                anyhow::bail!("the output {} is the input profile", output.display());
            }
            let p = cast::read_profile(&profile)?;
            let sketch = cast::Sketch::from_profile(&p);
            cast::write_sketch(&output, &sketch)?;
            writeln!(out, "profile_hash\t{}", sketch.profile_hash())?;
            writeln!(out, "entries\t{}", sketch.entries().len())?;
        }
        Command::SketchDist { sketches } => {
            let loaded = sketches
                .iter()
                .map(|p| cast::read_sketch(p).map(|s| (p, s)))
                .collect::<Result<Vec<_>, _>>()?;
            // Refuse before writing anything if any pair cannot be compared (SPEC 1).
            let (first_path, first) = &loaded[0];
            for (path, s) in &loaded[1..] {
                cast::compare_sketches(first, s).with_context(|| {
                    format!("comparing {} with {}", first_path.display(), path.display())
                })?;
            }
            writeln!(
                out,
                "spec_version\ta_hash\tb_hash\tscale\ta_entries\tb_entries\t\
                 shared\tmismatches\tsite_jaccard\tmismatch_rate\test_substitutions"
            )?;
            let six = |x: Option<f64>| x.map_or_else(|| "NA".to_string(), |v| format!("{v:.6}"));
            for i in 0..loaded.len() {
                for j in i + 1..loaded.len() {
                    let (a, b) = (&loaded[i].1, &loaded[j].1);
                    let c = cast::compare_sketches(a, b).expect("checked above");
                    writeln!(
                        out,
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        a.spec_version(),
                        a.profile_hash(),
                        b.profile_hash(),
                        c.scale,
                        c.a_entries,
                        c.b_entries,
                        c.shared,
                        c.mismatches,
                        six(c.site_jaccard()),
                        six(c.mismatch_rate()),
                        c.est_substitutions()
                            .map_or_else(|| "NA".to_string(), |x| x.to_string())
                    )?;
                }
            }
        }
    }
    out.flush()?;
    Ok(())
}
