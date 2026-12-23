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
        /// The masked assembly that `cast mask` wrote for this assembly. The
        /// single-copy filter then counts repeat copies on the assembly as it is
        /// before the mask, and sites whose window holds a masked base are
        /// dropped (SPEC 2.3, record 0007). Without it, a masked FASTA given as
        /// the assembly is counted as it stands.
        #[arg(long, value_name = "MASKED_FASTA")]
        masked_assembly: Option<PathBuf>,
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
        /// Minimum shared-site guard (record 0018 draft) for this species code:
        /// adds a column low_n, true when n is under half the species median n
        /// (data/min_n.tsv). d and n are printed as before; a low_n pair is not
        /// to back a 0 to 2 SNP call. Refused for a species with no value.
        #[arg(long, value_name = "SPECIES")]
        min_n_guard: Option<String>,
    },
    /// d and n for one pair with bracket alignment (R2, record 0009), as TSV.
    ///
    /// The confirming comparison (SPEC 7.7): the shared sites of the two profiles
    /// are anchors, and the bases between neighbouring anchors are compared, so a
    /// SNP that lies within 15 bases of another variant is counted too. Needs the
    /// assemblies the profiles were made from; give the masked assemblies (SPEC
    /// 7.2) so that a base the reads do not support is N. Names, sketches and
    /// indexes stay on exact sites. d_exact and n_exact are the values of `cast
    /// dist` without the filter; d and n add the bracket substitutions and the
    /// aligned bases; d_filtered and n_filtered are after the recombination filter
    /// (SPEC 4) over all compared positions. Skipped brackets are counted by reason.
    Bracket {
        /// Profile of the first assembly.
        profile_a: PathBuf,
        /// The first assembly (FASTA).
        assembly_a: PathBuf,
        /// Profile of the second assembly.
        profile_b: PathBuf,
        /// The second assembly (FASTA).
        assembly_b: PathBuf,
        /// Filter window, in compared positions [default: 1000].
        #[arg(long)]
        window: Option<u64>,
        /// Filter family-wise error rate [default: 0.001].
        #[arg(long)]
        alpha: Option<f64>,
        /// Minimum shared-site guard (record 0018 draft) for this species code,
        /// on the exact n: adds a column low_n. Refused for a species with no value.
        #[arg(long, value_name = "SPECIES")]
        min_n_guard: Option<String>,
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
    /// Per-base read mask (SPEC 7.2) and mixed-position count (record 0017).
    ///
    /// Reads the isolate's own assembly and the text output of
    /// `samtools mpileup -a -B -q 1 -Q 0 -d 0 -f asm.fa own.bam` (the isolate's
    /// own short reads mapped to its own assembly with bwa mem). A base becomes N
    /// when its depth is under 10, or when under 90% of the reads carry the
    /// assembly base (record 0007); a position the pileup does not list is masked
    /// too. A mixed position has 20 or more reads of base quality 20 or more
    /// (deletions not counted), with 20% to 80% of them not carrying the
    /// assembly base. The report gives mixed positions per Mb of tested
    /// positions and the median depth of those positions, since detection of a
    /// minor strain depends on depth. A minor strain under about 20% is not
    /// counted and can still add a few SNPs to d.
    /// Writes the masked assembly (uppercase, 80 bases a line) and the mask
    /// report (TSV, magic line `#cast_mask_report<TAB>1`). Profile the masked
    /// assembly with `cast profile`.
    Mask {
        /// The isolate's own assembly (FASTA, plain or gzip).
        #[arg(long)]
        assembly: PathBuf,
        /// samtools mpileup text of the isolate's own reads on that assembly
        /// (plain or gzip; one BAM; -a so that every position is listed).
        #[arg(long)]
        pileup: PathBuf,
        /// Output masked assembly (FASTA).
        #[arg(short, long)]
        output: PathBuf,
        /// Output mask report (TSV).
        #[arg(long)]
        report: PathBuf,
        /// Mixed positions per Mb of tested positions above which the genome
        /// gets the flag `mixed` (record 0017: SAL 75). With a limit, a genome
        /// with fewer than half of its bases tested is also flagged `mixed`.
        /// Without it, the count is reported and no genome is flagged.
        #[arg(long, value_name = "PER_MB")]
        mixture_limit: Option<f64>,
        /// bwa version used for the mapping, written to the report as given.
        #[arg(long, value_name = "V")]
        bwa_version: Option<String>,
        /// samtools version used for the pileup, written to the report as given.
        #[arg(long, value_name = "V")]
        samtools_version: Option<String>,
    },
    /// Hierarchical labels (SPEC 7): founder tables and records.
    #[command(subcommand)]
    Name(NameCommand),
    /// Signed, append-only record files that labs share, merged by set union
    /// (SPEC 6.1, record 0025, proposed; a proof of concept).
    #[command(subcommand)]
    Fed(FedCommand),
    /// Cover addresses (record 0020, draft): stable labels compared by containment.
    #[command(subcommand)]
    Cover(CoverCommand),
}

#[derive(Subcommand)]
enum CoverCommand {
    /// Build a founder table from a distance matrix and a genome list.
    ///
    /// Genomes are put in table order (snapshot, public date, accession). A genome
    /// whose n is under the fraction of the species median n, or that is flagged
    /// mixed, is refused: it founds nothing and has no address. The table file
    /// names every rule that made it. The no-false-split guarantee of the rule
    /// holds when d is a metric; on real filtered d it is measured, not proven.
    Build {
        /// Distance matrix (TSV: a line of accessions, then one line per accession).
        #[arg(long)]
        matrix: PathBuf,
        /// Genome list (TSV: accession, snapshot, public_date, n, mixed).
        #[arg(long)]
        genomes: PathBuf,
        /// Species code of the table.
        #[arg(long)]
        species: String,
        /// Species median n. Default: the value of data/min_n.tsv for the species.
        #[arg(long)]
        median_n: Option<u64>,
        /// Ladder of thresholds, coarse to fine, comma separated.
        #[arg(long, default_value = "250,100,50,25,10,5,2")]
        ladder: String,
        /// Ball margin delta.
        #[arg(long, default_value_t = cast::cover::DELTA)]
        delta: u32,
        /// Output table file.
        #[arg(short, long)]
        output: PathBuf,
    },
    /// The address of a sample against a table: a query, from its distances to the founders.
    ///
    /// The distance file has one line per founder, `accession<TAB>d` (founders only
    /// are read; every founder of the table must be present). Prints the written
    /// form, the spoken form and the levels at which no founder covers the sample
    /// (provisional there). With --n, also whether the sample could be registered.
    Address {
        /// Table file from `cast cover build`.
        #[arg(long)]
        table: PathBuf,
        /// Distances of the sample to the founders.
        #[arg(long)]
        distances: PathBuf,
        /// The sample's own n, to check that it could be registered.
        #[arg(long)]
        n: Option<u64>,
        /// The sample carries the mixture flag.
        #[arg(long)]
        mixed: bool,
        /// Species median n (default: data/min_n.tsv).
        #[arg(long)]
        median_n: Option<u64>,
    },
    /// Print the table id and the hash chain of a founder table.
    ///
    /// The chain is h_k = SHA-256(h_(k-1), spec version, snapshot, sorted accessions
    /// of snapshot k). Two labs that hold the same table print the same id. The
    /// id is stored in the table file and checked when the file is read.
    Id {
        /// Table file.
        table: PathBuf,
    },
    /// Compare two tables by their hash chains and find the first differing snapshot.
    ///
    /// Equal ids mean equal tables. Otherwise a binary search over the prefix
    /// hashes finds the first snapshot at which the two differ, and says how many
    /// comparisons it took. A table that is a prefix of the other is behind, not
    /// different. Addresses of genomes before the first differing snapshot are the
    /// same in both tables. This detects a difference; it does not say who is right.
    ///
    /// A directory is a release bundle (record 0021, draft). A bundle is checked
    /// for integrity: its table against its own id, its profiles against the hashes
    /// of the manifest and the table, and the manifest against the table. A
    /// signature file is reported as present and is not verified, because no
    /// signature scheme is fixed. Given two paths, the tables (or the bundles'
    /// tables) are also compared by their chains.
    Verify {
        /// A table file, or a bundle directory.
        a: PathBuf,
        /// A second table file or bundle, to compare with.
        b: Option<PathBuf>,
    },
    /// Make a release bundle: the table file, the founders' profiles and a manifest.
    ///
    /// Each founder's profile is taken from DIR/<accession>.castp and its hash must
    /// be the one the table names. The output directory must not exist.
    Bundle {
        /// Table file.
        #[arg(long)]
        table: PathBuf,
        /// Directory of profile files named <accession>.castp.
        #[arg(long)]
        profiles: PathBuf,
        /// Alias log of the cluster names (cast cover names), added to the bundle.
        #[arg(long)]
        log: Option<PathBuf>,
        /// Output bundle directory.
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Rebuild a table from one snapshot on, keeping every snapshot before it.
    ///
    /// The genome list is the whole universe, as for `cast cover build`; its
    /// genomes before the snapshot must be those of the table. The result is
    /// identical to a full rebuild and only the tail is computed.
    Rebuild {
        /// The table to keep the beginning of.
        #[arg(long)]
        table: PathBuf,
        /// First snapshot to rebuild.
        #[arg(long)]
        from_snapshot: u32,
        /// Distance matrix.
        #[arg(long)]
        matrix: PathBuf,
        /// Genome list (the whole universe).
        #[arg(long)]
        genomes: PathBuf,
        /// Species median n (default: data/min_n.tsv for the table's species).
        #[arg(long)]
        median_n: Option<u64>,
        /// Output table file.
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Name every genome of a table by single-linkage clusters and write the alias log.
    ///
    /// Recommended design (record 0022, draft): the table is built with the ladder
    /// 250 only (region); at each named level t the clusters are the components of
    /// d at most t over the registered genomes, named by the earliest member in
    /// table order. A genome refused at registration is not a member and never
    /// bridges. When two clusters join, the later name becomes an alias of the
    /// earlier one and a row is appended to the log. A name never excludes a case.
    Names {
        /// Table file (`cast cover build`).
        #[arg(long)]
        table: PathBuf,
        /// Distance matrix.
        #[arg(long)]
        matrix: PathBuf,
        /// Named levels, coarse to fine, comma separated.
        #[arg(long, default_value = "50,25,10,5")]
        levels: String,
        /// Output alias log.
        #[arg(long)]
        log: PathBuf,
        /// Take edges from every earlier genome instead of only those whose t250
        /// region is in the new genome's t250 ball (the default). Needed for the
        /// guarantee that no close pair is split: filtered d is not a metric (triangle
        /// inequality broken on about 17 to 32 percent of triples on real sets, per an
        /// independent review), so the region shortcut is measured, not proven.
        #[arg(long)]
        all_pairs: bool,
        /// Output names table (accession, region, one column per level).
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Resolve old cluster names through an alias log, forward.
    Resolve {
        /// Alias log from `cast cover names`.
        #[arg(long)]
        log: PathBuf,
        /// The level, in SNPs.
        #[arg(long)]
        level: u32,
        /// Names to resolve.
        #[arg(required = true, num_args = 1..)]
        names: Vec<String>,
    },
    /// The chain head over a table and its alias log.
    ///
    /// Two labs with the same head have the same table and the same log. The log
    /// must name the table's id; a log of another table is refused.
    Head {
        /// Table file.
        #[arg(long)]
        table: PathBuf,
        /// Alias log.
        #[arg(long)]
        log: PathBuf,
    },
    /// Compare two addresses in written or spoken form, level by level.
    ///
    /// Prints one line per level: same-cell, contained or apart. Contained is a
    /// possible link, apart is a prompt not to compare; neither says that two
    /// isolates are or are not related. A spoken form has no ball, so it can only
    /// give same-cell or apart.
    Relate {
        /// First address, for example 3.17.52-4~3:50,51.
        a: String,
        /// Second address.
        b: String,
        /// Number of levels in the table's ladder.
        #[arg(long, default_value_t = 7)]
        levels: usize,
    },
}

#[derive(Subcommand)]
enum FedCommand {
    /// Make the signing key of a lab and print its public key, for the trust
    /// list of the labs that will read its entries.
    Keygen {
        /// New key file. Never written over an existing file. Keep it private.
        #[arg(short, long, value_name = "FILE")]
        output: PathBuf,
    },
    /// Append one signed entry for each genome of the snapshot lists to the
    /// record file of this lab. Entries already there are left as they are.
    Publish {
        #[arg(long, value_name = "FILE")]
        key: PathBuf,
        /// Snapshot lists (record 0013) of this lab's genomes.
        #[arg(long = "snapshot", value_name = "TSV", required = true, num_args = 1..)]
        snapshots: Vec<PathBuf>,
        /// Folder of mask reports, as for `cast name build`: a genome above the
        /// mixture limit is published with the flag `mixed`.
        #[arg(long, value_name = "DIR")]
        mask_reports: Option<PathBuf>,
        /// Publication time in UTC, YYYY-MM-DDTHH:MM:SSZ. It is signed.
        #[arg(long, value_name = "TIME")]
        published: String,
        /// The record file of this lab, named *.fed.jsonl.
        #[arg(long, value_name = "FILE")]
        record_file: PathBuf,
    },
    /// Verify every signature, key and chain of the record files.
    Verify {
        /// Trust list: `#cast_trust<TAB>1`, `lab<TAB>public_key`, one row per lab.
        #[arg(long, value_name = "TSV")]
        trust: PathBuf,
        /// Record files, or directories of *.fed.jsonl files.
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
    /// Verify and write the set union of the record files as one file.
    Merge {
        #[arg(long, value_name = "TSV")]
        trust: PathBuf,
        #[arg(short, long, value_name = "FILE")]
        output: PathBuf,
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
    /// Verify, merge and name: the founder table and the records that
    /// `cast name build` gives for the genomes of the union.
    Derive {
        #[arg(long, value_name = "SPECIES")]
        species: String,
        #[arg(long, value_name = "TSV")]
        trust: PathBuf,
        /// Folders of <accession>.castp profiles, one per node. A profile is
        /// used only if its hash is the signed one.
        #[arg(long = "profiles", value_name = "DIR", required = true)]
        profiles: Vec<PathBuf>,
        /// Founder table to write.
        #[arg(short, long, value_name = "FILE")]
        output: PathBuf,
        #[arg(long, value_name = "JSONL")]
        records: PathBuf,
        /// Records of an earlier derivation. Refuse if any of its names would
        /// change.
        #[arg(long, value_name = "JSONL")]
        frozen: Option<PathBuf>,
        /// As for `cast name build`. Nodes must agree on it to get one table.
        #[arg(long)]
        min_n_guard: bool,
        #[arg(long, default_value_t = 1, value_name = "N")]
        threads: u32,
        /// Most profiles held in memory at once (as for `cast name build`).
        #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(2..))]
        max_profiles_in_memory: Option<u64>,
        #[arg(required = true)]
        paths: Vec<PathBuf>,
    },
}

#[derive(Subcommand)]
enum NameCommand {
    /// Name every genome of a sequence of snapshots under the leader rule (SPEC 7.3).
    ///
    /// Genomes are taken in order of snapshot, then INSDC first-public date, then
    /// accession. At each level (250, 100, 50, 25, 10, 5, 2, 0 SNPs) a genome
    /// joins the earliest founder within t SNPs (filtered d) inside its cluster at
    /// the next coarser level, if they share at least 90% of the smaller profile's
    /// sites; otherwise it founds a cluster there and at every finer level. Writes
    /// the founder table and one record (JSON line) per genome of the given
    /// snapshots. With --previous (and --previous-records), the table grows and
    /// no earlier record changes. Each record lists, at each level, every
    /// earlier genome within t (issue 64).
    ///
    /// Cost: each genome is compared with every earlier genome of the
    /// species, so a run over G genomes makes G(G-1)/2 comparisons between
    /// genomes, plus one for each new genome with itself, whatever the limit
    /// on memory. A record lists up to all earlier
    /// genomes at each level, so its size grows with G, and the size of all
    /// records together with G^2. All records are held in memory until they
    /// are written. For the profiles in memory, see --max-profiles-in-memory.
    Build {
        /// Species code (SPEC 7.5), for example SAL.
        #[arg(long)]
        species: String,
        /// Snapshot lists (record 0013), in their published order.
        #[arg(long, required = true, num_args = 1..)]
        snapshots: Vec<PathBuf>,
        /// Founder table of the earlier snapshots, to add the new ones to it.
        #[arg(long, requires = "previous_records")]
        previous: Option<PathBuf>,
        /// Records of every run up to --previous (all of them): the lists of
        /// genomes within t need every earlier genome, also those that found
        /// nowhere and so are not in the table (issue 64).
        #[arg(long, requires = "previous", num_args = 1..)]
        previous_records: Vec<PathBuf>,
        /// Folder of profiles named <accession>.castp, for every genome of the
        /// snapshots and every genome of --previous-records (founders and
        /// genomes that found nowhere).
        #[arg(long)]
        profiles: PathBuf,
        /// Output founder table.
        #[arg(short, long)]
        output: PathBuf,
        /// Output records, one JSON object per line.
        #[arg(long)]
        records: PathBuf,
        /// Also print the spoken form of each numbered level of each label
        /// (SPEC 7.5), as lines spoken<TAB>accession<TAB>form after the counts.
        #[arg(long)]
        spoken: bool,
        /// Threads for the distances. The output is the same for every count.
        #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u16).range(1..))]
        threads: u16,
        /// Hold at most N profiles in memory at once (N is a count of
        /// profiles, 2 or more; issue 71). The output is the same for every N.
        /// There is no default limit: without this option the run holds all
        /// new profiles at once, so a large run must give it. The run first
        /// reads each new profile once to check its hash. Then it names the
        /// genomes in blocks of N - 1: it reads the profiles of a block, then
        /// reads the earlier genomes in windows of the places the block leaves
        /// free, and compares each with the whole block. Memory: N profiles of
        /// 32 bytes per site each, plus the working memory of the profile that
        /// is read and of each comparison that runs (one per thread; one
        /// comparison needs less than one profile of working memory, see SPEC
        /// 7.9), the distances of one block and all records. Threads above the
        /// pairs of one step (block times window, or the pairs inside a block)
        /// do not help; with N = 2 the run compares one pair at a time. Time:
        /// G(G-1)/2 comparisons for G genomes, plus one for each new genome
        /// with itself, whatever N. For M new genomes after P earlier ones,
        /// with b = N - 1 and B = ceil(M / b) blocks, a run reads
        /// 2 M + B P + b B (B - 1) / 2 profiles, and each read checks the
        /// profile hash again.
        #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(2..))]
        max_profiles_in_memory: Option<u64>,
        /// Minimum shared-site guard (record 0018 draft): a genome whose best
        /// shared-site count with the genomes named before it is under half the
        /// species median n (data/min_n.tsv) gets the flag low-n: it keeps a
        /// label, founds no cluster and bridges no two clusters. The first genome
        /// of a species has no reference set and is not flagged. Refused for a
        /// species with no value.
        #[arg(long)]
        min_n_guard: bool,
        /// Folder of mask reports of `cast mask` (record 0017, issue 85), one
        /// per genome of the snapshots, named <accession>.mask.tsv (as
        /// profiles are <accession>.castp). Every genome of the snapshots must
        /// have one; the run refuses and lists the missing ones. The flag is
        /// made again from the report's bases, mixed_positions and
        /// positions_tested against the mixture limit that the spec version
        /// fixes for the species (SAL 75 per Mb); the report's flag and
        /// mixture_limit columns are not used (a warning says when its flag
        /// differs). Refused while the species has no limit. A genome above
        /// the limit, or with fewer than half of its bases tested, gets
        /// "flags":["mixed"] in its record: it never founds a
        /// cluster (where it would, its label stops at the last level it
        /// joined; its record keeps the lists at every level, with a null
        /// founder below the cut) and the merged view never joins two
        /// clusters through it. A report of another spec version is refused.
        /// The genomes of --previous-records keep the flags their records hold;
        /// their reports are not read again. Prints mask_reports (reports
        /// read) and mixed (genomes flagged) after the counts. Warns on stderr
        /// about each *.mask.tsv in the folder that matches no genome of the
        /// snapshots (a misnamed report is not used).
        #[arg(long, value_name = "DIR")]
        mask_reports: Option<PathBuf>,
    },
    /// Label private isolates against a founder table (SPEC 7.3 steps 2 and 3).
    ///
    /// Each profile is named against the founders of the table only, with the
    /// leader rule of `cast name build`. A private isolate never founds a
    /// cluster and never changes the table. Where it would found one, its label
    /// ends with a provisional part P-<LABCODE>-<counter>-<hash> (SPEC 7.5): the
    /// counter is taken from --counter in the order the profiles are given, and
    /// <hash> is the first 4 hex digits of the profile hash. Without
    /// --lab and --counter, an isolate that needs a provisional part is refused
    /// and nothing is written. Writes one record (JSON line) per profile, in
    /// the order given; its accession is the profile file stem. Each record
    /// lists, at each level joined, every public genome of --records within t.
    Assign {
        /// Founder table (record 0013), for example the latest published one.
        #[arg(long)]
        table: PathBuf,
        /// Folder of the profiles of every public genome in --records (founders
        /// and genomes that found nowhere), named <accession>.castp. Since
        /// issue 64, a lab that names private isolates needs the founder table,
        /// all published records and the profiles of every public genome, not
        /// only of the founders.
        #[arg(long)]
        founders: PathBuf,
        /// The published records of the runs that made the table (all of
        /// them): they name every public genome, for the lists of genomes
        /// within t (issue 64).
        #[arg(long, required = true, num_args = 1..)]
        records: Vec<PathBuf>,
        /// Lab code for provisional parts: ASCII letters and digits.
        #[arg(long, requires = "counter")]
        lab: Option<String>,
        /// Counter file kept by the lab: one line with the next number (1 or
        /// more). Read, used and written back with the next unused number.
        /// <counter>.lock is held for the run; a second run refuses meanwhile.
        #[arg(long, requires = "lab")]
        counter: Option<PathBuf>,
        /// Read platform written into the records (not checked). Without it the
        /// records hold null.
        #[arg(long)]
        read_platform: Option<String>,
        /// The isolates have ONT reads only: each record carries the flag
        /// ont-only (SPEC 7.2), because ONT consensus errors that pass the mask
        /// enter d.
        #[arg(long)]
        ont_only: bool,
        /// Output records, one JSON object per line.
        #[arg(short, long)]
        output: PathBuf,
        /// Threads for the distances. The output is the same for every count.
        #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u16).range(1..))]
        threads: u16,
        /// Hold at most N profiles in memory at once (N is a count of
        /// profiles, 2 or more; issue 71). The output is the same for every N.
        /// There is no default limit: without this option the run holds all
        /// isolates at once. The run names the isolates in blocks of N - 1,
        /// and reads the public genomes in windows of the places the block
        /// leaves free, once for each block. Memory: N profiles of 32 bytes per
        /// site each, plus the working memory of the profile that is read and
        /// of each comparison that runs (one per thread; one comparison needs
        /// less than one profile of working memory, see SPEC 7.9), the
        /// distances of one block and all records. Threads above the pairs of
        /// one step (isolates of the block times window) do not help. Time:
        /// each isolate is compared with every public genome, whatever N. For
        /// K isolates and P public genomes, with B = ceil(K / (N - 1)) blocks,
        /// a run reads 2 K + B P profiles: it reads each isolate once for the
        /// checks before any distance, and again in its block.
        #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(2..))]
        max_profiles_in_memory: Option<u64>,
        /// Minimum shared-site guard (record 0018 draft): an isolate whose best
        /// shared-site count with any public genome is under half the species
        /// median n (data/min_n.tsv) carries the flag low-n in its record. It
        /// stays named, founds nothing and bridges no two clusters; d and n are
        /// unchanged. Refused for a species with no value.
        #[arg(long)]
        min_n_guard: bool,
        /// Folder of mask reports of `cast mask` (record 0017, issue 85), one
        /// per isolate, named <stem>.mask.tsv, where <stem> is the profile file
        /// stem (the isolate's name in its record). Every isolate must have
        /// one; the run refuses and lists the missing ones. The flag is made
        /// again from the report's counts against the mixture limit that the
        /// spec version fixes for the species of the table, as for
        /// `cast name build --mask-reports`; refused while the species has no
        /// limit. An isolate above the limit, or with fewer than half of its
        /// bases tested, gets "mixed" in its flags; the
        /// merged view never joins two clusters through it. Its label is made
        /// as without the flag (a private isolate never founds; where it would,
        /// its label keeps the provisional part). A report of another spec
        /// version is refused. The public genomes of --records keep the flags
        /// their records hold; their reports are not read. Prints mask_reports
        /// and mixed after the counts. Warns on stderr about each *.mask.tsv
        /// in the folder that matches no isolate given.
        #[arg(long, value_name = "DIR")]
        mask_reports: Option<PathBuf>,
        /// Profiles of the private isolates (.castp).
        #[arg(required = true, num_args = 1..)]
        profiles: Vec<PathBuf>,
    },
    /// Merged view through bridging genomes (issue 64): merge only, never rename.
    ///
    /// At each level, joins the cluster of each genome with the cluster of
    /// every earlier genome within t listed in its record (union-find). A
    /// cluster is named by its founder and its number at that level; a group by
    /// its earliest founder in the order key. Labels do not change. Writes one
    /// row per founder per level: t, founder, number, group, group_number,
    /// bridge_joins (the bridge joins the cluster is one side of). With
    /// --groups and --joins, also writes a chaining report: per group, the
    /// clusters, the genomes and the longest chain (joins on a shortest path
    /// between two clusters, counted in joins, not SNPs); per join, the links
    /// that hold it, the genomes on each side of those links, "bridge" if one
    /// side has exactly one genome, and bridge_genomes (that genome, or both
    /// if both sides have one). A bridge needs a direct comparison of reads
    /// before an outbreak call (SPEC 7.9). The output does not depend on the
    /// order of the records. Records of `cast name assign` may be given too.
    /// Prints the number of genomes listed in a within_t list without a record
    /// of their own (listed_without_record): above 0, the records are not
    /// complete.
    Merged {
        /// Founder table (record 0013) that holds every founder the records name.
        #[arg(long)]
        table: PathBuf,
        /// Records files (JSON lines) of `cast name build` or `cast name assign`.
        #[arg(long, required = true, num_args = 1..)]
        records: Vec<PathBuf>,
        /// Output merged view (TSV).
        #[arg(short, long)]
        output: PathBuf,
        /// Chaining report per group (TSV): clusters, genomes, longest chain.
        #[arg(long)]
        groups: Option<PathBuf>,
        /// Chaining report per join of two clusters (TSV): links, bridge.
        #[arg(long)]
        joins: Option<PathBuf>,
    },
    /// Triangle check of the single-linkage groups (SPEC 7.10, record 0024).
    ///
    /// A merged group is single linkage, so two genomes A and C can sit in it
    /// through a chain (A, B, ..., C) while the direct d(A, C) is above t. For
    /// every such pair this reports the direct d, the sum of the link d along
    /// the chain, v = d - sum (positive: the triangle is broken), the cap U (the
    /// A to C differences that no link of the chain reports, because a chain
    /// genome lacks the site or the recombination filter removed it from every
    /// link that differs there) and the slack U - v. v is never above U. A pair
    /// is `hidden` when d - U <= t (only sites the chain cannot see put the pair
    /// above t) and `drift` when d - U > t (the visible differences alone are
    /// above t: real chaining). A group carries a flag when it holds such a pair.
    ///
    /// The cap needs the identifiers of the kept differences of the direct pair
    /// and of every link: give the profiles (--profiles) or the diffs files of
    /// `cast name diffs` that other labs share (--diffs). Without them the cap
    /// is NA and the pair is `unchecked`; with --pairs (a, c, d_filtered,
    /// n_filtered) and --hole-rate the report gives est_hidden = hole_rate * d,
    /// an estimate and not a bound. For a chain of two links and the profile of
    /// the middle genome, b_lacks is the number of A to C differences at sites
    /// the middle genome lacks, and filter_term the rest of U.
    Triangle {
        /// Founder table (record 0013).
        #[arg(long)]
        table: PathBuf,
        /// Records files (JSON lines) of `cast name build` or `cast name assign`.
        #[arg(long, required = true, num_args = 1..)]
        records: Vec<PathBuf>,
        /// Folder of <accession>.castp: the kept differences of every pair of a
        /// group are computed here.
        #[arg(long)]
        profiles: Option<PathBuf>,
        /// Diffs files, or folders of *.diffs files, from `cast name diffs`.
        #[arg(long, num_args = 1..)]
        diffs: Vec<PathBuf>,
        /// Direct comparisons without identifiers (TSV: a, c, d_filtered, n_filtered).
        #[arg(long)]
        pairs: Option<PathBuf>,
        /// Levels, comma separated, from the ladder 250,100,50,25,10,5,2,0.
        #[arg(long, default_value = "10,5,2")]
        levels: String,
        /// Share of the A to C differences that the middle genome cannot see,
        /// for the est_hidden column. It depends on species and lineage (0.07 to
        /// 0.57 in the four sets of the lemma): an estimate, never a bound.
        #[arg(long)]
        hole_rate: Option<f64>,
        /// Threads for the comparisons. The output is the same for every count.
        #[arg(long, default_value_t = 4)]
        threads: usize,
        /// Profiles per tile held in memory (two tiles at a time).
        #[arg(long, default_value_t = 32)]
        tile: usize,
        /// A group above this many genomes is listed as skipped, not checked.
        #[arg(long, default_value_t = 1000)]
        max_group: usize,
        /// Output: one row per pair above t (TSV).
        #[arg(short, long)]
        output: PathBuf,
        /// Output: one row per group (TSV).
        #[arg(long)]
        groups: PathBuf,
    },
    /// Write the kept differences of two profiles (SPEC 7.10), for another lab's
    /// triangle check. The file holds the spec version, both accessions and
    /// profile hashes, d and n, and one identifier per difference. An
    /// identifier is the two 15-base flanks of the site: the file shows the
    /// sequence around each difference and nothing else of the genomes.
    Diffs {
        /// First profile (<accession>.castp; the accession is the file stem).
        a: PathBuf,
        /// Second profile.
        b: PathBuf,
        /// Output file (name it <a>__<c>.diffs, accessions in order).
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Outbreak candidates at a level (issue 86): which genomes are candidates
    /// for the same outbreak as this isolate, or as the cluster of this label?
    ///
    /// A genome B is a candidate for isolate A at level t when A and B have the
    /// same founder at t (same_cluster); or B is in the within_t list of A's
    /// record at t, or A is in B's (listed_within_t); or B is in A's merged
    /// group at t (merged_group), as `cast name merged` makes it: no join
    /// through a genome flagged mixed. Each genome is given once per level,
    /// with the first of these relations that holds, and with d and n from the
    /// record that lists the pair (NA where no record lists it). A
    /// merged_group row gives the genomes that hold the joins on a shortest
    /// path from the query's cluster, two per join (near side, far side).
    ///
    /// Every row is a candidate only (SPEC 7.7). A genome that is not in the
    /// output carries no claim: nothing is ruled out. Confirm a candidate by a
    /// direct d after a private exchange.
    ///
    /// A label (full, or cut, without a provisional part; free text after a
    /// space is not used) names one cluster at each level it numbers, and at
    /// each coarser level through the founder table. The query gives its
    /// members (same_cluster), every genome outside it that a list pairs with
    /// a member (listed_within_t, with d of that pair and the member in path;
    /// this finds a flagged genome that has no cluster) and its merged group.
    /// A level finer than the label is listed in the header line
    /// #levels_not_answered. A private isolate at a level where it would
    /// found has no list there; its candidates there are the genomes of its
    /// finest list within t.
    ///
    /// Not searched (the header says so): pairs that share under 90% of the
    /// smaller profile's sites (in no list, SPEC 7.3), pairs of private
    /// isolates of two labs, and genomes without records. A same_cluster or
    /// merged_group row with d NA can be more than t apart (SPEC 7.9). Writes
    /// a TSV (magic line #cast_query<TAB>1). The output does not depend on the
    /// order of the records.
    Query {
        /// Founder table (record 0013) that holds every founder the records name.
        #[arg(long)]
        table: PathBuf,
        /// Records files (JSON lines) of `cast name build` or `cast name
        /// assign`: all the published records of the runs that made the
        /// table, plus any private records.
        #[arg(long, required = true, num_args = 1..)]
        records: Vec<PathBuf>,
        /// The genome asked about: an accession with a record (for a private
        /// isolate, its profile file stem).
        #[arg(long, conflicts_with = "label", required_unless_present = "label")]
        accession: Option<String>,
        /// The cluster asked about: a label such as TST1-L1:3.3.3.
        #[arg(long)]
        label: Option<String>,
        /// Levels, comma separated, from the ladder 250,100,50,25,10,5,2,0
        /// (spec issue 81, open question 2: t5 and t2 by default).
        #[arg(long, default_value = "5,2")]
        levels: String,
        /// Output (TSV).
        #[arg(short, long)]
        output: PathBuf,
    },
    /// Carry every label from spec major version v1 to v2 (record 0014).
    ///
    /// Reads the v1 founder table and every v1 record (the only input across
    /// the versions), the v2 profile <accession>.castp of every genome the
    /// records name, and a band file (magic line #cast_band<TAB>1; columns t,
    /// h_t, pairs, percentile; one row per level, coarse to fine). A profile
    /// of any version other than v2 is refused, so no v1 profile is compared
    /// with a v2 profile. Genomes are taken in the v1 order. At each level a
    /// v1 founder founds again (never demoted); another genome keeps its v1
    /// founder while that founder is in its v2 parent cluster and within
    /// t + h_t SNPs under v2 (filtered d); otherwise it looks again with
    /// strict t (and the 90% rule on n), and founds if none passes. Founders
    /// keep their numbers; a new founder gets the next free number at its
    /// level. A genome flagged mixed founds nowhere; the flag is carried from
    /// its v1 record (no v2 mask report is read). Writes the
    /// v2 founder table (layout 2, with number columns, when the numbers do
    /// not follow the row order), the v2 records, and the map of every genome
    /// whose numbers changed (the spec major in the label always changes and
    /// is not counted). A released build knows no earlier spec version yet,
    /// so it refuses every migration.
    Migrate {
        /// Founder table of v1 (record 0013).
        #[arg(long)]
        old_table: PathBuf,
        /// Every records file (JSON lines) of the runs that made the v1 table.
        #[arg(long, required = true, num_args = 1..)]
        old_records: Vec<PathBuf>,
        /// Folder of v2 profiles, <accession>.castp, one per genome of the records.
        #[arg(long)]
        profiles: PathBuf,
        /// Band file: h_t in SNPs at each level (record 0014 step 6).
        #[arg(
            long,
            required_unless_present = "calibrate",
            conflicts_with = "calibrate"
        )]
        band: Option<PathBuf>,
        /// Measure the band from the data instead of reading it: h_t at each
        /// level is the 99th percentile (nearest rank), at least 1 SNP, of the
        /// change in filtered d from v1 (the records) to v2 (the profiles) over
        /// the pairs of a genome and its v1 founder at that level whose v1 d
        /// is above t/2 (any d at t0), founders excluded (record 0014 step 6).
        #[arg(long)]
        calibrate: bool,
        /// Output (with --calibrate): the measured band, as a band file with
        /// the number of pairs behind each level, to publish with the release.
        #[arg(long, requires = "calibrate")]
        band_out: Option<PathBuf>,
        /// Output: the churn report and the release gate (record 0014 step 7).
        /// One row per level (kept, moved, fraction moved), a row for t250 to
        /// t5 (each genome once), then `gate<TAB>pass` or `gate<TAB>fail<TAB>
        /// <fraction>`. The gate fails when more than 1% of the genomes with a
        /// label down to t5 moved; then cast exits with code 3, after every
        /// output is written.
        #[arg(long)]
        churn: Option<PathBuf>,
        /// Output: v2 founder table.
        #[arg(long)]
        out_table: PathBuf,
        /// Output: v2 records (JSON lines), in the v1 order.
        #[arg(long)]
        out_records: PathBuf,
        /// Output: old-to-new label map (TSV, magic line #cast_label_map<TAB>1).
        #[arg(long)]
        map: PathBuf,
        /// Threads for the distances. The output is the same for every count.
        #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u16).range(1..))]
        threads: u16,
        /// Most profiles held in memory at once (as for `cast name build`).
        #[arg(long, value_name = "N", value_parser = clap::value_parser!(u64).range(2..))]
        max_profiles_in_memory: Option<u64>,
    },
    /// Check spoken labels such as "SAL1 t5 140022-4" (SPEC 7.5).
    ///
    /// A spoken label names one level of a label: species code and spec major
    /// version, the level, and the species-wide number of the cluster at that
    /// level, with a Damm check digit after the `-` over the place of the level
    /// (t50 = 0 to t0 = 5) and the number. A wrong check digit (a misheard
    /// level, one misheard digit, or two neighbouring digits swapped) is refused;
    /// some other errors, such as a dropped digit, can pass. A spec major
    /// version other than this cast's is refused. Prints the form, species,
    /// major version, level and number, tab separated. `cast name assign`
    /// (and `cast name build --spoken`) print the spoken forms of each label
    /// they give, as lines `spoken<TAB>accession<TAB>form`.
    Spoken {
        /// Spoken labels, each in quotes, for example "SAL1 t5 140022-4".
        #[arg(required = true, num_args = 1..)]
        forms: Vec<String>,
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

/// One line per numbered level of a label: `spoken`, the isolate, the spoken
/// form (SPEC 7.5, issue 65).
fn spoken_lines(isolate: &str, label: &str) -> Result<String> {
    let mut lines = String::new();
    for s in cast::spoken::spoken_forms(label)? {
        lines.push_str(&format!("spoken\t{isolate}\t{s}\n"));
    }
    Ok(lines)
}

/// The spoken lines of a record of `cast name build`. A genome flagged mixed
/// that joined no level from t50 down has a label with no numbered level
/// (issue 85), so it has no spoken form.
fn spoken_lines_of(r: &cast::name::Record) -> Result<String> {
    let t50 = cast::name::LADDER.iter().position(|&t| t == 50).unwrap();
    // A flagged genome has all 8 levels; the levels it joined have a founder.
    let joined = r.levels.iter().filter(|l| !l.founder.is_empty()).count();
    if r.mixed && joined <= t50 {
        return Ok(String::new());
    }
    spoken_lines(&r.accession, &r.label)
}

/// Warn on stderr about mask reports that match no genome named, and about
/// reports whose own flag differs from the flag made from the spec's limit
/// (issue 85).
fn warn_mask_reports(f: &cast::name_records::MaskFlags, what: &str) {
    for p in &f.unmatched {
        eprintln!(
            "warning: mask report {} matches no {what} of this run; it is not used",
            p.display()
        );
    }
    for (p, theirs, ours) in &f.disagree {
        eprintln!(
            "warning: mask report {} says flag {theirs:?}; with the mixture limit of this \
             spec version the flag is {ours:?}, which is used",
            p.display()
        );
    }
}

/// `--max-profiles-in-memory` as a count this machine can hold.
fn profiles_limit(n: u64) -> Result<usize> {
    usize::try_from(n).with_context(|| format!("--max-profiles-in-memory {n} is too large"))
}

fn run() -> Result<()> {
    let mut out = BufWriter::new(std::io::stdout().lock());
    match Cli::parse().command {
        Command::Profile {
            assembly,
            output,
            k,
            threads,
            masked_assembly,
        } => {
            let contigs = cast::read_assembly(&assembly)?;
            let removed = match &masked_assembly {
                Some(path) => {
                    let masked = cast::read_assembly(path)?;
                    Some(
                        cast::mask::removed_bases(&contigs, &masked)
                            .with_context(|| format!("reading the mask from {}", path.display()))?,
                    )
                }
                None => None,
            };
            let seqs: Vec<Vec<u8>> = contigs.into_iter().map(|c| c.seq).collect();
            let (profile, counts) = match &removed {
                Some(r) => cast::profile_assembly_masked(&seqs, r, k, threads as usize),
                None => cast::profile_assembly_threads(&seqs, k, threads as usize),
            }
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
            if masked_assembly.is_some() {
                writeln!(out, "removed_masked\t{}", counts.removed_masked)?;
            }
            writeln!(out, "sites\t{}", counts.sites)?;
        }
        Command::Bracket {
            profile_a,
            assembly_a,
            profile_b,
            assembly_b,
            window,
            alpha,
            min_n_guard,
        } => {
            let guard_median = match &min_n_guard {
                Some(sp) => Some(
                    cast::minn::median_n(sp)
                        .ok_or_else(|| cast::minn::MinNError::NoValue(sp.clone()))?,
                ),
                None => None,
            };
            let params = cast::FilterParams::new(
                window.unwrap_or(cast::DEFAULT_WINDOW),
                alpha.unwrap_or(cast::DEFAULT_ALPHA),
            )?;
            let pa = cast::read_profile(&profile_a)?;
            let pb = cast::read_profile(&profile_b)?;
            let seqs = |path: &PathBuf| -> Result<Vec<Vec<u8>>> {
                Ok(cast::read_assembly(path)?
                    .into_iter()
                    .map(|c| c.seq)
                    .collect())
            };
            let (sa, sb) = (seqs(&assembly_a)?, seqs(&assembly_b)?);
            let r = cast::bracket::bracket_distance(&pa, &sa, &pb, &sb, &params)
                .context("comparing with bracket alignment")?;
            writeln!(
                out,
                "spec_version\ta_hash\tb_hash\td_exact\tn_exact\td\tn\td_filtered\tn_filtered\t\
                 masked_positions\tmasked_differences\tbracket_substitutions\tindel_events\t\
                 aligned_bases\tbrackets_compared\tskipped_too_long\tskipped_length_difference\t\
                 skipped_divergent\tskipped_ambiguous_indel\tw\talpha{}",
                if guard_median.is_some() {
                    "\tlow_n"
                } else {
                    ""
                }
            )?;
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}",
                pa.spec_version(),
                pa.hash(),
                pb.hash(),
                r.exact.d,
                r.exact.n,
                r.unfiltered.d,
                r.unfiltered.n,
                r.filtered.d,
                r.filtered.n,
                r.masked_positions,
                r.masked_differences,
                r.bracket_substitutions,
                r.indel_events,
                r.aligned_bases,
                r.brackets_compared,
                r.skipped.too_long,
                r.skipped.length_difference,
                r.skipped.divergent,
                r.skipped.ambiguous_indel,
                params.window(),
                params.alpha(),
                guard_median.map_or(String::new(), |med| format!(
                    "\t{}",
                    cast::minn::is_low_n(r.exact.n, med)
                ))
            )?;
        }
        Command::Dist {
            profiles,
            recomb_filter,
            window,
            alpha,
            min_n_guard,
        } => {
            let guard_median = match &min_n_guard {
                Some(sp) => Some(
                    cast::minn::median_n(sp)
                        .ok_or_else(|| cast::minn::MinNError::NoValue(sp.clone()))?,
                ),
                None => None,
            };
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
                 d_filtered\tn_filtered\tmasked_sites\tmasked_differences\tw\talpha{}",
                if guard_median.is_some() {
                    "\tlow_n"
                } else {
                    ""
                }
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
                        "{}\t{ha}\t{hb}\t{}\t{}\t{per_mb}\t{}{}",
                        a.spec_version(),
                        c.d,
                        c.n,
                        filter.join("\t"),
                        guard_median.map_or(String::new(), |med| format!(
                            "\t{}",
                            cast::minn::is_low_n(c.n, med)
                        ))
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
        Command::Name(NameCommand::Build {
            species,
            snapshots,
            previous,
            previous_records,
            profiles,
            output,
            records,
            spoken,
            threads,
            max_profiles_in_memory,
            min_n_guard,
            mask_reports,
        }) => {
            let lists = snapshots
                .iter()
                .map(|p| cast::name::read_snapshot(p))
                .collect::<Result<Vec<_>, _>>()?;
            let previous = previous
                .map(|p| cast::name_records::read_previous(&p, &previous_records, &species))
                .transpose()?;
            // Fail before hours of work: every profile file must exist, and the
            // output folders too. Hashes are checked when each profile is read.
            let accessions = previous
                .iter()
                .flat_map(|(_, g)| g.iter().map(|r| r.accession.as_str()))
                .chain(
                    lists
                        .iter()
                        .flat_map(|l| l.genomes.iter().map(|g| g.accession.as_str())),
                );
            for acc in accessions {
                let p = profiles.join(format!("{acc}.castp"));
                if !p.is_file() {
                    anyhow::bail!("{acc}: no profile file {}", p.display());
                }
            }
            for o in [&output, &records] {
                let dir = o.parent().filter(|d| !d.as_os_str().is_empty());
                if dir.is_some_and(|d| !d.is_dir()) {
                    anyhow::bail!("{}: output folder does not exist", o.display());
                }
            }
            let load = |acc: &str| {
                cast::read_profile(&profiles.join(format!("{acc}.castp"))).map_err(|source| {
                    cast::name::NameError::Profile {
                        accession: acc.to_string(),
                        source,
                    }
                })
            };
            let res = cast::name::Resources {
                threads: threads as usize,
                max_profiles: max_profiles_in_memory.map(profiles_limit).transpose()?,
            };
            // Mask reports (issue 85): read before any distance.
            let new_accessions = lists
                .iter()
                .flat_map(|l| l.genomes.iter().map(|g| g.accession.as_str()));
            let flags = mask_reports
                .as_deref()
                .map(|dir| cast::name_records::read_mask_flags(dir, &species, new_accessions))
                .transpose()?;
            if let Some(f) = &flags {
                warn_mask_reports(f, "genome");
            }
            let mixed = flags.as_ref().map(|f| f.mixed.clone()).unwrap_or_default();
            let (table, recs) = cast::name::build_guarded(
                &species,
                previous,
                &lists,
                &mixed,
                min_n_guard,
                &load,
                res,
            )?;
            // Spoken forms before any file is written: a label they cannot read
            // stops the run with nothing on disk.
            let spoken = if spoken {
                recs.iter()
                    .map(spoken_lines_of)
                    .collect::<Result<String>>()?
            } else {
                String::new()
            };
            // Records first: the table is the state a later run builds on, so it
            // is written only when the records are on disk.
            cast::name::write_records(&records, &recs)?;
            cast::name::write_founder_table(&output, &table)?;
            writeln!(out, "genomes\t{}", recs.len())?;
            writeln!(out, "founders\t{}", table.rows.len())?;
            if let Some(f) = &flags {
                writeln!(out, "mask_reports\t{}", f.reports)?;
                writeln!(out, "mixed\t{}", f.mixed.len())?;
            }
            out.write_all(spoken.as_bytes())?;
        }
        Command::Name(NameCommand::Assign {
            table,
            founders,
            records,
            lab,
            counter,
            read_platform,
            ont_only,
            output,
            threads,
            max_profiles_in_memory,
            min_n_guard,
            mask_reports,
            profiles,
        }) => {
            let options = cast::name_assign::Options {
                table: &table,
                founders: &founders,
                records: &records,
                profiles: &profiles,
                provisional: lab.as_deref().zip(counter.as_deref()),
                read_platform: read_platform.as_deref(),
                ont_only,
                output: &output,
                threads: threads as usize,
                max_profiles: max_profiles_in_memory.map(profiles_limit).transpose()?,
                min_n_guard,
            };
            let summary =
                cast::name_assign::run_with_mask_reports(&options, mask_reports.as_deref())?;
            writeln!(out, "isolates\t{}", summary.isolates)?;
            writeln!(out, "provisional\t{}", summary.provisional)?;
            if let Some(f) = &summary.mask_reports {
                warn_mask_reports(f, "isolate");
                writeln!(out, "mask_reports\t{}", f.reports)?;
                writeln!(out, "mixed\t{}", f.mixed.len())?;
            }
            for (isolate, label) in &summary.labels {
                out.write_all(spoken_lines(isolate, label)?.as_bytes())?;
            }
        }
        Command::Mask {
            assembly,
            pileup,
            output,
            report,
            mixture_limit,
            bwa_version,
            samtools_version,
        } => {
            let s = cast::mask::run(&cast::mask::Options {
                assembly: &assembly,
                pileup: &pileup,
                output: &output,
                report: &report,
                mixture_limit_per_mb: mixture_limit,
                bwa_version: bwa_version.as_deref(),
                samtools_version: samtools_version.as_deref(),
            })?;
            let c = &s.counts;
            if c.not_in_pileup > 0 {
                eprintln!(
                    "warning: {} of {} positions are not in the pileup and were masked \
                     (no read support); a contig with no reads needs samtools mpileup -aa, \
                     and a pileup that was cut short looks the same",
                    c.not_in_pileup, c.bases
                );
            }
            writeln!(out, "bases\t{}", c.bases)?;
            writeln!(out, "masked_bases\t{}", c.masked())?;
            writeln!(out, "positions_not_in_pileup\t{}", c.not_in_pileup)?;
            writeln!(out, "positions_tested\t{}", c.tested)?;
            writeln!(out, "mixed_positions\t{}", c.mixed)?;
            writeln!(out, "flag\t{}", s.flag)?;
        }
        Command::Cover(c) => run_cover(c, &mut out)?,
        Command::Fed(c) => run_fed(c, &mut out)?,
        Command::Name(NameCommand::Spoken { forms }) => {
            for f in &forms {
                let s = cast::spoken::parse_spoken(f)?;
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}",
                    s,
                    s.species(),
                    s.major(),
                    s.t(),
                    s.number()
                )?;
            }
        }
        Command::Name(NameCommand::Migrate {
            old_table,
            old_records,
            profiles,
            band,
            calibrate,
            band_out,
            churn,
            out_table,
            out_records,
            map,
            threads,
            max_profiles_in_memory,
        }) => {
            let m = cast::name_migrate::run(&cast::name_migrate::Options {
                old_table: &old_table,
                old_records: &old_records,
                profiles: &profiles,
                band: match (&band, calibrate) {
                    (Some(b), false) => cast::name_migrate::BandSource::File(b),
                    _ => cast::name_migrate::BandSource::Calibrate,
                },
                band_out: band_out.as_deref(),
                churn: churn.as_deref(),
                out_table: &out_table,
                out_records: &out_records,
                map: &map,
                res: cast::name::Resources {
                    threads: threads as usize,
                    max_profiles: max_profiles_in_memory.map(profiles_limit).transpose()?,
                },
            })?;
            writeln!(out, "from\t{}", m.from_version)?;
            writeln!(out, "to\t{}", m.table.spec_version)?;
            writeln!(out, "genomes\t{}", m.records.len())?;
            writeln!(out, "founders\t{}", m.table.rows.len())?;
            writeln!(out, "labels_changed\t{}", m.map.len())?;
            if churn.is_some() {
                let pass = m.churn.gate_passes();
                writeln!(
                    out,
                    "gate\t{}\t{}/{}",
                    if pass { "pass" } else { "fail" },
                    m.churn.any_moved,
                    m.churn.eligible()
                )?;
                if !pass {
                    // Every output is written: exit 3 tells a script that the
                    // release gate failed (issue 88).
                    out.flush()?;
                    drop(out);
                    std::process::exit(3);
                }
            }
        }
        Command::Name(NameCommand::Query {
            table,
            records,
            accession,
            label,
            levels,
            output,
        }) => {
            let target = match (accession, label) {
                (Some(a), None) => cast::name_query::Target::Accession(a),
                (None, Some(l)) => cast::name_query::Target::Label(l),
                _ => unreachable!("clap requires exactly one of --accession and --label"),
            };
            let levels = cast::name_query::parse_levels(&levels)?;
            let q = cast::name_query::run(&cast::name_query::Options {
                table: &table,
                records: &records,
                target,
                levels,
                output: &output,
            })?;
            // Distinct candidate genomes over all levels answered.
            let candidates: std::collections::BTreeSet<&str> = q
                .rows
                .iter()
                .filter(|r| r.relation != cast::name_query::Relation::Query)
                .map(|r| r.accession.as_str())
                .collect();
            let not_answered: Vec<String> = q.not_answered.iter().map(|t| t.to_string()).collect();
            writeln!(out, "candidates\t{}", candidates.len())?;
            writeln!(
                out,
                "levels_not_answered\t{}",
                if not_answered.is_empty() {
                    "-".to_string()
                } else {
                    not_answered.join(",")
                }
            )?;
            writeln!(out, "listed_without_record\t{}", q.unrecorded)?;
            writeln!(
                out,
                "founders_without_record\t{}",
                q.founders_without_record
            )?;
            if q.founders_without_record > 0 {
                eprintln!(
                    "warning: {} founders of the table have no record in the records given: \
                     the records of a run are missing, so candidates can be missed",
                    q.founders_without_record
                );
            }
            if !not_answered.is_empty() {
                eprintln!(
                    "warning: levels {} not answered: the label is cut above them, or the \
                     private record has no level there (it would found). No candidate at \
                     these levels is not a claim that there is none",
                    not_answered.join(",")
                );
            }
            if q.unrecorded > 0 {
                eprintln!(
                    "warning: {} genomes are listed without a record of their own: the records \
                     are not complete, so a candidate can be missed",
                    q.unrecorded
                );
            }
        }
        Command::Name(NameCommand::Triangle {
            table,
            records,
            profiles,
            diffs,
            pairs,
            levels,
            hole_rate,
            threads,
            tile,
            max_group,
            output,
            groups,
        }) => {
            let levels = cast::name_query::parse_levels(&levels)?;
            if let Some(q) = hole_rate {
                anyhow::ensure!((0.0..=1.0).contains(&q), "--hole-rate is a share, 0 to 1");
            }
            let s = cast::name_triangle::run(&cast::name_triangle::Options {
                table: &table,
                records: &records,
                profiles: profiles.as_deref(),
                diffs: &diffs,
                pairs: pairs.as_deref(),
                levels,
                hole_rate,
                threads,
                tile,
                max_group,
                output: &output,
                groups: &groups,
            })?;
            writeln!(out, "pairs_over_t\t{}", s.pairs_over_t)?;
            writeln!(out, "exact\t{}", s.exact)?;
            writeln!(out, "unchecked\t{}", s.pairs_over_t - s.exact)?;
            writeln!(out, "pairs_unknown\t{}", s.pairs_unknown)?;
            writeln!(out, "bound_violations\t{}", s.bound_violations)?;
            writeln!(out, "record_mismatches\t{}", s.record_mismatches)?;
            writeln!(out, "skipped_groups\t{}", s.skipped_groups)?;
            writeln!(
                out,
                "t\tgroups\twith_pairs_over_t\twith_hidden\twith_drift_only\twith_break\tunchecked"
            )?;
            for l in &s.per_level {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    l.t,
                    l.groups,
                    l.with_pairs_over_t,
                    l.with_hidden,
                    l.with_drift_only,
                    l.with_break,
                    l.unchecked
                )?;
            }
            anyhow::ensure!(
                s.bound_violations == 0 && s.record_mismatches == 0,
                "the check failed its own tests: {} bound violations, {} record mismatches",
                s.bound_violations,
                s.record_mismatches
            );
        }
        Command::Name(NameCommand::Diffs { a, b, output }) => {
            let stem = |p: &std::path::Path| {
                p.file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default()
            };
            let (pa, pb) = (cast::read_profile(&a)?, cast::read_profile(&b)?);
            let c = cast::name_triangle::write_diffs(
                &output,
                (&stem(&a), &pa),
                (&stem(&b), &pb),
                &cast::FilterParams::default(),
            )?;
            writeln!(out, "d\t{}\nn\t{}", c.d, c.n)?;
        }
        Command::Name(NameCommand::Merged {
            table,
            records,
            output,
            groups,
            joins,
        }) => {
            let summary = cast::name_merged::run(&cast::name_merged::Options {
                table: &table,
                records: &records,
                output: &output,
                groups: groups.as_deref(),
                joins: joins.as_deref(),
            })?;
            writeln!(out, "clusters\t{}", summary.clusters)?;
            writeln!(out, "groups\t{}", summary.groups)?;
            writeln!(out, "listed_without_record\t{}", summary.unrecorded)?;
        }
    }
    out.flush()?;
    Ok(())
}

fn run_cover(c: CoverCommand, out: &mut impl Write) -> Result<()> {
    use cast::cover;
    match c {
        CoverCommand::Build {
            matrix,
            genomes,
            species,
            median_n,
            ladder,
            delta,
            output,
        } => {
            let median = match median_n.or_else(|| cast::minn::median_n(&species)) {
                Some(m) => m,
                None => anyhow::bail!(
                    "species {species:?} has no minimum-n value in data/min_n.tsv; give --median-n"
                ),
            };
            let levels: Vec<u32> = ladder
                .split(',')
                .map(|x| x.trim().parse::<u32>())
                .collect::<Result<_, _>>()
                .context("--ladder must be whole numbers separated by commas")?;
            anyhow::ensure!(
                !levels.is_empty() && levels.windows(2).all(|w| w[0] > w[1]),
                "--ladder must be strictly decreasing"
            );
            let params = cover::Params {
                levels,
                delta,
                ..cover::Params::default()
            };
            let (names, mat) = cover::read_matrix(
                &std::fs::read_to_string(&matrix)
                    .with_context(|| format!("reading {}", matrix.display()))?,
            )?;
            let gs = cover::read_genomes(
                &std::fs::read_to_string(&genomes)
                    .with_context(|| format!("reading {}", genomes.display()))?,
            )?;
            let at: std::collections::BTreeMap<&str, usize> = names
                .iter()
                .enumerate()
                .map(|(i, a)| (a.as_str(), i))
                .collect();
            for g in &gs {
                anyhow::ensure!(
                    at.contains_key(g.key.accession.as_str()),
                    "genome {} is not in the matrix",
                    g.key.accession
                );
            }
            let table =
                cover::build_ordered(&species, gs, median, |a, b| mat[at[a]][at[b]], &params)?;
            std::fs::write(&output, cover::table_text(&table, cast::SPEC_VERSION))
                .with_context(|| format!("writing {}", output.display()))?;
            writeln!(
                out,
                "table_id\t{}",
                cover::table_id(&table, cast::SPEC_VERSION)
            )?;
            writeln!(out, "genomes\t{}", table.accessions.len())?;
            writeln!(
                out,
                "refused\t{}",
                table.meta.iter().filter(|m| m.refused.is_some()).count()
            )?;
            for (li, f) in table.founders.iter().enumerate() {
                writeln!(out, "founders_t{}\t{}", params.levels[li], f.len())?;
            }
        }
        CoverCommand::Address {
            table,
            distances,
            n,
            mixed,
            median_n,
        } => {
            let (t, spec) = cover::read_table_text(
                &std::fs::read_to_string(&table)
                    .with_context(|| format!("reading {}", table.display()))?,
            )?;
            anyhow::ensure!(
                spec == cast::SPEC_VERSION,
                "the table is for spec version {spec}, this cast is {}: comparing across versions is refused",
                cast::SPEC_VERSION
            );
            let mut d: std::collections::BTreeMap<String, u32> = Default::default();
            for l in std::fs::read_to_string(&distances)
                .with_context(|| format!("reading {}", distances.display()))?
                .lines()
                .filter(|l| !l.is_empty())
            {
                let (a, v) = l
                    .split_once('\t')
                    .with_context(|| format!("distance line {l:?}: expected accession<TAB>d"))?;
                d.insert(
                    a.to_string(),
                    v.parse().with_context(|| format!("distance line {l:?}"))?,
                );
            }
            let mut founders: Vec<usize> = t.founders.iter().flatten().copied().collect();
            founders.sort_unstable();
            founders.dedup();
            for &f in &founders {
                anyhow::ensure!(
                    d.contains_key(&t.accessions[f]),
                    "no distance given for founder {}",
                    t.accessions[f]
                );
            }
            let a = t.address_query(|x| d[&t.accessions[x]]);
            writeln!(out, "address\t{}", cover::render(&t, &a))?;
            writeln!(out, "spoken\t{}", cover::render_spoken(&t, &a))?;
            let prov: Vec<String> = a
                .primary
                .iter()
                .enumerate()
                .filter(|(_, p)| p.is_none())
                .map(|(li, _)| format!("t{}", t.params.levels[li]))
                .collect();
            writeln!(
                out,
                "provisional\t{}",
                if prov.is_empty() {
                    "-".into()
                } else {
                    prov.join(",")
                }
            )?;
            if let Some(n) = n {
                let median = median_n
                    .or_else(|| cast::minn::median_n(&t.species))
                    .with_context(|| {
                        format!(
                            "species {:?} has no minimum-n value; give --median-n",
                            t.species
                        )
                    })?;
                match t.params.registration(n, median, mixed) {
                    Ok(()) => writeln!(out, "registration\tok")?,
                    Err(r) => writeln!(out, "registration\trefused\t{r:?}")?,
                }
            }
        }
        CoverCommand::Names {
            table,
            matrix,
            levels,
            log,
            all_pairs,
            output,
        } => {
            use cast::cluster;
            let (t, spec) = read_cover_table(&table)?;
            let lv: Vec<u32> = levels
                .split(',')
                .map(|x| x.trim().parse::<u32>())
                .collect::<Result<_, _>>()
                .context("--levels must be whole numbers separated by commas")?;
            anyhow::ensure!(
                !lv.is_empty() && lv.windows(2).all(|w| w[0] > w[1]),
                "--levels must be strictly decreasing"
            );
            anyhow::ensure!(
                lv.iter().all(|l| cluster::NAMED_LEVELS.contains(l)),
                "--levels must be among the named levels {:?}",
                cluster::NAMED_LEVELS
            );
            let (names, mat) = cover::read_matrix(
                &std::fs::read_to_string(&matrix)
                    .with_context(|| format!("reading {}", matrix.display()))?,
            )?;
            let at: std::collections::BTreeMap<&str, usize> = names
                .iter()
                .enumerate()
                .map(|(i, a)| (a.as_str(), i))
                .collect();
            for a in &t.accessions {
                anyhow::ensure!(
                    at.contains_key(a.as_str()),
                    "genome {a} is not in the matrix"
                );
            }
            let dist = |a: &str, b: &str| mat[at[a]][at[b]];
            let (n, cost) = if all_pairs || t.params.levels.is_empty() {
                (cluster::cluster_table(&t, &lv, dist), None)
            } else {
                let (n, c) = cluster::cluster_table_by_region(&t, &lv, dist);
                (n, Some(c))
            };
            if let Some(c) = cost {
                eprintln!(
                    "edges: {} exact distances computed, {} of {} earlier pairs skipped (region not in the ball)",
                    c.computed, c.skipped, c.all_pairs
                );
            }
            let id = cover::table_id(&t, &spec);
            std::fs::write(&log, cluster::log_text(&n.log, &spec, &id))
                .with_context(|| format!("writing {}", log.display()))?;
            let mut s = format!(
                "#cast_cover_names\t1\nspec_version\t{spec}\ntable_id\t{id}\nhead\t{}\nlevels\t{}\n",
                cluster::head(&id, &n.log),
                levels
            );
            s.push_str("accession\tregion");
            for l in &lv {
                s.push_str(&format!("\tt{l}"));
            }
            s.push('\n');
            for (g, a) in t.accessions.iter().enumerate() {
                if t.meta[g].refused.is_some() {
                    continue;
                }
                s.push_str(a);
                s.push('\t');
                match t.primary.first().and_then(|p| p[g]) {
                    Some(x) => s.push_str(&t.accessions[x]),
                    None => s.push('-'),
                }
                for li in 0..lv.len() {
                    s.push('\t');
                    s.push_str(n.name_of(li, a).unwrap_or("-"));
                }
                s.push('\n');
            }
            std::fs::write(&output, s).with_context(|| format!("writing {}", output.display()))?;
            writeln!(out, "table_id\t{id}")?;
            writeln!(out, "head\t{}", cluster::head(&id, &n.log))?;
            writeln!(out, "alias_rows\t{}", n.log.len())?;
            for (li, l) in lv.iter().enumerate() {
                writeln!(out, "clusters_t{l}\t{}", n.cluster_count(li))?;
            }
        }
        CoverCommand::Resolve { log, level, names } => {
            let (rows, _, _) = cast::cluster::read_log_text(
                &std::fs::read_to_string(&log)
                    .with_context(|| format!("reading {}", log.display()))?,
            )?;
            for n in &names {
                writeln!(out, "{n}\t{}", cast::cluster::resolve(&rows, level, n))?;
            }
        }
        CoverCommand::Head { table, log } => {
            let (t, spec) = read_cover_table(&table)?;
            let (rows, lspec, tid) = cast::cluster::read_log_text(
                &std::fs::read_to_string(&log)
                    .with_context(|| format!("reading {}", log.display()))?,
            )?;
            let id = cover::table_id(&t, &spec);
            anyhow::ensure!(
                tid == id && lspec == spec,
                "the log is for table {tid} ({lspec}), not for {id} ({spec})"
            );
            cast::cluster::check_log(&t, &rows)?;
            writeln!(out, "table_id\t{id}")?;
            writeln!(out, "alias_rows\t{}", rows.len())?;
            writeln!(out, "head\t{}", cast::cluster::head(&id, &rows))?;
        }
        CoverCommand::Id { table } => {
            let (t, spec) = read_cover_table(&table)?;
            let ch = cover::chain(&t, &spec);
            writeln!(out, "table_id\t{}", ch.last().map_or("", |x| x.1.as_str()))?;
            writeln!(out, "spec_version\t{spec}")?;
            for (snap, h) in &ch {
                writeln!(out, "snapshot\t{snap}\t{h}")?;
            }
        }
        CoverCommand::Verify { a, b } => {
            let load = |p: &PathBuf, out: &mut dyn Write| -> Result<(cast::cover::Table, String)> {
                if p.is_dir() {
                    let r = cast::cover_bundle::verify_bundle(p)?;
                    writeln!(out, "bundle\t{}", p.display())?;
                    if let (Some(h), Some(n)) = (&r.head, r.log_rows) {
                        writeln!(out, "log_rows\t{n}")?;
                        writeln!(out, "head\t{h}")?;
                    }
                    writeln!(out, "founders\t{}", r.founders)?;
                    writeln!(out, "profiles_checked\t{}", r.profiles_checked)?;
                    writeln!(
                        out,
                        "signature\t{}",
                        match r.signature {
                            cast::cover_bundle::Signature::Absent => "absent",
                            cast::cover_bundle::Signature::PresentNotVerified =>
                                "present, not verified (no scheme is fixed)",
                        }
                    )?;
                    for pr in &r.problems {
                        writeln!(out, "problem\t{pr}")?;
                    }
                    anyhow::ensure!(
                        r.integrity_ok(),
                        "the bundle {} failed {} check(s)",
                        p.display(),
                        r.problems.len()
                    );
                    writeln!(out, "bundle_result\tintegrity_ok")?;
                    writeln!(
                        out,
                        "authenticated\tno (the parts agree; who made the bundle is not checked)"
                    )?;
                    read_cover_table(&p.join("table.tsv"))
                } else {
                    read_cover_table(p)
                }
            };
            let (ta, sa) = load(&a, out)?;
            let Some(b) = b else {
                anyhow::ensure!(
                    a.is_dir(),
                    "give two tables to compare, or one bundle directory"
                );
                return Ok(());
            };
            let (tb, sb) = load(&b, out)?;
            anyhow::ensure!(
                ta.chain_version == tb.chain_version,
                "the tables have chain versions {} and {}: their ids cannot be compared, rebuild \
                 the older one",
                ta.chain_version,
                tb.chain_version
            );
            let (ca, cb) = (cast::cover::chain(&ta, &sa), cast::cover::chain(&tb, &sb));
            let r = cast::cover::compare_chains(&ca, &cb);
            let word = match r.relation {
                cast::cover::ChainRelation::Identical => "identical",
                cast::cover::ChainRelation::ABehind => "a-behind",
                cast::cover::ChainRelation::BBehind => "b-behind",
                cast::cover::ChainRelation::Differ => "differ",
            };
            writeln!(out, "result\t{word}")?;
            if let Some((i, sna, snb)) = r.first_diff {
                writeln!(out, "first_differing_snapshot_index\t{i}")?;
                writeln!(out, "snapshot_a\t{sna}")?;
                writeln!(out, "snapshot_b\t{snb}")?;
            }
            writeln!(out, "comparisons\t{}", r.comparisons)?;
        }
        CoverCommand::Bundle {
            table,
            profiles,
            log,
            output,
        } => {
            let text = std::fs::read_to_string(&table)
                .with_context(|| format!("reading {}", table.display()))?;
            let ltext = match &log {
                Some(l) => Some(
                    std::fs::read_to_string(l)
                        .with_context(|| format!("reading {}", l.display()))?,
                ),
                None => None,
            };
            let n = cast::cover_bundle::make_bundle_with_log(
                &text,
                ltext.as_deref(),
                &profiles,
                &output,
            )?;
            let r = cast::cover_bundle::verify_bundle(&output)?;
            anyhow::ensure!(
                r.integrity_ok(),
                "the bundle just written fails its own check: {:?}",
                r.problems
            );
            writeln!(out, "table_id\t{}", r.table_id)?;
            writeln!(out, "founder_profiles\t{n}")?;
            if let (Some(h), Some(r)) = (&r.head, r.log_rows) {
                writeln!(out, "log_rows\t{r}")?;
                writeln!(out, "head\t{h}")?;
            }
        }
        CoverCommand::Rebuild {
            table,
            from_snapshot,
            matrix,
            genomes,
            median_n,
            output,
        } => {
            let (old, spec) = read_cover_table(&table)?;
            let median = median_n
                .or_else(|| cast::minn::median_n(&old.species))
                .with_context(|| {
                    format!(
                        "species {:?} has no minimum-n value; give --median-n",
                        old.species
                    )
                })?;
            let (names, mat) = cover::read_matrix(
                &std::fs::read_to_string(&matrix)
                    .with_context(|| format!("reading {}", matrix.display()))?,
            )?;
            let gs = cover::read_genomes(
                &std::fs::read_to_string(&genomes)
                    .with_context(|| format!("reading {}", genomes.display()))?,
            )?;
            let at: std::collections::BTreeMap<&str, usize> = names
                .iter()
                .enumerate()
                .map(|(i, a)| (a.as_str(), i))
                .collect();
            for g in &gs {
                anyhow::ensure!(
                    at.contains_key(g.key.accession.as_str()),
                    "genome {} is not in the matrix",
                    g.key.accession
                );
            }
            let (new, kept) =
                cover::rebuild_tail(&old, from_snapshot, gs, median, |a, b| mat[at[a]][at[b]])?;
            std::fs::write(&output, cover::table_text(&new, &spec))
                .with_context(|| format!("writing {}", output.display()))?;
            writeln!(out, "table_id\t{}", cover::table_id(&new, &spec))?;
            writeln!(out, "kept\t{kept}")?;
            writeln!(out, "rebuilt\t{}", new.accessions.len() - kept)?;
        }
        CoverCommand::Relate { a, b, levels } => {
            let (pa, pb) = (cover::parse(&a, levels)?, cover::parse(&b, levels)?);
            let rels = cover::relate_text(&pa, &pb);
            for (li, r) in rels.iter().enumerate() {
                let w = match r {
                    cover::Rel::SameCell => "same-cell",
                    cover::Rel::Contained => "contained",
                    cover::Rel::Apart => "apart",
                };
                writeln!(out, "level{}\t{w}", li + 1)?;
            }
            writeln!(out, "shared_prefix\t{}", cover::shared_prefix_len(&pa, &pb))?;
        }
    }
    Ok(())
}

fn read_cover_table(path: &std::path::Path) -> Result<(cast::cover::Table, String)> {
    Ok(cast::cover::read_table_text(
        &std::fs::read_to_string(path).with_context(|| format!("reading {}", path.display()))?,
    )?)
}

fn print_union(u: &cast::federation::Union, out: &mut impl std::io::Write) -> Result<()> {
    writeln!(out, "entries\t{}", u.entries.len())?;
    writeln!(out, "genomes\t{}", u.claims.len())?;
    writeln!(out, "genome_set\t{}", u.genome_set_id())?;
    for h in &u.heads {
        writeln!(out, "lab\t{}\t{}\t{}", h.lab, h.entries, h.id)?;
    }
    Ok(())
}

fn run_fed(c: FedCommand, out: &mut impl std::io::Write) -> Result<()> {
    use cast::federation as fed;
    match c {
        FedCommand::Keygen { output } => {
            writeln!(out, "public\t{}", fed::keygen(&output)?)?;
        }
        FedCommand::Publish {
            key,
            snapshots,
            mask_reports,
            published,
            record_file,
        } => {
            let mut mixed = std::collections::BTreeSet::new();
            if let Some(dir) = mask_reports {
                for path in &snapshots {
                    let s = cast::name::read_snapshot(path)?;
                    let flags = cast::name_records::read_mask_flags(
                        &dir,
                        &s.species,
                        s.genomes.iter().map(|g| g.accession.as_str()),
                    )?;
                    mixed.extend(flags.mixed);
                }
            }
            let n = fed::publish(&key, &snapshots, &mixed, &published, &record_file)?;
            writeln!(out, "appended\t{n}")?;
        }
        FedCommand::Verify { trust, paths } => {
            print_union(&fed::union(&paths, &fed::read_trust(&trust)?)?, out)?;
        }
        FedCommand::Merge {
            trust,
            output,
            paths,
        } => {
            let u = fed::union(&paths, &fed::read_trust(&trust)?)?;
            u.write(&output)?;
            print_union(&u, out)?;
        }
        FedCommand::Derive {
            species,
            trust,
            profiles,
            output,
            records,
            frozen,
            min_n_guard,
            threads,
            max_profiles_in_memory,
            paths,
        } => {
            let u = fed::union(&paths, &fed::read_trust(&trust)?)?;
            let (lists, mixed) = u.snapshots()?;
            let load = |acc: &str| {
                let name = format!("{acc}.castp");
                let path = profiles
                    .iter()
                    .map(|d| d.join(&name))
                    .find(|p| p.is_file())
                    .unwrap_or_else(|| profiles[0].join(&name));
                cast::read_profile(&path).map_err(|source| cast::name::NameError::Profile {
                    accession: acc.to_string(),
                    source,
                })
            };
            let res = cast::name::Resources {
                threads: threads as usize,
                max_profiles: max_profiles_in_memory.map(profiles_limit).transpose()?,
            };
            let (table, recs) =
                cast::name::build_guarded(&species, None, &lists, &mixed, min_n_guard, &load, res)?;
            if let Some(f) = frozen {
                fed::check_frozen(&f, &recs)?;
            }
            cast::name::write_records(&records, &recs)?;
            cast::name::write_founder_table(&output, &table)?;
            print_union(&u, out)?;
            writeln!(out, "founders\t{}", table.rows.len())?;
        }
    }
    Ok(())
}
