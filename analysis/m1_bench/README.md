# Speed and memory of `cast profile` and `cast dist` (milestone 1, ticket 8)

Date: 2026-12-07. Ticket 8 of milestone 1 is GitHub issue #18. This is a report,
not a gate.

## Question

Can a lab profile one 5 Mb bacterial assembly, and compare one pair, on an
ordinary machine? The targets in spec #7 are a proposal (open question 5):

- `cast profile`: under 5 s on one core, under 1 GB peak memory.
- `cast dist` on one pair: under 1 s.

## Inputs

Two closed public genomes of *Salmonella enterica* serovar Typhimurium, chosen
by Ant on 2026-12-07 and downloaded from NCBI on that day:

| Role | Strain | Accession | Records | Bases | MD5 of `_genomic.fna.gz` |
| --- | --- | --- | --- | --- | --- |
| profile, pair A | LT2 | GCF_000006945.2 (ASM694v2) | chromosome, pSLT | 4,951,383 | 3d4db127af17ce499dfec8cad09d4323 |
| profile, pair B | SL1344 | GCF_000210855.2 (ASM21085v2) | chromosome, 3 plasmids | 5,067,450 | 9d5745b560b8dcf54374e182111f0663 |

Spec #7 section 8 says that milestone 1 uses only simulated and hand-written
data. Ticket 8 asks for a public assembly, so this report is the one exception.
The data policy is `open` (record 0001), and no genome data enters the
repository.

`cargo bench` checks the CAST profile hash of each file after its first run,
so it refuses any other genome. Step 2 below (the command-line tool) does not
check; the expected hashes are in `benches/profile.rs` (`LT2_HASH`,
`SL1344_HASH`), and `cast profile` prints the hash.

## How to reproduce

Run from the repository root. GNU time is the `time` package on Debian and
Ubuntu (`/usr/bin/time`); the shell built-in `time` does not report memory.
`taskset` comes from util-linux.

```
dir=SOME_DIR; mkdir -p "$dir"
( cd "$dir"
for d in GCF_000006945.2_ASM694v2 GCF_000210855.2_ASM21085v2; do
    p="${d:4:3}/${d:7:3}/${d:10:3}"
    curl -sSO "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/$p/$d/${d}_genomic.fna.gz"
done
md5sum *_genomic.fna.gz            # compare with the table above
for f in *_genomic.fna.gz; do
    echo "$f: $(zcat "$f" | grep -c '>') records, $(zcat "$f" | grep -v '>' | tr -d '\n' | wc -c) bases"
done )
A="$dir/GCF_000006945.2_ASM694v2_genomic.fna.gz"
B="$dir/GCF_000210855.2_ASM21085v2_genomic.fna.gz"
nproc; lscpu | grep 'Model name'; rustc -V

# 1. In-process timings, one thread, 5 runs each.
CAST_BENCH_A="$A" CAST_BENCH_B="$B" cargo bench --bench profile

# 2. Independent check: the command-line tool under GNU time -v, pinned to one core.
cargo build --release
taskset -c 0 target/release/cast profile -o "$dir/sl1344.castp" "$B" > /dev/null
for i in 1 2 3 4 5; do
    /usr/bin/time -v taskset -c 0 target/release/cast profile -o "$dir/lt2.castp" "$A" 2>&1 > /dev/null \
        | grep -E 'Elapsed|Maximum resident'
done
for i in 1 2 3 4 5; do
    /usr/bin/time -v taskset -c 0 target/release/cast dist "$dir/lt2.castp" "$dir/sl1344.castp" 2>&1 > /dev/null \
        | grep -E 'Elapsed|Maximum resident'
done
ls -l "$dir"                       # sizes of the profile and FASTA files
```

## Machine

`nproc`: 4. `lscpu`: Intel(R) Xeon(R) Processor @ 2.30GHz (a Linux x86_64 cloud
machine). `rustc -V`: rustc 1.97.0 (2d8144b78 2026-07-07). Release build. The
input was read from the gzip file each time.

## Result

`cargo bench --bench profile`:

```
cast:1, k 31, one thread, 5 runs each (median, slowest)
profile LT2 (4841328 sites, read + profile): 0.506 s, 0.540 s (under target)
profile SL1344 (4969147 sites, read + profile): 0.509 s, 0.516 s (under target)
pair LT2 vs SL1344 (read 2 profiles + compare): 0.282 s, 0.326 s (under target)
  of which compare only: 0.023 s, 0.024 s
pair result (unfiltered, no per-base mask): d 797, n 4753366
```

The bench time excludes writing the profile and freeing memory, so it is lower
than the command-line time. The target verdict uses the slowest run.

`/usr/bin/time -v` on the command-line tool, one core, 5 runs each.
"Maximum resident set size" is in KiB (1,024 bytes); the table gives MB
(1,000,000 bytes).

| Command | Wall time | Peak memory |
| --- | --- | --- |
| `cast profile` LT2 (includes writing the profile file) | 0.72 to 0.85 s | 276 MB (269,744 to 269,804 KiB) |
| `cast dist` LT2 against SL1344 (includes reading both profile files) | 0.47 to 0.54 s | 318 MB (310,176 to 310,228 KiB) |

1. **All targets are met with a wide margin.** Profiling one 5 Mb closed genome
   takes under 1 s on one core with 276 MB of memory: about 6 times faster than
   the target, and about a quarter of the memory limit. One pair takes about
   0.5 s, most of it to read the two profile files; the comparison itself takes
   about 0.02 s.
2. **What this means for outbreak work, within what was timed.** The two steps
   timed here, profiling without the per-base mask and one comparison without
   the recombination filter, each take under 1 s on one core. Steps that a lab
   also runs were not timed: the per-base mask (SPEC 7.2), which maps the
   isolate's own reads to its assembly; the recombination filter (SPEC 4), which
   is not built yet; and comparison of one isolate against a collection.
3. **The profile file is large.** The LT2 profile file is 77,461,289 bytes: 16
   bytes per site (8 for the site and 8 for its position, record 0010) plus 41
   bytes of headers. That is about 16 times the 4.95 Mb of sequence and about 53
   times the 1,471,540-byte gzip FASTA. For exchange between labs, this has two
   consequences, noted here and not changed in this ticket:
   - Sending the gzip FASTA and profiling again takes less data and under 1 s.
   - Site identifiers are the 30 flank bases and the positions put them in order,
     so a profile holds about as much as the assembly itself. A profile is not a
     private summary of a genome (OPEN_QUESTIONS 2).
4. **`cast dist` holds every profile it is given in memory.** Peak memory for 2
   profiles was 318 MB, against 276 MB to profile one. Memory therefore grows
   with the number of profiles given; only 2 were timed.

LT2 and SL1344 differ by `d` = 797 at `n` = 4,753,366 shared sites. This `d` is
unfiltered (no recombination filter), without the per-base mask, and counts
chromosome and plasmid sites. Both inputs are older references with known base
errors, so part of `d` can be assembly error. It is a timing input and a value to
catch changes, not a typing result; this report makes no claim about the
relationship of the two strains.

## For later optimisation: SKA2 on the same inputs, and the profile file size

Ant asked on 2026-12-07 to record these numbers for later optimisation. They are
not ticket 8 targets, and nothing was changed because of them. Run after the
block above, with the same `dir`, from the repository root, with `ska` 0.5.1 on
PATH (`cargo install ska --version 0.5.1 --locked`), and python3 with numpy:

```
for i in 1 2 3 4 5; do
    /usr/bin/time -v taskset -c 0 ska build -k 31 --threads 1 -o "$dir/lt2" "$A" 2>&1 > /dev/null \
        | grep -E 'Elapsed|Maximum resident'
done
for i in 1 2 3 4 5; do
    /usr/bin/time -v taskset -c 0 ska build -k 31 --threads 1 -o "$dir/pair" "$A" "$B" 2>&1 > /dev/null \
        | grep -E 'Elapsed|Maximum resident'
done
for i in 1 2 3 4 5; do
    /usr/bin/time -v taskset -c 0 ska distance --min-freq 0 --threads 1 "$dir/pair.skf" 2>&1 > /dev/null \
        | grep -E 'Elapsed|Maximum resident'
done
ls -l "$dir/lt2.skf" "$dir/pair.skf"
gzip -c "$dir/lt2.castp" | wc -c
python3 -I - "$dir/lt2.castp" <<'PY'
import sys, zlib
import numpy as np
raw = open(sys.argv[1], "rb").read()
start = 9 + raw[8] + 2
count = int.from_bytes(raw[start : start + 8], "little")
sites = np.frombuffer(raw, dtype="<u8", count=count, offset=start + 8)
gaps = np.diff(sites)
bits = np.ceil(np.log2(gaps.astype(np.float64) + 1)).mean()
print(f"sites {count}; sites part {sites.nbytes} bytes; with zlib level 6 "
      f"{len(zlib.compress(sites.tobytes(), 6))} bytes; mean bits per gap {bits:.1f}, "
      f"about {count * bits / 8:.0f} bytes with gaps alone")
PY
```

`/usr/bin/time -v`, one core, 5 runs each, same machine as above:

| Step | CAST | SKA2 0.5.1 |
| --- | --- | --- |
| Type LT2 (`cast profile`, `ska build -k 31 --threads 1`) | 0.72 to 0.85 s, 276 MB | 3.07 to 3.29 s, 614 MB (599,988 to 600,248 KiB) |
| Compare LT2 with SL1344 | 0.47 to 0.54 s, 318 MB (reads 2 profiles) | 0.56 to 0.61 s, 100 MB (97,308 to 97,576 KiB), after a joint `ska build` of both genomes: 3.97 to 4.15 s, 676 MB (659,864 to 660,164 KiB) |
| File for LT2 | 77,461,289 bytes | 48,362,091 bytes (`lt2.skf`) |

The SKA2 file size was not the same in every run (48,357,996 and 48,362,091
bytes in two runs on the same input); the CAST file is byte-identical in every run.

The two pair steps are not alike. SKA2 compares samples inside one merged file,
so a new pair needs a new joint build. CAST compares two profiles that each lab
made alone, as the pairwise rule asks.

Why the CAST file is larger, and how much it could shrink (output of the
Python step above):

```
sites 4841328; sites part 38730624 bytes; with zlib level 6 30811835 bytes; mean bits per gap 38.4, about 23257554 bytes with gaps alone
```

- CAST stores 16 bytes per site: 8 for the site and allele, 8 for the position
  (contig and offset, for the recombination filter). SKA2 stores no positions.
- CAST does not compress its file. In the ska 0.5.1 source
  (`src/merge_ska_array.rs`), SKA2 writes CBOR and compresses it with snappy.
  The LT2 CAST file is 48,952,829 bytes after `gzip` (default level), about the
  size of the SKA2 file.
- Without positions, the sites part is 38,730,624 bytes, and 30,811,835 bytes
  with zlib.
- The sites are sorted. Storing the gap to the previous value takes 38.4 bits
  per site on average, about 23.3 MB for LT2 before any other compression. This
  is an estimate from the gap sizes, not a tested format.
- The positions are in site order, not genome order, so they compress badly.

Options to weigh later, in order of the size they save: drop positions from the
exchanged file (they are needed only for the recombination filter), store sorted
sites as gaps, and compress. Each one changes record 0010 and the profile hash
rules, so each needs a decision. The choice also depends on OPEN_QUESTIONS 2 (do
labs exchange profiles or assemblies?). If labs exchange the 1.5 MB gzip FASTA
and profile it again, the file size matters much less.

## Limits

- Closed genomes only (2 and 4 records). Draft short-read assemblies have tens
  to hundreds of contigs, N runs and IUPAC codes, and these change the time and
  `n`. No draft assembly was timed, so the result may be faster than for real
  outbreak input.
- One genome size (about 5 Mb). Spec #7 names 1 to 12 Mb; 12 Mb was not timed,
  and its time and memory are not estimated here.
- Warm page cache: the FASTA after the first run, and the profile files just
  after they were written. A cold disk would add read time.
- One shared cloud machine; times vary from run to run, and the table gives the
  range of 5 runs. macOS arm64 was not timed.
- `cast dist` on many profiles compares all pairs, so its time grows with the
  square of the number of profiles. Only one pair was timed, as the ticket asks.
