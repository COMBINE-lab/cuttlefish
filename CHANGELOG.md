# Changelog

## Unreleased

- zstd-compressed input is read directly
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). libzstd decodes
  it on a thread of its own, overlapped with parsing, and reads concatenated
  frames and frames written with `zstd --long=31`. A zstd frame decodes
  serially, at about 700 MB/s on the test machines, and that rate bounds a
  single large `.zst`. Partitioning a 15.0 GB pangenome FASTA (3.9 GB as zstd)
  at 64 threads on an idle 128-core node took about 21.5 s from the `.zst`,
  against 14–15.5 s from the plain file and 19–24 s through
  `--seq <(zstd -dc ...)`. On a busier host with an older zstd it took 26 s,
  against 15.5 s and 33 s. A full build from the `.zst` gave the same
  185,222,150 unitigs as 3.1.0 from the plain file.
- Compression is told from a file's first bytes rather than its name, so gzip
  and zstd input is decompressed whatever it is called, including through a
  pipe. xz, bzip2 and lz4 input is rejected with a message that names the
  format and how to decompress it; it used to fail as an unknown FASTA/FASTQ
  format.
- zstd decode threads come out of the `--threads` budget, as gzip's do. A file
  under 4 MiB, or one opened while the budget is spent, decodes on its
  reader's thread.
- Partitioning reports its progress every 15 s
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)): how much input
  it has read, as a share of the total when every input is a regular file, how
  many records, and the average rate. Sizes and rates are of the input files
  as stored, so compressed bytes for compressed input. A partition that ends
  within 15 s prints no report.
- A build ends by reporting its total wall time, with the setup, partition and
  graph build times that make it up
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). "graph build
  completed in" leaves out partitioning, and had been read as the total.
- Uncolored partitioning reads each input's size once to put the largest
  inputs first. It used to read the sizes again at every comparison of its
  sort, which on a Linux host took 5.1 s for 150,000 files with their metadata
  cached, against 0.3 s now.
- One large uncompressed FASTA or FASTQ file is partitioned by every thread
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). When the input
  is fewer files than partition workers, uncompressed files are cut into
  pieces at record boundaries, and each worker parses pieces, scans them and
  packs buckets, handing full batches to workers with nothing left to parse.
  A single file used to be read by one thread, with up to half of the others
  held for decompression it did not need. Partitioning the 15.0 GB pangenome
  FASTA at 64 threads on an idle 128-core node took 4.5–4.6 s, against
  12.1–15.3 s, and at 128 threads 2.9 s, against 15.7–15.9 s. The full build
  at 64 threads took 88.5 s, against 100.0 s, and gave the same 185,222,150
  unitigs. A FASTQ file is cut where a four-line record starts; if any piece
  fails to parse, as wrapped FASTQ can, the input is read as before, with a
  message that says so. Compressed input, pipes and colored builds are read as
  before.
- The "local sink worker time" line names each timer by what it measures
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). In colored and
  uncolored builds alike, the timer labelled "color resolve/write" measured
  the local-unitig bucket writers, which take the labels, unitig records and
  any color runs; it now reads "local-unitig bucket write". The direct writes
  beside it then carry only the trivial unitigs, and read "trivial-unitig
  I/O". Multi-threaded builds use buckets unless file descriptors run short;
  without them, the timer reads "color-run write" in colored builds and is
  left out of uncolored ones.
- Local contraction no longer writes the edge matrix while holding a block's
  lock ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). Most of a
  pangenome's edges have a φ endpoint, so every subgraph appends to all of the
  φ row's blocks, and a write that blocked under one of those locks held up
  every worker. Workers now copy their edges in under the lock, swap a full
  buffer for an empty one, and leave the write to writer threads, one per 16
  workers, from 1 to 8. A worker that finds every queued buffer in use waits
  for one. With the work directory on NFS, on an idle 128-core node, local
  contraction of the 15 Gbp pangenome at k = 63 and 192 threads took 74–86 s,
  against 96–113 s. On local NVMe the phase is bound by computation and takes
  as long as before. On a 4-socket host's SSD at 192 threads it also takes as
  long as before. The phase log reports what the writers wrote and how long
  the workers waited for them. Edges are also grouped by block with a
  counting sort instead of a sort of 88-byte records. Full builds give the
  same 185,222,150 unitigs, and colored builds the same color sets. Details
  are in
  [docs/engineering/performance-record.md](docs/engineering/performance-record.md).
- The edge matrix's φ row is spread over eight files
  ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)). The row holds
  the edges with a φ endpoint, 15.6 GB of the 24.8 GB that local contraction
  writes for the 15 Gbp pangenome at k = 63, and writes into one file
  serialize, so the writer threads could not write it in parallel. Its blocks
  now go to one file for each group of adjacent columns. With the work
  directory on NFS, on an idle 128-core node, local contraction at 192 threads
  took 100–112 s, against 164–221 s with the row in one file, in interleaved
  runs on a day the filesystem was slower than for the measurement above. On
  local NVMe it takes as long as before. On a 4-socket host's SSD it took 2%
  less time at 64 threads, and as long as before at 192, where the workers'
  waits for the writers fell to a seventh: the φ row's file was not what bound
  the phase there. The matrix opens seven more files, and keeps the row in one
  file when file descriptors run short. Full builds give the same 185,222,150
  unitigs, and colored builds the same color sets. Details are in
  [docs/engineering/performance-record.md](docs/engineering/performance-record.md).
- Discontinuity contraction and expansion run their one-thread steps in
  parallel ([#70](https://github.com/COMBINE-lab/cuttlefish/issues/70)).
  Expansion reads each partition's row, diagonal and φ blocks in one pass of
  1 MiB reads that every thread takes from, where one thread used to read the
  φ block. At k > 31 it loads path-info files in parallel chunks and clears
  its table by bumping a generation, as k ≤ 31 already did. Contraction keeps
  its meta-vertices where its workers made them and writes them on a thread
  of its own while the next partition contracts, flushes a column's blocks in
  parallel, and empties only the table slots it used. On the 15 Gbp
  pangenome at k = 63, on a shared 4-socket host at 64 threads, contraction
  took 8.7–8.9 s, against 22.7–26.8 s, and expansion 13.5–14.3 s, against
  48.1–50.6 s, so builds reached the end of expansion in 66.4–66.7 s,
  against 113.9–120.3 s. On an idle 128-core node at 192 threads they took
  6.8–7.3 s and 8.8–9.1 s, against 14.2–14.3 s and 37.5–37.8 s, with the work
  directory on local NVMe, and 15.0–17.3 s and 62.3–79.6 s, against
  33.0–36.1 s and 96.7–106.9 s, on NFS. A new log line sums the expansion
  edge pass's reads, appends and path-record writes over its threads.
  Expansion also keeps each partition's path-info file open until the
  partition loads it, where it opened the file for each of about 53,000
  appends, if the descriptor limit leaves room. On NFS at 192 threads that
  took expansion from 53.2–56.9 s to 30.0–34.2 s; on local storage it took
  as long, or at 192 threads on the shared host 0.8–3.6 s less. On a network
  filesystem it also starts writing its path records back to the server as
  it writes them, so the closes after its last partition send only the last
  1.2–1.4 GB: on NFS at 192 threads they took 1.2–2.6 s, against 5.1–5.6 s,
  and the path-info map after them read about 2 GB less back from the server
  and took 37.4–38.5 s, against 40.6–42.9 s. The path-info map now closes its
  1,024 coordinate buckets in parallel, where it finished them one after
  another and reopened each coordinate file to write its header, and on a
  network filesystem it writes them back as it writes them too. On NFS at 192
  threads it took 18.7–19.2 s, against 38.6–43.7 s; on a loopback NFS mount
  it took 13.0–13.2 s, against 37.4–38.4 s, and full builds 197.9–199.1 s,
  against 220.3–223.3 s. The tables, the edge matrix and the file formats
  are unchanged. Full builds give the same 185,222,150 unitigs, and colored
  builds the same color sets. Details are in
  [docs/engineering/performance-record.md](docs/engineering/performance-record.md).
- A long maximal unitig no longer stops the build. The records that order a
  maximal unitig's local unitigs gave each one's position 16 bits, as the C++
  `weight_t` does, so a unitig of more than 65,536 local unitigs failed the
  build with "malformed stitched coordinate bucket" just after the expansion
  table was set up, in colored and uncolored builds alike. 3.0 releases
  panicked a step later instead, with "materialized rank fits C++ weight_t".
  At k = 31 and the default minimizer length, that is a unitig of about
  650 kbp: a single random 700 kbp sequence failed, as did 34 random records
  of up to 5 Mbp. The position now has 24 bits, for about 16.8 million local
  unitigs, or a unitig of about 170 Mbp at k = 31; a longer one stops the
  build at expansion with a message that says so. A 16.5 Mbp random sequence
  with `--min-len 30`, which makes a local unitig of nearly every k-mer,
  builds as one unitig.
- To make that room in the 24-byte coordinate record, label offsets within a
  coordinate bucket go from 46 to 38 bits. These still address 256 GiB of
  2-bit labels, about 1.1 trillion bases; a bucket is reduced in memory, and
  one that large would need more than 300 GB for itself alone. The private
  intermediate formats advance to `CF3SCB4`, `CF3MCB5` and `CF3MCU2`. Details
  and measurements are in
  [docs/engineering/long-unitig-ranks.md](docs/engineering/long-unitig-ranks.md).
- Library users: `InputError` has a new variant, `UnsupportedCompression`, so
  an exhaustive `match` on it needs another arm. Building `cuttlefish-rs` on
  its own now needs a C compiler, for the bundled libzstd; the command-line
  tool's default jemalloc build already did.
- `cuttlefish -V` prints the version, as `--version` does. It used to print
  the help and exit with 1, because the command is lowercased before it is
  matched. `-v` now prints the version too.

## 3.1.0

Faster builds that write far less to the working directory, with the same
graphs. On 149,998 Salmonella assemblies (k = 31), measured back to back on
one host against 3.0.3, with intermediate compression off (3.0.3 has none):

| | 16 threads | 64 threads | written (t16) |
| --- | ---: | ---: | ---: |
| uncolored | 12:12 to 6:05 (-50%) | 4:45 to 2:45 (-42%) | 472 to 204 GB |
| colored | 17:46 to 11:56 (-33%) | 6:30 to 4:20 (-33%) | 616 to 347 GB |

Peak memory stays close to 3.0.3: within 0.2 GB in three of the four
configurations, and about 0.4 GB higher colored at 64 threads (18.5 against
18.1 GB). For comparison, C++ Cuttlefish 3 took 14:43 uncolored and 25:06
colored at 16 threads, writing 644 and 970 GB. Output matches 3.0.3: the same
unitigs, and matching color digests (a cyclic unitig may start at a different
position).

### Speed

- The partition's minimizer scan is vectorized: AVX2 on x86-64, chosen at
  run time with an identical scalar fallback, and NEON on aarch64. It follows
  simd-minimizers (Groot Koerkamp and Martayan, SEA 2025). Partitioning is
  23-28% faster.
- Reference FASTA records made only of upper-case ACGT skip the per-byte
  fragment scan (SSE2 on x86-64, NEON on aarch64).
- The 32-base label packer gains a NEON form on aarch64.
- At cutoff 1, the reference default, local contraction keeps edges as
  presence bits in the vertex state. Vertex-table slots shrink from 24 to
  20 bytes colored and from 16 to 12 uncolored, making uncolored local
  contraction 11% faster at 150k.
- For k > 31 the vertex table no longer pads every slot to 32 bytes.
  Uncolored local contraction is 14% faster at k = 55, and read mode's peak
  memory falls from 7.1 to 6.1 GB.

### Intermediate I/O

- Much less is written to the working directory:
  - partition buckets store each label once and reference it after that;
  - local contraction replays its color pass from memory instead of
    re-reading the bucket;
  - intermediate labels are stored at 2 bits per base;
  - the path-info, coordinate and edge records are narrower.
- `--compress-intermediates auto|on|off` lz4-compresses the local-unitig,
  coordinate and color streams. `auto`, the default, decides at startup from
  the storage under `--work-dir`:
  - network filesystems, rotational disks and FUSE mounts (with a warning)
    are compressed without timing;
  - other storage is timed for about a second, and compressed unless it
    keeps well ahead of the build.
  On a spinning disk, compression made colored builds 24% faster. On fast
  NVMe, forcing it on costs about 2%, and `auto` leaves it off at moderate
  thread counts. The bar rises with threads (up to about 4.7 GB/s from 64
  threads on), so near it the choice can go either way; it never changes the
  graph.
- `cuttlefish probe -w DIR -t N` shows that measurement and what `auto`
  would choose. It is built on a new crate, `scratch-probe`, supported on
  Linux and macOS.
- `cuttlefish cleanup` also removes files left by an interrupted probe, but
  skips any modified in the last minute.

### Compatibility

- Final outputs are unchanged. The private intermediate formats change, so
  intermediates left by an interrupted 3.0.x build are not readable by 3.1.0.
- Super-k-mers are assigned to subgraphs by a new hash, so subgraph contents
  differ from earlier releases and from C++ Cuttlefish 3. The unitigs do not.
- Library users: `BuildParams` has a new public field,
  `compress_intermediates`, so code that builds it with a struct literal must
  set it (`BuildParams::new` does). Its default, `Auto`, makes the build entry
  points time the work directory once and print their choice to stderr; set
  `On` or `Off` to skip that.

### Fixes

- A colored build whose super-k-mers all fall in one subgraph, and so has no
  discontinuity edges, wrote an empty FASTA. This affected only very small
  inputs.

## 3.0.3

- Colored builds use far less memory at low and moderate thread counts. On
  149,998 Salmonella assemblies at 16 threads, peak RSS falls from 22.4 GB to
  8.9 GB (C++ Cuttlefish 3: 11.5 GB), with wall time unchanged; at 64 threads
  it falls from 25.5 GB to 18.0 GB. Colored partition buckets are now written
  as they fill instead of being staged for a 12 GiB source window. The window
  is kept only as the fallback for a source too large to stage whole, which it
  still regroups exactly. Output is unchanged.
- The maximal-unitig coordinate map holds smaller per-bucket writer buffers
  (128 KiB instead of 1 MiB), and colored worker batches flush when any of
  their streams fills. This removes about 3 GB from the colored map-phase peak
  and about 1.2 GB from uncolored builds.
- Local contraction workers reuse their per-subgraph output buffers instead of
  allocating and freeing them for every one of the 16,384 subgraphs, which
  removes about a third of the phase's page faults, and the unitig walk no
  longer builds error values it then has to drop. Together these keep colored
  local contraction at 3.0.2's speed; end to end, 150k-assembly colored builds
  are as fast as 3.0.2 at 16 threads and 8.5% faster at 256.

## 3.0.2

- Fix [#63](https://github.com/COMBINE-lab/cuttlefish/issues/63): materialized
  coordinate buckets can address label buffers larger than 4 GiB. Label
  offsets now use 46 bits by storing their high bits in the record's unused
  flag bits, preserving the 24-byte record size and addressing up to 64 TiB
  per bucket. Path IDs and color fields retain their existing widths.
- Check label-offset limits in release builds, including disk serialization,
  shard concatenation, and retained-tail rebasing. Oversized offsets now report
  the affected bucket and supported range instead of wrapping silently.
- Rebase and copy packed records in batches, and avoid rewriting offsets when
  loading the first shard. These keep the ordinary small-bucket path efficient.
- Validate the complete materialized bucket and its retained tails before
  removing its coordinate files. This does not add checkpoint/resume support.
  The private coordinate format advances to `CF3MCB3`; failed 3.0.1 runs cannot
  be resumed using their old coordinate files. Final output formats and CLI
  interfaces are unchanged.

## 3.0.1

Performance release; outputs and interfaces are unchanged.

- The weak-super-k-mer label packer's `PEXT` fast path now dispatches on
  runtime CPU-feature detection instead of a compile-time `bmi2` gate. Every
  distributed 3.0.0 artifact (GitHub binaries, `cargo install`, bioconda) was
  silently running the scalar fallback — forfeiting a measured ~6.5% of the
  partition phase that only `target-cpu=native` builds kept. Any BMI2-capable
  CPU (Haswell, 2013+) now gets the fast path regardless of build flags.
- Builds now carry portable per-target CPU baselines, mirroring piscem:
  x86-64-v3 with AVX2 on x86-64, Neoverse-N1 / Apple-A14 on arm64.
  `.cargo/config.toml` is tracked with these baselines and the release
  workflow applies them to the prebuilt binaries; local `target-cpu=native`
  tuning moves to an explicit, gitignored `.cargo/config.local.toml`.
  The prebuilt x86-64 binaries consequently assume x86-64-v3; on older
  machines, `cargo install cuttlefish-rs-cli` still produces a baseline
  binary whose runtime dispatch keeps the packer correct everywhere.
- `cuttlefish build` now reports its CPU-capability tier at startup: silent
  when the fast paths are compiled in statically, a one-line note on portable
  builds (dispatch active, with the `RUSTFLAGS` recipe for a native rebuild),
  and a loud warning on pre-BMI2 CPUs where the scalar fallback runs.

## 3.0.0

First release of the Rust implementation of Cuttlefish 3, and the release in
which it becomes the canonical Cuttlefish: `main` is now the Rust
implementation, and this version succeeds the C++ Cuttlefish 2 (2.2.0) as the
`cuttlefish` everyone installs. It constructs uncolored and colored compacted
de Bruijn graphs from reference sequences or sequencing reads, in external
memory, for odd `k` from 3 through 63.

The Cuttlefish 3 algorithm was first carefully implemented in C++; that
initial implementation is preserved on the `cuttlefish3-cpp` branch. The C++
Cuttlefish 1 & 2 line lives on the `cuttlefish-1-2` branch (integration
history on `develop-legacy`), and its `v1.x`/`v2.x` tags are unaffected.

Versioning, stated once: the major version tracks the product generation, so
a backward-incompatible change to what a user depends on — the output FASTA,
the color repository format, or the command line — bumps the *minor* version
and is called out here. Rust library dependents should pin an exact version.

### Highlights

- **Reference and read graphs**, uncolored and colored, from FASTA, FASTQ, and
  gzip-compressed input.
- **Exact positional colors.** A vertex's color set is the set of inputs that
  contain it; the implementation does not introduce approximation beyond a
  genuine hash collision between distinct observed color sets.
- **Parallel decompression within the thread budget.** The whole gzip family is
  handled by one decoder: BGZF members decode block-parallel, and a plain
  single-member `.gz` decodes through speculative mid-stream splits, so a large
  compressed input is not bounded by one decompressing thread. Decode workers
  come out of `--threads`, never in addition to it.
- **`cuttlefish colors`** reads a colored build's repository back: `dump` for
  every color run of every unitig, `sets` for the distinct source sets, and
  `grep` for unitigs matching a source predicate. All three stream and can gzip
  their output, since a dump is larger than the graph it describes.
- **`cuttlefish cleanup`** removes the intermediates an interrupted build left
  behind, matching only names cuttlefish itself produces and reporting anything
  else it finds.
- **`cuttlefish compare`** decides whether two unitig FASTA files describe the
  same graph, canonicalizing strand and cyclic rotation, sorting to disk so the
  comparison is bounded by chunk size rather than by the graph.

### Performance

Measured against the C++ implementation on the same host and inputs, 64
threads, 149,998 Salmonella assemblies at k = 31:

| | Rust | C++ |
| --- | ---: | ---: |
| uncolored, wall | 4:27.6 | 4:57.6 |
| uncolored, peak RSS | 10.0 GB | 23.3 GB |
| colored, partition phase | 112.6 s | 119.5 s |

Roughly half the peak memory and half the intermediate disk of the C++
implementation, with identical unitig and base counts. At k = 55 on 10,000
assemblies the uncolored build is 40.8 s against 42.2 s, and colored is at
parity.

### Notes

- Odd `k` only, up to 63. The k-mer representation switches from one word to
  two above k = 31; both widths are covered by the test suite.
- Uncolored partition buckets are LZ4-compressed by default;
  `--no-compress-buckets` turns that off. Colored buckets are always compressed.
- A successful build leaves `--work-dir` empty. An interrupted one does not; see
  `cuttlefish cleanup`.
- The color repository format is `cf3rs-color-repository-v2` and sits beside the
  output FASTA, which cannot be interpreted without it.
