# Issue #70: HPRCv2 at k = 63 — analysis

[Issue #70](https://github.com/COMBINE-lab/cuttlefish/issues/70) asks for
path-cover output. It also reports five problems from one uncolored reference
build of a deduplicated HPRCv2 (15 Gbp, k = 63, 64 threads, work directory on
NFS):

1. `.fa.zst` input is rejected.
2. Nothing is printed for about three minutes after startup, at about 100% CPU.
3. Local contraction stays under 250% CPU despite 64 workers.
4. Overall CPU rarely exceeds 700%, and materializing coordinates drops to
   0–10% in disk sleep.
5. The 18 GB unitig FASTA is larger than the 15 GB input.

This note reproduces the build and explains each observation. Every
measurement was taken in December 2026 on a 96-core Linux host.
[Reproduction](#reproduction) describes the setup and gives the commands.

## Summary

- **The run was bound by its NFS work directory, not by CPU.** Nearly every
  phase in the reported log moved data at roughly 100–120 MB/s, about what a
  1 Gb/s link carries. On a local SSD the same graph builds in 197.5 s with 3.0.3 and
  143–151 s with 3.1.0. The reported run took about 1,500 s: its "graph build
  completed in 1272.6 s" leaves out the 225 s partition.
- **3.1.0 already helps.** It writes 98 GB instead of 144 GB, which should
  bring the same NFS run down to about 17 minutes. Local scratch is still the
  tenfold gain. This input peaks at 56.5 GB of scratch, so `/dev/shm` is an
  option on a large-memory node.
- **zstd input.** Compression is chosen by file extension, and only `.gz` is
  recognized. `--seq <(zstd -dc FILE)` works today and builds the identical
  graph; on fast storage the pipe makes partitioning 18 s slower.
- **The silent minutes** are the partition phase, which prints no progress.
- **The output is larger than the input.** The graph has 185 M unitigs
  averaging 94 bp, and each string carries k − 1 = 62 bases beyond its k-mers.
  Those 62-base overlaps make up 66% of the output bases.
- **Path cover** was a Cuttlefish 2 option; neither Cuttlefish 3
  implementation has it. On this graph a greedy path cover would cut the
  output to 9.59 Gbp (−45%), within 0.03% of the optimum (eulertigs). Greedy
  matchtigs, which may repeat k-mers, reach 8.26 Gbp (−53%). pandedup computes
  them from Cuttlefish's unitigs in about 6 minutes.

## The report

The log is from a 3.0.x build. It lacks the intermediate-compression line that
3.1.0 prints, and 3.1.0 was released on 2026-09-30, two days after the issue
was opened. The command was

```sh
cuttlefish build --ref --seq hprcv2.dedup.fa --kmer-len 63 --threads 64 --work-dir work --output graph -m 512
```

The input was pandedup's deduplicated HPRCv2: 59,985,335 records and 14.88 Gbp
of short contigs that partially overlap. The reporter wants a small k-mer
spectrum (SPSS) of HPRCv2, and planned to run matchtigs on the unitigs.
pandedup's README now describes a pipeline of `pandedup dedup`, then GGCAT
through its API, then `pandedup matchtigs`.

## Reproduction

**Input.** The reported file is not public, so it was regenerated from the
same assembly archive, `HPRC_r2_assemblies_0.6.1.agc` (3.30 GB, 1.40 Tbp),
with pandedup at `23ef7b4`. The command was
`pandedup dedup ... -k 64 -w 100 -j 64`; it took 603 s and peaked at 32.9 GiB.
Two `array_windows` calls were replaced by `windows(2)` so that pandedup builds
on stable Rust.

The result is a 3.95 GB `.fa.zst` written as a single zstd frame, 15.04 GB
decompressed. It holds 59,669,336 records and 14,860,031,092 bases (mean
249 bp), all upper-case ACGT. pandedup has changed since the issue was filed,
and the record count is 0.5% lower than the reporter's, but the graph is the
same. 3.0.3 reproduces the reported intermediate counts exactly:

- 412,787,871 local unitigs;
- 455,131,777 discontinuity exits;
- 332,590,235 discontinuity edges, 210,048,693 phi edges and 957,652 diagonal
  edges;
- 105,024,514 meta-vertices and 121,188,525 reinserted edges after
  discontinuity contraction.

It also produces the same 185,222,150 unitigs and 17,394,632,954 bases.
`cuttlefish compare` finds the 3.0.3 and 3.1.0 graphs identical.

**Host.** Four Xeon Platinum 8160 sockets (96 cores, 192 hardware threads)
with 1.5 TB RAM. The work directory and output were on a SAS SSD (ext4), and
the input was in the page cache. The binaries were release builds of the
`v3.0.3` and `v3.1.0` tags, compiled with Rust 1.93.1. Builds used the issue's
settings: 64 threads and `-m 512`. Other jobs held about 17 cores during the
runs, and repeated builds differ by up to 5%.

**Measurement.** A sampler read `/proc` every 0.5 s for CPU time, RSS and bytes
written (`wchar`), and recorded the work directory's size. Phase boundaries
come from the log's own completion lines. "Written" counts everything the
process wrote: intermediates and the FASTA.

**Commands.** The archive is in the HPRC's public S3 bucket.
`CF3_RS_EXIT_AFTER_PARTITION` and `CF3_RS_PARSE_ONLY` are diagnostic
environment variables.

```sh
# Input
curl -O https://s3-us-west-2.amazonaws.com/human-pangenomics/submissions/B4174A5F-F20E-4DCF-8470-F8A907B640BC--HPRCv2_0.6.1_pr_agc_submission/HPRC_r2_assemblies_0.6.1.agc
pandedup dedup HPRC_r2_assemblies_0.6.1.agc -k 64 -w 100 -j 64 -o hprcv2.dedup.k64w100.fa.zst
zstd -d hprcv2.dedup.k64w100.fa.zst

# Builds, as in the issue
cuttlefish build --ref --seq hprcv2.dedup.k64w100.fa --kmer-len 63 --threads 64 \
  --work-dir work --output graph -m 512

# Partition only; adding CF3_RS_PARSE_ONLY=1 also skips the minimizer scan
CF3_RS_EXIT_AFTER_PARTITION=1 cuttlefish build ...

# 64 files: records dealt round-robin, passed as a comma-separated list
awk -v n=64 '/^>/{f=sprintf("part%02d.fa", (r++)%n)} {print > f}' hprcv2.dedup.k64w100.fa
cuttlefish build --ref --seq "$(ls part*.fa | paste -sd, -)" ...

# zstd input through process substitution
cuttlefish build --ref --seq <(zstd -dc hprcv2.dedup.k64w100.fa.zst) ...

# Greedy matchtigs from the unitigs
pandedup matchtigs graph.fa -k 63 -j 64 -o greedytigs.fa

# Comparing two graphs
cuttlefish compare -a A.fa -b B.fa -k 63 -w DIR
```

## Where the time went

| | 3.0.3 | 3.1.0 |
| --- | ---: | ---: |
| Wall | 197.5 s | 150.9 s (repeat 143.2 s) |
| CPU | 5,052 s | 4,806 s |
| Average cores | 25.6 | 31.9 |
| Peak RSS | 37.7 GiB | 27.7 GiB |
| Written, including the 18.1 GB FASTA | 144.1 GB | 97.6 GB |
| Peak work directory | not measured | 56.5 GB |

3.1.0's `--compress-intermediates auto` turned compression on for this SSD. It
measured 1.06 GB/s against a 4.73 GB/s bar at 64 threads. With compression
off, the build took 143.9 s and wrote 100.8 GB. On this input, then,
compression saves only 3% of the bytes. Nearly all of 3.1.0's reduction comes
from its leaner intermediate formats.

Each phase, against the reported times:

| Phase | Reported (NFS) | SSD 3.0.3 | 3.0.3 writes | Reported rate | SSD 3.1.0 | 3.1.0 writes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Partition | 225.2 s | 42.5 s | 11.6 GB, reads 15.0 GB | 118 MB/s | 16.4 s | 11.4 GB |
| Local contraction | 530.1 s | 61.0 s | 59.5 GB | 112 MB/s | 39.0 s | 37.8 GB |
| Discontinuity contraction | 133.5 s | 28.5 s | 13.6 GB | 102 MB/s | 29.1 s | 14.2 GB |
| Expansion | 209.3 s | 46.6 s | 13.3 GB | 64 MB/s | 50.9 s | 11.6 GB |
| Map (materialize coordinates) | 292.6 s | 6.2 s | 32.8 GB | 112 MB/s | 3.8 s | 10.6 GB |
| Reduce and FASTA | 106.9 s | 12.1 s | 13.0 GB | 122 MB/s | 11.0 s | 12.0 GB |
| Whole build | ≈1,498 s | 197.5 s | 144.1 GB | | 150.9 s | 97.6 GB |

The reported rate is the volume 3.0.3 writes in that phase, divided by the
reported time. It is between 102 and 122 MB/s in every phase except
expansion, which also rereads path-info: the reported log shows 88 s of
path-info reads. Part of the FASTA, the unitigs with no discontinuity exits,
is written during local contraction.

One rate accounts for the whole run. 144.1 GB written plus the 15.0 GB input,
at 110 MB/s, comes to about 1,450 s; the report shows about 1,498 s. The
computation itself was no slower than on the test host:

| Local workers (3.0.x) | Reported | SSD 3.0.3 |
| --- | ---: | ---: |
| Reading and building subgraphs | 1,099 s | 1,085 s |
| Walking unitigs | 1,022 s | 1,270 s |
| Inside the two locked output sections | 19,349 s | 180 s |

At the same rate, 3.1.0's 97.6 GB would take about 1,020 s. Reading the input
as zstd (3.9 GB instead of 15 GB) would save roughly another 100 s.

## The observations

### `.fa.zst` input is rejected

`parse_fragments_borrowed_with_registry` (`crates/cuttlefish-rs/src/input.rs:171`)
selects gzip by the `.gz` extension and reads anything else as text. A zstd
file therefore reaches the format sniffer as binary and fails with
`unknown FASTA/FASTQ format: FILE`. The message does not say that the file is
compressed.

Process substitution or a named pipe works now:

```sh
cuttlefish build --ref --seq <(zstd -dc hprcv2.dedup.fa.zst) --kmer-len 63 ...
```

Both checks passed:

- on a test input, `cuttlefish compare` found the graph identical to the
  plain-file build;
- the full HPRCv2 partition through a pipe produced the same 490,987,045
  super-k-mers.

The pipe slows the partition from 15 s to 33.2 s on the SSD, because the zstd
CLI delivers about 450 MB/s into a pipe. On the reported NFS it would be
faster instead, since it reads 3.9 GB rather than 15 GB.

Single-thread decode rates on the test host:

| Decoder | MB/s decompressed |
| --- | ---: |
| libzstd, via the `zstd` crate 0.13 | 718 |
| zstd CLI 1.4.8, to `/dev/null` | 632 |
| ruzstd 0.8 (pure Rust) | 215 |

3.1.0's single reader parses plain FASTA at about 1.17 GB/s: this input takes
12.9 s with the minimizer scan and buckets disabled. Decoding with libzstd on
its own thread would put this partition near 21 s; ruzstd would put it near
70 s. pandedup writes a single zstd frame, which cannot be decoded in parallel.
Files written as multiple frames could be.

### Nothing printed for three minutes

This is the partition phase. It prints its configuration, then nothing until
it finishes. In the report it took 225 s:

- the reader thread's parse-and-send time was 212.6 s, about 71 MB/s of input;
- the 32 partition workers spent 4,034 of their 4,818 worker-seconds (84%)
  flushing buckets to NFS.

The CPU use of about 100% is consistent with that one reader.

On SSD the phase takes 42.5 s in 3.0.3 and 15 s in 3.1.0. In both versions
the reader is the limit: 356 MB/s in 3.0.3, and about 1 GB/s in 3.1.0, whose
reader skips the per-byte scan for upper-case ACGT records. A single file is
still read by one thread, so 3.1.0's 32 workers are only 58% busy:

| 3.1.0 partition, 64 threads | Wall |
| --- | ---: |
| One file (default) | 14.6–15.9 s |
| One file, minimizer scan and buckets disabled (parse only) | 12.9 s |
| One file, decode threads not reserved (experimental patch) | 14.7–14.9 s |
| One file piped from `zstd -dc` | 33.2 s |
| The same input split into 64 files | 6.4 s |

The streamed partitioner reserves half of the remaining threads for
decompression even when the input is plain (`partition.rs:353`). With 64
threads and one file, that leaves 1 reader, 32 workers and 31 idle decode
slots. Giving those slots to workers changed nothing, because the reader is the
bottleneck. Splitting the file lets the direct path give each worker its own
input, which halves the phase.

### Local contraction under 250% CPU

On SSD this phase runs at 41.5 cores (3.0.3) and 60 cores (3.1.0), so the
limit is not in how work is scheduled. Workers pass their local unitigs and
discontinuity edges to shared writers under mutexes
(`ConcurrentLocalOutputSink::write`, `discontinuity.rs:13393`).

The reported time implies 112 MB/s for the volume 3.0.3 writes in this phase.
When a write blocks on NFS, the thread holding the lock blocks with it, and
the other workers queue behind it. The reported workers spent 9,787 s and
9,562 s in the two locked sections, 57% of all worker time. On SSD, 3.0.3
spent 43 s and 137 s there. In uncolored builds the first of these timers is
labelled "color resolve/write", but it measures the local-unitig bucket
writer.

The same lock limits scaling on fast storage. At 192 threads, edge emission
took 2,113 worker-seconds (142 s at 64 threads), and the phase was no faster:
35.0 s against 36.4 s.

### Materialization at 0–10% CPU

3.0.3's map phase writes 32.8 GB of coordinates. On SSD that takes 6.2 s at
57 cores; in the report it took 292.6 s, or 112 MB/s. Writes first fill the
page cache at full speed: that is the brief 1,600%. The writers then sleep in
the kernel's dirty-page throttling while the NFS client drains, which is the
disk sleep the reporter saw. 3.1.0 writes about 11 GB in this phase.

### The output is larger than the input

The FASTA holds 185,222,150 unitigs: 17,394,632,954 bases in 18,135,521,554
bytes. The bases are the 5,910,859,654 distinct 63-mers plus k − 1 = 62 bases
for each string. Those 62-base overlaps total 185.2 M × 62 = 11.48 Gbp, 66% of
all bases. Headers (`>0`) and line ends add 4 bytes per record, 0.74 GB in all.
The unitigs are short because a pangenome graph at k = 63 branches at every
variant: the mean unitig is 94 bp, or 32 k-mers.

The input is smaller only because its records are longer (mean 249 bp), so
they pay the 62-base overhead fewer times. The input is not free of repeats:
its 11.2 G 63-mer positions hold the 5.91 G distinct 63-mers about 1.9 times
each.

Any set of strings that holds each of these k-mers exactly once has
length = k-mers + strings × 62. Fewer strings is therefore the only way to
shrink the output; such a set is a spectrum-preserving string set (SPSS).

### Path cover

**History.** Cuttlefish 2's `--path-cover` built a maximal vertex-disjoint path
cover. During its pass over the edges, it kept an edge when both of the edge's
endpoint k-mer sides were still free (`Read_CdBG_Constructor::add_path_cover_edge`).
The C++ Cuttlefish 3 kept that code but switched it off
(`const auto path_cover = false;`), and the Rust implementation never had it.
The option is documented only on the C++ pages
(`website/src/content/docs/cpp/usage.md` and `differences.md`), which is
presumably where the reporter saw it.

**Measurement.** The gain was computed from the 3.1.0 unitigs with a
standalone prototype. It keys each unitig end by its canonical 62-mer and
joins ends that share one. It was checked against matchtigs 2.1.9:

- On a slice of 2 million unitigs from this graph, both produced the same
  eulertigs (684,226 strings, 52,088,180 bases). The prototype's greedy path
  cover was within 17 strings of matchtigs' pathtigs.
- On a synthetic pangenome, its path cover and eulertigs matched matchtigs'
  (11,590 strings, 2,712,963 bases).

| Representation | Strings | Bases | vs. unitigs | FASTA |
| --- | ---: | ---: | ---: | ---: |
| Unitigs (Cuttlefish) | 185,222,150 | 17,394,632,954 | — | 18.14 GB |
| Greedy path cover, cycles broken | 59,294,348 | 9,587,109,230 | −44.9% | 9.82 GB |
| Eulertigs (fewest strings without repeated k-mers) | 59,279,031 | 9,586,159,576 | −44.9% | 9.82 GB |
| Greedy matchtigs (pandedup; k-mers may repeat) | 28,689,049 | 8,257,687,692 | −52.5% | 8.34 GB |

The path-cover and eulertig FASTA sizes assume Cuttlefish's 4 bytes of header
and line ends per record. The other two are measured files.

- **Greedy is near optimal.** The greedy cover has 15,317 more strings (0.03%)
  than the eulertig optimum, one for each cycle it had to break.
- **Matchtigs** go 14% further, but repeat k-mers. Dedicated tools already
  produce them. pandedup took 6 min 7 s and 15.1 GiB at 64 threads on these
  unitigs, and GGCAT has eulertig, greedy-matchtig and pathtig modes. matchtigs
  2.1.9 had read only 751 MB of the 18.1 GB unitig file after 4 min 13 s, and
  was stopped.
- **Graph model.** The prototype joins any two ends that share a (k − 1)-mer,
  as eulertigs do. Cuttlefish 2 joined only along (k + 1)-mers present in the
  input, so it could join fewer ends. That variant was not measured.

## Thread count

The two 3.1.0 builds below ran back to back with the same instrumentation.

| 3.1.0 | 64 threads | 192 threads |
| --- | ---: | ---: |
| Wall | 143.2 s | 150.4 s |
| Average cores | 32 | 54 |
| Peak RSS | 28.2 GiB | 45.6 GiB |
| Local contraction | 36.4 s at 61 cores | 35.0 s at 120 cores |
| Discontinuity contraction and expansion | 76.6 s at 17 cores | 80.5 s at 35 cores |
| Reduce | 10.6 s | 14.4 s |

Beyond 64 threads this build gets no faster and uses 17 GiB more memory:

- local contraction loses its gain to the edge-writer lock (see above);
- the reduce's slowest worker grows from 10.6 s to 14.4 s.

At 64 threads, discontinuity contraction and expansion take 77 of the 143 s,
on 17 cores. More threads only raise their CPU use. They are the largest
remaining compute cost on fast storage.

The largest subgraph bucket is about 100 times the mean size. Even so, local
contraction progress is steady in 3.1.0 at both thread counts, so skew is not
a factor here.
