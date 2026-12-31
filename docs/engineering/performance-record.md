# Rust rewrite architecture and performance

This document records the production architecture of the Rust rewrite and the
evidence required for performance-parity claims. Benchmark results are valid
only when C++ and Rust use the same inputs, `k`, minimizer length, input mode,
thread limit, storage, and host allocation.

## Production architecture

The implementation follows the Cuttlefish 3 external-memory algorithm instead
of constructing a global in-memory de Bruijn graph.

1. Input records are parsed without copying sequence fragments. Rolling packed
   k-mers and the C++ wyhash minimizer specialization produce weak super-kmers.
2. Partitioning size-sorts the complete source set and schedules it dynamically
   across the requested workers, matching the C++ partitioner. Each colored
   worker drains its atlas tails after a source; uncolored workers defer atlas
   tails until the source set is exhausted.
3. A 128-subgraph atlas is source-partitioned in place. The active worker pool
   drains worker-atlas chunks directly in worker order, matching the reference
   handoff and avoiding a second full counting-sort allocation.
4. Compressed buckets are decoded through borrowed packed records. Local
   subgraphs use a dense state arena indexed by a fast, non-adversarial hash
   table, then emit compact local-unitig, label, color-run, and blocked-edge
   streams.
5. The discontinuity graph uses a true blocked external edge matrix. Partition
   contraction follows C++'s high-to-low dependency order and emits prepared
   blocked edges directly from the concurrent table scan.
6. Expansion uses the C++ path-info propagation order and compact generation-
   tagged slots. Final mapping scatters path information into max-unitig
   coordinate buckets, followed by parallel bucket reduction and FASTA output.
7. Color sets are deduplicated in a concurrent repository using a fast hash,
   compact coordinates, varint sidecars, and positional writes.

The binary layouts are Rust-specific where a smaller or cheaper representation
is available; phase boundaries and dependency ordering remain equivalent to
C++.

## Adaptive resource policy

The Rust CLI derives its work directory from `std::env::temp_dir()` and, like
C++, defaults to one quarter of the available hardware threads (with an
eight-thread fallback when the host count is unavailable). `--threads` is an
upper bound used by every production phase; there are no dataset-size
crossovers or fixed 64-worker caps.

`-m, --max-memory <GiB>` is a Rust-only soft memory budget; the current C++
Cuttlefish 3 CLI has no corresponding option. It reduces partition,
local-contraction, and post-local concurrency according to their replicated
state estimates. Memory-induced worker reductions are rounded down to leave
headroom for workload-sized shared tables.
Largest-bucket graph tables, output buffers, and the colored repository impose
a workload-dependent minimum, so this option is not an RSS hard limit.
An explicit budget that admits every requested worker preserves the exact
request, including non-power-of-two counts. Only a phase whose estimate exceeds
the budget is rounded down. A regression test covers 96 requested workers at
both 24 GiB (96/96/96 workers) and 12 GiB (96/32/96 workers).

On the 1000-genome HumGut2 control, every point below produced 40,370,131
unitigs and 2,726,597,540 bases. Wall time and peak RSS were measured on the
same host and local filesystem:

| mode | threads | C++ wall | Rust wall | Rust/C++ | C++ RSS KiB | Rust RSS KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| uncolored | 32 | 19.81 s | 20.67 s | 1.043 | 9,260,764 | 9,258,312 |
| uncolored | 64 | 17.70 s | 18.62 s | 1.052 | 12,754,100 | 9,689,004 |
| uncolored | 128 | 21.50 s | 22.05 s | 1.026 | 17,995,892 | 10,495,064 |
| uncolored | 256 | 31.33 s | 22.35 s | 0.713 | 25,856,860 | 15,981,980 |
| colored | 32 | 23.03 s | 23.34 s | 1.013 | 9,964,708 | 10,100,644 |
| colored | 64 | 21.81 s | 19.93 s | 0.914 | 17,229,760 | 12,262,212 |
| colored | 128 | 24.31 s | 22.38 s | 0.921 | 31,056,452 | 20,184,668 |
| colored | 256 | 35.85 s | 25.50 s | 0.711 | 37,863,660 | 23,918,524 |

Uncolored is within 5.2% or faster throughout this matrix. Colored is within
1.3% at 32 threads and faster at 64, 128, and 256 threads. The colored result
uses C++-style direct worker-tail handoff: final worker-atlas tails retain
worker order instead of undergoing an extra Rust-only source counting sort.

The current soft-memory checks used 256 requested threads and the 1000-genome
HumGut2 control. Correct output was preserved at every point tested:

| mode | budget | partition/local/post workers | wall | peak RSS KiB |
| --- | ---: | ---: | ---: | ---: |
| uncolored | 8 GiB | 128/16/64 | 21.11 s | 7,958,716 |
| colored | 8 GiB | 128/16/64 | 25.63 s | 8,651,520 |
| colored | 16 GiB | 256/64/128 | 19.72 s | 14,657,080 |

Additional non-power-of-two controls used 96 requested threads. They catch a
previous policy bug which rounded 96 to 64 merely because `--max-memory` was
present, even when the estimate admitted all requested workers:

| mode | budget | partition/local/post workers | implementation | wall | peak RSS KiB |
| --- | ---: | ---: | --- | ---: | ---: |
| colored | none | 96/96/96 | C++ | 21.19 s | 23,838,576 |
| colored | 24 GiB | 96/96/96 | Rust | 18.63 s | 8,592,332 |
| colored | 12 GiB | 96/32/96 | Rust | 20.29 s | 7,540,308 |
| uncolored | none | 96/96/96 | C++ | 18.04 s | 16,139,028 |
| uncolored | 12 GiB | 96/32/96 | Rust | 17.43 s | 7,350,200 |

All four Rust controls emitted 40,370,131 unitigs and 2,726,597,540 bases.
The 12 GiB controls remain faster than C++ despite deliberately reducing only
local contraction to 32 workers. The external strand-normalizing comparator
also matched all 40,370,131 unitigs from the colored 12 GiB run to C++.

The colored 8 GiB run exceeds the requested value by 5.6%; its shared color
table and largest graph tables are not reducible by lowering worker count.
Uncolored remains below the requested limit. These checks validate budget
adaptation, not C++ memory-limit parity because Cuttlefish 3 exposes no such
limit.

## Engineering decisions

- Use phase-local bounded worker pools. The compact `k <= 31` path does not keep
  an idle global Rayon pool competing with explicit phase workers.
- Use fast deterministic hash functions for packed integer keys. Rust's default
  collision-resistant hasher is intentionally not used in graph hot paths.
- Grow worker-local graph maps from observed insertions and reuse them across
  subgraphs, matching the reference. There is no HumGut-derived vertices-per-
  weak-super-kmer preallocation factor.
- Keep labels, colors, edges, and path information external. Memory is bounded
  by the largest active bucket/table/window rather than total graph size.
- Preserve the C++ atlas order. Overflowed worker fragments and final worker
  tails are appended directly; the production path performs no extra global
  source counting sort.
- Use the active worker pool for atlas draining and bucket finalization, as the
  reference does; no Rust-only 16- or 4-worker cap remains.
- Compare unitigs after canonicalizing strand. A maximal unitig may legally be
  emitted in forward or reverse-complement orientation.

## HumGut2 acceptance result

The first authoritative colored parity run used 1000 genomes from
`/scratch3/tmp/humgut2/profile1000.list`, `k=31`, minimizer length 12, reference
mode, and a requested 256 threads. Rust bounds phase-local pools internally.

| implementation | process wall time | peak RSS | unitigs | bases |
| --- | ---: | ---: | ---: | ---: |
| C++ baseline | 20.60 s | 17,234,540 KiB | 40,370,131 | 2,726,597,540 |
| Rust | 19.92 s | 13,840,356 KiB | 40,370,131 | 2,726,597,540 |

The comparator confirmed that all 40,370,131 strand-normalized unitigs match.
Rust was 3.3% faster and used 19.7% less peak RSS on this run.

## HumGut2 scale results

A matched 5,000-genome run on the first 5,000 entries of `genomes.list` used
64 threads, `k=31`, minimizer length 12, cutoff 1, reference mode, and local
`/scratch3/tmp` storage. All implementations produced 179,767,076 unitigs and
11,337,993,544 bases. Internal local-unitig, edge-matrix, meta-vertex, and
path-info counts also matched exactly.

| path | implementation | wall time | peak RSS |
| --- | --- | ---: | ---: |
| colored | C++ | 73.28 s | 29,495,880 KiB |
| colored | Rust, direct worker tails | 75.89 s | 14,228,856 KiB |
| uncolored | C++ | 61.70 s | 26,122,016 KiB |
| uncolored | Rust, deferred atlas emission | 64.17 s | 14,231,404 KiB |

Colored Rust is 3.6% slower and uses 51.8% less memory at this rung. Uncolored
Rust is 4.0% slower and uses 45.5% less memory. Both satisfy the current 5%
scale-parity gate while preserving exact unitig and base counts.

At 1,000 genomes the same deferred atlas path completed in 18.81 s and used
13,893,160 KiB, versus 16.32 s and 23,481,744 KiB for C++. Partitioning took
1.62 s and performed exactly 16,384 flushes. This confirms the partition
optimization independently of the noisier downstream 5,000-genome phases.

### Current high-thread acceptance

The latest 5,000-genome runs used the same local filesystem and a process file
limit of 1,024 for Rust. C++ required a limit of 65,536. Rust preserves C++'s
1,024 maximal-unitig coordinate buckets when descriptors permit it and reduces
the fanout from the live descriptor count otherwise. Local contraction applies
the same accounting to its unitig buckets, weak-super-kmer readers, color
writers, and transient blocked-edge appends.

| mode | threads | C++ wall | Rust wall | Rust/C++ | C++ RSS KiB | Rust RSS KiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| uncolored | 128 | 63.10 s | 60.94 s | 0.966 | 30,692,100 | 25,799,636 |
| uncolored | 256 | 67.66 s | 62.21 s | 0.919 | 41,323,272 | 45,648,484 |
| colored | 128 | 73.14 s | 73.21 s | 1.001 | 42,448,572 | 47,550,812 |
| colored | 256 | 79.56 s | 71.20 s | 0.895 | 59,645,080 | 51,103,548 |

Rust is within 0.1% or faster at every high-thread point. The 256-thread
colored Rust run emitted the exact 179,767,076 unitigs and 11,337,993,544
bases. The 1,000-genome external comparator also matched all 40,370,131
strand-normalized unitigs after descriptor adaptation.

The 128-thread colored point was repeated immediately after its paired C++
run because an earlier Rust sample was 7.6% slower while the host load was
falling. The repeat was 73.21 seconds against C++'s 73.14 seconds. The
256-thread Rust run was 10.5% faster than C++ under the same scale workload.

On the 1,000-genome colored control at 256 threads, a matched descriptor A/B
showed that adaptation is not a hidden performance tax. With `RLIMIT_NOFILE`
1024, Rust selected 128 final coordinate buckets and completed in 20.50 seconds
at 14,332,044 KiB RSS. With a 65,536 limit, it retained C++'s 1,024 buckets and
completed in 21.95 seconds at 23,046,624 KiB RSS. Both emitted exact output;
the default-limit path was 6.6% faster and used 37.8% less peak memory. C++
still requires the raised descriptor limit on this workload.

The final no-preallocation uncolored binary also produced a 74.05-second
outlier while host load averaged 73; its unchanged post-local expansion alone
rose by about ten seconds. An immediate repeat completed in 62.21 seconds, in
line with the preceding 61.98-second run, while local contraction improved to
12.12 seconds. The outlier is not used as the acceptance sample.

C++ output at 128 and 256 threads is nondeterministic on this build. For
example, the 256-thread colored run emitted 179,764,872 records, and repeated
128-thread uncolored runs emitted different counts below the expected
179,767,076. These C++ timings remain useful performance baselines, but their
outputs cannot serve as high-thread correctness references. Rust's uncolored
5,000-genome output was checked against the known-good 64-thread C++ topology.

Subsequent profiling found that reverse-front local-unitig assembly compiled
the checked ASCII base conversion into range checks and indirect jump tables.
A valid-ASCII complement lookup reduced the 5,000-genome local contraction
from 22.77 s to 19.98 s, slightly faster than the C++ 20.46 s phase. Folding
the blocked contractor's lock into the unused high bit of its 62-bit k-mer key
and overlapping diagonal compression with non-diagonal block reads reduced a
matched 1,000-genome graph build from 18.13 s to 17.60 s (19.72 s process
wall, 13,376,800 KiB peak RSS). Counts remained exact at 40,370,131 unitigs
and 2,726,597,540 bases. A 5,000-genome validation reached local contraction
in 19.35 s and 48 of 128 discontinuity partitions in 2.8 s, but the execution
wrapper stopped the run before final output; do not treat that partial timing
as a completed parity result.

A later blocked-contraction migration replaced the Rust read-all-files barrier
with dynamically scheduled, aligned 1 MiB reads that immediately decode,
contract, and emit edges through reusable worker buffers. On the matched 5,000
genome input, contraction fell from 13.76 s to 9.02 s while preserving the
179,767,076-unitig / 11,337,993,544-base result. C++ takes 7.15 s, so this
closes 4.74 s of the 6.61 s contraction deficit but does not yet reach parity.
The same run completed in 77.53 s process wall time, down from 82.88 s; C++
remains at 61.70 s. A fused path-info `pread` experiment won on 1,000 genomes
but regressed at 5,000 and was rejected. Final collation now uses C++-style
32-bit bucket-local label offsets and packs flags into the 30-bit color-count
word, reducing its hot in-memory coordinate from 40 to 32 bytes. Scale timing
for that isolated layout change was collected under heavy host contention and
is not suitable as a new total-time acceptance result.

The uncolored local path now follows C++ for trivial maximal unitigs: unitigs
with no discontinuity exits are canonicalized and emitted during local
contraction instead of being written to local-coordinate buckets and reread by
the global collator. On 5,000 HumGut2 genomes this bypassed 60,463,337 unitigs,
reduced intermediate writes by about 5.8 GB, and lowered path-info mapping from
4.00 s to 3.62 s. The matched run completed in 77.16 s with exact counts, a
small improvement over 77.53 s; local contraction absorbed the canonicalization
cost. The 1,000-genome strand-normalized comparator still matched all
40,370,131 C++ unitigs exactly.

The materialized coordinate buckets now use the same native 32-byte layout as
the reducer's in-memory coordinate record. This removes the field-by-field
decode and narrowing pass that C++ avoids by loading `Unitig_Coord` records
directly. On the 1,000-genome control, reducer wall time fell from 1.51 to 1.33
seconds and the largest group's load time fell from 225 to 145 milliseconds.
The full build completed in 20.54 seconds and the topology comparator matched
all 40,370,131 C++ unitigs.

Expansion vertex path-info uses a native aligned 24-byte temporary record for
`k <= 31`, with rank and flags already packed for the compact lookup table.
The compact table uses byte-sized per-slot epochs instead of borrowing the two
unused high bits of a 62-bit `k=31` key. The old tags wrapped every four graph
partitions and repeatedly cleared the full table; epochs make all 128 normal
partition clears constant-time. A direct 5,000-genome A/B measured 34.12
seconds for epoch expansion and 73.32 seconds for the graph build, versus 37.84
and 77.44 seconds with the tagged-key table. Peak RSS was 37.79 GB versus 38.13
GB, and both runs emitted 179,767,076 unitigs and 11,337,993,544 bases.

Earlier profiling of the 5,000-genome colored partition identified a different
barrier.
Rust spends about 3.6-4.2 s scanning and packing, followed by 5.8-7.3 s of
window-level atlas collation and compression. C++ drains 64 KiB worker-local
atlas chunks during scanning. Whole-window pipelining was rejected because it
left partition time near 10 s and raised peak RSS to 36.2 GB. An initial attempt
to remove source collation was rejected because it retained other Rust-only
layout differences and moved work into local contraction.

The subsequent implementation drains 64 KiB worker-atlas chunks after source
boundaries and writes subgraph buffers once they reach 64 KiB. Exact source
sets are recovered with the reference algorithm's reusable bit-vector
deduplication. At 5,000 genomes this reduced colored partitioning to 6.16 s and
the measured full-run peak RSS to 14,563,704 KiB. The full run took 97.45 s,
but unchanged contraction, expansion, and reduction phases were substantially
slower during that shared-system run, so it is not a valid total-time A/B
against the earlier 78.70 s result. Keeping all 16,384 bucket descriptors open
was tested and rejected: partitioning regressed to 6.53 s.

The uncolored partitioner now uses the same bounded hierarchy as the C++
atlas: each worker retains one interleaved 64 KiB chunk per atlas, including
the destination graph ID, and drains records into 64 KiB subgraph buffers.
This replaces the graph-separated source-window representation, which created
over one million independently growing vectors at 64 workers. With the memory
bound moved to worker-atlas chunks, uncolored inputs use one globally balanced
source range rather than 2,048-source windows. On 5,000 genomes partitioning
took 3.943 s versus 3.838 s for C++, and partition peak RSS was 3.50 GB. The
complete Rust run took 69.16 s and 15,211,244 KiB peak RSS, produced the exact
179,767,076-unitig / 11,337,993,544-base totals, and remained 12.1% slower than
the 61.70 s C++ baseline while using 41.8% less peak memory. On the 1,000-genome
control, it completed in 16.49 s and 10,355,644 KiB; all 40,370,131
strand-normalized unitigs matched C++ exactly.

The CLI uses jemalloc by default. A feature-controlled mimalloc A/B on the
same 1,000-genome binary and input took 19.74 s and 13,380,700 KiB, versus
16.49 s and 10,355,644 KiB with jemalloc. Mimalloc is retained only as an
experimental build feature; it is 19.7% slower and uses 29.2% more memory on
this workload.

For `k <= 31`, blocked discontinuity edges now use the reference widths:
two 64-bit endpoints, a 16-bit weight, a 32-bit local-unitig coordinate, one
flags byte, and a 16-bit coordinate-bucket ID. This reduces each external edge
record from 31 to 25 bytes. The contraction table likewise stores its weight
as `u16`, reducing an atomic slot from 32 to 24 bytes. On 1,000 genomes the
change reduced graph construction from 15.176 to 14.640 seconds and
contraction from 2.848 to 2.707 seconds while preserving all 40,370,131
strand-normalized unitigs. The 5,000-genome run remained exact and reduced
peak RSS from 15,211,244 to 14,388,616 KiB; its 69.65-second wall time was
effectively flat on a noisy shared host, so the layout is retained for its
lower external I/O and memory footprint rather than claiming a scale runtime
win from that single sample.

The final path-info map now also matches the reference buffering condition:
each worker/bucket flush waits for independent 8 KiB coordinate and label
buffers (and an independent 8 KiB color buffer when colored), rather than
flushing when their combined size reaches 8 KiB. Materialized coordinates use
the reference `uint16_t` rank, local-unitig length, and per-unitig color count,
reducing the sortable record from 32 to 24 bytes. On the 5,000-genome
uncolored workload this reduced path-info reduction from 5.57 to 4.96 seconds,
graph construction from 64.25 to 62.92 seconds, process wall time from 68.36
to 67.00 seconds, and external writes by about 11.4 GB. The run emitted the
exact 179,767,076 unitigs and 11,337,993,544 bases. A 1,000-genome colored run
also completed without a width overflow and emitted the exact 40,370,131
unitigs and 2,726,597,540 bases in 17.42 seconds of graph time with 12,478,300
KiB peak RSS.

Diagonal contraction now preserves its endpoint hash-table allocation across
all 128 partitions, matching the lifetime of C++'s
`ankerl::unordered_dense` workspace. Reconstructing and reserving a new Rust
table per partition was insignificant at 1,000 genomes but costly at scale.
On 5,000 genomes, reuse reduced measured diagonal compression from about 3.9
to 2.93 seconds and total discontinuity contraction to 8.65 seconds. The run
retained the exact 119,303,739 meta-vertex and 713,577,963 expanded path-info
counts and produced the exact final unitig/base totals.

Path-info reduction now retains one materialized coordinate, label, and color
buffer per worker and grows each buffer only to that worker's largest group.
This mirrors the reference reducer's max-bucket workspaces and removes repeated
allocation and initialization for every group. On the 5,000-genome uncolored
workload, reduction fell from 5.11 to 2.88 seconds and graph construction took
61.93 seconds, compared with 61.70 seconds for C++. An external canonical
comparison confirmed that all 179,767,076 unitigs match C++ topology. The
1,000-genome colored workload completed in 16.44 seconds and emitted the exact
40,370,131 unitigs and 2,726,597,540 bases. Multi-shard tests cover label and
color-offset rebasing, and the generated two-source fixture passes
source-derived color validation.

Colored materialized buckets now match C++'s coordinate/color split: the
24-byte coordinate stores both the color offset and count, while the color
sidecar is one contiguous native `UnitigColor` array. The earlier Rust format
wrote an extra count word per colored coordinate and reconstructed spans while
loading. On 5,000 genomes, raw color arrays reduced mapping from 4.74 to 4.29
seconds, reduction from 3.67 to 3.34 seconds, graph construction from 69.00 to
67.41 seconds, and filesystem output by about 2.8 GB. Process wall time was
73.75 seconds and peak RSS was 14,387,348 KiB, versus C++ at 73.28 seconds and
29,495,880 KiB. The run emitted the exact 179,767,076 unitigs and
11,337,993,544 bases; the 1,000-genome topology and source-derived colored
fixture also pass.

The 5,000-genome topology can be compared exactly with bounded memory:

```bash
python3 scripts/compare_colored_fasta.py \
  --cpp-fasta /scratch3/tmp/humgut2/scale5000/cpp-uncolored3.fa \
  --rust-fasta /scratch3/tmp/humgut2/scale5000/rust-uncolored.fa \
  --topology-only --external-work-dir /scratch3/tmp/cf3-compare -k 31
```

Colored local contraction now resolves source sets directly into the final
8-byte `UnitigColor` coordinate runs. The production path no longer builds a
source-bearing `LocalUnitigColorRun` vector for every local unitig and then
allocates a second vector to repack it in the output sink; that richer form is
retained only by the test/helper API. On 5,000 HumGut2 genomes, local
contraction fell from 33.04 to 31.07 seconds and peak RSS from 14,229,424 to
14,067,268 KiB. On 10,000 genomes, local contraction fell from 63.57 to 55.41
seconds, process wall time from 127.73 to 126.20 seconds, and peak RSS from
16,102,060 to 15,674,340 KiB. The run preserved the exact 277,146,851-unitig /
16,550,721,590-base result. The 1,000-genome external comparator matched all
40,370,131 strand-normalized C++ unitigs, and all core color/source tests pass.
Unchanged blocked contraction and expansion were slower in the accepted 10,000
genome run, absorbing most of the 8.17-second local-stage gain; those phases
are the next profiling target.

The accepted colored partitioner removes source windows entirely. Inspection
of the active C++ small-source path showed that it does not run a final source
counting sort: overflowed worker-atlas chunks and final worker tails are
appended in worker order. Migrating that behavior directly reduced the
1,000-genome 64-thread run from 29.06 to 19.93 seconds and the 5,000-genome run
from 80.73 to 75.89 seconds. The latter is within 3.6% of C++ and uses 51.8%
less peak RSS.

The colored local scheduler no longer applies its historical 64-worker cap.
That cap addressed allocator and sink contention in the older source-bearing
color-run path, but direct packed color resolution and bucketed local output
removed those bottlenecks. In a paired 10,000-genome run with 256 requested
threads, Rust local contraction fell from 53.57 to 34.61 seconds and total
process wall time fell from 121.69 to 99.59 seconds. Peak RSS increased from
15,699,600 to 25,846,328 KiB, still 62% below the paired C++ peak of
68,087,012 KiB. C++ completed in 109.51 seconds, so Rust was 9.1% faster on
the paired run. Rust and C++ produced the same 1,100,356,370 local unitigs,
182,024,288 meta-vertices, 1,005,346,617 expanded path-info records, and final
277,146,851-unitig / 16,550,721,590-base result. The 1,000-genome external
comparator also matched all 40,370,131 strand-normalized unitigs under the
256-worker scheduler.

Local contraction now emits each completed unitig directly into the local
output representation instead of first retaining every `LocalUnitig` and then
making a second pass to classify unitigs and prepare blocked edges. Colored
contraction retains only the compact pending color runs needed for resolution.
Subgraph groups are scheduled by compressed bytes, matching the C++
longest-bucket-first policy more closely than the previous logical-record
ordering. On the 5,000-genome uncolored workload, direct emission reduced local
contraction from 14.64 to 12.54 seconds and preserved all 179,767,076 canonical
unitigs. A repeated colored run completed in 68.25 seconds and 22,119,004 KiB
RSS, versus C++ at 73.28 seconds and 29,495,880 KiB.

Earlier builds used a two-billion-exit crossover to cap post-local work at 64
threads. That dataset-specific policy has been removed. Every unrestricted
phase now receives the user-requested thread count, while an explicit soft
memory budget can reduce phase concurrency. The 32/64/128/256 control matrix
above verifies parity across thread counts; the 5,000-genome 64-thread
uncolored run completed in 64.17 seconds versus C++ at 61.70 seconds and
emitted the exact 179,767,076-unitig topology.

The Rust command was:

```bash
CF3_RS_PROFILE_RSS=1 /usr/bin/time -v \
  target/release/cuttlefish build \
  --list /scratch3/tmp/humgut2/profile1000.list \
  --kmer-len 31 --min-len 12 --ref --color --threads 256 \
  --output /scratch3/tmp/humgut2/profile1000-inplace16.fa \
  --work-dir /scratch3/tmp/humgut2/profile1000-inplace16-work
```

Topology was checked with:

```bash
python3 scripts/compare_colored_fasta.py \
  --cpp-fasta /scratch3/tmp/humgut2/cpp-profile1000-current.fa.fa \
  --rust-fasta /scratch3/tmp/humgut2/profile1000-inplace16.fa.fa \
  --topology-only -k 31
```

## Scale-validation protocol

Use at least three rungs: the 1000-genome control, a larger subset, and the full
31,225-genome HumGut2 list when resources permit. Run colored and uncolored
paths separately. For every rung:

1. Build the same ordered input list for both programs.
2. Set `PARLAY_NUM_THREADS` for C++ and pass `--threads` to Rust.
3. Raise `RLIMIT_NOFILE` equally and use separate work directories on the same
   local filesystem.
4. Capture complete stdout, stderr, `/usr/bin/time -v`, binary revision, command
   line, and intermediate/output byte counts.
5. Require equal unitig count and base count.
6. Require exact strand-normalized FASTA multiset equality. For colored runs,
   validate source-derived colors on a tractable subset as well.
7. Report process wall time and peak RSS, not selective phase timers.

The authoritative full-corpus comparisons used all 31,225 genomes, `k=31`,
minimizer length 12, reference mode, 256 requested threads, and paired runs on
`/scratch3/tmp`. The direct-emission colored path completed in 3:18.25 with
37,574,892 KiB peak RSS; C++ completed in 3:47.25 with 88,006,804 KiB peak
RSS. Rust was 12.8% faster and used 57.3% less peak memory. The direct-emission
uncolored path completed in 2:49.11 with 42,467,428 KiB peak RSS; C++ completed
in 3:12.36 with 62,787,908 KiB peak RSS. Rust was 12.1% faster and used 32.4%
less peak memory.

Both Rust modes produced 1,987,425,531 local unitigs, 1,780,367,364 blocked
edges, 360,512,617 meta-vertices, 1,780,691,705 expanded path-info records, and
the final 567,570,784 unitigs / 31,235,773,275 bases. The native external-memory
comparator streamed both full FASTA files and matched all 567,570,784
strand-normalized unitigs with zero one-sided records. The 1,000-genome
source-derived fixture supplies the corresponding color-content check.

Repeated full C++ runs were not topology-deterministic at high thread counts;
an experimental slot-lock change reduced but did not eliminate that mismatch
and was not retained. Full-scale Rust colored/uncolored equality is therefore
the deterministic topology gate, while tractable matched C++ runs remain the
cross-implementation topology gate.

The best pre-parity full-corpus Rust implementation took 8:40.59 and
22,354,288 KiB RSS. The current direct packed-color path is 2.63 times faster;
its higher peak memory is the deliberate consequence of honoring all 256
requested local workers rather than applying the obsolete 64-worker cap.

## Read-mode performance record

Reference workloads drove every measurement above. Read workloads were never
benchmarked, and they exposed a structural limit that reference input hides.

`BuildParams::partition_workers` clamps workers to the input *file* count, and
the production partitioner gives each worker one whole file. Sequencing-read
input is a handful of very large files, so partitioning ran on two cores of 256
for a two-file input, and its cost was identical at `--threads 4` and
`--threads 256`. On `SRR105788_{1,2}.fastq.gz` (4.4 GB gzip, `k=31`, `l=15`),
partitioning took 48.3 s of a 63.9 s build at either thread count.

Two changes address this. The gzip backend moved from `flate2`'s default
`miniz_oxide` to `zlib-rs`, the pure-Rust port of zlib-ng, which is enabled with
`flate2`'s `zlib-rs` feature and introduces no C code. The partitioner then
gained a streamed path: when the input presents fewer files than requested
workers, one reader thread per file decompresses and assembles records into a
bounded pool of recyclable fragment batches, and every requested worker drains
that pool to run the minimizer scan and bucket packing. This mirrors the C++
partitioner's chunk queue (`Graph_Partitioner::read_chunks`). Inputs with at
least as many files as workers keep the direct one-file-per-worker path
unchanged, so reference-mode behavior and tuning are untouched.
`CF3_RS_DIRECT_PARTITION=1` forces the direct path for A/B measurement.

| stage | wall | partition | peak RSS |
| --- | ---: | ---: | ---: |
| baseline | 63.91 s | 48.32 s | 13.0 GB |
| `zlib-rs` | 56.88 s | 40.94 s | 12.6 GB |
| streamed partitioner | 32.07 s | 15.82 s | 12.2 GB |
| C++ | 68.54 s | — | 19.8 GB |

Partitioning is 3.05 times faster and the build 1.99 times faster; against C++
the build is 2.14 times faster using 38% less memory. Every run emitted the
exact 13,309,867 unitigs and 1,223,963,745 bases, and `cuttlefish compare`
matched all 13,309,867 strand-normalized unitigs against both the previous Rust
output and a C++ reference.

Read rungs at 256 threads with the accepted build, all counts exact:

| dataset | files | gzip bytes | before | after | C++ |
| --- | ---: | ---: | ---: | ---: | ---: |
| `SRR105788` pair | 2 | 4.4 GB | 63.91 s | 30.87 s | 68.54 s |
| `ggallus` | 12 | 23 GB | 92.62 s | 55.19 s | 91.33 s |
| `SRR622461_1` | 1 | 2.4 GB | — | 52.60 s | — |
| `mbal` | 4 | 48 GB | — | 167.68 s | — |

`mbal` is the remaining limit rather than a win. Two of its four files hold 96%
of the data, so only four reader threads can be used and 145.9 s of its 167.7 s
is partitioning. Single-member gzip cannot be split without a speculative or
indexed decoder, so reader-side parallelism is bounded by the file count. Inputs
that are one enormous gzip member will stay decompression-bound.

## Descriptor and fanout policy

Maximal-unitig coordinate buckets were previously fixed at C++'s 1024 and
reduced only when `RLIMIT_NOFILE` forced it. Two experiments revised that.

Making `OpenMaterializedWriterCache` a real descriptor budget — its `limit` was
set to the bucket count, so its eviction path never ran — was rejected. A
mapping worker scatters every batch across all buckets, so a writer cache
smaller than the bucket count thrashes. Capping open writers to 768, 256, 128,
and 64 cost 8.7%, 24%, 29%, and 31% of wall time on the colored 10,000-genome
workload at 256 threads. Under `ulimit -n 1024` the evicting plan took 52.59 s
against 39.70 s for the existing fanout-reducing plan.

Reducing the fanout itself was the actual lever. On the same workload:

| buckets | wall | peak RSS | descriptor peak |
| ---: | ---: | ---: | ---: |
| 1024 | 42.17 s | 35.8 GB | 3562 |
| 512 | 40.53 s | 25.4 GB | 2057 |
| 256 | 39.56 s | 28.3 GB | 1285 |
| 128 | 38.95 s | 24.4 GB | 978 |
| 64 | 39.04 s | 22.8 GB | 974 |

Two opposing costs decide the fanout. Each mapping worker keeps staging and a
writer per bucket, which favours fewer buckets as workers increase. But the
reducer sizes its per-worker workspaces from the *largest* bucket, so halving
the fanout doubles that workspace in every worker, which favours more buckets as
the graph grows.

A thread-count rule captured only the first effect and was wrong at scale. On
149,998 Salmonella assemblies at 256 threads, narrowing to 256 buckets cost 33%
more peak memory than 1024 — 74.9 GB against 50.3 GB — for no time difference,
exactly inverting the 10,000-genome result. A 50,000-genome guard had not been
A/B'd on fanout and did not catch it.

The fanout is therefore chosen from bucket *size*, using the local-unitig base
count already carried in the inputs: at 128 threads or more it narrows to 256
buckets only while each would hold at most 64 MiB of local-unitig bases, and
otherwise keeps Cuttlefish's 1024. Measured colored runs at 256 threads:

| genomes | local unitig bases | fanout | wall | peak RSS |
| ---: | ---: | ---: | ---: | ---: |
| 10,000 | 1.21e10 | 256 | 39.94 s | 26.9 GB |
| 50,000 | — | 1024 | 1:54.63 | 39.8 GB |
| 149,998 | 4.38e10 | 1024 | 4:43.26 | 49.9 GB |

Below 128 threads the full fanout is always used, so that path is unchanged.
`CF3_RS_MCOORD_BUCKETS` overrides the fanout for measurement.

A related observation: before this change, running with a *lower* descriptor
limit was already both faster and lighter than running with a generous one
(39.70 s and 22.5 GB at `ulimit -n 1024` versus 42.58 s and 33.5 GB unrestricted).
The tool was leaving that on the table whenever descriptors were plentiful.

## Rejected experiments

- **Link-time optimization.** `lto = "fat"` with `codegen-units = 1` was 1.4% to
  2.7% slower on reference workloads across interleaved repeats, for about 1.8%
  on read workloads, at 4.6 times the build time. Reverted.
- **Materialized writer eviction.** Described above.

## Colored repository at scale

The fixed color table is capped at 2^26 slots and diverts to an `scc` overflow
map once three quarters full, after which every lookup on a saturated table
spins in `wait_until_quiescent`. On 10,000 and 50,000 Salmonella assemblies the
table reported 67,108,864 slots and **zero** overflow entries, so this cliff is
not reached on that corpus and the redundancy of a single-species collection
keeps the distinct-color-set count far below the cap.

At 149,998 assemblies the table does saturate, reporting 67,108,864 slots and
36,810,127 overflow entries. Admitting all of them into the primary table — by
raising both the estimate ceiling and the slot cap, which produced a
134,217,728-slot table with zero overflow — changed nothing measurable: the
colored full-corpus build took 4:42.34 and 75.0 GB against 4:41.22 and 75.7 GB
for the saturated configuration. Overflow is a slope, not a cliff, and the
`scc` map absorbs tens of millions of colors at the cost of the flat table.
The default ceiling is therefore unchanged; `CF3_RS_EXPECTED_COLORS` and
`CF3_RS_COLOR_TABLE_SLOTS` expose both bounds for further measurement.

`AtomicColorTable::entry` now resolves an already-published key with a plain
probe before touching `active_insertions`, which previously performed a
`fetch_add` and `fetch_sub` on one shared cache line for every call including
pure hits. `wait_until_quiescent` latches once the counter drains, since
saturation stops further increments. Both measured neutral on the workloads
tested here — colored 10,000 genomes at 256 threads was 40.52 s median either
way — and are retained for the contention they remove rather than a measured
win. The 2,097,151-source ceiling is now a `TooManySources` error raised during
partitioning instead of an assertion inside a contraction worker.

## Full-corpus Salmonella acceptance

149,998 of the 149,999 assemblies in `/scratch4/rob/blackwell_salmonella`,
`k=31`, minimizer length 12, reference mode, 256 requested threads. One input,
`SAMEA2674605.contigs.fa.gz`, is zero bytes; `gzip -t` and the pre-change binary
reject it identically, and it is excluded. `--skip-unreadable` now allows such a
corpus to build without curating the list by hand.

| mode | wall | peak RSS | descriptor peak | unitigs | bases |
| --- | ---: | ---: | ---: | ---: | ---: |
| uncolored | 3:42.82 | 65,858,656 KiB | 1033 | 252,487,658 | 16,417,233,428 |
| colored | 4:43.26 | 52,325,000 KiB | 3593 | 252,487,658 | 16,417,233,428 |

Colored and uncolored agree exactly, which is the deterministic topology gate at
this scale.

Matched against C++ on the same corpus, colored, same host and filesystem:

| threads | impl | wall | peak RSS | descriptor peak | unitigs |
| ---: | --- | ---: | ---: | ---: | ---: |
| 16 | Rust | 21:44.64 | 10.2 GB | 3113 | 252,487,658 |
| 16 | C++ | 24:33.02 | 10.9 GB | 27,915 | 252,487,658 |
| 32 | Rust | 11:48.29 | 11.9 GB | 3145 | 252,487,658 |
| 32 | C++ | 13:12.56 | 17.1 GB | 27,980 | 252,487,658 |
| 64 | Rust | 7:21.32 | 15.7 GB | 3209 | 252,487,658 |
| 64 | C++ | 7:33.78 | 28.3 GB | 28,109 | 252,487,658 |
| 256 | Rust | 4:43.08 | 44.6 GB | 3588 | 252,487,658 |
| 256 | C++ | 8:34.00 | 69.4 GB | 28,878 | 252,481,862 |

Rust is ahead on wall time and peak memory at every point. Its margin is not
monotonic — 11.4%, 10.6%, 2.7%, then 81.6% — because 64 threads is C++'s best
scaling step (1.75 times from 32) after which it degrades, running 1.13 times
*slower* at 256 than at 64. Rust improves throughout but sub-linearly: 1.84,
1.60, and 1.56 times for the 16-to-32, 32-to-64, and 64-to-256 steps.

Memory parity is closest at 16 threads, where the two are 6.4% apart. Rust's
advantage comes largely from per-worker replicated state that barely exists at
low worker counts, so the gap widens with thread count rather than being a
constant factor.

The 16-thread point is worth noting on its own: a 150,000-genome colored graph
builds in 10.2 GB, which fits a modest machine.

Below 128 threads C++ is deterministic and both implementations emit identical
counts at full corpus scale, so only the 256-thread C++ output is unusable.

Smaller reference rungs at low thread counts, all counts matching:

| genomes | mode | threads | Rust | C++ | Rust RSS | C++ RSS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1,000 | uncolored | 16 | 23.78 s | 26.03 s | 4.2 GB | 5.8 GB |
| 1,000 | uncolored | 32 | 15.99 s | 17.57 s | 5.3 GB | 8.6 GB |
| 1,000 | colored | 16 | 28.43 s | 31.39 s | 6.2 GB | 6.9 GB |
| 1,000 | colored | 32 | 18.97 s | 22.51 s | 7.9 GB | 9.3 GB |
| 10,000 | uncolored | 16 | 1:28.12 | 1:30.74 | 4.8 GB | 6.8 GB |
| 10,000 | uncolored | 32 | 52.32 s | 54.79 s | 5.6 GB | 10.8 GB |
| 10,000 | colored | 16 | 1:56.01 | 2:05.89 | 7.0 GB | 8.6 GB |
| 10,000 | colored | 32 | 1:08.59 | 1:15.46 | 8.8 GB | 11.7 GB |

`cuttlefish compare` matched all 252,487,658 strand-normalized unitigs between
the two 64-thread outputs, so the implementations are verified identical at full
corpus scale, not merely equal in count. C++'s 5,796-unitig deficit at 256
threads is therefore a function of thread count rather than workload.

## Dense path-info arrays dominated peak memory

Tracing RSS across phases showed the peak was not where the earlier fanout work
assumed. At 64 threads it arrived during the path-info map, which added 25.5 GB
on top of 13.7 GB; at 256 threads the reduce phase added a further 31.5 GB.

The map phase builds a dense array with one 16-byte `DenseLocalPathInfo` per
local unitig *in the bucket being processed*, and keeps one per worker. Local
unitig buckets were capped at the worker count, so the total was

    workers * (local_unitigs / buckets) * 16  =  local_unitigs * 16

independent of thread count — 18.2 GB for the 1,136,040,479 local unitigs of
149,998 assemblies, which is exactly the amount the phase trace could not
otherwise account for.

Each worker now owns a private contiguous span of several buckets and rotates
through them, so bucket ownership stays worker-exclusive and the writer mutexes
stay uncontended, while each bucket — and therefore each dense array — shrinks
by the oversubscription factor. Total buckets are capped at 1024, because the
extra files are nearly free at 64 workers but cost 3.3% of wall time at 256.

| workload | before | after |
| --- | ---: | ---: |
| 149,998 colored, 64 threads | 7:13.75, 39.2 GB | 7:21.32, 15.7 GB |
| 149,998 colored, 256 threads | 4:43.26, 49.9 GB | 4:43.08, 44.6 GB |
| 10,000 colored, 64 threads | 49.12 s, 16.0 GB | 49.00 s, 12.0 GB |
| 10,000 colored, 256 threads | 39.94 s, 26.9 GB | 40.18 s, 25.9 GB |

Peak memory falls 60% at 64 threads and 25% at 10,000 genomes, for 1.7% of wall
time at the full-corpus 64-thread point and nothing measurable elsewhere.

## Allocation and inner-loop cleanups

Four changes, measured together on interleaved repeats:

- `complement_ascii` is now a 256-entry lookup table built at compile time from
  `Base::from_ascii(..).complement().to_ascii()`, so it is equivalent by
  construction (a test asserts this for all 256 bytes). Reverse-strand label
  assembly complements one base at a time, and the enum path compiled to range
  checks and a jump table.
- The direct-FASTA writer reused a header buffer instead of allocating a `Vec`
  per unitig, and stopped cloning a `PathBuf` per record purely to build an
  error that is almost never constructed.
- Expansion takes `compressed_diagonal_edges` from the contraction instead of
  deep-copying it. The caller drops the contraction immediately afterwards, so
  the copy was pure waste.
- `add_prepared_edges` counts phi and diagonal edges inside its existing loop
  rather than making two further passes over the batch.

| workload | before | after |
| --- | ---: | ---: |
| Salmonella 10,000, colored, 256 threads | 40.64 s | 39.73 s |
| Salmonella 10,000, uncolored, 256 threads | 34.83 s | 34.44 s |
| `SRR105788` read, 256 threads | 29.56 s | 28.98 s |

Read-mode peak RSS also fell from about 9.7 GB to 9.0 GB. All counts were
preserved and `cuttlefish compare` matched all 51,644,203 strand-normalized
unitigs against the deterministic 64-thread C++ reference.

## The single-large-gzip limit

`mbal` is the workload this does not help. Its four files are 21.4 GB, 2.2 GB,
21.4 GB, and 2.2 GB, so only four reader threads apply and the two large files
dominate: 145.9 s of a 167.7 s build is partitioning. That works out to about
147 MB/s of compressed input per reader, which is the single-thread `zlib-rs`
inflate rate. Reader parallelism is bounded by file count because a gzip member
is a single LZ77 stream: block boundaries are not byte-aligned, are not indexed,
and back-references reach up to 32 KiB into already-decoded output.

Surveyed options, none currently adoptable under a pure-Rust dependency policy:

| approach | status |
| --- | --- |
| `rapidgzip` crate | Rust bindings over the vendored C++ decoder; violates the no-C-code policy |
| `gzp` | parallel *compression*, and decompression only for block formats (BGZF, mgzip); no arbitrary-gzip parallel decode, and its backends are not pure Rust |
| `flate2` + `miniz_oxide`/`zlib-rs` | pure Rust, single-threaded decode only |
| pugz | C++, and restricted to text whose bytes lie in 9-126 |

There is no pure-Rust parallel gzip decoder. The `flate2` maintainers have
discussed adopting the rapidgzip approach but nothing exists.

**This survey is now obsolete.** `rapidgzip-core` -- a pure-Rust
reimplementation of the rapidgzip algorithm on the same zlib-rs backend
`flate2` already uses here -- has since been published and is adopted; route 3
below happened, externally. See "Parallel plain-gzip inflation" at the end of
this document for the measured result: `mbal` partitioning fell from 135.1 s
to 64.1 s and wall from 2:35.2 to 1:24.0, means of two order-alternated pairs.

Three routes remain, in increasing order of effort:

1. **Exploit block-structured input when present.** Implemented. BGZF
   concatenates independent gzip members and records each member's compressed
   size in a `BC` extra-field subfield, so members are located by reading headers
   alone and inflated concurrently. `crate::bgzf::ParallelBgzfReader` deals whole
   blocks round-robin to a worker pool and returns them in the same rotation, so
   the decompressed byte stream is identical to a serial decode and parsing is
   untouched. Detection reads the first 64 bytes; plain gzip falls back to the
   serial decoder at no cost.

   On a 1.66 GB BGZF transcode of `SRR197985_1` (6.3 GB of payload) at 256
   threads, against the same data as plain gzip:

   | input | wall | partition | graph build |
   | --- | ---: | ---: | ---: |
   | plain gzip | 20.80 s | 11.65 s | 9.04 s |
   | BGZF | 16.81 s | 7.34 s | 9.35 s |

   Partitioning is 37% faster and the build 19% faster, with the graph phase
   unchanged, confirming the gain is confined to decompression. Both emitted
   9,714,930 unitigs and 682,165,789 bases. The remaining serial work in a
   reader is record assembly, which bounds the speedup well below the worker
   count. Sequencer and SRA FASTQ is usually single-member, so this helps
   callers who control their own compression — including anyone willing to
   transcode once with `bgzip` or `rebgzf`.
2. **Persist a gzip index.** One serial pass records the bit offset and 32 KiB
   history window at chosen block boundaries; later runs over the same file seek
   and inflate in parallel. This does not help a first run, which is the common
   case for a one-shot assembly, and adds a sidecar file to manage.
3. **Implement rapidgzip-style speculative parallel inflate in Rust.** Workers
   start at arbitrary offsets, find plausible deflate block headers by trial and
   error, decode with an unknown initial window, and reconcile once the true
   window arrives from the preceding chunk. This is the only route that speeds
   up a first pass over an arbitrary single-member gzip, and the published
   speedups are large, but it is a substantial standalone project and a
   correctness-critical one.


## Closing the uncolored partition gap

Uncolored full-corpus builds trailed C++ at 16, 32, and 64 threads while
leading everywhere else. Bisecting both implementations at the same phase
boundaries located the cause precisely, after several plausible explanations
failed to survive measurement.

Diagnostic switches make the phases separable: `CF3_RS_EXIT_AFTER_PARTITION`
and `CF3_EXIT_AFTER_SPLIT` stop each implementation after partitioning,
`CF3_RS_SCAN_ONLY` and `CF3_SCAN_ONLY` suppress record emission, and
`CF3_RS_PARSE_ONLY` additionally suppresses the minimizer scan.

On 10,000 genomes as plain FASTA, the original split was:

| stage | Rust | C++ |
| --- | ---: | ---: |
| parse | 0.708e12 | — |
| minimizer scan | 4.350e12 | — |
| scan total (parse + minimizer) | 5.257e12 | 3.274e12 |
| emit | 1.790e12 | 3.024e12 |
| partition total | 7.634e12 | 6.298e12 |

Rust's emit path was already 41% cheaper than C++'s; the entire deficit, and
more, was in scanning. Four changes addressed it:

| change | partition instructions |
| --- | ---: |
| baseline | 7.634e12 |
| `PEXT` label packing | 7.141e12 |
| single bulk record write | 7.047e12 |
| vectorized line append | 6.848e12 |
| fused scan loop | 5.763e12 |

The last is the substantive one. The scan ran as a per-base window walker
invoking a visitor closure, plus a closure tracking super-k-mer boundaries.
Disassembly showed the closure was never inlined, so its state lived in a
closure environment and was reloaded and stored through memory on every base,
on top of a call. `#[inline(always)]` did not persuade the compiler; merging
the loops did, and the visitor now runs once per weak super-k-mer.

Rust's partition is now cheaper than C++'s: 5.763e12 instructions against
6.298e12, and 106.6 s against 113.5 s on the full corpus at 64 threads.

| threads | Rust before | Rust after | C++ |
| ---: | ---: | ---: | ---: |
| 16 | 15:15.10 | 14:05.75 | 14:42.67 |
| 32 | 8:21.99 | 7:48.26 | 8:02.13 |
| 64 | 5:12.76 | 4:57.06 | 4:48.37 |

Rust leads at 16 and 32 threads and trails by 3.0% at 64. Colored improved to
7:00.71 at 64 threads against C++'s 7:33.78, and read mode to 29.51 s. All
counts exact.

### Rejected along the way

Each was measured and reverted: atlas-lock scope (partition 4% worse), bucket
compression as an uncolored default (7-8% slower at 32-64 threads), retained
bucket-file handles (2% at 32 threads for eight times the descriptors),
jemalloc decay tuning (11.6% slower), a smaller per-file read buffer (no
effect), and a seed-0 wyhash specialization (already constant-folded). Two
hypotheses were disproved outright: C++'s ISA-L inflate accounts for only 8%
of the gap, and page faults concentrate downstream of partitioning rather than
in file reading.

## Closing the collation gap

Collation trailed C++ at every thread count, unlike local contraction which
only differed at 64. Splitting the phase against matched C++ runs on the full
Salmonella corpus showed the deficit was not where it looked:

| sub-phase | C++ t64 | Rust t64 | Δ |
| --- | ---: | ---: | ---: |
| discontinuity contraction | 9.15 | 11.38 | +2.24 |
| expansion | 31.97 | 29.12 | −2.85 |
| path-info map | 4.06 | 5.43 | +1.37 |
| path-info reduce | 4.68 | 4.28 | −0.40 |
| unattributed | — | 4.08 | +4.08 |

Rust already led on expansion and reduce. The largest single item was time no
timer accounted for, and it was flat across thread counts — 4.09 s at 16, 4.56 s
at 32, 4.26 s at 64 — which rules out anything that scales with workers.

Instrumenting the untimed statements between phases found it: `remove_dir_all`
on the edge-matrix block directory cost **3.835 s**, single-threaded, on the
critical path. A second `remove_dir_all` over the expansion buckets cost about
0.9 s and sat *inside* the map timer, which is most of why map appeared slower.
The neighbouring suspects were nothing: dropping the contraction table took
0.004 s and `malloc_trim` 0.000 s.

Nothing downstream reads either directory. `spawn_background_dir_removal`
unlinks them on eight threads — the work is syscall-bound, so a handful of
threads saturates the filesystem without competing for the cores map and reduce
are using — and the caller joins before returning so the work directory is
still clean when the build finishes. The join measures 0.000 s at every thread
count: the removal completes entirely within the phases it now overlaps.

| threads | collation before | collation after | residual before | residual after |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 90.10 | 86.77 | 4.09 | 0.02 |
| 32 | 65.44 | 57.61 | 4.56 | 0.03 |
| 64 | 54.30 | 50.00 | 4.26 | 0.06 |

Post-local total against C++ at 32 threads went from +9.29 s to +1.46 s. Wall
time is 7:38.51 at 32 threads against C++'s 8:02.13, and 4:55.00 at 64 against
4:48.37. Topology is unchanged: 252,487,658 strand-normalized unitigs match the
predecessor binary exactly, on a byte-identical FASTA.

Wall-time deltas are noisier than the phase timers here. The 16-thread run
recorded 14:06.81 against a 14:05.75 baseline despite collation improving 3.3 s,
because partition and local contraction — phases this change does not touch —
happened to run 4.4 s slower on that pass. Run-to-run spread on the earlier
phases is roughly ±4 s at this scale, so the collation timer is the signal.

Trivial (exit-free) local unitigs now go straight into the output FASTA instead
of a temporary file that collation copied in. This was pursued as the suspected
residual and was not it: the copy measured 0.185 s for 3.4 GB because
`std::io::copy` reaches `copy_file_range`. It is kept only because it removes
3.4 GB of redundant temporary write and read, and it is neutral on wall time.

The remaining collation gap at 64 threads is +1.03 s, now dominated by
discontinuity contraction at 12.43 s against C++'s 9.15 s. Its scan and
diagonal halves run concurrently under a `join`, so the two reported timers
overlap and cannot be added.

## Anatomy of the remaining contraction gap

Discontinuity contraction is the last sub-phase where Rust trails: 12.43 s
against C++'s 9.15 s at 64 threads, 13.13 s against 10.61 s at 32. Aligning the
two implementations' sub-timers shows the deficit is narrower than it looks.

| | t16 | t32 | t64 |
| --- | ---: | ---: | ---: |
| Rust table scan | 14.41 | 6.43 | 4.85 |
| C++ non-diagonal contraction | 14.36 | 6.90 | 4.50 |
| Rust diagonal | 4.54 | 4.25 | 4.74 |
| C++ diagonal (computation + contraction) | 4.45 | 2.38 | 3.11 |

Rust's scan matches C++ and scales 2.97x from 16 to 64 threads. The diagonal
does not scale at all. `compress_diagonal_block_with_ends` is a sequential
chain walk: each edge's result depends on `ends` insertions made by earlier
edges, and it runs once per partition on one thread. It cannot be hoisted or
run across partitions either, because `block(p, p)` only becomes final after
every partition above `p` has reinserted into it.

The raw timer overstates the cost. The diagonal runs as one half of a
`rayon::join` against the column scan, so what matters is how much the scan
hides. Timing the join's wall clock alongside both halves:

| threads | scan | diagonal | join wall | exposed |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 7.37 | 4.42 | 8.54 | 1.18 |
| 64 | 4.69 | 4.79 | 6.27 | 1.58 |

Only 1.2-1.6 s of the diagonal is on the critical path; the scan absorbs the
rest. Removing it entirely would leave contraction around 10.8 s at 64 threads,
still above C++'s 9.15 s.

Instrumenting the statements the phase timers skipped found the other half of
the gap, the same way the collation residual was found. Per-partition setup was
negligible at 0.04 s, but concatenating each scan task's meta-vertex vector into
one cost **1.58 s**, single-threaded. Pre-sizing that vector — a partition
contributes on the order of a million meta-vertices, so growth by doubling
copies gigabytes across the run — takes it to 1.23 s, and leaves 0.37 s
unattributed in the phase.

C++ avoids both costs by construction: its workers append diagonal chain edges
to per-worker buckets *during* the parallel non-diagonal scan, then flatten them
with a prefix sum and a parallel memcpy and contract them with a
`parlay::parallel_for`. There is no serial diagonal pass and no serial gather.

Matching that is the remaining work, and it is not cheap. Eliminating the gather
copy means threading nested per-task vectors through five call sites and the
meta-vertex writer, for about 1.2 s. Eliminating the exposed diagonal means
restructuring the contraction core so chains are collected under the atomic
table's slot locks during the scan, for about 1.6 s. Together they are worth
roughly 2.8 s of a 295 s run — under 1% — against real risk to a
correctness-critical path, so they are recorded here rather than attempted.

## The 4-thread read-mode memory gap

An earlier reading of the record had Rust at 1.55x C++'s peak RSS on
`SRR105788` at 4 threads. That number came from a stale binary. Re-measured on
the current build:

| | wall | peak RSS |
| --- | ---: | ---: |
| Rust, as recorded | 1:21.86 | 5.24 GB |
| Rust, current | 1:20.62 | 3.71 GB |
| C++ | 1:55.87 | 3.38 GB |

The real figure is 1.10x, against a 30% lead on wall time. The phase profile
puts the whole peak in local contraction — partitioning peaks at 1.46 GB and
collation never exceeds 0.88 GB — climbing with bucket progress and collapsing
to 93 MB the moment the phase ends.

Three explanations were tested and all three are wrong:

- **Per-block edge write buffers.** `ConcurrentBlockedEdgeWriters` keeps a
  buffer per block, `clear()` retains capacity, and the block count is
  `DEFAULT_VERTEX_PARTITIONS` squared regardless of threads — 16,384 blocks at
  256 KiB is 4 GB of latent staging that a 4-thread run would show and a
  256-thread run would hide. Sweeping the total budget over a 16x range moved
  peak RSS from 3.66 to 3.84 GB, in the wrong direction. Not it.
- **Vertex-map high-water retention.** Each worker carries its map to the next
  subgraph, so it grows to the largest subgraph seen. Disabling reuse entirely
  changed peak RSS from 4.10 to 4.11 GB. Not it.
- **jemalloc page retention.** Rust links jemalloc and C++ does not, which fits
  a diffuse excess with no single structure behind it. Forcing immediate return
  with `dirty_decay_ms:0,muzzy_decay_ms:0` *raised* peak RSS to 3.86 GB from
  3.76 GB and cost 1.7 s. Not it.

The remaining 0.3 GB is unattributed. It is 10% on the one configuration where
Rust is 30% faster, so it is recorded rather than chased further.

### Vertex-map reuse is workload-dependent

The investigation turned up a larger effect than the memory gap. Removing the
reuse entirely made 4-thread read mode *faster*: local contraction 44.67 s to
33.45 s, wall 1:20.91 to 1:09.14, on identical unitig counts. `clear_and_reserve`
calls `HashTable::clear`, which walks the table's capacity rather than its
length, so a map still sized for the largest bucket makes every later, smaller
subgraph pay for that size.

It does not generalize. On the full Salmonella corpus reuse is worth 8.2 s of
local contraction at 64 threads and 7.7 s at 16, and at 256 threads in read mode
the whole phase is 4.4 s and the policy is irrelevant. The effect only appears
where one worker processes thousands of subgraphs in sequence.

A carried-map policy keyed on `LocalBucketGroup::stored_bytes` — reuse only when
the held map is not sized more than N times beyond the incoming subgraph — was
implemented and swept:

| slack | read t4 local | ref t64 local |
| ---: | ---: | ---: |
| always reuse | 44.67 | 136.72 |
| 64 | 44.08 | 135.52 |
| 16 | 34.87 | 140.92 |
| 4 | 35.22 | 139.76 |
| never reuse | 33.45 | 144.93 |

No threshold serves both: the read win needs 16 or below, and those same values
cost 3-4 s on the reference corpus. That `stored_bytes` fails to separate them
suggests it is a poor proxy — bytes per vertex differs sharply between long
low-coverage reference contigs and short high-coverage reads. The change was
reverted rather than landed with a regression.

### A self-calibrating criterion works

Keying on the map's actual capacity against a running mean of the vertex counts
each worker has recently seen removes the need for a per-workload constant.
`LocalVertexMap::capacity` reports what a clear would walk; the carried map
records an exponentially-weighted mean of `len()` across subgraphs, and is kept
only while its capacity stays within eight times that mean. The mean is held
separately from the map so discarding an oversized table does not also discard
what the worker has learned. Small maps below 4096 slots are always carried,
since clearing them costs less than the branch declining to.

Uniform reference buckets keep capacity near the mean and never trip the test.
Read data trips it on the subgraph after an outlier, which is exactly where the
old policy was paying to clear a table sized for a bucket it would not see
again.

| workload | metric | before | after |
| --- | --- | ---: | ---: |
| read, 4 threads | local contraction | 43.87 / 44.15 | 34.59 / 34.90 |
| read, 4 threads | wall | 1:19.05 / 1:21.17 | 1:10.81 / 1:10.34 |
| Salmonella, 64 threads | local contraction | 138.75 / 137.45 / 137.41 | 138.60 / 138.57 / 136.98 |
| Salmonella, 16 threads | local contraction | 408.74 | 408.83 |
| Salmonella colored, 64 threads | wall | 6:57.60 | 6:54.27 |

Read mode at 4 threads improves 21% in the phase and 11.9% end to end. The
reference corpus is flat: 0.13% at 64 threads over three interleaved pairs,
against a 1.3 s spread within the baselines themselves, and 0.02% at 16.
Colored is slightly faster. Topology was checked against the C++ output
directly — 13,309,867 strand-normalized unitigs match — and unitig and
discontinuity-exit counts are identical across every run above.

Two caveats on the record. The 16-thread and colored rows are single pairs
rather than three. And wall time on the reference corpus sits 0.4-0.6% above
baseline while the phase the change actually touches is flat, which is
consistent with variance in the surrounding phases rather than an effect, but
is not separable at this sample count.

## Edge-matrix container files

A 150k uncolored build wrote roughly 36,600 physical files. The edge matrix was
the largest single class: one file per block, and although the matrix is
129x129, it is upper-triangular, so 8,384 of the 16,641 blocks actually get a
file. `docs/edge-matrix-containers.md` carries the design; this records what it
cost and bought.

One file per matrix row replaces one file per block. Appends reserve space with
an atomic cursor and then `write_all_at`, so no container-wide lock is held and
nothing is opened or closed per flush; each block records the extents its bytes
landed in, and adjacent extents coalesce.

Measured on 149,998 Salmonella assemblies, `k=31`, 64 threads, under
`--mem-limit 64G` -- without that cap this host's 1.5 TB of RAM absorbs the page
cache effects entirely and the comparison is meaningless. Four interleaved A/B
pairs, plus two column-axis runs:

| metric | baseline | containers | resolvable? |
| --- | ---: | ---: | --- |
| edge-matrix files | 8,384 | 129 | structural |
| peak files, work dir | 23,376 (spread 901) | 17,250 (spread 61) | yes |
| peak work-dir bytes* | 237.1 GB (1.4) | 231.2 GB (1.3) | yes |
| contraction | 12.319 s (0.52) | 12.805 s (0.38) | yes, +4.0% |
| expansion | 29.057 s (3.82) | 30.459 s (3.59) | no |
| wall | 296.3 s (4.96) | 292.4 s (6.21) | no |
| peak RSS | 9.22 GB (0.65) | 9.39 GB (0.57) | no |
| `wchar` | 439 GB | 438 GB | unchanged |

\* These two are *apparent* size: the sampler still used `du -sb` when this
pair was measured, and only later moved to allocated blocks after XFS
speculative preallocation turned out to hold 332.7 GB for 237.8 GB of bucket
data. Both arms were sampled identically so the delta stands, but the absolute
figures understate real disk and are not comparable with the allocated-block
numbers reported for the bucket containers below.

Only two metrics have a delta larger than either arm's spread, and they are the
file count and the peak disk. Every run emitted the exact 252,487,658 unitigs
and 16,417,233,428 bases with identical internal counts -- 162,177,995
meta-vertices and 703,792,519 reinserted edges -- and `cuttlefish compare`
matched all 252,487,658 strand-normalized unitigs against the 64-thread C++
reference. Colored is flat as well: 6:39.70 against 6:42.00, with an unchanged
41 GiB color index and exact counts.

One container-arm contraction sample was a 14.681 s outlier against 12.9, 12.9
and 12.6; the +4.0% above excludes it. Including it the figure is +7.8%.

### The axis choice did not survive measurement

The design's sharpest claim was that contraction reads columns and expansion
reads rows, so no axis makes both sequential, and that rows win because
expansion is the heavier phase. The disfavoured half is real -- contraction pays
0.49 s for scattered `pread`s -- but the favoured half is not there. Expansion
was 30.459 s with row containers against 29.057 s without, inside a per-arm
spread of nearly 4 s, and the column axis measured 12.884 s and 31.394 s, which
is the row axis to within noise on both timers.

Expansion streaming *is* implemented: it reads row `partition`, which under row
containers is one whole file, in a single front-to-back sweep demultiplexed by
extent. Its downstream tasks already carried their own column, so no
reassembly pass was needed and peak memory is unchanged. It simply does not pay
on this host, which is consistent with the design's own note that inode and
directory-metadata pressure dominates on Lustre and GPFS and much less so on
local XFS. `CF3_RS_EDGE_CONTAINER_AXIS` is retained so the question can be
settled on a network filesystem for the price of an environment variable.

Contraction deliberately kept its task-based pipeline rather than becoming a
container pass: it reads, decodes, contracts and emits through reusable
per-worker buffers, which is the structure that took it from 13.76 s to 9.02 s
at scale, and materialising a column first would give that back. It sorts tasks
by `(container, offset)` instead, which is the locality streaming would have
provided.

The change is therefore justified by a 65x reduction in edge-matrix files and
5.9 GB less peak disk, at a measured cost of 0.49 s in contraction and no
detectable change in wall time. On a network filesystem the metadata saving
should be worth considerably more than it is here.

### A fault worth recording

The conversion failed six pipeline tests for a reason specific to what
containers change. Contraction reconciles its concurrent appenders into the
matrix at two points, and both moved the appender's edge *count* without its
*extents*. Under per-block files that was correct by construction: the appender
wrote to the very path the matrix block already knew, via `O_APPEND`, so the
count really was the only thing that had to move. A container holds the bytes
but only the matrix's extent list can find them again, so every edge reinserted
during contraction became unreachable, and the block's own length check failed
first.

The two writers are now reconciled by a single `merge_block_into` that moves
flush, extents and count together and asserts the resulting invariant at the
site. Nothing had previously constructed either writer outside production code;
a test now drives both against one block and reconciles the way contraction
does, and it fails at the merge with a message naming the cause when the
transfer is removed.

Two other hypotheses were checked and were not faults. Extents cannot interleave
out of write order in the blocked path, because every write goes through the
appenders and the per-block buffer mutex serialises spills -- the `&mut self`
path is the mutually exclusive single-threaded branch. And record alignment
holds by construction: a buffer only ever receives whole records and is flushed
wholesale, so every extent is a whole number of records. That is now a
documented invariant, since the streaming demultiplexer depends on it.

`scripts/bench_variant.sh` gained `file_peak` and `work_peak_bytes` for this
work. Its existing `du` runs after the process exits, and intermediates are
unlinked incrementally, so what it recorded was a residual and not a high-water
mark. The new columns change the TSV schema, so these runs are recorded in
`results-containers.tsv` rather than `results-io.tsv`.

## Weak-super-k-mer bucket containers

The other 16,385 files. Buckets move into one container per atlas, 129 files,
with each bucket owning a chain of 256 KiB segments inside its container.

Three measurements shaped this, and two of them contradicted the plan.

**The syscall argument is real but small.** `BucketFile::open_existing` cost an
`openat`, seven unbuffered reads to re-read a 42-byte header, a revalidation,
an `lseek` to the end and a `close` on every 64 KiB flush -- around eleven
syscalls, times the 14,400,851 flushes a full-corpus uncolored build performs.
That sounds decisive and is not: partitioning's entire system time is 436.70 s
of CPU across 64 threads over a 114 s phase, so about 6.8 s of wall is the
ceiling on *any* syscall saving, and that figure also covers input reads and
page faults. The measured win was 3.3 s.

**The directory is 40% larger than its contents.** XFS speculatively
preallocates on extending writes, and 16,385 repeatedly reopened files held
332.7 GB for 237.8 GB of data. This was invisible until measured because
`bench_variant.sh` reported apparent size; it now records allocated blocks.
Recovering that slack turned out to be the largest single effect of the change.

**The 935 GB in the earlier notes was the uncompressed volume.** 14,400,851
flushes times 64 KiB is 944 GB; with bucket compression on by default the
directory is 237.8 GB, and the mean compressed flush is 16.1 KiB.

Segments are sized from the measured distribution -- 16,385 buckets, mean
14.51 MB, p1 8.80 MB, p99 22.77 MB, min 0.40, max 35.84 -- which is tight
enough that the only real cost is each bucket's partial final segment. At
256 KiB that is 2.15 GB, 0.90% of the directory, against 7.3 MB of chain
metadata. Metadata is negligible at every candidate size, so it is not a design
constraint; waste is. A flush may straddle a segment boundary rather than
starting a fresh segment, which costs a second `pwrite` for the rare block that
spans one and avoids wasting the tail of every segment.

`BucketReader` treats its source as a sequential `Read`, so a chain adapter
implementing `Read` left record iteration, compressed-block framing and the
borrowed-record fast path untouched. That is what kept the change tractable.
Two costs disappear outright: the per-bucket header becomes one per directory,
and `finish`'s parallel pass -- which existed only to reopen all 16,384 files
and patch a record count into each header -- is gone, because the manifest
carries the count. `stored_bytes` likewise comes from the manifest, where the
per-file layout had to stat every bucket before the longest-bucket-first sort
could run.

### Reclaim and teardown were both wrongly assumed unnecessary

The first full-corpus A/B regressed: peak disk +24.5 GB and wall +9 s, against
a 90% cut in file count.

Deferring reclaim was justified on the grounds that containers start ~94 GB
below the per-file layout and that the work-directory peak sits at the end of
partitioning. The first half holds. The second only held for the layout being
replaced: containers move the peak *into* local contraction, where they still
hold everything while local-unitig buckets, labels and the edge matrix pile on
top. `fallocate(FALLOC_FL_PUNCH_HOLE)` over a consumed bucket's segments
restores the incremental release the per-file layout got from `remove_file`,
and works because segments are reserved at a 4 KiB multiple -- raw extents,
averaging 16.1 KiB and unaligned, would have left about a quarter of each
behind.

Removing the bucket directory had been measured as dead work: local contraction
drains it to a single manifest file, and disabling all 16,384 incremental
unlinks moved the phase by 0.47 s in 123 s. Containers invalidate that premise.
The directory is no longer drained, so teardown became a bulk delete of 129
files holding 237.8 GB in the foreground -- the same shape as the edge-matrix
directory, whose removal cost 3.835 s. It now uses the same background
unlinkers.

With both, over two interleaved pairs at 149,998 assemblies, t64, under
`--mem-limit 64G`, against edge-matrix containers alone:

| metric | edge only | plus buckets | resolvable? |
| --- | ---: | ---: | --- |
| peak files | 17,277 (spread 32) | 1,795 (spread 0) | yes |
| peak work dir | 324.3 GB (0.9) | 234.2 GB (0.4) | yes, -27.8% |
| wall | 295.2 s (0.62) | 290.2 s (1.48) | yes, -1.7% |
| partition | 115.7 s (0.73) | 112.4 s (0.32) | yes, -2.9% |
| local contraction | 125.0 s (3.03) | 124.9 s (0.90) | no |
| `wchar` | 439 GB | 438 GB | unchanged |

Every delta except local contraction exceeds both arms' spreads. Local
contraction being flat is the useful negative: punching a consumed bucket's
segments costs no more than unlinking its file did.

### End to end, against `rust-rewrite`

The staged comparisons above cannot be chained: the same edge-only binary
measured 292.44 s in one campaign and 295.20 s in another, a drift larger than
several of the effects, and the earlier campaigns sampled apparent size where
the later ones sample allocated blocks. Both container stages were therefore
measured against the baseline directly, in single interleaved campaigns.

Uncolored, three pairs; colored, two:

| metric | uncolored base | uncolored final | colored base | colored final |
| --- | ---: | ---: | ---: | ---: |
| wall | 298.27 s | **293.13 s** | 407.94 s | **396.53 s** |
| partition | 120.694 s | **112.787 s** | 133.218 s | **122.400 s** |
| local contraction | 125.623 s | 128.309 s | 221.626 s | 219.738 s |
| contraction | — | — | 11.307 s | 11.302 s |
| expansion | — | — | 30.379 s | 31.361 s |
| peak work dir | 331.3 GB | **233.6 GB** | 528.6 GB | **357.6 GB** |
| peak files | 23,786 | 2,423 | 24,015 | 3,376 |
| peak RSS | — | — | 15.97 GB | 15.77 GB |

That is -1.7% wall and -29.5% peak disk uncolored, and -2.8% and -32.3%
colored. Colored gains more on both because it writes more -- 619 GB against
439 GB -- so the flush count and the preallocation slack both scale with it.
The color index is unchanged at 41 GiB and every run emitted the exact
252,487,658 unitigs and 16,417,233,428 bases.

Partitioning carries the whole time win: -7.9 s uncolored and -10.8 s colored.
It also becomes far more deterministic -- the final arm's partition spread is
0.089 s across the colored pairs against 2.546 s for the baseline -- which is
what removing eleven syscalls per flush across 16,385 files should look like.

Colored is the useful check on the read side rather than a formality, because
`contract_colored_impl_with` re-opens every bucket a second time to collect
source sets. If the segment-chain reader cost anything, doubled read pressure
would expose it in local contraction; instead colored local contraction is
1.89 s *faster*. That also settles the uncolored reading, where local
contraction appeared 2.69 s worse against a 6.29 s spread driven entirely by
one outlier sample whose file-count reading (3,678 against 1,795 twice)
suggests the sampler caught the background unlinkers still running.

Taken together, a full uncolored build now peaks at 2,423 files against 23,786
and 233.6 GB against 331.3 GB, and `cuttlefish compare` matched all 252,487,658
strand-normalized unitigs against the 64-thread C++ reference.

### Stage 3 was investigated and rejected

After both container stages a full uncolored build peaks at 3,713 files:
2,048 stitch-coords, 1,024 local-unitig buckets, 512 expansion buckets, 257
edge-matrix (129 containers plus 128 meta-vertex buckets) and 129 wsk. The
obvious next step is to containerise the first three, and measurement says not
to bother.

**Peak disk cannot improve.** Sampling the work directory every two seconds and
capturing its composition at the maximum shows the peak is 236.98 GB and
consists *only* of the bucket directory, at the end of partitioning before
local contraction has written anything. The other directories grow into space
the buckets vacate, and the total never returns to that mark. There is real
speculative preallocation elsewhere -- 35.9 GB in the edge matrix, 29.2 GB in
local-unitig buckets, 18.4 GB in stitch-coords, 7.1 GB in expansion buckets --
but all of it sits at moments below the peak. `ftruncate` to the exact size
frees it (verified: 27.9% slack to 0%), and doing so would not move the number
that matters.

Note that slack tracks file *size*, not file count: stitch-coords carry ~0% at
10,000 genomes and 63% at 149,998. Consolidating files makes each one bigger
and so makes speculative preallocation worse, which is why the edge-matrix
containers carry 47.5%.

**File count alone does not pay**, which the edge matrix already established at
8,384 files to 129 for no measurable time.

**The syscall churn is gone.** Across a whole 1,000-genome build: 176,845
`pwrite64`, 35,841 `openat` and 2,097 `lseek`. The residual ~13 opens per file
is eviction in the stitch writers, three orders of magnitude below the 14.4
million flush envelopes that justified the bucket work.

The only surviving argument is inode and directory-metadata pressure on Lustre
and GPFS, which this host cannot measure -- the same argument the edge-matrix
stage rests on. stitch-coords would be the cheapest target at 2,048 files.

One incidental result: the wsk directory's slack is *negative* (-1.0%) because
the reserved-but-unwritten tail of each bucket's final segment is a sparse
hole. The 2.15 GB of tail waste the 256 KiB segment size was chosen to bound
costs no real disk, so that choice is far less sensitive than its derivation
assumed.

## Continuous integration

There is a `rust` workflow, and its shape is deliberate: every job exists
because something real got past the checks before it.

- **test**, on Linux *and* macOS. Exact unitig and base counts against
  in-repository fixtures, which is what caught the edge-matrix extent-transfer
  bug the moment its invariant broke. Deliberately a debug build, because the
  container code asserts that invariant with `debug_assert` and release
  compiles it away.
- **fmt + clippy**, with `-D warnings` passed after `--` so it binds this
  workspace rather than every dependency compiled alongside it.
- **cross-check** against `aarch64-apple-darwin` and
  `aarch64-unknown-linux-musl`. The Apple target caught a build break that
  Linux cannot see -- `libc::fallocate` does not exist there -- and a clippy
  lint that fires only on that path. musl covers the non-glibc case where
  `malloc_trim` is absent.
- **low descriptor limit**, checking output rather than exit status. This axis
  is invisible on a development machine: the host these measurements were taken
  on runs soft = hard = 262144, so every container path was unconstrained until
  it was tested deliberately, at which point the bucket containers turned out to
  have made a soft budget into a hard floor and a narrowed build wrote a
  manifest naming container files it had never created.

`libc` is a direct dependency and that is accepted rather than merely tolerated.
There is no alternative for hole punching -- `nix` and `rustix` both gate
`fallocate` behind `target_os = "linux"` and neither offers the Apple
`fcntl(F_PUNCHHOLE)` path -- and it is bindings only, already in the lockfile
and already linked, since `std` itself goes through libc on Unix.

What CI does *not* cover is performance. Runner variance dwarfs the effects this
document records -- several of them are 1-3% -- and the session that produced
them found that even on dedicated hardware a non-interleaved comparison is
untrustworthy at that magnitude in both directions. Timing claims belong in
interleaved pairs on a known host, not in a check.

### CI immediately found a bug nothing local could

The first run failed five pipeline tests on both Linux and macOS with
`UnexpectedEof` reading the local-unitig file, and the cause was a path that a
development machine effectively never takes.

The local-contraction sink has two implementations and the worker count picks
between them. The serial one derived its index into the unitig file from
`inputs.stats.local_unitigs`, which also counts *trivial* unitigs -- those with
no discontinuity exits, which go straight to the output FASTA and are never
written to that file. So the seek ran past the records that existed, and
`add_prepared_edges` was handed a base naming the wrong unitig. The concurrent
sink keeps the two apart by construction, tracking `next_unitig` for the file
and adding the trivial count only to the reported total.

It reproduces at exactly `--threads 1` and nowhere above, which is why it
survived: workers are sized from the core count, so no machine used for this
work ever ran it. A two-core CI runner did. It predates the container work --
the pre-session binary fails identically -- so it had been there for some time.

`normalized_uncolored_fixture_with_threads` now pins a fixture to one worker so
the serial path is exercised wherever the tests run, and reintroducing the bug
fails that test.

Two smaller things came from the same run. CI's clippy is a newer toolchain
than the one this was developed against, and caught three lints the older one
had no rules for -- worth remembering that "clippy clean" is only ever a claim
about a specific version. And `--threads 1` is now a tested configuration
rather than an assumed one.

### Worker count is derived, so low-worker paths need sweeping

A `--threads` floor of 2 was considered and rejected, because it would not have
prevented the bug above. `workers` is derived rather than given -- local
contraction uses `threads.min(groups.len())`, and other phases derive it from
block counts, partition counts and bucket counts -- so the single-worker
branches are reached by *input shape* at any thread count:

| input | `--threads` | bucket groups | derived `workers` |
| --- | ---: | ---: | ---: |
| a 20-base contig | 64 | 1 | **1** |
| `refs2.fa` | 64 | 6 | 6 |
| `compat-small.fa` | 64 | 14 | 14 |

There are 27 such branches. A floor would leave every one of them reachable on
small or skewed inputs while removing the only cheap way to force them in a
test, so these paths have to be correct rather than avoided. Both the uncolored
and colored fixtures now sweep the bottom of the range instead of running at
whatever the host's core count implies. Colored is worth sweeping separately:
it has its own sink and reads every bucket a second time to collect source sets.

Reclaim is also asserted rather than assumed. A failed punch is ignored by
design, so a platform where `fcntl(F_PUNCHHOLE)` silently does nothing would
cost peak disk with no other symptom -- which is precisely the shape of the
24.5 GB regression that deferred reclaim caused. A unit test now writes eight
segments, punches them and requires the blocks back, so the macOS path is
verified by CI rather than inferred from the fact that it compiles.

## Descriptor limits need no user intervention

Cuttlefish 3 previously wanted `ulimit -n` raised: the C++ build needs 65,536
on the full Salmonella corpus. The Rust rewrite already needed far less --
peak descriptor use is 2,185 uncolored and 3,210 colored at 64 threads -- and
now it needs nothing at all from the user.

The CLI raises its own soft limit to the hard limit at startup. That requires
no privileges, a process may always do it, and on a systemd host the hard
limit is typically 524288 against a soft limit of 1024. The phases that fan
out already size themselves from the live budget, so a generous limit simply
lets them stay wide.

The container work made this necessary rather than merely nice. Bucket and
edge-matrix containers hold descriptors for the whole build where the
per-file layouts opened and closed per flush, so eager creation of 128 + 129
of them turned a soft budget into a hard floor -- a build under `ulimit -n
384` failed outright on `00125.wskc`. Both now size their container count from
the descriptor budget and fall back to sharing: several atlases, or several
matrix rows, to one file. That is safe without further work because the
segment cursor is already atomic, and it costs only read locality, since a
row's planned runs treat another row's bytes as gaps.

Measured floors on 10,000 genomes at 64 threads, forcing the soft limit down:

| `ulimit -n` | result | wall | bucket containers | matrix containers |
| ---: | --- | ---: | ---: | ---: |
| 1024 | ok | 35.97 s | 128 | 129 |
| 512 | ok | 35.94 s | 62 | 125 |
| 256 | ok | 39.09 s | 1 | 28 |
| 192 | ok | 42.57 s | 1 | 1 |
| 128 | fails | — | — | — |

The floor is 192, which is exactly where the pre-container build failed too, so
graceful degradation is preserved rather than merely restored. Nothing is lost
until 512, and the full-corpus build runs with the stock 1024 soft limit
untouched because the process raises it first.

Recommendation, if one is wanted despite the above: any limit at or above 1024,
which is the default nearly everywhere. Below 512 the build still completes but
narrows its fanout and slows.

### Platform notes

The two facilities involved are not portable in the same way, and no crate
abstracts the harder one. `nix` and `rustix` both expose `getrlimit`/
`setrlimit` across platforms, and both gate `fallocate` behind
`target_os = "linux"` with no Apple equivalent -- because there is none to
wrap: Linux punches holes with `fallocate(FALLOC_FL_PUNCH_HOLE)` and macOS
with `fcntl(F_PUNCHHOLE)` and an `fpunchhole_t`. Since a `libc` dependency is
needed for the macOS path regardless, adding `nix` or `rustix` on top would buy
only ergonomics, so `libc` is used directly for both.

Two portability bugs were fixed in the process, neither of which this host
could have caught, since it is Linux and has soft = hard = 262144:

- The hole punch called `libc::fallocate` with no `cfg`, which does not exist
  on Apple. macOS builds would not have compiled. `cargo check --target
  aarch64-apple-darwin` reproduces it and now passes.
- `RLIMIT_NOFILE` was hardcoded as `7`. It is 8 on Apple and 6 on Linux/sparc,
  so the limit query was reading the wrong resource on both. It now uses
  `libc::RLIMIT_NOFILE`.

macOS also refuses a soft limit above `sysconf(_SC_OPEN_MAX)` while reporting
an effectively infinite hard limit, so raising to the hard limit directly fails
with `EINVAL` and silently leaves the process where it started. The raise
clamps to that ceiling. This matters more on macOS than Linux: the stock soft
limit there is 256 rather than 1024, close enough to the 192 floor to force
heavy narrowing.

Checked against `aarch64-apple-darwin` and `aarch64-unknown-linux-musl` as well
as the native target; musl exercises the non-glibc path where `malloc_trim`
does not exist.

Hole punching lands on APFS in practice. APFS has been the default since macOS
10.13 High Sierra for all-flash storage, and 10.14 Mojave converts startup
disks generally, so HFS+ now survives only on external or deliberately
formatted volumes -- reachable here only if `--work-dir` points at one, where
the punch fails and the space is simply held until the container is unlinked.
Both interfaces also require block-aligned ranges, and macOS returns `EINVAL`
otherwise; every punch is a whole number of segments and the segment size
admits only multiples of 4096, so this holds by construction.

Bumping the `x86_64-apple-darwin` deployment target above its 10.12 default
would not help. `MACOSX_DEPLOYMENT_TARGET` governs weak linking, availability
checking and the minimum OS the loader accepts; `F_PUNCHHOLE` is the integer
99 passed to `fcntl`, a function present on every macOS, so there is no symbol
to gate and whether the punch works is decided by the running kernel and
filesystem. Raising it would only stop the binary launching on older systems,
turning graceful degradation into a refusal to run -- and a 10.12 machine
predates APFS, so it would be HFS+ with nothing to punch anyway.

What does matter is that a failed punch used to be silent, which costs peak
disk invisibly and is most of what the container layout is for. The first
failure now says so once.

The supported floor is **macOS 11.0**. The Rust toolchain already sets one --
`aarch64-apple-darwin` targets 11.0 and `x86_64-apple-darwin` targets 10.12 --
and 11.0 is the Apple Silicon minimum regardless, comfortably inside the APFS
era, and above any ambiguity about when `F_PUNCHHOLE` became available. Nothing
in the code needs a newer API than that.

## The leapmap and scc contractors were unreachable, not inferior

Two alternative column-scan implementations sat behind
`CF3_RS_LEAPMAP_CONTRACTOR` and `CF3_RS_SCC_CONTRACTOR`, and the natural
assumption was that they had been measured and lost. They had not. Both
arrived in the initial rewrite commit and no commit or measurement in this
record judged them either way.

They could not have been. Putting `panic!` at the top of each and running the
whole suite plus a real build with each variable explicitly set reaches
neither. They live on the in-memory `SerialEdgeMatrix` contraction path, which
production does not use -- the CLI goes through `contract_blocked_external` --
and the only remaining callers of that path are two tests that pass
`threads = 1`, which returns at the `threads <= 1` guard before the variables
are ever read. The env switches were dead controls on a dead path, which
`dead_code` could not see precisely because the branch made the functions
syntactically reachable.

Both are removed, along with the two switches. That drops the `leapfrog`
dependency entirely, since `LeapMap` had no other user. `scc` stays: it is
also the colored repository's overflow map, which holds 36.8 million entries
on the full corpus, so it is production code rather than an experiment.

The lesson generalises past these two. An `#[allow(dead_code)]` is visible and
an env-gated branch is not, so a switch that selects nothing is a more durable
way to keep dead code alive than simply forgetting to delete it. Worth probing
the remaining `CF3_RS_*` switches the same way before trusting that any of them
still do what their name says.

### Seven more switches were dead the same way

Finding the two contractors unreachable prompted probing every `CF3_RS_*`
switch the same way. Replacing each `env::var` call with a wrapper that logs
its name, then running uncolored, colored and read builds across thread counts,
input fixtures, both stitch paths and full corpus scale, showed 24 of 31 being
consulted. The remaining seven never were, and a `panic!` in each host function
confirmed it: no build enters them at all, and only two are entered by tests.

| switch | why it never fires |
| --- | --- |
| `CF3_RS_PARALLEL_CONTRACTOR` | same in-memory path as the two contractors, entered only at `threads = 1`, which returns first |
| `CF3_RS_ADJACENCY_STITCH` | the legacy stitch implementation is unreachable even with `CF3_RS_ENDPOINT_STITCH` set |
| `CF3_RS_DEBUG_STITCH` | as above, in two functions |
| `CF3_RS_NEIGHBOR_DISK_PATH_INFO` | its branch always took the other arm |
| `CF3_RS_RETAIN_MAXIMAL_LABELS` | gated a filter on a collation entry point the CLI never calls |
| `CF3_RS_DUMP_COLLATION_CANDIDATES` | debug hook on that same entry point |
| `CF3_RS_DUMP_MAXIMAL_FILTER_REMOVALS` | debug hook inside the filter that switch gated |

Removing them took 468 lines with it, because each removal exposed code that
`dead_code` then flagged in turn -- the maximal-label filter and its dump
helper, two neighbour-based stitch writers, and the parallel column scan.
Counts are unchanged, so none of it was doing anything.

The general point is worth keeping: an `#[allow(dead_code)]` is visible in the
source and an env-gated branch is not. A switch that selects nothing is a more
durable hiding place for dead code than forgetting to delete it, and no lint
will say so. Probing what the process actually reads is cheap and is the only
way to tell.

## Color-set encoding

The color repository is the largest artifact a colored build produces, and it
was four times the size of C++'s: 176.0 GB against 43.6 GB on 149,998
Salmonella assemblies.

Two things about it were initially misread and are worth recording, because
both look like defects and neither is. It is not residue -- it carries a
`metadata.tsv` declaring format, k, encoding and source count, the CLI prints
its path, and it is the color index that accompanies the FASTA. And the
primary color table's overflow, 36,810,130 entries past a 2^26 ceiling, has
nothing to do with it: that table is 1 GiB of memory, and admitting every
overflowed color was already measured to leave wall time and peak RSS
unchanged.

The size came from the encoding. Each set was a varint count followed by varint
gaps, which spends a byte per member. In a pangenome of near-identical
assemblies most k-mers are core, so a typical set names almost every source and
costs over a hundred kilobytes.

C++ avoids this with `fulgor::color_set_builder`, vendored at
`include/color_sets/hybrid.hpp`, which picks one of three regimes by how much of
the source set a color covers:

| coverage | encoding |
| --- | --- |
| below a quarter | Elias-delta gaps between members |
| a quarter to three quarters | a plain bitmap, one bit per source |
| above three quarters | Elias-delta gaps between *absences* |

The last regime is what matters at pangenome scale, and Elias delta rather than
varints is what makes the first and last cheap: a run of adjacent sources costs
a few bits instead of a byte each.

Implementing the same scheme, with Fulgor's LSB-first bit order:

| | before | after | C++ |
| --- | ---: | ---: | ---: |
| 1,000 assemblies | 135 MB | 58 MB | — |
| 149,998 assemblies | 176.0 GB | 43.4 GB | 43.6 GB |

Source IDs are one-based here, so the thresholds and the bitmap width are sized
by the largest ID plus one, matching C++'s `max_source_id + 1`. Sizing them by
the source *count* silently drops the top source from the bitmap; the colored
compat test caught it.

The cost was 3.4% of wall time, measured over two interleaved pairs at 64
threads -- 6:31.13 against 6:44.29, with the two baselines within 1.1 s of each
other, so an effect rather than noise. Most of it was in the bit writer rather
than the encoding: it drained its accumulator a byte at a time, so a full
64-bit append cost eight `Vec::push` calls. Buffering a whole word and
appending it in one go, plus dropping a per-absence `Option` check from the
complement loop, took two further pairs from 6:44.67 to 6:35.50, a 2.3%
recovery. The net cost of the new encoding is 1.1%.

Fusing the three appends of an Elias delta code into a single register-built
word was tried and reverted: it is 2% *slower* at 1,000 assemblies across two
pairs, despite issuing a third as many appends. The complement walk itself was
also examined and left alone -- it already iterates only the breaks in the
sorted source list, and scanning that list is a lower bound on finding them.

Against C++'s 7:33.78 the build is 12.8% faster while matching its output size.
Peak RSS moves by about 1%.

The repository also now defaults to `<output_prefix>.cf3rs.color-repository`,
beside the FASTA. It was written into `--work-dir`, which callers treat as
scratch; C++ likewise writes its own color files next to the FASTA as
`<output>.fa.col.N`.

## The dead-code removal campaign, and an order-bias lesson

The code-review cleanup (see `review-findings.md`, section C) removed about
5,300 lines: both stitch subsystems, every retired strategy implementation
behind `#[allow(dead_code)]`, the never-read public surface, the legacy
uncolored partition path, and duplicated helpers. `discontinuity.rs` shrank
from 18,643 to 13,922 lines and the release binary by 3.8 MB. Most tranches
are zero-codegen by construction; the one that is not -- specializing the
discontinuity-unitig stream to the compact record layout, which touches the
live local-contraction sink -- is why the whole batch was gated on interleaved
pairs across all three workloads.

The first campaign taught a methodology lesson worth recording. Its script ran
the baseline *first* in every pair, and the cleaned arm trailed by 4-7 s
consistently -- across uncolored, colored, and mbal alike, with the seconds
landing in *expansion*, a phase the cleanup does not touch. Two facts unmasked
it: the only pair that ran after the concurrent build activity on the host had
stopped showed parity, and a second campaign with the order flipped reversed
the sign in every pair (uncolored -0.55 s and -3.21 s, colored -5.00 s, clean
arm first). Scripted pairs must alternate order; a fixed order turns any
drift, including the operator's own compile jobs, into a systematic bias
against the second arm.

Verdict across the quiet-machine pairs: no regression on any of the three
workloads, exact counts everywhere (252,487,658 / 16,417,233,428 uncolored and
colored; 59,972,805 / 2,799,494,155 mbal), and topology equality between the
cleaned and baseline binaries' FASTAs. Uncolored peak RSS is ~220 MB lower in
both first-campaign pairs (9.64 vs 9.86 GB).

A harness fix landed with this campaign: colored rows now record `local_s`
(the scrape only matched the uncolored message), so colored local contraction
-- 267-272 s of the 7:30-7:43 colored wall at t64 -- appears in the TSV for
the first time.

## Parallel plain-gzip inflation through rapidgzip

`rapidgzip-core` 0.3.1 (pure Rust, zlib-rs backend, MSRV 1.88) now decodes
plain gzip whenever the inflate budget exceeds one thread; BGZF keeps the
dedicated block-parallel reader, and `CF3_RS_SEQUENTIAL_INFLATE` forces the
serial decoder for measurement. The colored partitioner, previously hardwired
to one inflate thread per source, now spends `threads / workers` threads per
file on decompression -- within-source byte order has no stake in the
color-signature grouping invariant, so this is safe by construction.

On `mbal` (read mode, a single large plain-gzip input, t256, `--mem-limit
64G`), same binary, decoder switched by environment, order alternated across
two pairs:

| arm | wall | partition |
| --- | ---: | ---: |
| sequential inflate | 2:35.64 / 2:34.72 | 135.19 / 135.02 |
| rapidgzip | 1:26.76 / 1:21.23 | 66.97 / 61.13 |

Partitioning falls 52%, wall 45%, with identical unitig and base counts and
canonical topology equality between the arms' FASTAs. The remaining 64 s of
partition time is bounded by the serial per-reader work -- line splitting,
fragment scanning, and batch copy -- which is the seam a thread-broker
integration would address next; rapidgzip-core's `busy-time-accounting`
feature maps directly onto that crate's `Producer` trait.

## One decoder for the whole gzip family

The dedicated block-parallel BGZF reader was evaluated against routing BGZF
through rapidgzip like every other gzip input. Three interleaved pairs on the
1.66 GB BGZF transcode at t256, order alternated: hand-rolled partition
5.554 / 5.570 / 5.646 s against rapidgzip 6.362 / 5.482 / 5.553 s, identical
counts, wall inside the noise band. Parity -- so `bgzf.rs` (293 lines, plus a
fresh `inflate_workers + 1` thread set spawned and joined per file, plus a
strict-rotation reorder buffer and an extra whole-stream memcpy) is deleted,
and every compressed input now flows through one decoder that the inflate
registry can control. The 64-byte BGZF probe and its rewind disappear with it.

## A closed-loop split evaluated, and why the static one stays

`thread-broker` v0.1.0 was integrated over the streamed partitioner's
decompress/shard split: every rapidgzip decoder registers in an
`InflateRegistry` (exact busy time via `busy-time-accounting`), sharding
workers park at a `ShardingGate` when the consumer target shrinks, and busy
time is metered with `BatchTimer`s constructed after the blocking pool take so
queue waits are never charged as work. The consumer meter cross-checks the
partitioner's own worker timer to within 0.1 s, so the measurements feeding
the control law are sound.

Measured on `mbal` at t256 against the static `workers/readers` split
(65.1 / 66.7 s partition), three broker runs settled at three different
splits: 91/165 (74.2 s), 255/1 (120.6 s -- decode starved, converged in
2.2 s), and 18/238 (69.8 s). Two findings worth recording:

- **The measured cost ratio is real but the budget model loses anyway.** The
  instrumented run measured 3072 s of decoder busy CPU against 669 s of
  sharding busy CPU -- rapidgzip's speculative decode costs ~5.7x the CPU of
  sequential inflate for the same 191.6 GB, so the law's decode-heavy answer
  is correct *for a hard shared budget*. But the static path oversubscribes:
  all 256 sharding workers exist alongside lazily-spawned decode workers, and
  blocked threads cost nothing, so blocking itself balances the pipeline and
  strictly dominates any hard split on a host with cores >= threads.
- **One run in three misconverged** to 255/1 in 2.2 s, doubling partition
  time; the ratification guard did not catch it. Reported upstream with the
  trajectories.

The broker integration stays behind `CF3_RS_DYNAMIC_INFLATE_SPLIT` as the
evaluation harness (off by default), with the settled split, both sides' busy
time, and the decision trajectories printed at finish. It is worth revisiting
when `-t` is well below the core count -- the regime the budget model assumes
-- or after upstream addresses the misconvergence.

## The per-unitig label allocation

Local contraction allocated one `Vec<u8>` per local unitig -- 1.14 billion on
the full Salmonella corpus -- whose contents were immediately copied into the
shared labels buffer and freed. `extract_maximal_unitig_compact` now writes
into a per-contraction scratch and the emit path hands a borrowed
`LocalUnitigRef` to the sink, which appends the slice directly. Trivial
unitigs additionally canonicalize straight into the FASTA buffer instead of
through an owned `canonical_label`, and the uncolored walk stops collecting
per-vertex data it never used. The owned `LocalUnitig` survives only in the
test-facing `contract()`/`contract_colored()` APIs. The same restructuring
folded the dense-vs-sorted vertex dispatch, previously duplicated across all
three contraction loops, into one `VertexOrder` plan.

Two interleaved pairs per mode at t64, order alternated, `--mem-limit 64G`:

| | pre | with | delta |
| --- | ---: | ---: | ---: |
| uncolored local contraction | 177.9 / 180.3 s | 173.9 / 173.5 s | **-3.0%** |
| colored local contraction | 267.3 / 270.8 s | 267.0 / 266.4 s | -0.9% |

Both comparisons resolve -- the arms do not overlap -- and counts are exact
everywhere with topology equality against the pre-change output. Walls move
inside their noise bands. The win is smaller than a billion allocations might
suggest because jemalloc already served same-sized round trips from
thread-local caches; what remains is the copy saved and the malloc/free pair
gone from the hottest loop.

## The lock-scope findings measured, and left alone

The review flagged two locks held across real work: LZ4 compression inside
the per-atlas mutex, and the container `pwrite` inside the per-block edge
buffer mutex. Both were gated on contention evidence before any change.
`CF3_RS_LOCK_PROFILE` now provides it: wait (request to acquisition) and hold
(guard lifetime) accounting on both lock families, printed at phase
finalization, costing one cached-bool branch when off.

Measured on 150k Salmonella at t64 and mbal at t256:

| lock family | acquisitions | wait | hold | wait share of worker time |
| --- | ---: | ---: | ---: | ---: |
| edge block buffers, uncolored t64 | 136.4 M | 4.2 s | 100.8 s | 0.04% |
| bucket atlases, uncolored t64 | 14.3 M | 213.5 s | 1,989.7 s | ~3% |
| bucket atlases, colored t64 | 12.5 M | 242.5 s | 2,489.6 s | ~3% |
| bucket atlases, mbal t256 | 1.4 M | 20.5 s | 324.3 s | 0.13% |

The edge-buffer design is vindicated outright: 8,384 blocks across 64
workers collide almost never. The atlas locks are busy -- 28-35% of partition
worker time runs under one -- but not fought over: a wait/hold ratio of ~0.10
at t64 and 0.06 at t256 means the expected wall win from moving compression
outside the lock is bounded by 2-3 s, at the campaign resolution floor, for
real surgery in a correctness-critical writer. Both findings close as
measured-and-retained; the profiler stays for the day a workload or host
changes the answer.

Also recorded: the review's per-fragment `Instant::now` finding (B3) was
withdrawn after quantification -- 18.1 ns per vDSO read times 23.9 M colored
fragments is 13 ms of wall across 64 workers. The color-table spin-waits now
escalate spin -> yield -> 50 us sleep (`crossbeam_utils::Backoff`, the
libradicl policy); two colored pairs confirm neutrality. Comments now record
why poison-swallowing locks are sound under `panic = "abort"` and why the
color-repository worker cap of 256 is load-bearing.

## R1, first attempt: inline vertex-map entries -- rejected by measurement

The R1 cycles profile put ~39% of the uncolored local-contraction phase in
the vertex-map probe chain (hashbrown control bytes -> u32 index slot ->
24-byte entry), and the obvious fix -- store `(key, VertexState)` inline in
the table, two lines per probe instead of three -- measured as a large
regression over two order-alternated pairs per mode: uncolored local
contraction 178.4 -> 206.8 s (+16%), colored 267.9 -> 284.3 s (+6%), peak
RSS +0.9 GB. Reverted.

The lesson is worth the failed pairs: the three-line chain was not three
misses. The control bytes and the dense 4-byte index array are small enough
to stay cache-resident, so the old layout pays roughly one DRAM miss per
probe -- the entry itself -- and inlining 24-byte entries grew the probed
array ~6x, evicted it, and turned one miss into two. A cycles profile
attributes time to the instruction touching the entry either way; only the
A/B distinguishes a cached line from a missed one. Any further attack on
this cost must *hide* the entry miss (software-pipelined probing with
explicit prefetch, which requires owning the probe loop rather than using
hashbrown) instead of re-arranging which lines are touched.

## R1, second attempt: a probe loop the crate owns, so records can prefetch

The failed inline attempt reduced the fix to one requirement: hide the single
DRAM miss each vertex probe pays, which means owning the probe loop --
hashbrown exposes no slot addresses. `FlatVertexMap` is open addressing with
linear probing over inline `(u64, VertexState)` slots at <= 4/5 load,
`u64::MAX` as the empty marker (unreachable for keys of at most 62 bits, so
K <= 31 rides it; K = 32 keeps the previous dense map and K > 32 the inline
`HashMap`). `add_packed_parts` pre-rolls each record -- at most ~20 k-mers of
register work -- issuing a prefetch for every vertex's home slot, then runs
the unchanged state-update loop against lines already in flight.

Two order-alternated pairs per mode at t64, `--mem-limit 64G`:

| | pre | flat + prefetch | delta |
| --- | ---: | ---: | ---: |
| uncolored local contraction | 178.4 / 178.9 s | 109.3 / 108.2 s | **-39%** |
| uncolored wall | 6:02.0 / 5:57.3 | 4:44.5 / 4:38.9 | **-22%** |
| colored local contraction | 267.6 / 266.8 s | 195.6 / 192.5 s | **-27%** |
| colored wall | 7:38.9 / 7:32.7 | 6:24.1 / 6:15.6 | **-17%** |

Exact counts on every run and strand-normalized topology equality in both
modes. The cost is the flat table's footprint: peak RSS 9.9 -> 10.7 GB
uncolored, 16.5 -> 18.2 GB colored. Against a ~76-78 s wall win per mode the
trade is not close, but it is a real cost and recorded as such.

This is the largest single win in the rewrite's history, and the pairing
with the failed attempt is the point of recording both: the same profile
justified both changes; only interleaved measurement could tell a layout
that touches fewer lines from one that misses fewer.

## R2: the colored second pass is the roll, not the probes

Applying the R1 flat-and-prefetch treatment to the wanted-color map -- the
structure the colored second pass probes once per vertex, 25.7% of the
post-R1 phase -- regressed colored local contraction 194.2 -> 212.1 s (+9%)
over two order-alternated pairs, and was reverted. The diagnosis inverts
R1's: the wanted map holds only the color-class representatives of one
subgraph, small enough to live in cache, so its probes never missed; the
second pass's cost is the k-mer re-roll itself (packed-base extraction,
roll, canonical-min), and the prefetch pre-pass doubled exactly that roll.
The same profile shape -- a hot per-vertex loop over a map -- meant opposite
things at two sizes of map, which is now the second entry in this record
proving that cycles profiles cannot substitute for interleaved measurement.

Where that leaves colored local contraction (194 s at t64, against 109 s
uncolored): the second pass's ~50 s is fundamental re-roll work, removable
only by fusing the passes -- collecting source relations during the first
read requires knowing the wanted set before contraction has produced it, so
a fusion would have to collect speculatively for every vertex, a memory
explosion. Recorded as a possible future redesign, not attempted. The walk
(8%), delta encoding (4.9%, already word-optimized), and repository ops
(~3%) offer no lever above the noise floor. R2 closes with the second pass
measured and understood.

## R3: the colored partition's missing half, attributed and halved

Colored partition workers were 50% scan-busy against uncolored's 84% on the
same inputs. New per-worker timers attribute the difference exactly: of the
122.5 s phase, scan+pack held 60.6 s/worker, the per-source drain 43.4
s/worker (35% -- the answer), parse-only 14.9 s/worker, and scheduling 3.6 s.
The drain's mechanism was `append_colored_atlas` dispatching every record
individually under the atlas lock: a graph-id lookup, two checked adds, and a
~36-byte copy, times billions, because pending chunks arrive with subgraphs
interleaved in arrival order. The uncolored deferred append shared the shape.

The fix moves the grouping off the lock: a stable counting sort by local
graph id (`AtlasSortScratch::group_by_graph`) runs on the worker's own time,
and the locked section then appends one contiguous run per touched subgraph
-- one bookkeeping update and one memcpy each -- with the post-append flush
sweep visiting only touched subgraphs instead of all 128. Stability preserves
each source's contiguity within a chunk.

Order-alternated pairs at t64, `--mem-limit 64G` (the uncolored arm got four
effective pairs after a campaign-script slip ran the colored labels
uncolored; the numbers agreed so completely that they are kept):

| | pre | run-sorted | delta |
| --- | ---: | ---: | ---: |
| colored partition | 122.1 / 122.5 s | 112.9 / 113.1 s | **-7.7%** |
| colored per-source drain | 2,777 worker-s | 2,084 worker-s | -25% |
| uncolored partition | 112.1 s (4 runs) | 104.9 s (4 runs) | **-6.4%** |

Exact counts everywhere, local contraction at parity, topology equality in
both modes. The attribution timers stay in the colored worker loop; they are
per-source granularity and cost nothing measurable.

Also corrected during R3, in the review document: the color-signature
grouping property is a performance matter, not a correctness invariant --
mid-run atlas flushes already interleave sources occasionally, and the
second pass rebuilds exact source sets regardless; an interleave only
fragments color-hash classes and costs extra resolution. Colored-partition
redesigns are therefore not hard-blocked on grouping.

## R4: the flush unit is right where it is

Post-R3, the bucket flush envelope averages ~90 us per 64 KiB call, which
made per-call overhead the natural suspect and doubling the chunk the
natural experiment. Measured over two order-alternated uncolored pairs,
128 KiB chunks are 3% *worse* in partition (104.0 -> 107.1 s) -- and the
counters explain it: calls halved (14.2 M -> 7.1 M) while the flush envelope
stayed flat (1,287 -> 1,269 worker-s), so the envelope is proportional work,
not call overhead, and the doubled staging (2 GB across 16,384 buckets) only
added cache pressure. The 64 KiB unit stands, now by measurement rather than
by the memory-budget argument alone. R4 closes with nothing changed.

## R5: expansion resists the prefetch that local contraction rewarded

The propagation/emission block (~30 s wall at t64) probes the compact
path-info table once per edge -- 1.05 G probes against 162 M meta-vertices,
structurally the same memory-latency pattern R1 cut by 39%, on a table this
crate already owns. An eight-edge look-ahead prefetch in four of the five
probe loops measured null over three order-alternated pairs: 30.3 s with
against 30.8 s without, arms fully interleaved. Reverted.

The asymmetry against R1 is instructive: local contraction's probe loop does
little else per vertex, so the miss was the critical path; expansion's per-
edge work -- inference, record construction, staged emission, occasional
file writes -- gives out-of-order execution enough to chew on that the probe
latency is already substantially hidden. R5 closes with expansion attributed
(propagation/emission is the phase; load/decode is 0.4 s) and unchanged.

## Exact colors at write time: the windowed sort, measured to parity

The read-side sort (preserved on branch `color-exact-read-sort`) proved the
exactness mechanism but cost +29% colored local contraction by destroying
the streaming read's cache behavior. The production fix is C++'s own
discipline, ported: sources are assigned in ascending id order through
byte-budgeted windows; colored records never leave the atlas buffers
mid-window; at each boundary the workers rendezvous and the last arriver
counting-sorts every bucket's staged records by source and flushes.
Ascending windows plus per-window sorting make every bucket globally
source-sorted, so the color-class hash is exact by construction and the
read side keeps streaming.

The first cut measured +49% partition (166-170 s against 113): 213 windows
of stop-the-world flush, with the sort itself running at ~0.3 GB/s per
worker -- fresh output allocations and their first-touch faults, the exact
allocation lesson B2/R1 already taught. Scratch reuse
(`sort_colored_payload_by_source_with`) cut the sort 9x (2,300 -> 250
worker-s), and a 12 GiB window default (memory-scaled under `--max-memory`,
`CF3_RS_COLOR_WINDOW_BYTES` to override) cut 213 windows to 78. Result over
interleaved runs at t64:

| | approximate (pre-window) | exact (windowed) | C++ (its own log) |
| --- | ---: | ---: | ---: |
| colored partition | 113.4 s | 121.7 s | 115.9 s |
| colored local contraction | 193.0 s | 187.8 s | 282.3 s |
| colored wall | 6:02.2 | 6:03.7 | 7:33.8 |
| peak RSS | 18.2 GB | 29.3 GB | 28.3 GB |

Exactness costs zero wall: the +8 s of partition is paid back by local
contraction, where source-sorted buckets make the last-source dedup branch
predictable. The partition phase sits 5% over C++'s equivalent; the
residual is the ~31 s stop-the-world flush wall, reclaimable with
double-buffered atlases and an overlapped flush crew if that 5% ever
matters -- recorded as the known lever, not built. Peak RSS lands at C++'s
own level, from the staged window.

## K > 31 taken from 2.2x slower than C++ to parity

Release 2's performance half. The starting point, once the k > 31 path
produced correct output at all (see the review record for the three defects
that had to be fixed first), was 1000 Salmonella genomes at k = 55, t64,
`--mem-limit 64G`:

| | wall | RSS | partition | local | contract | expand |
|---|---|---|---|---|---|---|
| Rust k = 55, as found | 30.58 s | 13.6 GB | 1.02 | 6.13 | 15.03 | 6.54 |
| C++ k = 55 | 14.01 s | 12.6 GB | | | | |
| Rust k = 31, same input | 14.23 s | 7.7 GB | 1.23 | 3.43 | 2.19 | 5.29 |
| C++ k = 31 | 16.54 s | 12.3 GB | | | | |

Two things stand out. Rust *wins* at k = 31 by 14% on the very same input, so
nothing about the workload disadvantages it. And contraction costs 15.0 s at
k = 55 against 2.19 s at k = 31 -- on a graph that is *smaller* (10.4 M
unitigs against 18.9 M). That is not a data effect; it is the wide arm.

**Contraction was single-threaded above k = 31.** The atomic partition table
packs the vertex into its key word and uses that word as both the identity and
the lock, which two-word k-mers cannot do, so K > 31 fell back to a serial
`HashMap` scan per partition. Giving it a wide slot -- state in a separate tag
word, key beside the value, same protocol -- put both widths back on one
parallel driver: **contraction 15.03 s -> 1.94 s, wall 30.58 s -> 17.62 s, RSS
13.6 GB -> 7.3 GB.** k = 31 was unchanged (13.75 s), as it must be: it still
takes the compact slot.

**Local contraction was using a HashMap.** With contraction fixed, local
contraction was the largest remaining wide-vs-narrow gap. The one-word path
has a flat open-addressed table whose probe loop the crate owns, specifically
so record processing can software-prefetch the home slot (R1, above); the wide
path had none of that, and it also lost the dense iteration order, because a
hash map cannot index its keys so every subgraph materialised a key vector.
The two-word twin -- `u128::MAX` as the empty marker, free because k is capped
at 63 -- took **local contraction 25.19 s -> 16.87 s and wall 52.12 s ->
43.53 s** on 10000 genomes.

Where that leaves k = 55 against C++, on 10000 genomes at t64, interleaved
order-alternated pairs:

| | Rust | C++ | Rust RSS | C++ RSS |
|---|---|---|---|---|
| uncolored | 43.53 / 42.88 / 43.12 s | 41.41 / 42.42 / 42.26 / 42.61 s | 8.4 GB | 15.0 GB |
| colored | 53.14 / 53.42 s | 53.05 / 52.11 s | 27.0 GB | 23.7 GB |

Uncolored is +2.4% on the means, colored +1.3% -- inside the run-to-run spread
C++ shows against itself in the colored pair (52.11-53.05 s). Unitig and base
counts are identical in every pair. Uncolored peak RSS is 44% below C++;
colored is 14% above.

Worth recording from those runs: **C++ colored is not deterministic at
k = 55.** One of the two C++ colored runs on 10000 genomes returned
31,949,223 unitigs / 4,630,190,503 bases where its own other run, and both
Rust runs, returned 31,949,232 / 4,630,190,998. Nine unitigs. This is the C++
implementation disagreeing with itself on identical input, not a Rust
discrepancy, but any future colored comparison at k > 31 has to expect it.

**The remaining wide-arm lever, not built.** Expansion still materialises a
whole matrix row into `Vec<DiscontinuityEdge<K>>` before propagating
(`read_flushed_row`), where the one-word path streams the same bytes through
`expand_non_diagonal_raw`, decoding into registers. At 1000 genomes that row
load/decode is 1.385 s of a 6.10 s expansion, about 8% of wall. Closing it
means a wide twin of the streaming loop, because the compact record packs the
vertex into a `u64` -- roughly 120 lines. Left undone at parity; it is the
first thing to try if k > 31 needs to be faster than C++ rather than level
with it.

## Where the k = 55 time actually goes, phase by phase

Parity was not the end of it. Attributing the wide arm's cost needs the *same
input at both widths*, which the 1000-genome runs above did not give at scale.
On 10000 Salmonella genomes, t64, no memory cap (so these walls sit below the
capped ones elsewhere in this record, and only the phase split matters):

| phase | k = 55 | k = 31 | wide delta |
|---|---|---|---|
| partition + bucket emission | 6.17 s | 7.76 s | **−1.59** |
| local contraction | 16.77 s | 12.08 s | **+4.69** |
| blocked contraction | 3.41 s | 3.93 s | −0.52 |
| expansion: row load/decode | 2.46 s | 0.17 s | **+2.29** |
| expansion: propagation/emission | 9.80 s | 9.76 s | +0.04 |
| collation + FASTA | 19.41 s | 17.63 s | +1.78 |
| **wall** | **36.18 s** | **29.71 s** | +6.47 |

Read that against the graphs' sizes and it says something sharper. At k = 55
the corpus yields 1.594 G weak super-k-mers and 31.9 M unitigs; at k = 31,
3.509 G and 51.6 M. Partitioning is *faster* at k = 55 because there is less of
it to do -- which is why the partition row is a credit, not a debit -- and
`local contraction is 39% slower on 55% fewer records`. Per vertex, wide local
contraction costs about **1.45x** narrow: 592 worker-s of bucket read/build
against 414, and 399 of unitig walk against 269.

**The row load/decode line was the one structural defect, and it is fixed.**
Expansion materialised a whole matrix row into `Vec<DiscontinuityEdge<K>>`
before propagating, where the narrow arm streams the same bytes and decodes
into registers. That is a 14x gap on the same phase. The blocker was that the
compact path-info form packs the path id into a `u64`, which a k-mer path id
cannot fit -- but wide path ids became dense integers when the K > 31 build was
fixed, so they do fit. One streaming loop now serves both widths: **row
load/decode 2.458 s -> 0.145 s, build 36.18 s -> 34.36 s**, and two
materialising branches plus `read_flushed_row` and three helpers are gone.

Which lands k = 55 uncolored here, 10000 genomes, `--mem-limit 64G`,
interleaved order-alternated:

| | Rust | C++ |
|---|---|---|
| wall | 40.60 / 41.10 / 40.63 s | 41.77 / 42.35 / 42.44 s |
| mean | **40.78 s** | 42.19 s |
| peak RSS | 8.3 GB | 15.0 GB |

**3.3% faster than C++ at k = 55, on 45% of the memory** -- where before this
section it was 2.4% slower.

**The remaining 1.45x in local contraction is not obviously recoverable.** The
wide slot is 32 bytes against the narrow 24 (a `u128` key beside a 16-byte
`VertexState`, no padding wasted), so probe traffic is 1.33x, and the k-mer
arithmetic -- roll, reverse-complement, canonicalize -- is two-word throughout.
Both are inherent to the width. The one layout lever that remains is splitting
keys from states so a probe touches 16 bytes instead of 32, and the R1 record
above is explicit that rearranging *which* lines a probe touches has already
been tried and measured worse: the cost is one DRAM miss per probe, the flat
table already hides it with the prefetch that R1's second attempt introduced,
and the wide table inherited that. Anyone attacking this should come with a
cycles profile showing something other than the entry miss.

Also observed across these runs: **C++ is nondeterministic at k = 55 in
uncolored mode too**, not only colored. Two of three C++ runs on identical
input returned 31,949,227 and 31,949,225 unitigs where its own third run, and
all six Rust runs, returned 31,949,232.

## R1 profiled: the phase is memory-bandwidth-bound, not latency-bound

R1 (local-contraction bucket read/build, ~10,000 worker-s and the largest
single cost in the build) was recorded as needing "a cycles profile to split
decode vs unpack vs hash-insert before choosing a mechanism". Done, on 10000
Salmonella genomes at k = 31, t64.

**It is not I/O and it is not decode.** `CF3_RS_DECODE_ONLY` reads and decodes
every bucket record and skips only the vertex insertion:

| | bucket read/build (worker-s) |
| --- | ---: |
| full | 405.6 |
| decode only, no vertex insert | 48.7 |

Segment reads, LZ4 decode and record unpacking together are **12%** of the
phase; vertex-table construction is **88%**. A `perf record` of the whole build
agrees: `LocalSubgraph::add_packed_parts` is 24.4% of all cycles -- the largest
symbol in the program -- while `lz4_flex` decompression is 0.87% and zlib
inflate 2.3%. Within `add_packed_parts` the hottest instruction is the probe's
compare against a stored key at 7.2%, with a 2.4% stall pad immediately before
it: the DRAM miss R1's second attempt predicted.

**Prefetch scheduling is exhausted.** The existing code prefetches every vertex
of a record in a pass before the state-update loop. Replacing that with a
software-pipelined producer -- one rolling pass instead of two, canonical forms
produced into a ring 8 (then 16) vertices ahead of consumption, each prefetched
as produced -- measured **neutral**:

| variant | bucket read/build | local phase |
| --- | ---: | ---: |
| bulk prefetch (shipped) | 405.6 s | 12.64 s |
| pipelined, distance 8 | 406.4 s | 12.81 s |
| pipelined, distance 16 | 411.9 s | 12.12 s |

Reverted. Note what this rules out: the pipelined version does strictly less
arithmetic (it deletes an entire redundant rolling pass over every record) and
still changes nothing, which means the removed ALU work was already hidden
under memory stalls.

**Why: the phase saturates memory at 64 threads.** Running the identical binary
and input at 16 threads instead of 64 costs materially less *worker* time for
the same work:

| | t16 | t64 | inflation at t64 |
| --- | ---: | ---: | ---: |
| bucket read/build | 334.9 worker-s | 411.9 worker-s | +23% |
| unitig walk | 110.2 worker-s | 268.7 worker-s | **2.4x** |

The same instructions take 2.4x longer per worker in the walk when 64 workers
run concurrently. That is contention for the shared memory system, not
per-thread latency, and it is why adding prefetches does nothing: the loop
already has memory-level parallelism (each vertex's probe is independent of the
last, so misses overlap), and the limit is how many can be in flight across the
socket, not how early any one is issued.

**The lever that follows is bytes touched per vertex, not latency hiding.** A
flat-map slot is 24 bytes: an 8-byte key plus a 16-byte `VertexState` of
`{ edges: EdgeFrequency, flags: u32, color_hash: u64 }`. `color_hash` is used
only by colored builds, so an uncolored build carries 8 dead bytes in every
slot -- a third of the slot, and a third of the cache lines a probe sweep
touches. Making the state's colored half conditional (a const-generic or a
second state type) would put 4 slots on a line instead of 2.67. On a
bandwidth-bound phase that is the shape of change that can pay, where
rearranging or prefetching cannot. Not attempted here; it threads through the
contraction walks as well as the table, so it wants its own interleaved pairs.

## Overlapping the colored window flush: evaluated, costed, not landed

The exact-colors section records a "~31 s stop-the-world flush wall,
reclaimable with double-buffered atlases and an overlapped flush crew". Here is
what that would take, measured on 10000 Salmonella genomes at k = 31, colored.

### What the barrier actually costs

At window end every worker drains its pending buffers, then all of them block
while the last arriver runs `flush_colored_window`, which sorts each bucket's
payload by source and appends it to the bucket's segment chain.

| | default window | 3 GiB window, t64 | 3 GiB window, t16 |
| --- | ---: | ---: | ---: |
| windows | 6 | 19 | 21 |
| flush wall | 2.147 s | 2.225 s | 5.236 s |
| source sort | 16.55 worker-s | 15.90 worker-s | 11.24 worker-s |
| barrier wait | 153.3 worker-s | 194.3 worker-s | 86.4 worker-s |
| partition phase | 9.549 s | 9.865 s | 24.924 s |

Barrier wait is 194.3 worker-s at t64, i.e. **3.04 s of wall** on a 9.87 s
partition phase: 31% of the phase is 64 workers waiting.

### The flush is I/O-bound, which is what makes overlap worth doing

The flush already spawns `min(threads, atlases)` = 64 threads. Yet sorting
accounts for only 15.9 of the 142 worker-seconds those threads occupy --
**11%**. The other 89% is inside `append_to_chain`'s `pwrite`s. Confirming that
it is not simply thread-starved: quadrupling the flush threads from 16 to 64
cuts per-window flush wall only from 0.249 s to 0.117 s, a 2.1x return on 4x
the threads.

So during every window boundary the machine has 64 parse workers blocked and 64
flush threads mostly blocked on writes. That idle CPU is the prize, and it is
why an overlapped crew pays here where prefetching did not pay in R1.

### What implementing it requires

The natural form is not a second buffer but *detaching* the first, which needs
no extra allocation:

1. Split `flush_colored_window` in two. `take_colored_window` locks each atlas,
   `mem::take`s every non-empty subgraph buffer into a job, resets the buffer,
   record count and `buffered_bytes`, and returns. This is pointer swaps, so
   the barrier it holds is microseconds rather than the current 0.117 s.
2. `flush_colored_job` sorts each detached payload by source outside any lock,
   then re-locks its atlas only to run `append_to_chain` and update the file
   meta.
3. The gate releases workers immediately after the take, so parsing of window
   N+1 overlaps the flush of window N. Before the *next* take it waits for the
   outstanding job. One window in flight is what keeps a bucket's segment chain
   in ascending source order, which is the invariant exactness rests on.
4. Errors move from the caller's `?` to the join point, and the drop guard has
   to fail the gate if the crew dies.

**The thread budget is the design constraint, not the mechanism.** Total
concurrency may not exceed `--threads`, so the crew has to be carved out of the
parse workers. With a crew of 16 and 48 parse workers, scan+pack goes from
310.7 worker-s / 64 = 4.85 s to 6.47 s (+1.62 s) while ~3.04 s of barrier wall
disappears -- projecting the phase from 9.87 s to roughly 7 s, near 30%. The
crew is cheap in CPU precisely because it is I/O-blocked 89% of the time, which
is what makes the trade favourable; a CPU-bound crew of the same size would not
pay.

### Why it is not in RC1

Every step above lands in the path that guarantees color exactness -- the
window ordering, the atlas buffers, and the segment chain. Validating it means
the full campaign that P0 needed: colored content against source-derived truth,
150k topology, and interleaved pairs at two scales, which is longer than the
implementation. Landing that days after declaring a production-ready candidate
buys ~8% of colored wall at the cost of re-opening the one invariant that took
the most work to establish. It is specified and costed here so it can be the
first change after RC1 rather than the last one inside it.

### Acting on it: the color slot leaves uncolored vertices

The profile above pointed at bytes per vertex, and the C++ implementation had
already drawn the same conclusion: `State_Config<bool Colored_>` specializes,
and its uncolored specialization has no color field. Rust carried one in both
modes -- `{ edges, flags, color_hash: u64 }`, 16 bytes -- so an uncolored build
spent 8 bytes per vertex on a hash it never reads.

`VertexState<C: ColorSlot>` now takes its color half as a type parameter,
zero-sized for uncolored builds and `u64` for colored, with the shared
contraction code staying generic through two slot methods (`hash`, `combine`)
that the uncolored slot implements as constants. Compile-time assertions pin
both sizes. The flat map, wide flat map, local vertex map, subgraph, reusable
map and contraction driver thread the parameter; the three drivers pick `()` or
`u64`, which is the only place coloredness has to be decided.

Uncolored slots go from 24 bytes to 16 -- four to a cache line instead of
2.67 -- on 10000 genomes at k = 31, t64, interleaved order-alternated pairs:

| | before | after | change |
|---|---:|---:|---:|
| unitig walk | 275.2 worker-s | 247.0 worker-s | **-10.2%** |
| local contraction phase | 12.45 s | 11.80 s | **-5.2%** |
| whole build | 29.02 s | 28.15 s | **-3.0%** |

Colored is unchanged, as it must be: its slot is still 16 bytes, and its pairs
are neutral inside a wide spread (35.9-43.3 s for the same binary). Counts are
exact in every run, color sets validate against source-derived truth at k = 31
through 63, and the k > 31 sweep against C++ still matches on all 32
graph/k combinations.

An earlier throwaway prototype -- deleting the field outright, which is only
valid for uncolored -- suggested a larger win (walk -23.8%, build -6.1%) on a
single unpaired run. The paired figures above are the honest ones; the
prototype's build time (27.9 s) and the shipped implementation's best run
(27.7 s) agree, so the difference was run-to-run spread rather than anything
the abstraction costs.

## R2 profiled: the colored walk is intrinsic, its second pass is already tight

R2 recorded the colored unitig walk at 6.7x the uncolored one and asked for a
profile splitting walk from `record_hash` from the coordinate cache. Done, on
10000 Salmonella genomes at k = 31, t64, colored.

**The 6.7x is stale.** The colored walk is now 656 worker-s against 275 for
uncolored on the same input -- **2.4x**, not 6.7x. R1's flat vertex map and R3's
run-sorted atlas appends closed most of that gap without targeting it.

Where a colored build's cycles actually go:

| symbol | share |
| --- | ---: |
| `add_packed_parts` | 19.8% |
| `walk_unitig` | 11.4% |
| **`collect_wanted_color_relations`** | **8.7%** |
| `read_vertex_path_info_bucket_into` | 5.9% |
| partition scan | 5.5% |
| `expand_non_diagonal_raw` | 4.9% |
| `contract_colored_resolved_with` | 1.8% |

No `record_hash` and no coordinate-cache symbol appears at all -- both inline
away. The colored-specific cost is not inside the walk; it is the *second
traversal*, `collect_wanted_color_relations`, which re-reads every record of
the bucket and re-rolls every k-mer to find which sources touch each
representative vertex.

**Its lookup structure is already the right one, which is the surprise.** The
annotation puts the time in `vpcmpeqb`/`kortestw`/`tzcnt` -- hashbrown's SIMD
control-byte scan -- so the probe is what costs, and R1's own remedy suggests
flattening it. Replacing `DenseWantedColorMap`'s index-into-entries layout with
one open-addressed array of inline `(key, value)` measured **worse**, over
interleaved pairs:

| | hashbrown (shipped) | flat inline | change |
| --- | ---: | ---: | ---: |
| unitig walk | 656.0 worker-s | 773.5 worker-s | +17.9% |
| colored build | 37.39 s | 38.40 s | +2.7% |

Reverted. This is R1's *first* attempt failing again for the same reason, and
worth stating plainly because the instinct to flatten is strong: most lookups in
this pass **miss**, and hashbrown's miss path touches one 16-byte control group
covering 16 slots, where an inline `(u64, u32)` array touches 12-16 bytes per
*slot*. Flattening helps a table whose probes hit and whose payload is wanted
anyway; it hurts a table used as a negative filter.

So the colored second pass costs 8.7% and its data structure is not the lever.
Removing it would mean not needing the traversal at all -- accumulating source
sets during the first pass, before contraction has decided which vertices are
representatives -- which is an algorithmic change, not a mechanical one. Not
attempted. The remaining colored lever with a known mechanism is the window
flush overlap, evaluated above.

## The overlapped flush crew: built, measured, and it does not pay

The evaluation above projected the colored partition phase from 9.87 s to
roughly 7 s by overlapping the window flush with the next window's parsing. It
was implemented and measured, and **the projection was wrong**. Recording why,
because the error is instructive and the evaluation above should not be acted
on again.

The implementation is the one specified: `take_colored_window` detaches every
staged payload under its atlas lock (pointer swaps, microseconds),
`flush_colored_job` sorts and compresses outside every lock and re-locks only
for the segment-chain append, and a crew thread runs one window while the
workers parse the next, joined before the next take so a bucket's chain still
grows in ascending source order. It is correct: color sets validate against
source-derived truth at k = 31, 33 and 55 with a 4 KiB window, which forces a
flush every few records and so exercises the overlap far harder than production.

It is also slower, on 10000 genomes at k = 31, t64, colored:

| flush crew threads | colored partition phase |
| --- | ---: |
| 2 | 46.27 s |
| 4 | 25.37 s |
| 8 | 15.70 s |
| 16 | 11.84 s |
| none -- barrier, 64 flush threads | **9.27 s** |

The intended effect happened: barrier wait fell 61% (150.7 to 56.9 worker-s) and
flush wall halved. The phase still got worse at every crew size.

**The premise was false.** The evaluation reasoned that sorting was 11% of the
flush threads' time, so the other 89% must be blocked in `pwrite` and a small
crew would therefore be nearly free. But colored buckets *always* compress --
`compress_buckets: params.color || params.compress_buckets` -- so most of that
89% is LZ4 compression, which is CPU, not I/O. The table above is the proof: an
I/O-bound flush would be nearly insensitive to crew size, and this one scales
almost linearly with it.

Once the flush is CPU-bound the whole idea collapses, because the barrier was
never wasting CPU. During it, 64 flush threads use the machine; the parse
workers are idle but the cores are not. Overlapping only re-partitions the same
CPU between two jobs, and then loses on top of that: parsing gives up threads to
the crew, and the crew's chain appends now contend with worker drains for atlas
locks, which showed up as drain time rising from 49 to 88 worker-s.

The lesson generalises past this change: "threads are blocked" and "the machine
is idle" are different claims, and only the second makes overlap free. The
distinguishing measurement is cheap -- vary the worker count of the phase you
believe is I/O-bound and see whether its wall moves. That was not done before
the estimate, and it should have been.

Reverted. The ~25% of colored partitioning spent at the window barrier is
therefore not recoverable by scheduling; it is compression and sort work that
has to happen somewhere. Making it *cheaper* -- a faster compressor for colored
buckets, or compressing fewer bytes by run-length-encoding the source field --
is a different lever, and unlike this one it has not been measured.

## What C++ does differently in colored phase 1

C++ partitions the colored 150k corpus in 115.9 s against our 121.7 s. Having
established that the window barrier is not recoverable by scheduling, the
question is what the C++ collator does that ours does not. Reading
`Atlas<true>::flush_collated` and `Super_Kmer_Chunk` (branch `cuttlefish3-cpp`)
against `flush_colored_window` and `sort_colored_payload_by_source_with`, the
designs agree on far more than they differ: both stage colored super-k-mers in
worker-local buffers with no flush until the window closes, both counting-sort
by source over a source range, both LZ4-compress, and both write attributes and
labels as separate compressed streams.

They differ in one thing, and it is a layout decision with three consequences.
**C++ stores a chunk as separate attribute and label arrays; we store one
interleaved record array.** From that:

1. *The histogram pass.* C++ builds its source histogram by reading
   `att_at(i).source()` out of the attribute array -- a few bytes per record,
   densely packed. Ours strides the full record (attributes *and* label words)
   to read four bytes of each, so the pass pulls the entire payload through
   cache to look at a small part of it.
2. *The placement pass.* C++ copies stretches of equal source with one call per
   stretch. Ours copied record by record. **Fixed here**: a worker owns a source
   for a whole window, so a bucket's payload is a few long runs, and placing
   runs instead of records took the source sort from 16.85 to 14.11 worker-s,
   **-16%**. It does not move the phase -- the sort is under 3% of it -- but it
   is strictly less work and it is what the reference does.
3. *The deinterleave.* Because our records are interleaved and the on-disk
   colored format is split, `encode_compressed_block` copies every record into
   separate attribute and label buffers before compressing. **C++ never does
   this pass at all**: its chunk is already in the layout the compressor wants.

So the residual gap is most plausibly that we pay two passes C++ does not -- a
histogram that touches labels it does not need, and a deinterleave before every
compression -- both of which are consequences of staging colored records
interleaved.

**The improvement available, not attempted.** Stage colored buckets as separate
attribute and label regions, matching C++. The on-disk format would not change,
because colored blocks are already written split, so bucket readers are
unaffected -- the blast radius is the staging buffer, the append path, the sort
and the block encoder. That deletes the deinterleave outright and shrinks the
histogram pass to the attribute region. The flush is 2.15 s of a 9.3 s colored
partition phase at 10000 genomes, and these two passes are a fraction of it, so
this is worth low single digits of the phase rather than the 25% the barrier
looked like it was worth -- but unlike the barrier, it is real work that would
actually disappear.

### Verified: the gap is real, and it grows with scale

The 121.7 s against 115.9 s above came from our phase timer and C++'s own log
line, which is not by itself a like-for-like claim. Checking the boundaries:
C++ times `t_0` -- taken after the graph and output sink are constructed --
through `Graph_Partitioner::partition` *and* `Subgraphs_Manager::finalize`,
printed as "Sequence splitting into subgraphs". We time `dispatch_partition`,
which likewise includes the sink's `finish`. The two brackets correspond.

Re-measured on the same host, same inputs, same thread count:

| corpus | Rust | C++ | gap |
| --- | ---: | ---: | ---: |
| 10000 genomes, colored, k=31, t64 | 9.347 / 9.331 s | 9.100 / 9.338 s | +1.3% |
| 150000 genomes, colored, k=31, t64 | 125.905 s | 119.547 s | **+5.3%** |

So the gap is real, it is not a measurement artefact, and it is **not constant**:
the two implementations are at parity at 10000 genomes and 6.36 s apart at
150000. Whatever costs us is superlinear in corpus size, which is consistent
with it living in the window flush -- flush wall is 23% of the phase at 10000
genomes and 27.7% (34.9 s of 125.9 s) at 150000.

### Ablated: what the deinterleave costs, and what to do about it

`CF3_RS_INTERLEAVE_COLORED` compresses colored blocks interleaved, which skips
the deinterleave pass entirely. The block header already records the layout, so
buckets written this way read back correctly -- verified against source-derived
color truth at k = 31 and 55 before trusting the timings. On 10000 genomes,
colored, t64, interleaved pairs:

| | split (shipped) | interleaved | change |
| --- | ---: | ---: | ---: |
| flush wall | 2.157 s | 1.912 s | **-11.4%** |
| partition phase | 9.509 s | 9.136 s | **-3.9%** |
| bucket bytes | 22.93 GB | 25.10 GB | **+9.4%** |

**So the deinterleave costs about 4% of the colored partition phase, and split
compression buys 9.4% smaller intermediates.** Simply interleaving is therefore
the wrong trade: those buckets are read back by local contraction, so 2.2 GB
more per 10000 genomes is paid again downstream.

**The decision: split the staging layout, not the compression.** Staging colored
records as separate attribute and label regions -- what C++'s `Super_Kmer_Chunk`
does -- keeps the 22.93 GB compression ratio *and* deletes the deinterleave,
because the compressor is handed the two regions it already wants. The ablation
above is the lower bound on that win, 3.9% of the phase, and the histogram pass
should add to it: with attributes in their own region the counting sort reads 4
bytes per record instead of striding a ~28-byte record to reach them.

At 150000 genomes 3.9% is 4.9 s against a measured 6.36 s gap, so this one
change plausibly accounts for most of what separates the two implementations in
colored phase 1. That makes it worth doing, and it is contained: the on-disk
format does not change, so bucket readers are untouched, and the work is the
staging buffer, the append path, the sort and the block encoder.

### What would still differ, and what the gap would be

Reading further into `Graph_Partitioner::partition` changes the comparison, and
it is worth stating plainly because the earlier P0 analysis in the review record
described the *wrong* C++ code path.

**The windowed collation path in C++ is commented out.** The `large_src` branch
-- read a round of chunks, track the round's source range, then
`collate_super_kmer_buffers(min_source, max_source)` -- is inside a `/* ... */`
block. The shipped path is the `else`: sort the sources by size descending, then
`parallel_for` over workers where each worker claims a whole source, reads it to
completion, and calls `flush_worker_if_req(w)` afterwards. `Atlas<true>::add`
never flushes ("No flush until collation / flush is invoked explicitly from
outside"), and nothing in the live path calls `flush_collated`. So **the
counting sort by source is dead code in the shipped binary**, which is also why
both colored timers print `0s`: they are only accumulated in the disabled
branch.

That means C++ obtains its per-source grouping *structurally, without sorting*.
A worker owns one source at a time and empties its local chunk only at source
boundaries, so every append into an atlas carries whole sources, and a source's
records land contiguously in a bucket by construction.

So after splitting our staging layout we would match C++ on the attribute/label
question and still differ in the larger one: **we counting-sort every window;
the shipped C++ never sorts at all.** Measured at 150000 genomes, colored, t64:

| | partition phase | gap to C++ |
| --- | ---: | ---: |
| C++ | 119.547 s | -- |
| Rust, shipped | 125.905 s | +6.36 s (+5.3%) |
| Rust, deinterleave removed (`CF3_RS_INTERLEAVE_COLORED`) | 121.401 s | **+1.85 s (+1.6%)** |

Removing the deinterleave is worth 4.50 s at this scale, close to the 3.9%
the 10000-genome ablation predicted, and it leaves **1.85 s**. Our source sort
costs 195.9 worker-s, about 3.06 s of wall at 64 threads, so the residual is
comfortably accounted for by work C++ does not do. Note the ablated run also
writes ~9% more bucket bytes; a real split-staging implementation keeps the
better ratio, so 121.4 s is an upper bound on where it would land.

**The improvement to consider is therefore not the sort's constant factor but
the sort itself.** If a colored worker drained its pending buffers only at
source boundaries -- what C++ does -- each source's records would be contiguous
in every bucket by construction, and the windowed counting sort could go away
entirely, taking its 3 s and its stop-the-world barrier with it. The cost is
memory: a worker must hold one whole source's records across all buckets before
draining, which is fine for a 5 MB assembly and is not for a mammalian genome.
That is presumably why C++ carries the windowed path at all, disabled, for the
large-source case. The shape to aim for is the hybrid: drain at source
boundaries while a source fits the per-worker budget, and fall back to the
windowed sort when it does not.

## The colored window sort, removed: it was repairing something already correct

The C++ reading above said the lever was not making the counting sort cheaper
but removing it, by draining colored buffers at source boundaries the way C++
does. Implementing that turned up something better: **we already drain at source
boundaries.** `SharedBucketEmitter::add_impl` never hands colored records over
mid-source -- its own comment says so, "as in C++" -- and the worker loop calls
`flush_colored_worker_if_required` only after a source finishes parsing. Each
source therefore already arrived as one contiguous run, and the per-window
counting sort was permuting payloads that were correct on arrival.

Measured rather than argued: the flush now detects, in the pass it already makes
to build the histogram, whether every source occupies a single run, and skips
the permutation when it does. On 150000 genomes, colored, t64: **1,277,952
payloads arrived grouped and 0 needed repair.** On 10000 genomes, 98,304 and 0.

Skipping is sound because grouping, not ordering, is what color exactness
requires: the class hash is an XOR over distinct sources, so it does not depend
on the order they appear in, only on each source's records being uninterrupted.

| 150000 genomes, colored, k=31, t64 | before | after |
| --- | ---: | ---: |
| partition phase (interleaved pairs) | 120.009 / 120.130 s | **117.339 / 117.760 s** |
| source sort | 189.9 worker-s | 76.9 worker-s |

**-2.1% on the phase**, and more than the sort's own cost, because the skipped
path also stops allocating and zero-filling a payload-sized scratch buffer per
bucket per window. Unitig and base counts are exact, and color sets validate
against source-derived truth.

### The fallback, and why correctness does not depend on the fast path

Draining only at source boundaries means a worker stages a whole source, which
is 2.3 MB for a Salmonella assembly and would be gigabytes for a mammalian one.
`MAX_COLORED_SOURCE_PENDING_BYTES` (512 MiB, overridable) caps that: a worker
over the cap hands records over mid-source, which interleaves the runs.

The point of detecting grouping from the payload rather than tracking it with a
flag is that this case then repairs itself. The flush sees the interleaving and
counting-sorts, exactly as before. Correctness rests on the repair, never on the
drain discipline -- so a future change that introduces a mid-source hand-over
costs the sort, not the colors.

Detection itself avoids touching a per-source array. A payload's runs are few,
so recording where the source changes and checking those sources for duplicates
is enough; the histogram is built from the run boundaries only when a repair is
actually needed. The array it replaces was 15 KB zeroed per payload, which is
19.7 GB of memset across a 150000-genome run for counts that were then
discarded.

Both paths are tested rather than assumed. `ungrouped_payloads_are_regrouped_by_source`
feeds the repair a payload whose sources are deliberately interrupted and checks
that every source comes back as one run with records intact and unduplicated;
`grouped_payloads_are_left_alone` checks the skip is byte-exact. End to end,
forcing a 64 KiB cap on 1000 real genomes turns the counters right over -- 0
grouped, 16,384 permuted -- and still produces the exact 18,910,541 unitigs and
1,783,360,006 bases.

Colors themselves were checked on real data for *both* paths rather than only
the fast one: 150 Salmonella assemblies at k = 31, once with the flush skipping
its permutation and once with a 64 KiB cap forcing every payload through the
repair, each yielding 2,797,788 colored unitigs whose source sets match truth
derived from the input sequences.

### Re-costing the deinterleave, after the sort came out

The ablation above put the deinterleave at 4.50 s and concluded it "plausibly
accounts for most of what separates the two implementations in colored phase 1".
Both halves of that are now stale, because the sort removal landed in between
and the two overlap: they move the same payload bytes through cache.

Re-measured on the current binary, 150000 genomes, colored, t64, interleaved
pairs:

| | partition phase | bucket bytes |
| --- | ---: | ---: |
| split staging (shipped) | 117.240 / 117.106 s | 304.5 GB |
| deinterleave removed (`CF3_RS_INTERLEAVE_COLORED`) | 114.160 / 115.231 s | 340.5 GB |

**2.47 s, or 2.1% of the phase** -- a little over half what it was worth before,
and about 1% of a colored build's 245 s wall. The other half of the original
4.50 s was memory traffic the sort removal has already claimed.

Read the bytes column carefully: **the ablation inflates disk usage and the
change it stands in for would not.** `CF3_RS_INTERLEAVE_COLORED` skips the
deinterleave by compressing records interleaved, and interleaved data compresses
worse, hence 340.5 GB against 304.5 GB. Split staging keeps split compression --
the encoder receives the same two arrays and emits byte-identical blocks, it
just stops copying them out of interleaved records first -- so on-disk volume is
unchanged. That makes 2.47 s a *lower* bound on the change: the ablation bought
its CPU saving while paying for 36 GB of extra writes, and split staging would
not pay that.

And the gap it was meant to close is gone: colored phase 1 is now 117.17 s
against C++'s 119.547 s, so we are 2.0% ahead rather than 5.3% behind. Splitting
the staging would take that to roughly 4% ahead.

**Recommendation: worth doing, not worth doing next.** It is real work that
disappears and the on-disk format does not change, so bucket readers are
untouched. But it is now the smallest measured item on the list, it buys ~1% of
colored wall, and it reopens the staging layout -- the atlas buffers, the append
path through `group_by_graph`, the block encoder, and the repair sort, which
would have to permute two arrays in step -- immediately after that path was
changed. The larger costs sit in local contraction, where `add_packed_parts` is
19.8% of a colored build and `collect_wanted_color_relations` 8.7%, and neither
has a known mechanism yet.

## Profiling the colored second pass: measured, and left alone

`collect_wanted_color_relations` is 8.7% of a colored build, and the earlier
attempt to speed it up by flattening its lookup table measured 17.9% worse. This
is what the pass actually does, and why nothing here is worth changing.

**97% of its probes miss, and the table is L1-resident.** Instrumented on 1000
genomes at k = 31, t64:

| | |
| --- | ---: |
| probes | 4,628,652,845 |
| hits | 139,142,506 (**3.006%**) |
| wanted entries | 2,334,772 over 16,384 subgraphs |
| mean entries per subgraph | **143** |

That combination rules out both obvious mechanisms. A 143-entry table is a few
kilobytes, so the misses are not cache misses -- which is why flattening it
hurt, and also why the reverse move does not help.

**A membership filter in front of the table measured neutral.** Eight bits per
entry, indexed from the high half of the hash so it is independent of the
table's own bits, conservative by construction: unitig walk 612.4 to 614.2
worker-s over the pass, inside noise. The reason is the same one that sank the
flattening: at 143 entries hashbrown's miss path is already a load of one
16-byte control group and a SIMD test, entirely in L1. A filter replaces one
cheap L1 operation with another cheap L1 operation. Reverted.

So the cost is not the lookup at all. It is that the pass exists: 4.63 billion
canonical k-mers rolled, hashed, and asked about, to learn 139 million answers.
The only changes that can pay are ones that ask fewer questions -- which means
not making the traversal, i.e. accumulating source sets during the first pass,
before contraction has decided which vertices are representatives. That is an
algorithmic change to how color classes are discovered, not a mechanical one,
and it is the only remaining candidate here.

**A note on the instrumentation, because it distorted the thing it measured.**
The probe counters cost enough that the same build reported 21.0 s with them and
14.3 s without. An ablation that gated the probe on `env::var_os` per record was
worse still -- 38 s, because that call locks -- and could not be made honest
without threading a flag through the call chain. Numbers from instrumented runs
here are used only as ratios within a single run, never compared against clean
runs, and the filter A/B above was measured with instrumentation on both sides.

## Split staging: the deinterleave removed, for real this time

The ablation priced the deinterleave at 2.47 s and called that a lower bound,
because it bought its saving while writing 11.8% more bytes. Implemented
properly, the saving is **3.17 s** and the bytes are unchanged.

The implementation is not the obvious one. Splitting records at birth would only
move the deinterleave into `add_impl`, the hottest path in partitioning, which
runs per super-k-mer. Instead the split rides a copy that already exists:
`group_by_graph` was already copying every record individually to group it by
subgraph, so it now copies attributes and labels to two destinations instead of
one. Same bytes moved, one whole pass eliminated, and `add_impl` untouched.

From there the two streams stay apart -- `SharedBucketFileMeta` carries a
`labels` buffer beside `buffer` -- until `encode_split_block` compresses them
directly. That function emits byte-identical blocks to what the old
deinterleaving path produced, which is the point: **the on-disk format does not
change**, so bucket readers are untouched and existing buckets still read.

150000 genomes, colored, k = 31, t64, interleaved pairs:

| | partition phase | bucket bytes |
| --- | ---: | ---: |
| before | 115.676 / 115.859 s | 304.61 / 304.59 GB |
| after | **112.094 / 113.099 s** | 304.46 / 304.60 GB |

**-2.7%**, disk identical, and colored phase 1 now sits **5.8% ahead of C++'s
119.547 s** where it began this sequence 5.3% behind.

Two paths needed splitting, not one, and the second was found by a test rather
than by reading: `flush_colored_emitters` appends worker tails record by record
through `append_colored_atlas_record`, bypassing `group_by_graph` entirely. It
wrote whole records into the attribute stream and left the label stream empty,
which the reader rejected as a malformed block --
`colored_worker_tails_preserve_cpp_worker_order` caught it immediately.

The repair sort now permutes both streams under one permutation, and its
detection pass got cheaper for free: it reads a dense 4-byte attribute stream
instead of striding a ~28-byte record to reach the source field. The serial
`BucketEmitter`, whose pending buckets are still whole records, keeps a plain
interleaved counting sort of its own.

Validated the way the sort removal was: 150 Salmonella assemblies at k = 31
produce 2,797,788 colored unitigs matching source-derived truth both with the
flush skipping its permutation and with a 64 KiB cap forcing every payload
through the repair, plus exact counts for 10000 uncolored and 150000 colored
and identical bucket bytes at both scales.

## The colored low-thread memory gap: the window, and the map-phase buffers

A co-author measured 149,998 Salmonella assemblies, colored, k = 31, at about
16 threads on another host: C++ in 42 minutes at 10 GB, Rust 3.0.2 in 30
minutes at 18 GB. The shape reproduces here. The earlier acceptance run (above)
had Rust at 10.2 GB at t16, so this was a regression introduced after it, not
a long-standing gap.

| t16, colored | wall | peak RSS |
| --- | ---: | ---: |
| C++ | 24:53.87 | 11.50 GB |
| Rust 3.0.2 | 17:53 (three runs) | 22.4 GB |

Three things held the difference, found in order by the phase trace and a
jemalloc heap profile (`tikv-jemallocator/profiling`, `prof_gdump`, read with
`jeprof` at the high-water dump).

**1. The colored window staged 12 GiB whatever the thread count.** Colored
atlas buckets were never written mid-window: every record waited in RAM until
the 12 GiB window closed, so staging -- plus retained `Vec` capacity -- reached
the same ~20 GB at 16 threads as at 64. C++ has no global window; each worker
flushes at source boundaries. Capping the window with
`CF3_RS_COLOR_WINDOW_BYTES=1073741824` alone took t16 from 22.8 to 11.2 GB at
no measurable cost, confirming it.

The window was not needed for correctness in the common case. Color-class
hashes need each source's records to be contiguous within a bucket, not in any
order: `add_source_hashed` dedups against the vertex's last source and XORs,
and `normalize_source_sets` rebuilds exact sets through a bitset. Emitters
already hand over only whole sources, and a whole source's records for an
atlas arrive in one `append_colored_atlas` call, so a bucket can be written as
soon as it fills, exactly as uncolored does.

The fix is a hybrid. By default colored buckets flush once attributes plus
labels reach `COLORED_FLUSH_BYTES`, and the window never closes before the end
of the input. An emitter whose source is still open when it hands records over
-- today only the 512 MiB per-source cap -- sets `retain_colored` on the sink
*before* taking the atlas lock for its first partial piece. From then until
the next window flush, buckets are retained rather than written, and the flush
regroups them with the existing repair sort. Everything written before the flag
consists of whole-source runs, and the interrupted source's pieces are all
retained, so the repair only ever sees data it can fix. The flag is marked
structurally (`source_open` on the emitter), so any future mid-source path is
caught without further changes.

**2. Materialized shard writers held 3 GB of buffers.** The path-info map keeps
one shard writer per coordinate bucket -- 1024 of them, all live -- and each had
a 1 MiB label `BufWriter`, a 1 MiB color `BufWriter`, and a record buffer that
filled to 1 MiB (up to 2 MiB with growth). About 41% of the map-phase peak was
there. `MATERIALIZED_SHARD_STREAM_BUFFER` is now 128 KiB
(`CF3_RS_MCOORD_STREAM_BUFFER` to override); it also made the phase faster, 3.25
to 2.76 s on 10,000 genomes. This applies to uncolored builds as well.

**3. Colored worker batches waited for all three streams.** A worker's
per-bucket batch flushed only when coordinates, labels *and* colors each
reached 8 KiB. Colors, at 8 bytes per run, are the slowest stream, so labels and
coordinates grew far past 8 KiB across every worker's 1024 batches, and the
unflushed tails were then carried into the reduce as retained memory. A colored
batch now flushes when any stream fills. That removed ~1 GB carried into the
reduce on 10,000 genomes, at no time cost.

After (1) the peak moved to the path-info map; after (2) and (3) it sits in
colored local contraction, which is per-worker state and therefore scales with
threads. That is the next lever, not pursued here.

### Colored flush size

The colored flush threshold bounds staging at 16,384 buckets times itself,
independent of threads. At t64 (150k, colored):

| flush | peak RSS | partition peak | peak disk | bytes written |
| ---: | ---: | ---: | ---: | ---: |
| 64 KiB | 17.5 GB | 4.5 GB | 332 GB | 635 GB |
| 256 KiB | 17.4-17.6 GB | 9.0 GB | 313 GB | 616 GB |
| 1 MiB | 26.3 GB | -- | 334 GB | 607 GB |
| 3.0.2 (window) | 25.3 GB | -- | 322-336 GB | 605 GB |

Pinned to one NUMA node, 256 KiB and 64 KiB ran 6:25.90 / 6:21.70 against
6:22.02 / 6:22.12: identical in time and memory, with 19 GB less written and a
19 GB lower disk peak, because larger blocks compress better. 1 MiB costs 9 GB
of RAM. The default is 256 KiB (`CF3_RS_COLORED_FLUSH_BYTES` to override). At
t16 its partition peak is 6.9 GB, still below local contraction's 8.9 GB.

### Result

149,998 assemblies, colored, k = 31, all counts exactly 252,487,658 unitigs /
16,417,233,428 bases. Order-alternated runs on an otherwise idle host. Runs
that overlapped another tenant's ~120-core job were discarded and rerun.

| threads | build | wall | peak RSS |
| ---: | --- | ---: | ---: |
| 16 | C++ | 24:53.87 | 11.50 GB |
| 16 | 3.0.2 | 17:53.09 / 17:53.27 / 17:53.53 | 22.40-22.46 GB |
| 16 | this change (64 KiB) | 18:03.13 / 17:48.42 / 17:58.16 | 8.85-8.88 GB |
| 16 | this change, pinned, 64 KiB | 17:35.78 | 8.92 GB |
| 16 | this change, pinned, 256 KiB | 17:33.22 | 8.86 GB |
| 64 | 3.0.2 | 5:57.55 / 5:53.80 | 25.3 GB |
| 64 | this change (64 KiB) | 5:59.21 / 5:48.24 | 17.5-17.6 GB |
| 256 | 3.0.2 | 4:00.50 | 55.7 GB |
| 256 | this change (64 KiB) | 3:45.03 | 50.0 GB |

At t16 Rust now uses 23% less memory than C++ and 61% less than 3.0.2, and is
28% faster than C++. Wall time against 3.0.2 is flat at t16 and t64 and 6%
faster at t256, where removing the 80 stop-the-world window flushes cut
partitioning from 69.9 to 53.8 s. Local contraction was consistently a few
seconds slower (about 1%) at t16 and t64; the next section finds and fixes
the cause.
Uncolored at t16 is unchanged in time (12:16.21 against 12:10.94, a single
pair) and 1.2 GB lighter (7.73 against 8.95 GB), from the shard-writer buffers.

`cuttlefish compare` matched all 252,487,658 strand-normalized unitigs of the
256 KiB t16 output against the C++ t16 output.

Colors were validated three ways:
- 10,000 genomes at t16: an order-independent digest of every unitig's
  canonical sequence and resolved color runs matched 3.0.2's exactly (51,644,203
  unitigs, 51,886,797 runs). The FASTA bytes differ only by color-ID numbering.
- 150 genomes: all 2,797,788 colored unitigs match source-derived truth, both by
  default and with `CF3_RS_COLORED_SOURCE_PENDING_BYTES=65536` forcing the
  retain-and-repair fallback.
- New unit tests cover direct flushing, the fallback and its reset, and a
  four-thread stress test of the grouping invariant under random mid-source
  hand-overs. Disabling the flag makes the latter two fail.

## The local-contraction slowdown was page churn, exposed by the smaller partition

With the colored window gone, colored local contraction at 150k and t16 ran
about 7 s (1%) slower than 3.0.2, every run. All of it sat in the unitig walk
(+80 to +90 worker-seconds); bucket read/build and the sink's I/O, color and
edge timers were unchanged, and 10,000 genomes showed no gap at all. Colored
flush size (64 KiB against 256 KiB) made no difference.

Hypotheses ruled out, each by measurement:

- **Transparent huge pages.** THP is `always` with `madvise` defrag. Sampled
  `AnonHugePages` was 0.3 GB of 8 GB during the phase for *both* builds, and
  `_RJEM_MALLOC_CONF=thp:always` changed neither the count nor the time.
- **Vertex-table sizing or schedule order.** A diagnostic summing live vertices
  over table capacity gave an identical 0.334 for both builds, and scheduling
  by record count instead of compressed bytes changed nothing.
- **Color-table saturation.** Both reported 67,108,864 slots and 36.8 M overflow
  entries.

Sampling `/proc/<pid>/stat` across the phase found it:

| t16, 150k colored | minor faults | stime | walk | local |
| --- | ---: | ---: | ---: | ---: |
| 3.0.2 | 71.8 M | 191 s | 5457 s | 650.4 s |
| window removed | 79.0 M | 209 s | 5545 s | 657.1 s |
| window removed, jemalloc never purges | 26.3 M | 153 s | 5479 s | 652.9 s |

Stopping jemalloc from ever returning pages
(`dirty_decay_ms:-1,muzzy_decay_ms:-1`) recovered three quarters of the walk
gap, at 28.6 GB peak RSS, so this was allocator page churn. A cumulative
allocation profile (`prof_accum`) named the churners: every subgraph started
its output vectors -- blocked matrix edges, unitig records and labels, trivial
FASTA -- empty, grew them by doubling, and dropped them after the sink wrote
them, 16,384 times. Purged pages were then faulted in again. 3.0.2 paid the
same churn but hid it: its partition had just freed ~20 GB of window staging,
which jemalloc was still recycling. Removing the window removed that cushion.

The fix is `LocalBuffers`: each contraction worker keeps those vectors and the
sink now borrows the output, so the next subgraph starts from warmed capacity.

| t16, 150k colored, pinned | minor faults | stime | build | walk | local | wall |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 3.0.2 | 68.3 / 65.6 M | 194 / 182 s | 4826 / 4802 s | 5455 / 5352 s | 650.7 / 642.3 s | 17:25.22 / 17:22.59 |
| recycled buffers | 41.9 / 42.1 M | 147 / 151 s | 4826 / 4838 s | 5359 / 5381 s | 643.9 / 646.1 s | 17:10.36 / 17:13.00 |

Local contraction is back to parity (645.0 against 646.5 s on the means) with
38% fewer faults than 3.0.2. The 12 s wall-time lead in that window did not
reproduce later (see host drift, below); the shipped build, remeasured after
the k = 55 fix that follows, is:

| t16, 150k colored, pinned | minor faults | local | wall | peak RSS |
| --- | ---: | ---: | ---: | ---: |
| 3.0.2 | 72.8 / 73.4 M | 653.4 / 653.1 s | 17:29.53 / 17:30.02 | 22.5 GB |
| shipped | 50.3 / 50.4 M | 651.6 / 651.0 s | 17:29.38 / 17:27.53 | 9.0 GB | At t256,
local contraction took 96.9 s against 103.7 s and the build 3:25.44 against
3:48.19 (one pair). Read mode (`SRR105788`, t4) is unchanged: 28.1 / 27.6 s
against 28.9 / 27.7 s. The buffers cost about 0.3 GB of peak RSS at t16 (9.2
against 8.9 GB), still well below C++'s 11.5 GB. `cuttlefish compare` matched
all 252,487,658 unitigs against C++.

### Rejected: vertex tables sized to the subgraph

The occupancy diagnostic also showed carried vertex tables at 33% occupancy,
because a worker's table never shrinks below the largest bucket it has seen.
Hashing into a power-of-two *prefix* of the carried allocation, sized from the
previous subgraph, keeps the allocation (no faults) but lets a clear touch only
the prefix and keeps probes in a table sized to the data. On colored t16 it
helped: at prefix headroom 5, 6 and 8 local contraction took 646.3, 641.6 and
648.8 s against 651.9 s. Elsewhere it hurt:

| workload | full carried table | prefix, headroom 6 |
| --- | ---: | ---: |
| read `SRR105788`, t4, local | 28.8 s | 32.4 s (+13%) |
| read `SRR105788`, t16, local | 7.8 s | 8.6 s (+10%) |
| 150k colored, t256, build worker-seconds | 12066 s | 13003 s (+8%) |

Read data prefers a sparse table in both build and walk (occupancy 0.20
against 0.62; only 78 in-place grows, so growth was not the cost), and at 256
threads the denser table's longer probe chains cost more memory bandwidth than
the smaller footprint saved. The best load factor is workload-dependent, so the
change was reverted rather than tuned per workload.

### k = 55: an eager error value the optimizer stopped removing

On 10,000 colored genomes at k = 55, t16, the recycling build's colored local
contraction ran 2-4% behind 3.0.2, all of it in the unitig walk. Disabling
recycling at run time did not recover it, nor did jemalloc purging or colored
block size, and the same source moved further with `codegen-units = 1`, so the
cause was code generation rather than anything the change did at run time.

Instruction counts could not see it: `callgrind` on 150 genomes put the two
binaries within 0.3% overall and within a few percent per function. The
disassembly could. In the recycling build the colored `walk_unitig` for
`LocalSubgraph<55, u64>` contained two out-of-line calls to
`drop_glue::<LocalSubgraphError>` and 88 stack references against 69; inside
its hot loops, 41 against 30, mostly extra spill stores. The calls come from
`.ok_or(LocalSubgraphError::MissingVertex)?` on the per-vertex lookups:
`ok_or` builds the error eagerly, so the success path must drop an unused
value whose type can own heap data (`Bucket` wraps I/O errors and paths).
The optimizer normally proves the value is the payload-free variant and deletes
the drop; a small change elsewhere in the crate changed its inlining budget,
the drop survived, and the call's clobbers forced the loop's 128-bit k-mers
onto the stack. k = 31 was hit the same way (78 stack references against 70),
with less effect because one-word k-mers leave more registers free.

All six such sites in `subgraph.rs` now use `ok_or_else`, which builds the
error only on failure. Both walks then compile to exactly 3.0.2's shape --
1,943 bytes and 70 stack references at k = 31, 2,021 bytes and 69 at k = 55,
no drop calls -- and they keep it under `codegen-units = 1`, so the shape no
longer depends on how the crate is partitioned. Interleaved with 3.0.2 at
k = 55: local contraction 68.3 / 69.5 s against 68.7 / 68.3 s, the
`codegen-units = 1` build 68.7 s, and exact counts throughout.

### Host drift, and what the comparisons can claim

The same binaries ran about 1.5% slower in the afternoon than in the morning
with other tenants using a single core, so only order-alternated runs within
one window are compared above. Interleaved on 150k colored t16, the shipped
source and the recycling build with two extra diagnostic counters were
indistinguishable (local 656.0 / 656.0 s against 657.8 / 658.9 s), so the
recycling result against 3.0.2 carries over to the shipped binary.

### The shipped build at k = 31, all thread counts

Remeasured with the final binary against 3.0.2, 150k Salmonella, k = 31,
order-alternated where two runs are listed (the first 3.0.2 t64 run overlapped
a build and is shown for completeness):

| workload | 3.0.2 wall | shipped wall | 3.0.2 local | shipped local | peak RSS |
| --- | ---: | ---: | ---: | ---: | --- |
| colored t64 | 5:54.73* / 5:50.66 | 5:40.07 / 5:44.17 | 192.0* / 188.9 s | 188.6 / 188.0 s | 25.5 -> 18.0 GB |
| colored t256 | 3:57.96 / 3:59.45 | 3:37.70 / 3:39.24 | 101.0 / 103.2 s | 104.2 / 105.1 s | 55.8 -> 52.3 GB |
| uncolored t16 | 12:04.17 | 12:06.39 | 330.1 s | 326.5 s | 9.1 -> 7.5 GB |
| read `SRR105788` t4 | 1:36.94 | 1:35.54 | 28.3 s | 28.3 s | 4.0 -> 3.7 GB |

At 256 threads colored local contraction is 1-3 s (1-2.5%) slower while the
build is 8.5% faster overall, the partition's 18 s saving outweighing it.
Worker user time in the phase is equal (21,671 against 21,799 s) and faults are
fewer (100.4 M against 107.6 M), but kernel time is higher (780 against 644 s):
256 threads faulting in vertex maps from scratch contend in the kernel where
3.0.2 reused memory its partition had already faulted in. jemalloc's
`background_thread:true` did not change it (local 103.4 / 106.4 s, kernel
750 / 839 s), so it is recorded rather than tuned.

## Intermediate I/O: smaller representations, and a vectorized minimizer scan

After 3.0.3 a `perf` profile of 150k Salmonella and a per-stream size census
named the targets. Nothing below was I/O-bound on this host (NVMe, ~1.5 TB of
RAM). The work is aimed at hosts where intermediate traffic is not free, so
bytes written and read are reported alongside wall time. Unless stated
otherwise, measurements are 150k Salmonella at k = 31, t16, order-alternated.
Output was checked with `cuttlefish compare` and, when colored, with the
color digest of 10,000 genomes.

### What was changed

| change | stream | effect |
| --- | --- | --- |
| pack each fragment once, extract every label from the packed words | partition staging | label packing no longer repeats per weak super-k-mer |
| 4096-slot per-bucket label cache: colored records reference a cached label; uncolored exact duplicates are dropped at cutoff 1 | `.wskc` | 10k colored buckets 19.74 -> 11.39 GB (with the compact block encoding) |
| local contraction reuses cached-label slots in the build pass and replays the color pass from a 64 MiB per-thread occurrence log instead of reading the bucket again | bucket reads | 150k colored reads 879 -> 631 GB, local 512.7 -> 486.0 s |
| intermediate unitig labels stored 2 bits per base | `.labels`, `.mlabel`, retained tails | |
| compact colored block encoding: source runs plus a u16 code per record (cache reference or literal) | `.wskc` | 150k colored 15:13 -> 13:54, writes 489 -> 361 GB, reads 631 -> 503 GB |
| edge path-info records 24 -> 16 bytes | P_e `.scb` | 10k 7.04 -> 4.69 GB |
| vertex path-info records 24 -> 20 bytes at k <= 31 | `.pv` | 10k 9.87 -> 8.25 GB |
| uncolored coordinate shards drop the unused color fields, 24 -> 18 bytes | `.mcoord` | with the two rows above: 150k uncolored writes 224 -> 204 GB, reads 414 -> 394 GB |
| discontinuity edges 25 -> 24 bytes at k <= 31 (flags folded into spare bits) | edge matrix | 10k 12.75 -> 12.24 GB |

Against 3.0.3, the first six rows took 150k colored from 19:00 to 15:10 and
uncolored from 12:26 to 8:00. Writes fell from 614 to 489 GB colored and from
470 to 224 GB uncolored. Colored peak RSS rose from 8.9 to 9.3 GB, and the
occurrence log added 0.3 GB more. Two bugs were caught before commit, each
now covered by a test: a second `.pv` writer still emitting 24-byte records,
and a stale padding-byte offset after the P_e change.

### The minimizer scan, after simd-minimizers

With the I/O cut, partition was about 60% of uncolored wall time. The
existing `CF3_RS_SCAN_ONLY` and `CF3_RS_PARSE_ONLY` diagnostics split it at
10k: parsing 3.7 s, parsing plus the minimizer scan 13.2 s (150.8
worker-seconds, about 4.3 ns per base per thread), full partition 19.6 s.
The scalar scan hashes both strands of every l-mer with 64-bit wyhash, whose
128-bit products do not vectorize.

A standalone benchmark on 0.85 Gbp of real fragments, one core, compared the
scan with simd-minimizers 3.0 (Groot Koerkamp and Martayan, SEA 2025,
doi:10.4230/LIPIcs.SEA.2025.20):

| ns per base | native | x86-64-v3 | baseline x86-64 |
| --- | ---: | ---: | ---: |
| current scan | 3.79 | 3.75 | 3.91 |
| simd-minimizers, positions only | 0.94 | 0.97 | 4.29 (`scalar` feature) |
| simd-minimizers + super-k-mer boundaries | 1.72 | 1.54 | 11.2 |

The crate could not be used as it is. It compares only the upper 16 bits of
each hash and breaks ties by position, and positions tie-break differently on
the two strands:

| graph id taken from | windows whose reverse complement disagrees | max / mean bucket | CV |
| --- | ---: | ---: | ---: |
| the compared 16 bits | 0 of 188 M | 4.67 | 0.84 |
| those 16 bits, mixed | 0 of 188 M | 10.7 | 1.28 |
| the full 32-bit hash | 28,395 of 188 M | 2.55 | 0.17 |
| current scan | -- | 2.62 | 0.17 |

A strand disagreement sends a k-mer and its reverse complement to different
subgraphs, which breaks the graph. Using only the compared bits keeps the
strands consistent, but the minimum of a window concentrates in few values,
so buckets become badly unbalanced. Baseline x86-64 builds also refuse to
compile without the crate's slower `scalar` feature.

`window_min` takes the crate's ideas and not its tie rule:

- eight contiguous chunks scanned in AVX2 lanes, reading bases with gathers
- the two-stacks sliding minimum
- a 32-bit hash that vectorizes: the murmur3 finalizer of the seeded canonical
  l-mer

Whole hashes are compared. The hash is a bijection on l-mers of at most 16
bases, so equal hashes mean equal l-mers, and the window minimum, from which
the subgraph is taken, is strand-invariant by construction. The AVX2 path is
chosen at run time and is tested equal to the scalar path, so output does not
depend on the CPU. Longer minimizers keep the wyhash scan.

The first version left out the seed, and the finalizer maps 0 to 0. The
poly-A l-mer then became the minimum of every window holding it, and the
largest 10k bucket grew from 77K to 174K records. Seeding brought it to 125K.

| 150k, node 1 | partition | local | wall | peak RSS | largest bucket |
| --- | ---: | ---: | ---: | ---: | ---: |
| uncolored t16, before | 283.5 / 284.1 s | 108.3 / 109.8 s | 7:46.05 / 7:47.39 | 7.3 GB | 786 K |
| uncolored t16, after | 207.4 / 207.4 s | 109.4 / 109.3 s | 6:30.56 / 6:30.29 | 7.3 GB | 2.35 M |
| colored t16, before | 286.5 s | 409.8 s | 12:54.52 | 9.4 GB | 6.67 M |
| colored t16, after | 207.4 s | 404.7 s | 11:29.88 | 9.4 GB | 9.81 M |
| uncolored t64, before | 102.4 / 103.0 s | 42.9* / 36.3 s | 3:14.14* / 3:06.27 | 11.2 GB | 787 K |
| uncolored t64, after | 78.8 / 79.1 s | 36.7 / 36.6 s | 2:43.21 / 2:43.45 | 11.2 GB | 2.35 M |
| colored t64, before | 101.6 s | 138.0 s | 4:47.05 | 19.6 GB | 6.67 M |
| colored t64, after | 77.0 s | 136.9 s | 4:21.47 | 19.5 GB | 9.81 M |

All runs produced 252,487,658 unitigs and 16,417,233,428 bases, and
`cuttlefish compare` matched the uncolored outputs unitig for unitig. The
largest bucket grows 1.5-3x, but local contraction time and peak RSS did not
move at t16. That also held at t64. Each worker's vertex map is sized to the
largest bucket it has seen, so this is where a larger bucket would have cost
memory or load balance, and neither local contraction time nor peak RSS
moved. (The starred t64 run was the first of its sequence and ran cold; its
partner, run last, shows the true local time.)

### Why the largest bucket grew: the seed, not the scheme

A standalone analysis replayed both partition schemes over all 149,998
genomes:

- **old:** `min(wyhash(fwd), wyhash(rev))`; the subgraph is the low 14 bits
  of the 64-bit window minimum.
- **new:** `fmix32(canonical ^ seed)`; the subgraph is the low 14 bits of the
  32-bit minimum.

It computed each (k-1)-mer window's minimum with a monotone deque and cut
runs of equal-subgraph windows into weak super-k-mer records at the length
cap. For each scheme and seed it counted windows and records per subgraph.
For the largest subgraphs it also counted which l-mer was the minimum and how
many distinct records there were.

Its record counts for the largest subgraphs equal the colored builds' logged
maxima exactly: 6,669,445 (old) and 9,808,937 (new). Colored builds keep
every record, so this is a like-for-like check.

| scheme, seed | max / mean (windows) | max / mean (records) | p99.9 / mean | p99 / mean | CV |
| --- | ---: | ---: | ---: | ---: | ---: |
| old, 0 (3.0.x) | 2.81 | 2.10 | 2.03 | 1.64 | 0.224 |
| old, 1 | 3.90 | 2.94 | 2.07 | 1.62 | 0.226 |
| new, `0x9e3779b9` (this branch) | 3.67 | 3.09 | 2.07 | 1.63 | 0.223 |
| new, 1 | 2.80 | 2.43 | 1.98 | 1.63 | 0.223 |

The distributions agree everywhere except their single maximum. That
maximum is a lottery in both schemes: changing the old scheme's seed makes it
worse than the new one, and changing the new scheme's seed makes it as good
as the old one. On 1,000 genomes, five seeds of each gave overlapping maxima
(2.43-3.79 old, 2.49-3.61 new) with a CV of 0.220-0.225 throughout.

The largest subgraphs are dominated by one l-mer:

| scheme, seed | largest subgraph | top minimizer l-mer | share of its windows | records | distinct records |
| --- | --- | --- | ---: | ---: | ---: |
| old, 0 | 88.99 M windows | `CCGCCGCCGCCG` | 74.4% | 6.67 M | 172,597 |
| old, 1 | 123.74 M windows | `GCCGTTGCCGCC` | 81.4% | 8.67 M | 169,423 |
| new, `0x9e3779b9` | 116.39 M windows | `AAATGCCGTCTG` | 78.1% | 9.13 M | 90,367 |
| new, `0x9e3779b9`, most records | 103.64 M windows | `CCGCCGTTGCCG` | 52.6% | 9.81 M | 179,457 |
| new, 1 | 88.61 M windows | `CGCCGTTGCCGC` | 76.2% | 7.63 M | 144,042 |

These l-mers are low-complexity GC runs or sequences repeated in every
genome; `AAATGCCGTCTG` is the minimum of about 600 windows per genome.
Whichever such l-mer draws a small enough hash wins every window around each
of its copies, and all that mass lands in one subgraph. This is a property of
random minimizers on repetitive sequence, and both schemes have it equally.

The uncolored logs overstated the gap (0.79 M against 2.35 M, 3x). The
uncolored maximum counts records left after the 4096-slot per-bucket
duplicate filter, so it depends on how a bucket's records collide in that
cache as much as on its contents. By distinct records, the new scheme's
largest subgraphs hold 90 K-179 K against the old's 173 K.

Nothing here is worth changing now, since local contraction time and peak
RSS were unchanged at t16 and t64. Tuning the seed on this dataset would only
re-draw the lottery. If a straggler ever shows up at high thread counts, the
real fix is a frequency-aware minimizer order that demotes the most frequent
l-mers, as BCALM2- and KMC-style partitioners do, or splitting oversized
buckets at local contraction.

One genuine hash defect did turn up in development: without the seed, the
finalizer maps the poly-A l-mer (canonical value 0) to hash 0. Every window
holding it then went to one subgraph, and the largest 10k bucket grew from
77 K to 174 K records. The seed fixes this, and a unit test guards it.

### A colored bug the new partition exposed

With the seeded hash, the k = 33 and k = 63 colored compat fixtures (three
short sources, minimizer length 3) fell into a single subgraph. The colored
build then wrote an empty FASTA. Without discontinuity edges the external
expansion writes no path-info files. Collation mapped range buckets only
from those files, fell through to a branch for in-memory records that the
external path never produces, and declared the direct local unitigs complete
without emitting one. The old code fails the same way when forced to one
subgraph. Uncolored builds escape it because their edge-free unitigs leave
through the trivial FASTA. Collation now maps every range bucket from the
(possibly empty) manifest, and `colored_single_subgraph_emits_every_unitig`
covers it.

### Measured and rejected

- **Direct stores for partition staging.** 93% of `append_labelled_record`'s
  samples sat on one load. The record was built in a stack array with
  unaligned 8-byte stores and copied out with 16-byte loads, which cannot be
  store-forwarded. Writing straight into the bucket buffer cut the function
  to 0.8% of samples, but its caller rose from 9.3% to 16.0%, and scan+pack
  went from 272.5 to 279.0 worker-seconds. The real cost is write-allocate
  misses on the 128 worker-atlas buffers, which the stall only exposed.
  Reverted.
- **Smaller worker-atlas chunks.** 32 KiB matched 64 KiB, and 16 and 8 KiB
  were slower.

### Host conditions

During this work another tenant's process grew to about 1 TB, most of it on
NUMA node 0, leaving that node 1 GB free and 20 GB of page cache. Identical
binaries pinned there slowed from 8:03 to 9:29 within one sequence. The
comparisons above were run in alternating order within one window, and the
minimizer-scan measurements were run on node 1. Absolute times in the last
table are therefore not comparable with the earlier node-0 numbers.

## Partition's hidden quarter, and the vertex state at cutoff 1

### The partition workers were never idle

At 150k the partition's workers looked about 27% idle: 2,431 worker-seconds
of scan+pack in a 207 s phase at t16. They were not idle. Each worker
inflates and parses its own input files, and the scan+pack timer starts only
once a fragment has been parsed. At 10k, 16 x 15.7 s - 187.6 worker-s = 64
worker-s is unaccounted for, and the parse-only diagnostic costs 62
(16 x 3.9 s). A parse-only profile split that time between zlib-rs inflate
(54%) and FASTA parsing: line copies, whitespace checks and a per-byte
fragment scan (about 45%).

**Parsing.** Each sequence line is now checked for upper-case ACGT 16 bytes
at a time (SSE2 on x86-64 and NEON on aarch64, both baseline). A record made only of such
lines is emitted as one fragment, which is what the scan would have found.
Any other line takes the unchanged path. A randomized test checks the parser
against the previous algorithm on messy FASTA.

| 150k uncolored t16, order-alternated | partition | wall |
| --- | ---: | ---: |
| before | 209.9 / 206.4 s | 6:36.03 / 6:28.26 |
| after | 195.7 / 193.9 s | 6:18.65 / 6:15.21 |

At 10k the parse-only diagnostic went from 3.74 to 2.89 s.

**Inflation, twice rejected.** Two whole-file decoders beat zlib-rs's
streaming decode in isolation but not inside the pipeline:

- **zune-inflate** (pure Rust): 785 against 602 MB/s per core, 16 cores
  concurrently.
  - Its first integration made parse-only *slower*, 3.7 against 2.9 s.
  - Two causes were fixed: it regrew (and, under jemalloc, copied) its
    output buffer at the end of nearly every file, and its CRC32 is a table
    loop. Verifying through flate2's zlib-rs CRC instead, which uses
    carry-less multiplication, left the decode itself still slower
    in-pipeline, 3.7 against 3.0 s.
  - Neither SMT placement nor jemalloc purging explained the rest.
- **libdeflate**: 1,290 MB/s per core in isolation.
  - Parse-only was 10% faster (2.84 to 2.55 s).
  - Full partition was 3% slower, because scan+pack grew by about 12
    worker-s. The likely cause, not measured: a whole decompressed file per
    thread (about 4 MB) evicts what bucket staging keeps in cache, whereas
    the streaming path cycles a 1 MiB buffer.
  - The wall time was a wash, and it would have added a C toolchain.

Both are kept only as local throwaway branches.

### Colored local contraction: where the time is, and what it cannot buy

A colored 10k profile at t16 puts local contraction at 52% of samples:

| stage | share of samples |
| --- | ---: |
| vertex-table build | 24.7% |
| - of which repeated-label references (`add_slotted_record`) | 12.3% |
| unitig walk and color runs | ~18% |
| color-pass replay | 6.9% |
| repository inserts | 1.9% |

Two ideas for the reference path were measured and dropped:

- **Skipping a label repeated within one source's run.** It is exact: every
  vertex already carries that source, so only the end flags change. But it
  fires on 14.2 M of 3.05 billion references (0.47%). Labels recur across
  genomes, not within them.
- **Upper bound for any layout change to that path.** Deleting every
  reference-path vertex update, which gives wrong output, took build time
  from 245 to 182 worker-s but walk time from 262 to 313, for about 2% of the
  phase. The walk pays the misses the build had been paying while bringing
  the table into cache. A dense, insertion-ordered vertex table would help
  that path at most this much, so it was not built.

The phase is bound by total memory traffic over the vertex table. The lever
that follows is bytes per vertex.

### The vertex state at cutoff 1

At cutoff 1, the reference default, an edge only needs to be present. Its
eight presence bits fit in `VertexState`'s unused flag bits 3-10, freeing the
4-byte counts. The state is packed to 4-byte alignment, and a flat-map slot
stores its key as two `u32`s so it carries no padding.

| slot | before | after |
| --- | ---: | ---: |
| colored | 24 B | 20 B |
| uncolored | 16 B | 12 B |

The color-slot type now also chooses the edge storage. `Presence` and
`ColoredPresence` use presence bits; `Counted` and `ColoredCounted` keep
4-bit counts for any cutoff. The dispatch uses the presence slots only at
cutoff 1, and `LocalSubgraph` refuses a presence slot at any other cutoff, so
read mode (cutoff 2) keeps its previous layout.

| order-alternated | local before | local after | wall before | wall after |
| --- | ---: | ---: | ---: | ---: |
| 10k colored t16 | 34.8 / 35.2 s | 33.3 / 33.0 s | 1:12.6 | 1:10.3 |
| 10k uncolored t16 | 14.2 / 14.3 s | 12.9 / 12.9 s | 50.9 s | 49.4 s |
| 150k uncolored t16 | 108.3 / 108.7 s | 96.7 / 96.3 s | 6:21.4 / 6:17.4 | 6:07.7 / 6:05.2 |
| 150k colored t16 (one pair) | 406.8 s | 403.4 s | 11:22.7 | 11:15.0 |

Read mode (SRR105788, t4) measured 99.0 / 99.4 s before and 97.5 / 97.8 s
after. That is noise, not a gain: neither change reaches it. Its input is
FASTQ, which the FASTA fast path does not touch, and at cutoff 2 it keeps the
counting states.

Outputs are unchanged:
- `cuttlefish compare` matches every uncolored and read-mode unitig, and the
  color digest is unchanged.
- A randomized test checks that the presence slots answer every edge, flag
  and color question as the counting slots do at cutoff 1.
- A second test contracts real buckets once per slot type, colored and
  uncolored. Local unitigs, exits, color runs and trivial FASTA must match.
- Read-mode output order varies from run to run (two baseline runs differ
  byte-wise), so compare, not checksums, is the check there.

The gain holds uncolored at 150k (-11% of the phase) but nearly vanishes for
colored at 150k (-0.8%, one pair; build -1.6%, walk flat), although colored
10k gained 5%. At that scale the vertex table is not where colored local
contraction's time goes.

**Peak RSS.** At 150k uncolored the peak rose about 0.2 GB. Three runs of
each build gave 7.25 / 7.34 / 7.33 GB before and 7.52 / 7.52 / 7.54 after.
This change did not add that memory:

- The peak is set during discontinuity contraction, which this change does
  not touch. RSS entering that phase is the same in both builds, and every
  size logged up to it matches.
- With jemalloc returning freed pages at once
  (`_RJEM_MALLOC_CONF=dirty_decay_ms:0,muzzy_decay_ms:0`), local
  contraction's own peak fell, 4.09 / 4.10 to 3.96 / 3.96 GB.
- Under the same setting the overall peak was 6.63 / 6.63 GB before and
  6.79 / 6.79 after. Some of the gap is retained dirty pages. The remaining
  0.16 GB is allocator state carried into a phase whose code and inputs are
  unchanged: most likely heap layout left by vertex maps in different size
  classes. That was not traced further.

The same setting takes about 0.7 GB off the peak for about 13 s of wall
time. That trade is left for the memory work.

### Wide (K > 31) vertex-map slots

The K > 31 flat map stored `(u128, VertexState)`. The key's 16-byte
alignment padded every slot to 32 bytes, whatever the state. Storing the key
as four `u32`s, as the narrow map does, gives 20 B uncolored at cutoff 1 and
24 B with counts.

The colored presence slot would be 28 B, but that was 6% slower in colored
local contraction at k = 55 (38.2 / 38.3 to 40.5 / 40.6 s; table build 209
to 238 worker-s). A 28-byte stride splits 6 of every 16 slots (37.5%) across
two cache lines, and 12% more density does not pay for that. The 20- and
24-byte slots split 25% but are a third and a quarter smaller, and the
narrow colored slot gained from 24 to 20 B, so no simple size rule decides
it. `ColorSlot::WidePad` pads the colored slot back to 32 B. That relies on
the table starting on a cache line, which jemalloc's large blocks do. A
`repr(align(32))` pad would guarantee it under any allocator. It was
measured and cost 1.5% of colored local contraction (38.6 / 38.9 / 39.0
against 38.0 / 38.4 / 38.3 s, order-alternated), so it was not kept.

| 10k, k = 55, t16, order-alternated | local before | local after | wall before | wall after |
| --- | ---: | ---: | ---: | ---: |
| uncolored | 23.9 / 23.8 / 23.8 s | 20.6 / 20.4 / 20.3 s | 57.1 / 56.9 / 56.6 s | 53.9 / 53.8 / 53.6 s |
| colored (padded, 32 B) | 38.2 / 38.4 s | 38.2 / 38.3 s | 1:12.2 / 1:12.0 | 1:11.9 / 1:12.3 |
| read SRR105788 (cutoff 2, 24 B) | 8.60 / 8.61 s | 8.59 / 8.41 s | 21.9 / 22.0 s | 21.9 / 21.7 s |

Read mode's gain is memory, not time: its peak falls during local
contraction, from 7.07 / 7.14 to 5.98 / 6.13 GB.

For reference inputs, peak RSS was flat or slightly lower. Uncolored and
read-mode outputs compare equal, and the color digest is unchanged. The
slot-equivalence test now also runs at K = 35, which exercises the wide map.

## Compressed intermediates, chosen from the work directory's storage

Three intermediate streams compress well: the local-unitig `.unitigs`
records (about 3x), `.mcoord` coordinates (about 1.25x) and `.mcolor` color
runs (about 2.2x). They are now written as lz4 blocks, each with an 8-byte
header of raw and stored length; a block that does not shrink is stored raw.
The edge matrix, path-info, P_e and labels were measured as incompressible
and are left alone.

Compressing costs CPU and saves I/O, so whether it pays depends on the
storage under the work directory. `--compress-intermediates auto|on|off`
chooses; `auto` (the default) asks the new `scratch-probe` crate:

- **Untimed:** network filesystems and rotational disks compress, and so
  do FUSE mounts (with a warning), whose speed says little about what they
  front.
- **Otherwise:** a probe times a direct write and read-back of up to
  256 MiB, about half a second each way. Storage that sustains twice the
  build's intermediate rate stays uncompressed.
- **A failed probe compresses.**

### What compression costs

On this host, which keeps intermediates in page cache over striped NVMe,
compression's cost is pure CPU. At 10k, t16, order-alternated:

| forced on | written | read | wall |
| --- | ---: | ---: | ---: |
| uncolored | -2.6 GB | -2.7 GB | unchanged |
| colored | -6.5 GB (63.4 to 56.9) | -6.5 GB | +1.7 s (+2.4%) |

That is about 0.26 s of wall time per GB of writes saved, so compression
pays wherever writing and reading those bytes costs more. At 10k `auto`
chose off in 0.07 s and matched the baseline: colored 1:10.33 / 1:09.56
against 1:09.64 / 1:09.62, uncolored 48.26 / 48.43 against 48.00 / 48.73 s.

At 150k and high thread counts the cost stays within noise (order-alternated):

| 150k | wall, on | wall, off | writes saved |
| --- | ---: | ---: | ---: |
| t128 uncolored | 2:12.2 / 2:12.6 | 2:11.8 / 2:12.1 | 7.5 GB (3.7%) |
| t128 colored | 3:39.5 / 3:35.8 | 3:37.1 / 3:36.9 | 20.6 GB (5.9%) |
| t256 uncolored | 1:57.0 / 1:57.1 | 1:54.8 / 1:56.6 | 7.7 GB (3.8%) |
| t256 colored | 2:43.5 / 2:52.2 | 2:52.8 / 2:50.9 | 20.4 GB (5.8%) |

The t256 colored pair is noisy: expansion swung between 34 and 42 s
independently of the setting.

### On a spinning disk

The measurements above keep intermediates in page cache, so they show only
compression's CPU cost. To see what it buys when storage cannot keep up, 10k
ran on newton's HDD scratch (ext4; the probe measures 0.06 GB/s direct write
and 0.10 GB/s read), t16. The build ran inside a 16 GiB memory cgroup, so page
cache could not absorb the 50-64 GB of intermediates. In the four runs where
the cgroup's peak was recorded, it sat at its limit. Written GB is the mean of
each pair.

| 10k, t16, HDD, 16 GiB cgroup | off | on | written, off to on |
| --- | ---: | ---: | ---: |
| colored | 1,722 / 1,781 s | 1,341 / 1,304 s | 63.8 to 57.6 GB |
| uncolored | 677 / 816 s | 770 / 695 s | 49.6 to 47.2 GB |

Colored builds are 24% faster compressed, and each run's color digest
matched. Uncolored builds compress only 5% of their writes, and the pairs'
spread (677 to 816 s) swamps any difference. `auto` classifies this disk as
rotational and compresses without timing it.

On an Apple Silicon laptop (APFS, 8 threads, 1k colored), `auto` chose off,
and forcing compression on or off made no difference (37.45 / 36.53 s on
against 37.74 / 35.40 s off). The probe reported about 15 GB/s write there. That
is the drive's write cache absorbing a 256 MiB burst: on macOS the probe
syncs with `fsync`, which does not flush the drive's cache, as a build's writes
never do either. A long build's sustained rate would be lower, but here it
still cleared the 1.2 GB/s bar with room to spare.

### The build's intermediate rate, and where it stops growing

`auto` compares the probe with an estimate of how fast the build writes
intermediates. The estimate started from 10k at 16 threads (0.96 GB/s, the
more demanding corpus) and grew as threads^0.65, fitted to 150k at 16 and 64
threads. Extrapolated, it claimed 3.7 GB/s at 128 threads and 5.8 at 256,
so `auto` compressed on this NVMe (about 6 GB/s write) from 128 threads up.
The rate actually plateaus near 2 GB/s (bytes written over wall time,
compression off):

| threads | 10k colored / uncolored | 150k colored / uncolored | old estimate |
| ---: | ---: | ---: | ---: |
| 16 | 0.88 / 0.99 | 0.50 / 0.55 | 0.96 |
| 64 | -- | 1.33 / 1.24 | 2.36 |
| 128 | 1.96 / 1.89 | 1.60 / 1.53 | 3.71 |
| 256 | 2.00 / 1.78 | 2.03 / 1.75 | 5.82 |

The estimate now holds its 64-thread value, 2.36 GB/s, for any larger
thread count. That still sits above every measurement. With the 2x margin
storage must sustain about 4.7 GB/s, and this host's NVMe stays uncompressed
at every thread count.

### Choices not taken

- **Free memory.** A host with ample page cache absorbs intermediates at
  memory speed, which would argue for leaving them uncompressed there. But
  free memory is a startup snapshot and host-wide, not per cgroup (SLURM,
  containers). Writeback thresholds vary by system. Using it would also need
  an estimate of the build's total intermediate volume. A wrong "off" on
  slow storage costs far more than a wrong "on" (about 2%). The probe
  reports it; the decision ignores it.
- **Timing rotational disks.** sysfs reports some SSD-backed virtual disks
  as rotational, so these can be compressed without need. That is kept as
  a deliberate, cheap bias toward compressing.

### An inlining regression on the way

Adding the probe outlined the weak-super-k-mer append path (`add_impl`),
which made partitioning slower at 10k: 13.8 to 16.4 s of wall time (+19%)
and 171 to 213 worker-s (+25%). `#[inline]` on `add_packed` and `#[inline(always)]` on `add_impl`
restore it (13.5 s).

## One large plain file, parsed in record-aligned pieces

Issue #70's 15.0 GB pangenome FASTA partitioned in 12–15 s at 64 threads on an
idle 128-core node (2 × Xeon 6710E, two NUMA nodes), and in 16 s at 128
threads. The streamed partitioner gave the one file one reader, which parses
plain FASTA at about 1.1 GB/s, and the reader's parse-and-send time was the
whole phase. It also held half of the remaining threads for decompression the
file did not need, but freeing them alone changed nothing (see
[issue-70-analysis.md](issue-70-analysis.md)). The same input split into 64
files partitioned in 6.4 s on a 96-core host.

When the input is fewer files than partition workers, and every input is a
regular file that is uncompressed, or compressed but under 4 MiB, a chunked
partitioner now runs instead of the streamed one:

- **Pieces.** Each uncompressed FASTA or FASTQ file is cut into pieces of its
  length over four per worker, clamped to 8–256 MiB. A file too small for two
  pieces, a small compressed file and a headerless sequence are read whole.
  Pieces and whole files are taken largest first.
- **FASTA boundaries are exact.** The serial parser starts a record at every
  line that starts with `>`. A piece owns the records whose header line starts
  in it, finds the first from the first line start at or after its offset, and
  parses its last record to the end, past its range.
- **FASTQ boundaries are tested, then proven.** `@` can start a quality line.
  A piece starts at the first line that begins a four-line record (an `@` line,
  a sequence, a `+` line, a quality line as long as the sequence, then another
  `@` line or the end of the file). The unmodified serial parser reads it up to
  the next such record after its end. That parser ends cleanly only at a record
  end, and the first piece starts at the file's first record, so when every
  piece parses cleanly, every boundary is a record end, by induction, and the
  pieces hold exactly the file's records. If any piece fails, the run goes back
  to the streamed partitioner, which gives the serial result or error, and
  `--skip-unreadable` behaves as before. Wrapped FASTQ fails this way, as does a
  file in which no four-line record starts within 64 MiB after a piece's end.
- **Every worker parses and scans.** All the partition workers parse items into
  batches. A full batch goes to the pool when a spare buffer is free, and is
  scanned where it was filled otherwise. Workers scan handed-over batches
  before taking another item, and once the items run out they scan what the
  others hand over. With many pieces this is the direct partitioner, and at the
  tail it is the streamed one. No thread is set aside for decompression.
- **Progress counts each byte and record once.** A piece counts only the bytes
  inside its range, by the furthest offset it has read, and tops up to its end
  when it finishes. Records count in steps of 4096 per piece and exactly at its
  end.

`CF3_RS_UNCHUNKED_PARTITION=1` turns the chunked partitioner off, and
`CF3_RS_PARTITION_CHUNK_BYTES` sets the piece size, both for measurement.

On the 128-core node, release builds of develop and of the change ran
interleaved, partition only:

| 15.0 GB FASTA | develop | pieces |
| --- | ---: | ---: |
| 64 threads, 5 pairs | 12.11–15.32 s, mean 14.04 | 4.51–4.58 s, mean 4.56 |
| 64 threads on one NUMA node, 3 pairs | 13.81–13.91 s | 4.16–4.18 s |
| 128 threads, 2 pairs | 15.69–15.94 s | 2.91–2.92 s |
| `.fa.zst`, 64 threads | 20.79 s | 20.73 s |

The change's binary took 14.19 s with `CF3_RS_UNCHUNKED_PARTITION=1`. At 64
threads the phase now reads 3.3 GB/s. Parsing takes 12.8–13.6 worker-seconds
in all, about what the single reader spent, and the scan 258–264
worker-seconds on 64 workers, against 251–257 on 32. The process's user CPU
did not grow (241–247 s, against 248–253 s). At 128 threads the scan took
318 worker-seconds.

Full builds at 64 threads gave the same 185,222,150 unitigs and
17,394,632,954 bases, and `cuttlefish compare` matched all 185,222,150
strand-normalized unitigs. The build took 88.5 s, against 100.0 s:
partitioning 4.6 s, against 15.0 s, and the graph build 83.7 s, against
84.9 s. The final version, which also frees grown buffers (below), built
the same graph as 3.1.0 on the 96-core host, under `cuttlefish compare`.

### Memory

A record free of ambiguity codes is one fragment, and the parser holds a
record whole. So, as on the direct path with many files, up to one record per
worker can be in memory at once, where the streamed path held one. A batch
that carries such a fragment grows to hold it, and a buffer keeps its size, so
the chunked partitioner frees a buffer grown past four times the batch size
once it has been scanned. On a 12-core laptop, partitioning 2.9 GB of 48 records of
40–80 Mbp at 12 threads peaked at 6.0–6.1 GB with that, at 6.9–7.0 GB
without it, and at 5.7 GB streamed: most of the peak is common to both
paths.

### Left as it was

- **Colored builds** keep one worker per whole source, since pieces of a source
  would break up its records' grouping in the buckets.
- **Pipes and compressed input** keep the streamed path, including plain input
  through a pipe, which cannot be measured or split. A set with one large
  compressed file streams every file in it.
- **The streamed split** gives each file a reader, then halves the rest of the
  budget between decode slots and scan workers; the readers do not scan. Only
  sets with a pipe or a large compressed file reach it now, but for them it
  costs most just below the worker count. At 64 threads and k = 63, on a
  shared 192-thread host (four Xeon Platinum 8160), 60 gzipped FASTA files of
  60 Mbp each (60 readers, 2 decode slots, 2 scan workers) partitioned in
  25.0–26.6 s, against 2.2 s on the direct path and 2.3 s for 64 such files.
  At 48 files the gap to the direct path was 3.3x, at 32 files 1.4x.
  Deferred: planning large compressed files as whole items of the chunked
  partitioner once a set has about half as many files as workers. Whole items
  decode serially, as on the direct path, and hand full batches to idle
  workers, so every worker would scan; smaller sets would keep the streamed
  path for its parallel gzip decoding. The threshold, for gzip and zstd, is
  not measured.
- **The direct path** still reads each file whole, so one large file among at
  least as many files as workers is parsed by one worker.
- **A long record** is scanned by one worker on every path. Scanning it in
  parts would need care where the parts meet.

## Local contraction's edge output, written outside the block locks

Local contraction's workers append the edges that leave their subgraphs to a
shared edge matrix: a 256 KiB buffer for each block, under the block's own
lock, and one container file for each row of blocks. A worker that filled a
buffer wrote it to the container while it held the block's lock. In issue
#70's reported build, with its work directory on NFS, workers spent 57% of
their local-contraction time in this section and in the local-unitig writer
beside it (see [issue-70-analysis.md](issue-70-analysis.md)). On fast
storage, edge emission took 2,113 worker-seconds at 192 threads against 142
at 64, and the phase was no faster.

### Where the time went

A develop build with timers around the block locks and the writes, on the
issue's input (k = 63, stopped once local contraction completed), on a shared
192-thread host (four Xeon Platinum 8160). Times other than the phase's are
summed over the workers:

| | 64 threads | 192 threads |
| --- | ---: | ---: |
| Local contraction | 42.1 s | 36.0 s |
| Edge emission, worker-seconds | 204.5 | 1,992 |
| The φ row's 128 block locks: wait, hold | 20.6 s, 41.0 s | 1,299.2 s, 276.6 s |
| The other blocks' locks: wait, hold | 12.6 s, 60.3 s | 82.2 s, 104.7 s |
| Writes made under the locks | 54.3 s | 295.0 s |
| Sorting each subgraph's edges by block | 25.1 s | 32.5 s |

- The input gives 335 million edges, 63% of them with a φ endpoint. Every
  subgraph appends to all 128 of the φ row's blocks: 2,097,152 lock
  acquisitions for 16,384 subgraphs. An edge record is 74 bytes at k = 63, so
  the phase writes 24.8 GB of edges, 15.6 GB of them into the φ row's one
  container file.
- Writes to one file serialize in the kernel. Buffered writes of 256 KiB
  reached 1.2 GB/s into one file from one writer and 1.7 GB/s from four,
  against 4.3 GB/s into four files from four. Writing the φ row therefore
  takes 9–13 s whichever threads do it, and that time can only overlap the
  computation.
- Each local-unitig bucket writer belongs to one worker, so those writers were
  not contended.

So at 192 threads the workers queued on the φ row's locks: a worker held a φ
block's lock through its write, and the write waited for the file. Taking the
writes out of the locks stops one slow write from holding up the other
workers.

### What changed

- **Writes leave the lock.** A worker holds a block's lock only to copy its
  records in. When the buffer would overflow, the worker swaps in an empty
  buffer of its own, and once the lock is released it queues the full one for
  the writer threads, taking an emptied buffer in exchange.
- **Writer threads.** One writer thread for every 16 workers, from 1 to 8,
  writes queued buffers to the containers. Twice as many buffers as there
  are workers, plus one per writer, can be queued or being written at once,
  at 256 KiB each: at 64 threads that is 132, room for the φ row's 128 blocks,
  which fill together. Each worker's own empty buffer is extra. A worker that
  finds every buffer in use waits for a writer to return one.
  `CF3_RS_LOCAL_EDGE_WRITERS` sets the number of writer threads; at 0, workers
  write every full buffer themselves, still outside the lock. At the end, the
  writer threads also write the partly filled buffers.
- **Workers wait rather than write.** Workers that write buffers themselves
  are slow on a network filesystem. The kernel throttles each thread that
  dirties pages, and a worker's occasional write is paused far longer than
  the writer threads' steady ones. In two interleaved rounds at 192 threads
  on such a filesystem, local contraction took 74.4–77.5 s in develop and
  54.5–62.1 s with writer threads and waiting workers. It took 72.4–86.5 s
  when every worker wrote its own full buffers outside the lock, and
  72.0–85.5 s when a worker wrote only the buffers that found the queue
  full. Those workers wrote 67,710–72,794 buffers at 0.09–0.12 s each.
- **A counting sort.** Each subgraph's edges were sorted by block as 88-byte
  records. A counting sort now groups them, and the blocks are visited in the
  order the subgraph first reaches them, so workers do not walk the φ row in
  step.
- **Extents in any order.** A block's extents can now be recorded out of the
  order its edges were appended. Nothing reads a block as a sequence:
  contraction reads a column's extents in file order and scans them in
  parallel, and expansion takes a row's blocks in parallel chunks.

The phase log gains a line on the writers:

```text
cuttlefish: local edge writers: 4 thread(s) wrote 100506 buffer(s), 24.774 GB, in 25.016s; workers waited 0.039s for an empty buffer; at most 132 queued
```

### Measurements

On an idle 128-core node (2 × Xeon 6710E, two NUMA nodes), release builds of
develop and the change ran three rounds each, alternating which went first,
every run stopped once local contraction completed. The work directory was on
the node's NVMe drive, or on a shared network filesystem mounted over NFSv3.
Phase CPU is the phase's wall time times the cores it kept busy; edge emission
is in worker-seconds.

| Storage | Threads | Build | Local contraction | Phase CPU | Edge emission |
| --- | ---: | --- | ---: | ---: | ---: |
| NVMe | 64 | develop | 37.60–38.90 s | 2,353–2,449 s | 82.5–84.7 |
| NVMe | 64 | change | 37.45–37.60 s | 2,370–2,394 s | 62.5–63.4 |
| NVMe | 192 | develop | 28.18–31.22 s | 3,416–3,462 s | 323.9–350.6 |
| NVMe | 192 | change | 28.31–32.85 s | 3,427–3,472 s | 341.2–365.8 |
| NFS | 64 | develop | 68.02–102.59 s | 2,286–2,344 s | 105.8–1,483.5 |
| NFS | 64 | change | 74.45–85.33 s | 2,472–2,554 s | 163.7–748.2 |
| NFS | 192 | develop | 95.58–113.22 s | 2,923–3,014 s | 10,961.1–13,459.4 |
| NFS | 192 | change | 73.58–85.84 s | 3,151–3,275 s | 3,965.1–6,432.3 |

- On the node's NVMe drive the phase is bound by computation: 63 of 64 cores
  at 64 threads. 192 threads oversubscribe the 128 cores, and rounds vary by
  3–4.5 s: round by round, the change took 4.7 s longer, 2.9 s less and
  2.4 s longer than develop, for the same phase CPU. Its workers waited
  0.0–0.5 s in all for an empty buffer at 64 threads, and 45–72 s at 192,
  when the writers fell behind the φ row's one file. The queue peaked at
  132–147 buffers and at 474–486.
- On NFS, at 192 threads, the change was faster in every round, by 21.6,
  21.8 and 39.6 s: 26% on average. The workers waited 3,777–6,268 s in all
  for an empty buffer, against 10,961–13,459 worker-seconds of develop's
  edge emission, and the queue peaked at 576 buffers: all 392 in flight,
  and the full buffers of 184 waiting workers. The phase used 8% more CPU.
  At 64 threads the filesystem varied more than the builds did: develop's
  rounds took 68–103 s.
- Lock-profiled at 192 threads on NVMe, one run each, a version with the
  same locking held the block locks for 82.2 s in all, against develop's
  93.8 s, and waited on them for 290.1 s, against 341.9 s. On this storage
  the writes were a small part of the holds; the waits come from copying
  under the locks with more threads than cores.

On the shared 192-thread host, quiet for these runs, with the work directory
on ext4 on an SSD, three rounds each:

| Threads | Build | Local contraction | Phase CPU | Edge emission |
| ---: | --- | ---: | ---: | ---: |
| 64 | develop | 36.64–37.44 s | 2,192–2,242 s | 138.2–146.6 |
| 64 | change | 36.32–36.51 s | 2,243–2,277 s | 96.8–103.2 |
| 192 | develop | 34.83–37.10 s | 4,256–4,381 s | 1,754.0–2,019.8 |
| 192 | change | 35.39–36.73 s | 4,084–4,395 s | 1,505.7–1,730.3 |

- At 64 threads the change was faster in every round, by 0.7 s on average.
- At 192 threads the time moved rather than shrank: the workers waited
  1,374–1,600 s in all for an empty buffer, about the 1,299 s develop's
  workers waited for the φ row's locks in the profile above, and the eight
  writers were busy for three quarters of the phase. The φ row's one file
  was not what held the phase back, though: spreading the row over several
  files later cut those waits to a seventh, and the phase took as long (see
  the next section).

Full builds at 64 threads, on the shared 192-thread host, gave the same graph
as develop, uncolored from the FASTA and colored from the same input split
into 64 files: 185,222,150 unitigs and 17,394,632,954 bases, all 185,222,150
strand-normalized unitigs matched by `cuttlefish compare`, and, colored, the
same 34,512,347 distinct color sets.

### Left as it was

- **The φ row's one file.** Writes into it still serialize in the kernel,
  and on NFS at 192 threads the writers fell behind. Splitting the row
  across several files would let them run in parallel. (Since split: see
  the next section.)
- **Lock waits beyond one thread per core.** With 192 threads on 128 cores,
  copying under the block locks still waits 290 s in all, as lock holders are
  descheduled. Several buffers for each φ block, chosen by worker, would
  spread the busiest of them.
- **Trivial unitigs** are written at an atomic offset into one FASTA file, and
  those writes serialize too: 19 worker-seconds at 64 threads and 41 at 192
  on the shared host.
- **Discontinuity contraction** still writes the edges it appends under the
  block's lock.

## The φ row, in several files

After the change above, local contraction's writer threads still wrote the
φ row into one container file. The row holds every edge with a φ endpoint:
63% of the edges of issue #70's input, and 15.6 GB of the 24.8 GB the phase
writes. Writes into one file serialize, so the writers could write the rest
of the matrix in parallel, but not that row.

### What changed

- **The φ row's blocks go to eight files.** Under the row axis, once every
  row has a file of its own, the φ row's blocks are split into groups of
  adjacent columns, as even as they divide: at 128 partitions, eight groups
  of 16. The first group stays in the row's own file, `00000.edge`, and the
  others go to `00000-01.edge` to `00000-07.edge`, so the matrix has 136
  files rather than 129.
- **Every block is still in one file.** A block's extents are offsets into
  one file, and every reader finds that file through the same lookup as
  before, so none of them changed. Nothing reads the φ row as a whole:
  contraction reads one φ block per column, with the column's other blocks,
  and expansion reads each partition's φ block on its own.
- **The rows come first.** The extra files come out of the matrix's
  descriptor budget after one file for each row. With room for fewer, the
  φ row gets fewer, and with none it stays in one file; if the budget cannot
  give every row a file, rows share files round-robin, as before. The column axis is unchanged,
  since its φ blocks already lie in every column's file.
  `CF3_RS_PHI_EDGE_FILES` sets the φ row's file count, and 1 keeps the row
  in one file.

Creating the matrix logs its layout:

```text
cuttlefish: edge matrix in 136 file(s), the φ row's blocks in 8 of them
```

### Measurements

On the idle 128-core node, release builds of the change above and of this
one ran three interleaved rounds each, every run stopped once local
contraction completed, with the work directory on the node's NVMe drive or
on the shared network filesystem over NFSv3. At 192 threads on NVMe, this
change with `CF3_RS_PHI_EDGE_FILES=1` ran in the same rounds. The writers'
write time is summed over the writer threads, four at 64 threads and eight
at 192, and the workers' wait over the workers.

| Storage | Threads | φ row | Local contraction | Phase CPU | Writers' write time | Workers' wait |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| NVMe | 64 | one file | 37.43–37.69 s | 2,376–2,387 s | 25.7–29.4 s | 0.6–1.1 s |
| NVMe | 64 | eight files | 37.27–37.66 s | 2,353–2,371 s | 14.5–15.8 s | 0.0–0.1 s |
| NVMe | 192 | one file | 28.19–30.11 s | 3,463–3,495 s | 55.8–63.3 s | 57.8–91.6 s |
| NVMe | 192 | one file, this change | 28.50–30.68 s | 3,453–3,544 s | 53.6–57.2 s | 62.5–82.2 s |
| NVMe | 192 | eight files | 27.39–29.91 s | 3,390–3,469 s | 26.2–29.1 s | 42.3–56.1 s |
| NFS | 64 | one file | 111.16–130.57 s | 2,317–2,362 s | 146.0–214.3 s | 1,016–2,117 s |
| NFS | 64 | eight files | 106.52–137.90 s | 2,329–2,386 s | 45.2–111.8 s | 112–433 s |
| NFS | 192 | one file | 163.55–221.35 s | 2,773–2,920 s | 994.0–1,423.9 s | 20,205–29,277 s |
| NFS | 192 | eight files | 99.57–111.66 s | 2,856–2,988 s | 266.5–307.7 s | 2,064–3,039 s |

- On NVMe the phase is bound by computation, as before, and eight files
  halve the writers' time without moving it. At 192 threads they were faster
  in every round, by 0.2, 1.4 and 0.8 s, but the same binary with the row in
  one file differed from the previous build by −0.5 to +0.6 s.
- On NFS at 192 threads, eight files were faster in every round, by 110, 58
  and 73 s: 43% on average, for 3% more phase CPU. With one file the eight
  writers were writing for three quarters of the phase or more, and the
  workers waited for them; with eight files the writers were busy for a
  third of it, and the workers waited a tenth as long. The queue still
  filled, at 573–576 buffers. The filesystem was slower on this day than
  for the measurements above, where the previous build took 74–86 s: a
  4.3 GB `dd` wrote at 468 MB/s, and partitioning took 55–133 s.
- On NFS at 64 threads the filesystem varied more than the builds did: eight
  files took 20.4 s less, 26.7 s more and 15.7 s less than one file, round
  by round, while the workers' wait fell from 1,016–2,117 s to 112–433 s.

On the shared 192-thread host (four Xeon Platinum 8160), with the work
directory on ext4 on an SSD, the same two builds ran three interleaved rounds
at 64 threads, and at 192 threads with this change also at one and at sixteen
files, the order rotating by round. Before each run the host had a 1-minute
load under 16, with other users at under 4 cores; during the runs, other
users took 1.2–1.4 cores on average in two of the 192-thread rounds, and
3.4–3.5 in the third and at 64 threads. One run that another user's job
overlapped was set aside, and its round run again.

| Threads | φ row | Local contraction | Phase CPU | Writers' write time | Workers' wait |
| ---: | --- | ---: | ---: | ---: | ---: |
| 64 | one file | 37.14–37.97 s | 2,270–2,283 s | 73.1–84.3 s | 44.2–71.9 s |
| 64 | eight files | 36.88–36.92 s | 2,243–2,253 s | 46.2–47.1 s | 35.1–39.8 s |
| 192 | one file | 33.93–35.93 s | 4,170–4,336 s | 214.1–218.9 s | 1,303–1,509 s |
| 192 | one file, this change | 34.76–37.63 s | 4,243–4,402 s | 209.8–211.8 s | 1,214–1,335 s |
| 192 | eight files | 34.56–36.37 s | 4,289–4,647 s | 62.9–66.0 s | 157–246 s |
| 192 | sixteen files | 34.33–37.21 s | 4,312–4,637 s | 58.8–61.1 s | 191–230 s |

- At 64 threads, eight files were faster in every round, by 0.2, 0.7 and
  1.1 s.
- At 192 threads the workers' wait fell to a seventh, but the phase did not
  shorten. Eight files took 0.6, 0.9 and 0.4 s longer than the previous
  build, round by round, and 0.2, 1.5 and 0.2 s less than the same binary
  with the row in one file; sixteen files did no better than eight. Phase
  CPU rose 6%: without the waits, the workers kept 126 of the 192 hardware
  threads busy rather than 122, for as long. So the φ row's file was not
  what bounded the phase at 192 threads on this host, though the waits in
  the section above suggested it; what does bound it is not measured.

Full builds at 64 threads on the shared host, with eight files, gave the
same graph as 3.1.0 and develop, uncolored from the FASTA and colored from
the input split into 64 files: all 185,222,150 strand-normalized unitigs
matched by `cuttlefish compare`, and, colored, develop's 34,512,347
distinct color sets.

### Left as it was

- **The 4-socket host at 192 threads.** With the writers out of the way,
  local contraction there takes about as long as at 64 threads, and what
  bounds it is not measured. The lock waits beyond one thread per core, in
  the section above, are one candidate.
- **The file count.** Eight; sixteen did no better on the SSD. On NFS the
  queue still filled at eight, and more files were not measured there.

## Discontinuity contraction and expansion, in parallel

After local contraction, the discontinuity graph is contracted one partition
at a time, from the last partition to the first, and then expanded from the
first to the last. On issue #70's input at k = 63, the two phases took about
22 s and 46 s at 64 threads on the shared 192-thread host, and slightly
longer at 192 threads. Most of that time went to steps that ran on one
thread.

### Where the time went

A develop build with timers around each step of each partition, on the
issue's input (k = 63, stopped once expansion completed), on the shared
192-thread host (four Xeon Platinum 8160), with the work directory on ext4 on
an SSD. Times are summed over the 128 partitions; cores are the step's CPU
time over its wall time.

| Contraction step | 64 threads | 192 threads |
| --- | ---: | ---: |
| Flush the column's block buffers, on one thread | 1.09 s | 1.26 s |
| Clear the whole 537 MB table | 1.59 s | 1.36 s |
| Scan the column in parallel, compressing the diagonal beside it | 6.00 s, 40 cores | 6.27 s, 92 cores |
| Concatenate the scan tasks' meta-vertices, on one thread | 3.36 s | 3.75 s |
| Finish the diagonal, mostly growing that vector | 3.87 s | 4.85 s |
| Sweep the whole table for unprocessed entries | 0.85 s | 0.98 s |
| Write the meta-vertices, in parallel into one file per partition | 3.44 s | 3.52 s |

| Expansion step | 64 threads | 192 threads |
| --- | ---: | ---: |
| Clear the whole 470 MB path-info table | 1.62 s | 1.91 s |
| Read the partition's path-info file, on one thread | 6.45 s | 7.13 s |
| Insert its records, in parallel | 4.77 s | 4.23 s |
| Walk the compressed diagonal's chains, on one thread | 1.06 s | 1.30 s |
| Read the row's blocks, about six reads at a time | 2.39 s | 2.77 s |
| Process the row's edges, in parallel | 3.08 s | 3.21 s |
| Read and process the original diagonal, in one chunk | 1.44 s | 1.83 s |
| Read the φ block, on one thread | 17.80 s | 20.17 s |
| Process the φ edges, in parallel | 3.69 s | 3.62 s |

- At 64 threads, of the 20.8 s the timers cover in contraction, steps on
  one thread took 9.4 s, and of expansion's 43.2 s, 23.3 s. The two
  full-table clears took another 3.2 s, and the meta-vertex writes 3.4 s:
  4.3 GB at 1.25 GB/s, about what buffered writes into one file reach.
- The φ blocks hold 304.9 million edges in all, 22.6 GB at 74 bytes each,
  and one thread read each from the page cache, at about 1.3 GB/s.
- From 64 to 192 threads, the parallel steps took as long on 2.4–2.8 times
  the CPU, and the steps on one thread took 10–25% longer. More threads
  added CPU, not speed, and the serial steps set most of the time.
- Interleaving all memory across the host's four NUMA nodes made every
  phase 20–35% slower than the default placement.

### What changed

The partition order, the tables, the edge matrix and every file format are as
before; the steps that ran on one thread now run on all of them, or beside
the next partition.

- **Expansion reads a partition's edges in one parallel pass.** The
  partition's row blocks, its original diagonal block and its φ block are
  cut into record-aligned reads of at most 1 MiB, sorted into file order, and
  every thread takes reads and processes the edges it read. The three kinds
  are independent once the partition's path-info is loaded and its
  compressed diagonal walked: row edges infer the path-info of vertices in
  later partitions and append it to their files, as before; diagonal and φ
  edges only read the table. One thread used to read the φ block, the row
  went in runs of up to 16 MiB, and the original diagonal in one chunk.
- **Path-info files load in parallel chunks at k > 31,** as they already did
  at k ≤ 31, rather than read whole by one thread.
- **The expansion table clears by generation at k > 31,** as the k ≤ 31
  table already did by epoch. Each slot's tag carries a 16-bit generation,
  and a tag of an older generation reads as empty, so clearing bumps the
  generation. Every 65,535 clears, the slots are rewritten.
- **Contraction keeps its meta-vertices where the scan made them.** The scan
  tasks' vectors are kept as segments, in the order the dense path ids
  follow, rather than concatenated and grown on one thread.
- **A writer thread writes each partition's meta-vertex file** while the
  next partition contracts, through a 1 MiB buffer, with the path ids as
  before. Up to two partitions can wait for it; contraction joins it before
  it returns, and reports its error if it fails.
- **A column's block buffers flush in parallel** before its scan.
- **The contraction table empties only the slots a partition filled.** Each
  claim of an empty slot is recorded; the finishing step reads exactly those
  slots, in parallel, and empties them as it goes. That replaces both a sweep
  of the whole table and a clear of all of it for every partition.

The phase logs name the new steps:

```text
cuttlefish: blocked contraction detail: setup 0.325s, partition contraction 8.101s, reinsertion 0.206s, meta write 0.653s (writer thread busy 6.897s), block flush 0.013s
cuttlefish: blocked expansion phases: path-info load 5.153s, compressed diagonal 1.201s, row, diagonal and phi edges 6.932s
cuttlefish: blocked expansion edge I/O, summed over workers: block reads 78.714s, path-info appends 15.810s (open 1.166s, write 14.352s, close 0.292s; 53151 appends, 6211.6 MB), path records 31.745s
```

"meta write" is the time contraction waited for the writer, and "table
clear" is gone from the "fused contraction phases" line. The third line is
described below, under the edge pass's I/O.

### Measurements

On the shared 192-thread host, with the work directory on ext4 on an SSD,
release builds of develop and the change ran three interleaved rounds at 64
and at 192 threads, the order rotating by round, every run stopped once
expansion completed. Before each run the host had a 1-minute load under 16,
with other users at under 4 cores; during the runs, other users took 1.4–1.5
cores on average and 2.7 at most. Phase CPU is the phase's wall time times
the cores it kept busy.

| Threads | Build | Contraction | Expansion | Contraction CPU | Expansion CPU |
| ---: | --- | ---: | ---: | ---: | ---: |
| 64 | develop | 22.68–26.81 s | 48.08–50.56 s | 482–497 s | 692–727 s |
| 64 | change | 8.65–8.94 s | 13.52–14.30 s | 310–317 s | 640–698 s |
| 192 | develop | 23.69–24.19 s | 47.36–48.33 s | 1,149–1,177 s | 1,404–1,519 s |
| 192 | change | 9.70–9.87 s | 15.72–16.23 s | 832–845 s | 1,671–1,725 s |

- The change was faster in every round: by 13.7–18.2 s in contraction and
  34.5–36.9 s in expansion at 64 threads, and by 13.9–14.3 s and 31.6–32.1 s
  at 192. At 64 threads the two phases took 22.3–23.1 s together, against
  70.8–77.4 s.
- Contraction's column scan took 6.0–6.6 s of its time, as in develop. The
  meta-vertex writer was busy for 5.7–6.4 s at 64 threads and 7.1–7.2 s at
  192, beside the following partitions, and contraction waited 0.2–0.7 s
  for it in all.
- At 64 threads, expansion's path-info loads took 5.0–5.2 s, against
  13.8–14.2 s, and its edges 6.6–7.3 s, against 32.3–34.3 s.
- On this host the change's contraction took about 1 s longer at 192
  threads than at 64, and its expansion about 2 s longer, while develop's
  phases took as long at both: more threads added CPU, not speed.

On the idle 128-core node (2 × Xeon 6710E, two NUMA nodes), the same two
builds ran three interleaved rounds at 64 and at 192 threads with the work
directory on the node's NVMe drive, and two rounds at 192 threads with it on
the shared network filesystem over NFSv3, alternating which build went first.

| Storage | Threads | Build | Contraction | Expansion | Contraction CPU | Expansion CPU |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| NVMe | 64 | develop | 9.58–11.14 s | 21.09–23.46 s | 255–308 s | 272–284 s |
| NVMe | 64 | change | 5.12–5.28 s | 8.32–9.10 s | 229–242 s | 334–385 s |
| NVMe | 192 | develop | 14.18–14.33 s | 37.48–37.80 s | 773–824 s | 1,369–1,427 s |
| NVMe | 192 | change | 6.84–7.26 s | 8.80–9.14 s | 587–613 s | 736–760 s |
| NFS | 192 | develop | 32.97–36.06 s | 96.71–106.95 s | 817–821 s | 1,399 s |
| NFS | 192 | change | 14.95–17.28 s | 62.28–79.58 s | 631–643 s | 728–752 s |

- On NVMe the change was faster in every round: by 4.3–5.9 s in contraction
  and 12.8–14.4 s in expansion at 64 threads, and by 6.9–7.4 s and
  28.4–28.8 s at 192. At 192 threads, which oversubscribe the 128 cores,
  develop's contraction took 27–50% longer than at 64 and its expansion
  60–79% longer; the change's expansion took as long as at 64 threads, and
  its contraction 1.6–2.1 s longer.
- On NFS the change was faster in both rounds: by 15.7 and 21.1 s in
  contraction, and by 34.4 and 27.4 s in expansion. In contraction, develop
  spent 12.1–13.3 s writing its meta-vertices, while the change's writer
  was busy for 10.9–11.9 s beside the following partitions and contraction
  waited 1.7–2.0 s for it. In expansion, the path-info loads took
  10.8–12.0 s, against 26.2–28.6 s, and the edge pass 45.3–62.7 s, against
  65.4–72.7 s for develop's row, diagonal and φ steps. That pass writes the
  inferred path-info into later partitions' files and the path records into
  theirs, all on the network filesystem, and the phase kept 9–12 cores busy.
  The filesystem varied between runs: partitioning took 21.4–29.0 s, against
  2.7–2.8 s on NVMe, and a 4.3 GB `dd` wrote at 684 MB/s.
- Local contraction, which the change does not touch, took 31.3–34.7 s in
  the change's runs at 192 threads on NVMe and 30.0–30.8 s in develop's,
  for the same worker time; at 64 threads, and on the shared host, it took
  as long in both.

Full builds at 64 threads on the shared host gave the same graph as 3.1.0
and develop, uncolored from the FASTA and colored from the input split into
64 files: all 185,222,150 strand-normalized unitigs matched by `cuttlefish
compare`, and, colored, develop's 34,512,347 distinct color sets. Every run
on both hosts reported develop's 105,234,834 meta-vertices, 122,943,297
reinserted edges and 334,784,448 path-info edge records, with none
unresolved. Builds stopped after expansion reached its end in 66.4–66.7 s at
64 threads on the shared host, against 113.9–120.3 s, and the uncolored full
build took 83.7 s in all.

### The edge pass's I/O

Expansion's edge pass also logs, summed over its workers, the time spent
reading blocks, appending inferred path-info to later partitions' files
(opening, writing and closing each), and handing path records to their
writers. Encoding meta-vertex records in parallel, which does not touch
expansion, was tried against the change in interleaved rounds: three per
host and thread count, two on the node's NVMe drive (see the meta-vertex
writer, below). The edge passes of its runs:

| Storage | Threads | Edge pass | Worker time | Block reads | Opens | Writes | Closes | Path records |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SSD, shared host | 64 | 6.7–7.3 s | 426–469 s | 61–76 s | 1.0–1.1 s | 12.4–12.6 s | 0.3 s | 29.5–31.0 s |
| SSD, shared host | 192 | 6.9–7.8 s | 1,321–1,503 s | 234–347 s | 2.0–2.8 s | 28.5–33.5 s | 0.6–0.7 s | 98–270 s |
| NVMe, node | 192 | 4.5–4.7 s | 856–902 s | 251–278 s | 0.6–0.8 s | 6.0–6.6 s | 0.1 s | 41–57 s |
| NFS, node | 192 | 41.4–48.1 s | 7,943–9,226 s | 100–126 s | 5,646–6,805 s | 13.5–18.7 s | 196–250 s | 102–234 s |

Worker time is the pass's wall time times its threads.

- Each build appended 6.2 GB of inferred path-info in about 53,150 appends.
  In these builds, as in develop, every read of a row block that infers
  path-info for a later partition opened that partition's file, appended to
  it and closed it. Expansion now keeps the files open; see "Path-info files
  kept open", below.
- On NFS the opens took 71–74% of the pass's worker time, 106–128 ms each on
  average, while writing the same 6.2 GB took 13.5–18.7 s. On local storage
  the opens took about 1 s in all.

### Memory

The sampler takes the build's peak resident memory from the kernel when the
process ends, and its resident memory every 0.5 s. The highest sample in each
phase, over both builds of those rounds:

| Host | Threads | Peak | Partitioning | Local contraction | Discontinuity contraction | Expansion |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Shared host, SSD | 64 | 28.4–29.3 GiB | 4.9 GiB | 28.2–29.2 GiB | 2.8–3.3 GiB | 3.4 GiB |
| Shared host, SSD | 192 | 45.7–46.4 GiB | 7.1 GiB | 45.6–46.1 GiB | 3.0–3.1 GiB | 4.0 GiB |
| Node, NVMe | 192 | 50.3–51.8 GiB | 9.3 GiB | 50.2–51.6 GiB | 6.2–6.8 GiB | 6.1–6.3 GiB |
| Node, NFS | 192 | 49.3–49.9 GiB | 9.3 GiB | 49.1–49.9 GiB | 4.9–5.0 GiB | 6.1–6.2 GiB |

Local contraction sets the build's peak. Expansion's figure includes its
470 MB path-info table. Full builds of the change at 64 threads on the
shared host peaked at 29.0–29.1 GiB uncolored and 40.9–41.9 GiB colored,
both in local contraction.

### Path-info files kept open

Expansion now opens each partition's path-info file once, when the phase
starts, and keeps it open until the partition loads it. An append reserves
its range by adding to the file's atomic end and writes there, as the edge
matrix's containers do, and the partition loads through the same handle, up
to that end, without opening the file again or asking for its length. The
loaded file is then closed on a thread of its own, since on NFS a close
waits until the file's writes reach the server. If fewer descriptors are free
than the 128 files, the path-record writers and a margin of 64, each append
opens its file as before. The log says which:

```text
cuttlefish: expansion keeps its 128 path-info file(s) open, opened in 0.010s
cuttlefish: expansion closed its 128 path-info file(s) on background threads, 0.001s summed; waited 0.001s after the last partition
```

or "descriptor budget leaves … free, short of the … needed to keep
expansion's 128 path-info file(s) open; each append opens its file".

Builds with the files opened per append, as before, and kept open ran
interleaved rounds, every run stopped once expansion completed: three rounds
each at 64 and 192 threads on the shared host's SSD, the order rotating by
round, and on the node, at 192 threads, two rounds on NVMe and three on NFS,
alternating which build went first. The appends' time is summed over the
edge pass's workers.

| Storage | Threads | Files | Expansion | Path-info load | Edge pass | Appends |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| SSD, shared host | 64 | opened per append | 13.86–15.14 s | 4.97–5.30 s | 7.01–7.73 s | 13.5–14.6 s |
| SSD, shared host | 64 | kept open | 13.66–15.14 s | 5.06–5.75 s | 6.78–7.71 s | 12.1–13.0 s |
| SSD, shared host | 192 | opened per append | 15.58–16.05 s | 6.00–6.33 s | 7.21–7.64 s | 26.8–33.0 s |
| SSD, shared host | 192 | kept open | 11.95–14.91 s | 4.41–5.91 s | 5.57–6.96 s | 25.0–29.1 s |
| NVMe, node | 192 | opened per append | 9.17–9.47 s | 2.88–3.01 s | 4.57–4.82 s | 7.1 s |
| NVMe, node | 192 | kept open | 9.09–9.28 s | 2.80–3.02 s | 4.57–4.65 s | 6.4–7.3 s |
| NFS, node | 192 | opened per append | 53.23–56.91 s | 9.88–10.59 s | 36.51–39.77 s | 5,179–5,750 s |
| NFS, node | 192 | kept open | 30.02–34.21 s | 7.60–7.97 s | 14.38–18.46 s | 31–53 s |

- **NFS.** Expansion was 22.5–23.2 s faster in every round, and its edge
  pass took 14.4–18.5 s, against 36.5–39.8 s. The appends took 31–53 s of
  worker time, all of it writing, against 5,179–5,750 s, of which opening
  files took 4,988–5,551 s. The path-info loads spent 2.5–2.8 s per worker
  reading, against 4.5–5.2 s, now that they read through the handle the
  appends wrote with rather than a new open. Opening the 128 files at the
  start took 0.05–1.2 s. Closing them took 7.0–7.1 s on their own threads,
  and expansion waited 0.01–0.04 s for the last of them.
- **With the opens gone, the NFS pass waits on reads.** Its block reads took
  715–820 s of worker time, against 107–112 s, and handing path records to
  their writers 316–381 s, against 105–181 s: the same bytes, in less than
  half the time.
- **Local storage.** At 64 threads on the shared host, and at 192 on the
  node's NVMe, expansion took as long as before: the difference was −0.5,
  −0.2 and +0.9 s in the three rounds on the shared host, and under 0.2 s on
  NVMe. At 192 threads on the shared host it was faster in every round, by
  0.8–3.6 s, in both the path-info loads and the edge pass, though the opens
  had taken only 2.1–2.3 s of worker time there; what else changed is not
  measured.
- **Memory.** Each round's peak moved by −0.5 to +0.6 GiB between the two
  builds, and local contraction still set it.
- **Graph.** Full builds at 64 threads on the shared host gave the same
  graph as 3.1.0 and develop: all 185,222,150 strand-normalized unitigs
  matched, uncolored and colored, and the colored build had develop's
  34,512,347 distinct color sets. Every timed run reported the same
  334,784,448 path-info edge records, with none unresolved. Under CI's
  descriptor limits on Linux, a hard limit of 256 left 223 descriptors free,
  one short of the 224 needed, so each append opened its file, and a hard
  limit of 384 kept the files open; both built the expected graph.

### Path records written back while expanding

Expansion's edges go to path-record writers, one file per local-unitig
bucket: 952 files at 192 threads on the node, 512 at 64 threads on the
shared host. A writer holds a 1 MiB buffer of records, and records wait in
small per-worker buffers before that, so on the 15 Gbp pangenome at k = 63,
4.1–4.4 GB of the 5.4 GB of path records reached the files during the edge
passes, a buffer at a time, and the rest after the last partition. On NFS,
closing a file sends the server what the file still holds in dirty pages,
and waits for it. The kernel writes dirty pages back by itself only once
they are 30 s old or past `vm.dirty_background_ratio` of memory, about
100 GB on the node. So the closes after the last partition sent most of the
5.4 GB at once, over the mount's single NFSv3 connection, on which a 4.3 GB
`dd` ran at 0.66–0.73 GB/s.

On a network filesystem under Linux, a thread now asks the kernel to start
writing each 1 MiB buffer back as its writer flushes it (`sync_file_range`
with `SYNC_FILE_RANGE_WRITE`), so the transfer runs during the edge passes.
It keeps at most 32 MiB in flight, waiting for the oldest range before it
starts another, since the pass's reads share the connection. It stops before
the writers close their files, which then send only what came last.
`CF3_RS_EARLY_WRITEBACK=on` or `off` overrides the choice. The log, whose
second line is printed either way:

```text
cuttlefish: expansion starts writing its path records back as it writes them, at most 32 MiB in flight: the work directory is on a network filesystem (nfs)
cuttlefish: expansion wrote out and closed its 952 path-record file(s) in 1.236s
cuttlefish: path-record writeback started for 3946 range(s), 4137.7 MB, while expanding; waited 1.228s to keep within the window; 0 range(s), 0.0 MB, left to the closes; 0 call(s) refused
```

One build ran with the writeback off and on, in three interleaved rounds on
the node at 192 threads with the work directory on NFS, alternating which
went first. Each run stopped once the path-info map, the phase after
expansion, completed.

| Writeback | Expansion | Closing path-record files | Path-info load | Edge pass | Path-info map |
| --- | ---: | ---: | ---: | ---: | ---: |
| off | 26.53–30.64 s | 5.07–5.59 s | 7.51–7.60 s | 11.01–16.04 s | 40.62–42.92 s |
| on | 23.00–34.13 s | 1.24–2.61 s | 8.07–11.19 s | 11.05–19.76 s | 37.44–38.53 s |

- **The closes after the last partition** took 2.7–4.4 s less in every
  round. The thread had started 3,946–3,951 ranges, 4.1 GB, with none left,
  and waited 1.2–3.2 s in all on ranges in flight. What remained for the
  closes was the 1.2–1.4 GB still in the workers' buffers and the writers'
  partial ones, written and sent at the end.
- **The path-info map** took 2.1–5.5 s less in every round. It read 7.4–7.9
  GB from the server, against 9.6–10.0 GB: the client kept more of the path
  records in its cache when they went out a buffer at a time than when the
  closes sent them in one burst. Why is not measured.
- **The path-info loads** took 0.6–3.6 s longer in every round, reading
  partitions' path-info files over the connection the writeback shares.
- **Expansion** as a whole moved by −3.5, +6.1 and −6.2 s in the three
  rounds, while its edge pass ranged from 11.0 to 19.8 s between runs.
  Expansion and the map together took 9.0 and 8.2 s less in two rounds, and
  2.0 s more in the round whose edge pass was slowest.
- **Local storage.** Without the override, the writeback runs only on a
  network filesystem. Forced on at 64 threads on the shared host's SSD, it
  started 4,160–4,171 ranges, 4.4 GB, and the writers then closed their
  files in 0.15–0.17 s; timings with it on and off were not compared there.
- **Memory.** Local contraction, which ends before expansion starts the
  writeback, still set every run's peak, at 49.6–49.8 GiB; within a round,
  the run with the writeback on peaked 0.07–0.24 GiB higher in that phase.
- **Graph.** Full builds with the writeback forced on, at 64 threads on the
  shared host, gave the same graph as 3.1.0: all 185,222,150
  strand-normalized unitigs matched, uncolored and colored, and the colored
  build had develop's 34,512,347 distinct color sets. Under CI's descriptor
  limits on Linux, every case built the expected graph with the writeback
  forced on and with it off.

### Coordinate buckets closed in parallel and written back early

The path-info map, the phase after expansion, writes each maximal unitig's
coordinates and labels into 1,024 buckets, each with a file for the
coordinates, one for the labels and, in colored builds, one for the colors:
10.0–10.1 GB in an uncolored build of the 15 Gbp pangenome at k = 63. It then
finished the buckets one after another. Each closed its files, which on NFS
waits for a file's dirty pages to reach the server, then reopened its
coordinate file to write two counts into the header, and closed it again. On
the node at 192 threads, with the work directory on NFS, the map read and
wrote for its first 13–15 s, then spent 20–27 s doing neither.

The map now finishes its buckets on its mapping threads, which take them in
turn, and writes the header's counts through the coordinate file's open
handle, so each file closes once. A stream opened again after an eviction
seeks to its end rather than appending, since the header is written in
place and Linux ignores the offset of a write to a file opened for
appending.

On a network filesystem under Linux, the early writeback that expansion's
path records use also covers the buckets. After each batch it takes, a
writer hands each of its files' newly written stretch, once it reaches
1 MiB, to the writeback thread, which keeps at most 32 MiB in flight and
stops before the writers close their files. It runs only when every writer
stays open, as the map's plan arranges. `CF3_RS_EARLY_WRITEBACK` now
overrides the choice for both, and `CF3_RS_MCOORD_WRITEBACK=on` or `off` for
the buckets alone, ahead of it. The log, whose second line is printed either
way:

```text
cuttlefish: path-info map starts writing its coordinate buckets back as it writes them, at most 32 MiB in flight: the work directory is on a network filesystem (nfs)
cuttlefish: path-info map wrote out and closed its 1024 coordinate bucket(s) on 192 thread(s) in 9.201s
cuttlefish: coordinate-bucket writeback started for 1438 range(s), 1634.9 MB, while mapping; waited 1.426s to keep within the window; 6687 range(s), 7581.0 MB, left to the closes; 0 call(s) refused
```

or, if some writers cannot stay open, "path-info map leaves its coordinate
buckets to their closes: only … of their … writers can stay open".

The node's NFS was not available at first, so these runs used an NFS mount
on the shared host itself. The kernel's NFS server exported a folder on one
of the host's SSDs, ext4, with `sync`, and the host mounted it over the
loopback interface with the node's mount options: NFSv3 over one TCP
connection, 1 MiB reads and writes, `hard`. Three builds ran as full builds
in two interleaved rounds at 192 threads, with the work directory on the
mount and the order reversed in the second round: the build before this
change, this change with the buckets' writeback turned off
(`CF3_RS_MCOORD_WRITEBACK=off`), and this change as it is. The input stayed
on the host's SSD, read into the page cache first. Before each run the host
had a 1-minute load under 16, with other users under 4 cores; during the
runs other users took 3.3–3.4 cores on average.

| Buckets | Map | Closing the buckets | Full build |
| --- | ---: | ---: | ---: |
| finished one after another | 37.36–38.41 s | — | 220.34–223.28 s |
| closed in parallel, writeback off | 14.16–14.70 s | 10.93–11.34 s | 199.97–200.72 s |
| closed in parallel, writeback on | 13.00–13.25 s | 9.04–9.20 s | 197.94–199.07 s |

- **The mount reproduces the node's slow map.** Before this change, the map
  wrote its 10.0 GB into the page cache in 3.5–3.7 s, then finished the
  buckets one after another for 34.0–34.8 s, at 0.3 cores. Its 37.4–38.4 s
  fall within the 37.4–43.7 s it took on the node's NFS, against 3.6–3.8 s
  on the shared host's SSD at 64 threads.
- **Closed in parallel,** the 1,024 buckets took 10.9–11.3 s on 192 threads,
  sending about 10 GB at about 0.9 GB/s, twice what one stream reached: a
  4 GiB `dd` into the mount, then `sync`, ran at 420 MB/s. The map took 23.2
  and 23.7 s less in the two rounds, and full builds 23.3 and 19.6 s less.
- **The writeback** started 1.6–1.7 GB of ranges while the map wrote, and
  left 7.5–7.6 GB to the closes, which then took 9.0–9.2 s. Its thread
  waited 1.4–1.5 s in all on ranges in flight; the writers do not wait for
  it, but the map's writing took 4.1–4.5 s, against 3.3–3.7 s with the
  writeback off. The map took 0.9 and 1.7 s less than with the writeback
  off, and full builds 0.9 and 2.8 s less. No call was refused.
- **The mount differs from the node's NFS on the server's side.** The client
  side is the same: the mount options above, and background writeback
  thresholds far above the map's 10 GB, so dirty pages wait for a close or
  the 30 s expiry. The server ran on the host, writing to one SSD and
  sharing the build's cores and memory, and took 2.5–2.7 cores on average.
  One stream reached 420 MB/s, against 0.66–0.84 GB/s on the node's NFS. The
  client kept what it had written in its cache and read only 0.9–1.4 GB back
  from the server in a whole build, where the map alone read 6.7–10.0 GB
  back from the node's. So the map wrote for 3.3–4.5 s here, against
  10.4–16.0 s on the node.
- **Elsewhere the builds took as long.** The reduce, the phase after the
  map, took 34.9–36.8 s in all three, and local contraction set every run's
  peak memory, at 45.2–46.1 GiB.
- **Local storage.** On the shared host's SSD at 64 threads, the map took
  3.6–3.7 s, as before, and its buckets closed in 0.06–0.07 s, with the
  writeback forced on and by default.
- **Graph.** Every build on the mount wrote 185,222,150 unitigs, and the
  first with the writeback on matched 3.1.0's graph: all 185,222,150
  strand-normalized unitigs. Full builds with the writeback forced on, at 64
  threads on the shared host's SSD, gave the same graph as 3.1.0, uncolored
  and colored, and the colored build had develop's 34,512,347 distinct color
  sets. Under CI's descriptor limits on Linux, builds by default and with
  either writeback forced on gave the expected graph, though their small
  input writes no coordinate bucket.

Once the node's NFS was back, the same three builds ran there as full
builds, in two rounds at 192 threads with the order reversed in the second,
the work directory on NFS and the input on the node's SSD, read into the
page cache first. The node ran nothing else. Before the runs, a 4 GiB `dd`
onto the node's NFS, then `sync`, ran at 0.84 GB/s, and a 1 GiB one before
each run at 0.65–0.85 GB/s.

| Buckets | Map | Closing the buckets | Full build |
| --- | ---: | ---: | ---: |
| finished one after another | 38.60–43.72 s | — | 192.45–193.85 s |
| closed in parallel, writeback off | 18.37–20.07 s | 8.15–9.05 s | 162.28–166.19 s |
| closed in parallel, writeback on | 18.69–19.23 s | 5.94–7.24 s | 157.86–160.32 s |

- **Before this change**, the map read and wrote for 10.8–16.0 s, then
  finished the buckets one after another for 27.8–27.9 s, at 0.1–0.2 cores.
- **Closed in parallel,** the buckets took 8.2–9.0 s, and the map 25.4 and
  18.5 s less in the two rounds.
- **The writeback** started 1.8–2.8 GB of ranges while the map wrote, and
  left 6.4–7.5 GB to the closes, which then took 5.9–7.2 s; its thread
  waited 4.7–5.2 s in all on ranges in flight. But the map's writing took
  12.3–12.8 s, against 10.4–11.1 s with the writeback off, so the map took
  as long: 0.3 s more and 0.8 s less in the two rounds. In every build the
  map read 13.0 GB, 6.7–7.7 GB of it from the server, over the connection
  the writeback shares; whether that slowed its writing is not measured.
- **Full builds** took 34.6 and 33.5 s less than before this change in the
  two rounds: 25.0 and 19.4 s in the map, 4.2 and 0.8 s in the reduce after
  it, and 5.3 and 13.5 s in the phases before the map, which the change does
  not touch and which took 115.7–130.0 s across the six builds. The map and
  the reduce together took 41.3–43.1 s, against 63.2–70.5 s before this
  change and 41.7–45.9 s with the writeback off.
- **Memory and graph.** Local contraction set every run's peak, at
  49.1–50.0 GiB, and every build wrote 185,222,150 unitigs.

### Left as it was

- **The compressed diagonal's walk** stays on one thread, since each chain
  resolves from its end. It took 1.2–1.6 s on the shared host and 1.1–1.3 s
  on the node, a little longer than develop's 1.1–1.2 s and 0.9–1.2 s; why
  is not measured.
- **The meta-vertex writer** still encodes each record as it writes it.
  Encoding a partition's records in parallel first, so that the writer only
  wrote, was tried against this change in interleaved rounds on both hosts.
  The writer's busy time fell by 0.4–1.2 s, but contraction spent 0.4–0.5 s
  encoding, and on local storage it took 0.02–0.54 s longer in every round.
  On NFS it waited 1.3–2.5 s for the writer, against 3.0–5.0 s, but took 4.1
  and 4.8 s less in two rounds and 3.4 s more in the third, while its column
  scan varied by 7.5 s between runs. The writer's time is its writes: 4.3 GB
  into one file per partition, at 0.6–0.75 GB/s on the shared host's SSD.
- **Partitions are still expanded one after another.** A partition's
  path-info load and its compressed diagonal's walk finish before its edges
  start, and took 6.2–6.4 s of expansion's 13.5–14.3 s at 64 threads on the
  shared host. Loading the next partition beside the current one's edges
  would need a second table, of 470 MB at k = 63.
- **The path records still buffered after the last partition**, 1.2–1.4 GB
  at 192 threads, are written and their files closed then, which took
  1.2–2.6 s on NFS with the writeback and under 0.2 s on local storage.
- **The path-info map** of an uncolored build took 18.7–19.2 s on the
  node's NFS and 13.0–13.2 s on the NFS mount, at 192 threads, of which
  closing its buckets took 5.9–7.2 s and 9.0–9.2 s: the closes sent the
  6.4–7.6 GB the writeback had not started. On the node it also read
  7.3–7.7 GB back from the server as it wrote. On the shared host's SSD at
  64 threads it took 3.6–3.7 s.
- **The path-info reduce**, the phase after the map, took 22.6–23.8 s on the
  node's NFS and 34.9–36.8 s on the NFS mount, at 192 threads, against
  13.9–15.0 s on the shared host's SSD at 64 threads. Its workers finished
  in 12.5–13.4 s on the node and 13.6–14.7 s on the mount, and closing its
  handle on the output file then took 10.1–10.4 s and 20.2–23.1 s, with no
  reads or writes and at most one core busy: on NFS that close sends the
  server the 12.3 GB of FASTA the workers had just written, and waits. On
  the SSD it took no measurable time.
- **Discontinuity contraction** still writes the edges it appends under the
  block's lock.
