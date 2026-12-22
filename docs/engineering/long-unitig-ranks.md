# Long maximal unitigs: 24-bit path ranks

A maximal unitig made of more than 65,536 local unitigs failed the build, in
colored and uncolored builds alike. The position of a local unitig along its
maximal unitig, its *rank*, was 16 bits wide in the records that carry it from
expansion to the reducer. It now has 24 bits. Both records keep their sizes.

## The failure

The build exited with status 1 after "discontinuity graph contracted", once
the expansion table was set up:

```text
malformed stitched coordinate bucket: <output>.cf3rs.stitch-coords.cpp-expansion/P_e/NNNNN.000.scb
```

A single random sequence at k = 31, with the default minimizer length of 12,
built at 650 kbp and failed at 700 kbp. At 1 Mbp a build failed at k = 21 and
passed at k = 63. A 51 MB file of 34 random records, 17 of them 0.2–5 Mbp,
failed too. Colored builds of the 700 kbp sequence and of the 34-record file
failed the same way.

## Cause

Expansion gives every local unitig the path id of its maximal unitig and its
rank along it. It writes these as edge path-info records (`P_e/*.scb`). The
map phase turns them into materialized coordinate records. The reducer then
sorts each path's records by rank and joins their labels. Ranks run from 0,
so a path of N local unitigs has ranks up to N − 1. Both records gave the rank
16 bits, as the C++ `weight_t` does. For a rank past 65,535, the path-info
writer returned the generic malformed-bucket error and named the shard it was
writing. 3.0 had a 64-bit rank in a 24-byte path-info record, so there the
materialized record's `u16::try_from(rank).expect(..)` panicked instead, while
materializing coordinates. 3.0.3 aborts that way on the 700 kbp sequence,
colored or not. 3.1.0 narrowed the path-info record to 16 bytes with a 16-bit
rank, which moved the failure to expansion.

Local unitigs end at discontinuity k-mers, which follow minimizer changes.
Their count per base therefore depends on k and the minimizer length l, not on
the input. At k = 31 and l = 12 there is about one per 10 bases: the 700 kbp
sequence has 69,930. With l = k − 1 nearly every k-mer is one. A larger k has
fewer, longer local unitigs, which is why k = 63 passed.

Contraction stores some edge weights in 16 bits as well. Those weights count
the local unitigs between neighbouring vertices that are still uncontracted.
Full path lengths go only into meta-vertex path info (30 bits at k ≤ 31, 64
at k > 31) and the expansion table. Vertices fall into 128 partitions by hash,
so the largest such weight is a gap between consecutive vertices of the last
partition. That gap averages 128 local unitigs, and any one gap has a chance
of about e^−514 of reaching 65,536. These weights are checked, so an overflow
would panic rather than corrupt the output.

## The record layouts

Edge path-info record, 16 bytes, little-endian:

| bytes | before (`CF3SCB3`) | now (`CF3SCB4`) |
| --- | --- | --- |
| 0–7 | path id | path id |
| 8–11 | local unitig index | local unitig index |
| 12–15 | rank (u16), flags (u8), a zero byte | `rank << 2 \| cycle << 1 \| reverse` (u32) |

Materialized coordinate record: 24 bytes in memory and in colored shards, and
18 bytes in uncolored shards, which drop the color index and count:

| field | before (`CF3MCB4`, `CF3MCU1`) | now (`CF3MCB5`, `CF3MCU2`) |
| --- | --- | --- |
| `rank_low` (u16) | rank | rank bits 0–15 |
| `flags` bits 0–1 | reverse, cycle | reverse, cycle |
| `flags` bits 2–7 | label offset bits 32–37 | label offset bits 32–37 |
| `flags` bits 8–15 | label offset bits 38–45 | rank bits 16–23 |

A rank above 2^24 − 1 = 16,777,215 is refused in two places. The path-info
writer refuses it at expansion, the first point where a path's ranks are known.
The materialized record refuses it again, because phantom records reach the map
phase without a path-info record. The message names the shard and says a
maximal unitig is too long.

## The limits

- **Rank: 24 bits**, 16,777,216 local unitigs in one maximal unitig. That is
  a unitig of about 170 Mbp at k = 31 and l = 12, and about 16.8 Mbp with
  l = k − 1. The path-info record has room for 30 bits. The materialized record
  sets the limit.
- **Label offset: 38 bits** (it was 46), counted in bytes of 2-bit labels within
  one coordinate bucket. That is 256 GiB of labels, about 1.1 trillion bases. A
  bucket is reduced in memory, so a bucket at this limit would put 256 GiB of
  labels, and its records besides, into one reducer's memory. For scale, the
  issue #63 experiment forced a colored 10,000-Salmonella build into a single
  bucket. Its 11.6 GB of labels, at one byte per base then, are 2.9 GB packed,
  about 1% of the new limit. The default fanout makes buckets hundreds of times
  smaller.

Widening the record to 32 bytes would have lifted both limits. Issue #63 kept
it at 24 bytes because the reducer holds a whole bucket's records in memory.
The same trade-off applies here.

## Correctness

- Unit tests round-trip path-info records at ranks 65,536, 69,930 and
  16,777,215, with every flag combination. They check that larger ranks and
  corrupt rank fields are refused, and that the writer's error names the shard.
  Materialized records round-trip in both the native and narrow layouts, at
  offsets across the 32- and 38-bit boundaries and ranks across the 16- and
  24-bit ones. Rebasing an offset keeps the rank.
- `path_ranks_past_16_bits_assemble_in_order` reduces one path of 70,000
  shuffled members back to its sequence.
- The compatibility test `unitig_longer_than_a_16_bit_rank_builds_whole` builds
  a random 72 kbp sequence at k = 21 and l = 20, about 72,000 local unitigs. It
  checks for exactly that sequence as one unitig, colored and uncolored. It
  failed with the error above before the fix. It takes about 2 s in a debug
  build.
- With the fix, these random inputs each come out as one unitig of exactly the
  input sequence: 650 kbp, 700 kbp and 1 Mbp at k = 31 (1 Mbp at 2, 4 and 8
  threads), and 1 Mbp at k = 63. Colored builds give the same result at 700 kbp
  (4 threads) and 1 Mbp (8 threads). The 34-record file gives 34 unitigs, its
  records, colored and uncolored.
- At k = 21 the 1 Mbp sequence gives 7 unitigs. That is correct: three of its
  21-mers repeat. The output has each of its 999,977 distinct canonical 21-mers
  exactly once, and no unitig end extends. It also matches the debug global
  contractor (`CF3_RS_DEBUG_GLOBAL_CONTRACTOR=1`), uncolored at 4 threads and
  colored at 1.
- With `--min-len 30` at k = 31, a random 16.5 Mbp sequence (16,498,948 local
  unitigs) builds as one unitig in 7.7 s at 8 threads, with 1.5 GB peak RSS. A
  17 Mbp one stops at expansion after 6.2 s with "a maximal unitig is too long:
  local unitig rank 16802483 exceeds the 24-bit maximum 16777215".
- `cargo test --workspace` passes, as do `cargo fmt --all --check` and
  `cargo clippy --workspace --all-targets -- -D warnings` on Rust 1.100.1.
  Clippy and `cargo check` also pass for `aarch64-unknown-linux-musl`.

## Performance

Measured on an Apple M4 Pro (12 cores, 48 GB, macOS). Baseline: `develop` at
76a155f. Both were built in release mode.

The materialized-record benchmark from issue #63 writes, loads, sorts and
assembles 2,000,000 records. The table gives medians of 7 interleaved pairs,
in seconds:

| mode | phase | develop | fix | change |
| --- | --- | ---: | ---: | ---: |
| uncolored | write | 0.0608 | 0.0611 | +0.5% |
| uncolored | load | 0.0168 | 0.0167 | −0.9% |
| uncolored | sort | 0.0540 | 0.0552 | +2.2% |
| uncolored | assemble | 0.2251 | 0.2159 | −4.1% |
| colored | write | 0.0675 | 0.0677 | +0.3% |
| colored | load | 0.0228 | 0.0227 | −0.5% |
| colored | sort | 0.0539 | 0.0549 | +1.9% |
| colored | assemble | 0.2686 | 0.2714 | +1.0% |

The sort is the one consistent difference, about 1 ms per 2 million records. It
comes from rebuilding the rank from two fields in the sort key. Write and load
are unchanged. Assembly varies by several percent from run to run in both.

End to end, both binaries built two synthetic inputs that `develop` can
handle, at k = 31 and 8 threads:

- *pan*: a random 4 Mbp genome and 24 copies of it with independent SNPs at
  0.3%, 101 MB in all, giving 754,750 unitigs;
- *long*: 200 random records of 250 kbp, each a unitig of about 25,000 local
  unitigs.

Compared as sorted canonical labels, the two binaries' outputs were identical.
The table gives medians of 5 interleaved pairs after a warm-up of each, in
seconds:

| input | mode | develop | fix | change |
| --- | --- | ---: | ---: | ---: |
| pan | uncolored | 2.97 | 2.97 | 0.0% |
| pan | colored | 3.51 | 3.52 | +0.3% |
| long | uncolored | 3.20 | 3.26 | +1.9% |
| long | colored | 3.57 | 3.54 | −0.8% |

Each set of five spread over 0.07–0.94 s, more than any of these differences.

## Reproduction

```sh
python3 -c 'import random,sys; n=int(float(sys.argv[1])); s=random.Random(7).randbytes(n).translate(bytes(b"ACGT"[i&3] for i in range(256))); open("one.fa","wb").write(b">r1\n"+s+b"\n")' 7e5
mkdir -p w
cuttlefish build --ref --seq one.fa --kmer-len 31 --threads 4 --work-dir w --output w/graph
cargo test -p cuttlefish-rs --lib -- materialized stitched_path_info path_ranks
cargo test -p cuttlefish-rs-compat-tests --test primitives unitig_longer_than_a_16_bit_rank_builds_whole
cargo test --release -p cuttlefish-rs --lib benchmark_materialized_coordinate_round_trip -- --ignored --nocapture --test-threads=1
```
