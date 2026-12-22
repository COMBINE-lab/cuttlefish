//! Weak-super-k-mer partitioning and bucket emission.
//!
//! The production partitioner dynamically schedules size-sorted inputs, scans
//! packed rolling windows, and drains worker-local 128-subgraph atlas chunks to
//! [`crate::buckets`]. Graph IDs are stable across colored and uncolored paths.

use crate::buckets::{BucketEmitStats, SharedBucketEmitter, SharedBucketSink};
use crate::dna::{ascii_base_bits, valid_ascii_base_bits};
use crate::hash::wyhash_u64;
use crate::input::{
    BorrowedSequenceFragment, InputError, InputLayout, ReadProgress, RecordChunk,
    expand_input_paths, parse_fragments,
};
use crate::params::{BuildParams, ParamError};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

const PARTITION_FRAGMENT_BATCH: usize = 16 * 1024;
const PARTITION_BATCH_BASES: usize = 8 * 1024 * 1024;

/// Fragment-batch geometry for the streamed partitioner.
///
/// Batches are deliberately much smaller than [`PARTITION_BATCH_BASES`] so that
/// a bounded pool keeps every worker fed without holding gigabytes in flight.
const STREAM_BATCH_BASES: usize = 1024 * 1024;
const STREAM_BATCH_FRAGMENTS: usize = 8 * 1024;
/// Upper bound on the bytes held by the streamed partitioner's batch pool.
const STREAM_POOL_BYTES: usize = 256 * 1024 * 1024;

#[derive(Debug, Clone, PartialEq, Eq)]
/// A weak super-k-mer assigned to one local subgraph.
///
/// `offset` and `len` address a fragment supplied to [`partition_fragment`].
pub struct WeakSuperKmer {
    pub graph_id: usize,
    pub offset: usize,
    pub len: usize,
    pub source_id: Option<u32>,
    pub left_discontinuous: bool,
    pub right_discontinuous: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
/// Aggregate parser and weak-super-k-mer partitioning counts.
pub struct PartitionStats {
    pub input_files: usize,
    pub records: u64,
    pub fragments: u64,
    pub fragment_bases: u64,
    pub weak_superkmers: u64,
    pub weak_superkmer_bases: u64,
    pub graph_histogram: Vec<u64>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
/// Partition counts, external bucket manifest, and phase timings.
pub struct PartitionEmissionStats {
    pub partition: PartitionStats,
    pub buckets: BucketEmitStats,
    pub parse_elapsed: Duration,
    pub worker_elapsed: Duration,
    pub bucket_flush_elapsed: Duration,
    pub bucket_flushes: u64,
    pub bucket_finish_elapsed: Duration,
}

struct PartitionWorkerOutput {
    stats: PartitionStats,
    elapsed: Duration,
}

struct PartitionFragmentBatch {
    fragments: Vec<PartitionBatchFragment>,
    bases: Vec<u8>,
}

struct PartitionBatchFragment {
    source_id: u32,
    offset: usize,
    len: usize,
}

impl PartitionStats {
    pub fn new(graph_count: usize) -> Self {
        Self {
            input_files: 0,
            records: 0,
            fragments: 0,
            fragment_bases: 0,
            weak_superkmers: 0,
            weak_superkmer_bases: 0,
            graph_histogram: vec![0; graph_count],
        }
    }

    #[inline]
    pub fn non_empty_graphs(&self) -> usize {
        self.graph_histogram
            .iter()
            .filter(|&&count| count > 0)
            .count()
    }

    #[inline]
    pub fn max_graph_superkmers(&self) -> u64 {
        self.graph_histogram.iter().copied().max().unwrap_or(0)
    }

    fn merge_from(&mut self, other: &Self) {
        self.input_files += other.input_files;
        self.records += other.records;
        self.fragments += other.fragments;
        self.fragment_bases += other.fragment_bases;
        self.weak_superkmers += other.weak_superkmers;
        self.weak_superkmer_bases += other.weak_superkmer_bases;
        for (dst, src) in self
            .graph_histogram
            .iter_mut()
            .zip(other.graph_histogram.iter())
        {
            *dst += *src;
        }
    }
}

pub fn emit_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
) -> Result<PartitionEmissionStats, PartitionRunError> {
    params.validate()?;

    let paths = expand_input_paths(params)?;
    if params.color {
        // Colored vertices retain their previous source in a packed 21-bit
        // field. Reject an oversized source set here, with the input count in
        // hand, rather than letting a contraction worker trip an assertion.
        if paths.len() > crate::state::MAX_SOURCE_ID as usize {
            return Err(PartitionRunError::TooManySources);
        }
        return emit_colored_weak_superkmer_buckets::<K>(params, graph_count, &paths);
    }
    emit_uncolored_windowed_weak_superkmer_buckets::<K>(params, graph_count, &paths)
}

/// Returns the reader count for the streamed partitioner, or `None` when
/// file-level parallelism already fills the requested worker count.
///
/// Reference workloads present thousands of sources, so one whole file per
/// worker saturates the machine with no batch copy at all. Read workloads
/// present a handful of very large files, where that mapping leaves nearly
/// every core idle; those inputs are streamed instead.
fn streamed_reader_count(params: &BuildParams, files: usize) -> Option<usize> {
    if std::env::var_os("CF3_RS_DIRECT_PARTITION").is_some() {
        return None;
    }
    // `usize::MAX` asks for the memory bound only, dropping the input-file clamp
    // that the direct path needs because it maps one whole file per worker.
    let workers = params.partition_workers(usize::MAX);
    if files == 0 || files >= workers {
        return None;
    }
    Some(files)
}

fn emit_uncolored_windowed_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
) -> Result<PartitionEmissionStats, PartitionRunError> {
    if let Some(readers) = streamed_reader_count(params, paths.len()) {
        return emit_uncolored_chunked_or_streamed_weak_superkmer_buckets::<K>(
            params,
            graph_count,
            paths,
            readers,
            chunked_partition_plan(params, paths),
        );
    }
    emit_uncolored_direct_weak_superkmer_buckets::<K>(params, graph_count, paths)
}

/// Runs the chunked partitioner when there is a plan for it, and the streamed
/// one when there is not or when the input cannot be split after all.
fn emit_uncolored_chunked_or_streamed_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
    readers: usize,
    plan: Option<Vec<PartitionItem>>,
) -> Result<PartitionEmissionStats, PartitionRunError> {
    if let Some(items) = plan {
        match emit_uncolored_chunked_weak_superkmer_buckets::<K>(params, graph_count, paths, &items)
        {
            Ok(emission) => return Ok(emission),
            Err(ChunkedPartitionError::Unsplittable(reason)) => eprintln!(
                "cuttlefish: could not split the input at record boundaries ({reason}); reading each file whole instead"
            ),
            Err(ChunkedPartitionError::Failed(error)) => return Err(error),
            // A worker stops only when another fails, so this is not expected.
            Err(ChunkedPartitionError::Stopped) => {
                return Err(PartitionError::WorkerDisconnected.into());
            }
        }
    }
    emit_uncolored_streamed_weak_superkmer_buckets::<K>(params, graph_count, paths, readers)
}

/// How many pieces per worker the chunked partitioner aims to cut its input
/// into, so that every worker starts on a piece of its own.
const CHUNKS_PER_WORKER: u64 = 4;
/// Pieces are at least this long, so finding their record boundaries costs
/// nothing to speak of, and at most the larger bound, so that a huge input
/// still comes in pieces small enough to share out.
const MIN_CHUNK_BYTES: u64 = 8 * 1024 * 1024;
const MAX_CHUNK_BYTES: u64 = 256 * 1024 * 1024;

/// What one worker of the chunked partitioner parses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PartitionItem {
    /// An input file, read whole by one worker.
    Whole { file: usize, len: u64 },
    /// A piece of an input file split at record boundaries.
    Chunk { file: usize, chunk: RecordChunk },
}

impl PartitionItem {
    fn file(&self) -> usize {
        match *self {
            Self::Whole { file, .. } | Self::Chunk { file, .. } => file,
        }
    }

    fn len(&self) -> u64 {
        match *self {
            Self::Whole { len, .. } => len,
            Self::Chunk { chunk, .. } => chunk.end - chunk.start,
        }
    }
}

/// The chunked partitioner's plan for these inputs, or `None` when it should
/// not run. `CF3_RS_UNCHUNKED_PARTITION` turns it off, and
/// `CF3_RS_PARTITION_CHUNK_BYTES` sets the piece size, both for measurement.
fn chunked_partition_plan(params: &BuildParams, paths: &[PathBuf]) -> Option<Vec<PartitionItem>> {
    if std::env::var_os("CF3_RS_UNCHUNKED_PARTITION").is_some() {
        return None;
    }
    let chunk_bytes = std::env::var("CF3_RS_PARTITION_CHUNK_BYTES")
        .ok()
        .and_then(|value| value.parse().ok());
    plan_chunked_partition(paths, params.partition_workers(usize::MAX), chunk_bytes)
}

/// Splits uncompressed FASTA and FASTQ files into pieces at record
/// boundaries, so that one large file keeps every worker busy, and lists the
/// other inputs whole, largest first.
///
/// Returns `None` when an input needs the streamed reader: a pipe, or
/// compressed input large enough to be decoded in parallel.
fn plan_chunked_partition(
    paths: &[PathBuf],
    workers: usize,
    chunk_bytes: Option<u64>,
) -> Option<Vec<PartitionItem>> {
    let layouts = paths
        .iter()
        .map(|path| crate::input::input_layout(path))
        .collect::<Vec<_>>();
    if layouts.contains(&InputLayout::Streamed) {
        return None;
    }
    let record_bytes: u64 = layouts
        .iter()
        .map(|layout| match *layout {
            InputLayout::Records {
                first_record, len, ..
            } => len.saturating_sub(first_record),
            _ => 0,
        })
        .sum();
    let chunk_bytes = chunk_bytes.unwrap_or_else(|| {
        (record_bytes / (workers as u64 * CHUNKS_PER_WORKER).max(1))
            .clamp(MIN_CHUNK_BYTES, MAX_CHUNK_BYTES)
    });
    let mut items = Vec::new();
    for (file, layout) in layouts.into_iter().enumerate() {
        match layout {
            InputLayout::Records {
                format,
                first_record,
                len,
            } => match crate::input::split_records(format, first_record, len, chunk_bytes) {
                Some(chunks) => {
                    items.extend(
                        chunks
                            .into_iter()
                            .map(|chunk| PartitionItem::Chunk { file, chunk }),
                    );
                }
                None => items.push(PartitionItem::Whole { file, len }),
            },
            InputLayout::Whole { len } => items.push(PartitionItem::Whole { file, len }),
            InputLayout::Streamed => return None,
        }
    }
    items.sort_by_key(|item| std::cmp::Reverse(item.len()));
    Some(items)
}

/// Why the chunked partitioner stopped.
#[derive(Debug)]
enum ChunkedPartitionError {
    /// A piece of an input failed to parse, so the input is read whole
    /// instead, which reproduces the serial parser's result or its error.
    Unsplittable(String),
    /// Another worker failed first.
    Stopped,
    /// A failure that reading the input whole would not mend.
    Failed(PartitionRunError),
}

impl ChunkedPartitionError {
    /// Which of two failures to report: the cause rather than its echoes.
    fn rank(&self) -> u8 {
        match self {
            Self::Stopped => 0,
            Self::Unsplittable(_) => 1,
            Self::Failed(_) => 2,
        }
    }
}

impl From<PartitionRunError> for ChunkedPartitionError {
    fn from(value: PartitionRunError) -> Self {
        Self::Failed(value)
    }
}

impl From<crate::buckets::BucketError> for ChunkedPartitionError {
    fn from(value: crate::buckets::BucketError) -> Self {
        Self::Failed(value.into())
    }
}

/// What one worker of the chunked partitioner did.
struct ChunkedWorkerOutput {
    stats: PartitionStats,
    buckets: SharedBucketEmitter,
    records: u64,
    whole_files: usize,
    parse_elapsed: Duration,
    scan_elapsed: Duration,
    handed_over: u64,
    scanned_in_place: u64,
}

/// One worker of the chunked partitioner: the batch it fills from what it
/// parses, and the buckets it packs into.
struct ChunkedWorker<'a, const K: usize> {
    params: &'a BuildParams,
    graph_count: usize,
    pool: &'a BatchPool,
    buckets: SharedBucketEmitter,
    stats: PartitionStats,
    batch: PartitionFragmentBatch,
    scan_elapsed: Duration,
    handed_over: u64,
    scanned_in_place: u64,
}

impl<const K: usize> ChunkedWorker<'_, K> {
    /// Takes items until they run out, scanning first whatever the other
    /// workers have handed over, and then helps with what is still handed
    /// over until every item is done.
    fn run(
        mut self,
        paths: &[PathBuf],
        items: &[PartitionItem],
        next_item: &AtomicUsize,
        progress: &Arc<ReadProgress>,
    ) -> Result<ChunkedWorkerOutput, ChunkedPartitionError> {
        let mut records = 0u64;
        let mut whole_files = 0usize;
        let mut parse_elapsed = Duration::ZERO;
        loop {
            if let Some(batch) = self.pool.try_take_ready() {
                self.scan_handed_over(batch)?;
                continue;
            }
            if self.pool.is_failed() {
                return Err(ChunkedPartitionError::Stopped);
            }
            let Some(&item) = items.get(next_item.fetch_add(1, Ordering::Relaxed)) else {
                // Every item is taken: scan what the others hand over until
                // the last of them is done.
                match self.pool.take_ready() {
                    Some(batch) => self.scan_handed_over(batch)?,
                    None if self.pool.is_failed() => return Err(ChunkedPartitionError::Stopped),
                    None => break,
                }
                continue;
            };
            let path = &paths[item.file()];
            let source_id =
                u32::try_from(item.file() + 1).map_err(|_| PartitionRunError::TooManySources)?;
            let started = Instant::now();
            let scanned_before = self.scan_elapsed;
            let parsed = match item {
                PartitionItem::Whole { .. } => {
                    crate::input::parse_fragments_borrowed_with_registry(
                        path,
                        source_id,
                        K + 1,
                        1,
                        None,
                        None,
                        Some(progress),
                        |fragment| self.push(fragment),
                    )
                }
                PartitionItem::Chunk { chunk, .. } => crate::input::parse_record_chunk(
                    path,
                    chunk,
                    source_id,
                    K + 1,
                    Some(progress),
                    |fragment| self.push(fragment),
                ),
            };
            // What the item produced goes on before a failure is judged, as
            // in the streamed partitioner, so a skipped input keeps it.
            let handed = self.hand_over();
            self.pool.reader_done();
            parse_elapsed += started
                .elapsed()
                .saturating_sub(self.scan_elapsed - scanned_before);
            match parsed {
                Ok(parsed) => {
                    records += parsed;
                    if matches!(item, PartitionItem::Whole { .. }) {
                        whole_files += 1;
                    }
                }
                Err(error) => self.parse_failure(item, path, error)?,
            }
            handed.map_err(|error| self.emission_failure(error))?;
        }
        Ok(ChunkedWorkerOutput {
            stats: self.stats,
            buckets: self.buckets,
            records,
            whole_files,
            parse_elapsed,
            scan_elapsed: self.scan_elapsed,
            handed_over: self.handed_over,
            scanned_in_place: self.scanned_in_place,
        })
    }

    /// Adds a fragment to the batch, which goes on once it is full.
    fn push(&mut self, fragment: BorrowedSequenceFragment<'_>) -> Result<(), InputError> {
        self.batch.push(fragment);
        if self.batch.is_full() {
            self.hand_over()?;
        }
        Ok(())
    }

    /// Hands the batch to whichever worker is free when a spare buffer allows,
    /// and otherwise scans it here: when every buffer is taken, every worker
    /// is busy.
    fn hand_over(&mut self) -> Result<(), InputError> {
        if self.pool.is_failed() {
            return Err(InputError::Partition(PartitionError::WorkerDisconnected));
        }
        if self.batch.fragments.is_empty() {
            return Ok(());
        }
        match self.pool.try_take_free() {
            Some(spare) => {
                self.pool.publish(std::mem::replace(&mut self.batch, spare));
                self.handed_over += 1;
            }
            None => {
                let started = Instant::now();
                let scanned = scan_fragment_batch::<K>(
                    self.params,
                    self.graph_count,
                    &self.batch,
                    &mut self.buckets,
                    &mut self.stats,
                );
                self.scan_elapsed += started.elapsed();
                self.scanned_in_place += 1;
                self.batch.clear_and_shrink();
                scanned?;
            }
        }
        Ok(())
    }

    /// Scans a batch another worker handed over, and gives the buffer back.
    fn scan_handed_over(
        &mut self,
        batch: PartitionFragmentBatch,
    ) -> Result<(), ChunkedPartitionError> {
        let started = Instant::now();
        let scanned = scan_fragment_batch::<K>(
            self.params,
            self.graph_count,
            &batch,
            &mut self.buckets,
            &mut self.stats,
        );
        self.scan_elapsed += started.elapsed();
        let mut batch = batch;
        batch.clear_and_shrink();
        self.pool.release(batch);
        scanned.map_err(|error| self.emission_failure(error))
    }

    /// Judges an error from scanning or handing over.
    fn emission_failure(&self, error: InputError) -> ChunkedPartitionError {
        match error {
            InputError::Partition(PartitionError::WorkerDisconnected) if self.pool.is_failed() => {
                ChunkedPartitionError::Stopped
            }
            error => ChunkedPartitionError::Failed(error.into()),
        }
    }

    /// Judges an error from parsing an item: an input that cannot be read is
    /// skipped or reported as the streamed partitioner would, and a piece
    /// that cannot be parsed sends the whole run back to that partitioner.
    fn parse_failure(
        &self,
        item: PartitionItem,
        path: &Path,
        error: InputError,
    ) -> Result<(), ChunkedPartitionError> {
        match error {
            InputError::Partition(_) | InputError::Bucket(_) => Err(self.emission_failure(error)),
            error => match item {
                PartitionItem::Whole { .. } => {
                    handle_source_failure(self.params, path, error).map_err(Into::into)
                }
                PartitionItem::Chunk { chunk, .. } => {
                    Err(ChunkedPartitionError::Unsplittable(format!(
                        "{}, in the piece from byte {}: {error}",
                        path.display(),
                        chunk.start
                    )))
                }
            },
        }
    }
}

/// Runs the minimizer scan and bucket packing over one batch of fragments.
fn scan_fragment_batch<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    batch: &PartitionFragmentBatch,
    buckets: &mut SharedBucketEmitter,
    stats: &mut PartitionStats,
) -> Result<(), InputError> {
    for fragment in &batch.fragments {
        let seq = &batch.bases[fragment.offset..fragment.offset + fragment.len];
        emit_fragment_seq_weak_superkmer_buckets::<K, InputError>(
            params,
            graph_count,
            fragment.source_id,
            seq,
            buckets,
            stats,
        )?;
    }
    Ok(())
}

/// Partitions plain input with every worker both parsing and scanning.
///
/// The work is the pieces and whole files of `items`. Each worker parses an
/// item into batches of fragments and scans them itself while every other
/// worker is busy, so with many pieces this is the direct partitioner. When
/// some workers run out of items, the others hand them full batches through
/// the pool instead, so the last items are still scanned by every worker, as
/// in the streamed partitioner. A record free of ambiguity codes is a single
/// fragment, which one worker scans in either partitioner, so the longest
/// record bounds the phase from below. No thread is set aside for
/// decompression, which plain input does not need.
fn emit_uncolored_chunked_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
    items: &[PartitionItem],
) -> Result<PartitionEmissionStats, ChunkedPartitionError> {
    let sink = SharedBucketSink::create(params, graph_count)?;
    let workers = params.partition_workers(usize::MAX);
    // Each worker fills a batch of its own; the spare ones let it hand a full
    // batch to a worker with nothing to parse.
    let spares = workers.min(STREAM_POOL_BYTES / STREAM_BATCH_BASES);
    let mut split_files = items
        .iter()
        .filter(|item| matches!(item, PartitionItem::Chunk { .. }))
        .map(PartitionItem::file)
        .collect::<Vec<_>>();
    let chunks = split_files.len();
    split_files.sort_unstable();
    split_files.dedup();
    eprintln!(
        "cuttlefish: uncolored partition splitting {} plain file(s) into {chunks} piece(s) and reading {} whole, across {workers} worker(s), {spares} spare batch buffer(s)",
        split_files.len(),
        items.len() - chunks,
    );
    let pool = BatchPool::new(spares, items.len());
    let next_item = AtomicUsize::new(0);
    let sizes = input_sizes(paths);

    let started = Instant::now();
    let (progress, reporter) = report_progress(&sizes);
    let outcome = std::thread::scope(|scope| {
        let handles = (0..workers)
            .map(|_| {
                let worker = ChunkedWorker::<K> {
                    params,
                    graph_count,
                    pool: &pool,
                    buckets: sink.deferred_uncolored_emitter(),
                    stats: PartitionStats::new(graph_count),
                    batch: PartitionFragmentBatch::with_capacity(
                        STREAM_BATCH_FRAGMENTS,
                        STREAM_BATCH_BASES,
                    ),
                    scan_elapsed: Duration::ZERO,
                    handed_over: 0,
                    scanned_in_place: 0,
                };
                let (pool, next_item, progress) = (&pool, &next_item, &progress);
                scope.spawn(move || {
                    let result = worker.run(paths, items, next_item, progress);
                    if result.is_err() {
                        pool.fail();
                    }
                    result
                })
            })
            .collect::<Vec<_>>();
        let mut outputs = Vec::with_capacity(workers);
        let mut failure: Option<ChunkedPartitionError> = None;
        for handle in handles {
            let error = match handle.join() {
                Ok(Ok(output)) => {
                    outputs.push(output);
                    continue;
                }
                Ok(Err(error)) => error,
                Err(_) => ChunkedPartitionError::Failed(PartitionRunError::WorkerPanic),
            };
            if failure
                .as_ref()
                .is_none_or(|worst| error.rank() > worst.rank())
            {
                failure = Some(error);
            }
        }
        match failure {
            None => Ok(outputs),
            Some(failure) => Err(failure),
        }
    });
    drop(reporter);
    let outputs = outcome?;

    let mut stats = PartitionStats::new(graph_count);
    stats.input_files = split_files.len();
    let mut worker_elapsed = Duration::ZERO;
    let (mut parse_seconds, mut handed_over, mut scanned_in_place) = (0.0, 0, 0);
    let mut emitters = Vec::with_capacity(outputs.len());
    for output in outputs {
        stats.records += output.records;
        stats.input_files += output.whole_files;
        stats.merge_from(&output.stats);
        worker_elapsed += output.scan_elapsed;
        parse_seconds += output.parse_elapsed.as_secs_f64();
        handed_over += output.handed_over;
        scanned_in_place += output.scanned_in_place;
        emitters.push(output.buckets);
    }
    let parse_elapsed = started.elapsed();
    eprintln!(
        "cuttlefish: chunked partition detail: parse {parse_seconds:.3}s (worker-seconds), {handed_over} batch(es) handed to another worker, {scanned_in_place} scanned where filled"
    );
    sink.flush_uncolored_emitters(emitters)?;

    let (bucket_flushes, bucket_flush_elapsed) = sink.flush_stats();
    let bucket_finish_started = Instant::now();
    let bucket_stats = sink.finish()?;
    let bucket_finish_elapsed = bucket_finish_started.elapsed();
    populate_emitted_graph_histogram(&mut stats, &bucket_stats)?;
    Ok(PartitionEmissionStats {
        partition: stats,
        buckets: bucket_stats,
        parse_elapsed,
        worker_elapsed,
        bucket_flush_elapsed,
        bucket_flushes,
        bucket_finish_elapsed,
    })
}

/// Parks sharding workers above the thread broker's consumer target.
///
/// The broker owns no threads; this gate is the [`thread_broker::Consumer`]
/// actuation surface. Workers check in between batches, so a shrink settles
/// within one batch (~1 MiB of bases) and a parked worker costs one condvar
/// wait. The target never drops below one, so the pool always drains.
struct ShardingGate {
    target: std::sync::Mutex<usize>,
    changed: std::sync::Condvar,
    live: AtomicUsize,
    meter: thread_broker::BusyMeter,
}

impl ShardingGate {
    fn new(workers: usize) -> Self {
        Self {
            target: std::sync::Mutex::new(workers),
            changed: std::sync::Condvar::new(),
            live: AtomicUsize::new(workers),
            meter: thread_broker::BusyMeter::new(),
        }
    }

    /// Blocks while `worker_id` is outside the admitted range.
    fn wait_admitted(&self, worker_id: usize) {
        let mut target = self.target.lock().unwrap_or_else(|p| p.into_inner());
        if worker_id < *target {
            return;
        }
        self.live.fetch_sub(1, Ordering::Relaxed);
        while worker_id >= *target {
            target = self.changed.wait(target).unwrap_or_else(|p| p.into_inner());
        }
        self.live.fetch_add(1, Ordering::Relaxed);
    }

    fn set_target(&self, n: usize, ceiling: usize) {
        let mut target = self.target.lock().unwrap_or_else(|p| p.into_inner());
        *target = n.clamp(1, ceiling);
        self.changed.notify_all();
    }

    /// Admits everyone so parked workers can observe shutdown and exit.
    fn release_all(&self, ceiling: usize) {
        self.set_target(ceiling, ceiling.max(1));
    }
}

/// Releases the gate on every exit path.
///
/// `std::thread::scope` joins its threads even when the closure returns early
/// through `?`, so a parked worker must be woken by drop rather than by
/// straight-line code -- an errored reader otherwise deadlocks the implicit
/// join. Found the hard way: the unreadable-input test hung exactly there.
struct ShardingGateRelease<'a> {
    gate: &'a ShardingGate,
    ceiling: usize,
}

impl Drop for ShardingGateRelease<'_> {
    fn drop(&mut self) {
        self.gate.release_all(self.ceiling);
    }
}

struct ShardingConsumer {
    gate: Arc<ShardingGate>,
    ceiling: usize,
}

impl thread_broker::Consumer for ShardingConsumer {
    fn set_threads(&self, n: usize) -> Result<(), thread_broker::ResizeError> {
        self.gate.set_target(n, self.ceiling);
        Ok(())
    }

    fn live_threads(&self) -> usize {
        self.gate.live.load(Ordering::Relaxed)
    }

    fn work(&self) -> thread_broker::Work {
        self.gate.meter.work()
    }
}

/// The registry of live rapidgzip decoders, viewed as one producer pool.
struct InflateProducer {
    registry: Arc<crate::input::InflateRegistry>,
}

impl thread_broker::Producer for InflateProducer {
    fn set_limit(&self, n: usize) -> Result<(), thread_broker::ResizeError> {
        self.registry.set_aggregate_limit(n);
        Ok(())
    }

    fn limit(&self) -> usize {
        self.registry.aggregate_limit()
    }

    fn active_slots(&self) -> usize {
        self.registry.sum_stats(|stats| stats.busy_workers)
    }

    fn auxiliary_threads(&self) -> usize {
        self.registry.sum_stats(|stats| stats.auxiliary_threads)
    }

    fn pressure(&self) -> thread_broker::ProducerPressure {
        use rapidgzip_core::DecoderPressure;
        let pressures = self.registry.pressures();
        if pressures.is_empty() {
            // No decoder is open: nothing to grow, and the consumer may well
            // be starving on plain uncompressed input.
            return thread_broker::ProducerPressure::SourceBound;
        }
        if pressures
            .iter()
            .any(|p| matches!(p, DecoderPressure::DecoderBound { .. }))
        {
            thread_broker::ProducerPressure::Starved
        } else {
            thread_broker::ProducerPressure::Satisfied
        }
    }

    fn work(&self) -> thread_broker::Work {
        let (busy_nanos, items) = self.registry.cumulative_work();
        thread_broker::Work { busy_nanos, items }
    }
}

/// Whether to run the closed-loop thread broker over the decompress/shard
/// split (evaluation opt-in).
///
/// Off by default after measurement: on this 256-core host the static split's
/// deliberate oversubscription -- every sharding worker plus lazily-spawned
/// decode workers, with blocking as the balancer -- beat every split the
/// broker chose, and one run in three misconverged to a decode-starved 255/1.
/// See docs/engineering/performance-record.md, "A closed-loop split evaluated".
fn dynamic_inflate_split_diagnostic() -> bool {
    static DYNAMIC_SPLIT: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *DYNAMIC_SPLIT.get_or_init(|| std::env::var_os("CF3_RS_DYNAMIC_INFLATE_SPLIT").is_some())
}

/// Streams fragment batches from per-file readers to a full pool of workers.
///
/// Decompression and record assembly stay on the reader threads while every
/// requested worker runs the minimizer scan and bucket packing, mirroring the
/// C++ partitioner's chunk queue. Uncolored emission has no source ordering
/// requirement, so batches may be consumed in any order.
fn emit_uncolored_streamed_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
    readers: usize,
) -> Result<PartitionEmissionStats, PartitionRunError> {
    let sink = SharedBucketSink::create(params, graph_count)?;
    let mut stats = PartitionStats::new(graph_count);
    let mut worker_elapsed = Duration::ZERO;
    // The user's thread budget caps *total* concurrency: reader threads,
    // sharding workers, and decode slots together must not exceed it. Decode
    // gets half the post-reader budget -- read-mode partitioning measured
    // decode-heavy -- and the shared DecoderPool makes that half one
    // aggregate ceiling: decoders spawn lazily against it, rapidgzip's
    // per-stream calibration trims what each file uses, and an early
    // finisher's capacity flows to the laggards instead of being stranded by
    // a per-reader division. When the (opt-in) broker is active this is only
    // the opening split.
    let budget = params.partition_workers(usize::MAX);
    let inflate_workers = (budget.saturating_sub(readers) / 2).max(1);
    let workers = budget
        .saturating_sub(readers)
        .saturating_sub(inflate_workers)
        .max(1);
    let buffers = (2 * (workers + readers)).min(STREAM_POOL_BYTES / STREAM_BATCH_BASES);
    eprintln!(
        "cuttlefish: uncolored partition streaming {readers} reader(s) into {workers} worker(s), pooled inflate budget {inflate_workers}, {buffers} batch buffer(s)"
    );
    let inflate_pool = rapidgzip_core::DecoderPool::builder()
        .workers(inflate_workers)
        .build()
        .ok();
    // The registry is the broker's control seam, and its even per-decoder
    // share is a hard cap: rapidgzip clamps both a decoder's local limit and
    // the demand it publishes to the shared pool, so with N files open no
    // decoder can exceed 1/N of the budget even while its peers idle, and the
    // share only recomputes when a file closes. The pool's own demand-driven
    // arbitration already moves capacity at task granularity, so the cap is
    // attached only when the broker diagnostic that re-issues it is running;
    // otherwise the DecoderPool is the sole aggregate ceiling, as on the
    // colored path.
    let registry = dynamic_inflate_split_diagnostic()
        .then(|| Arc::new(crate::input::InflateRegistry::new(inflate_workers)));
    let gate = Arc::new(ShardingGate::new(workers));
    let broker = registry.as_ref().and_then(|registry| {
        thread_broker::ThreadBroker::builder(
            ShardingConsumer {
                gate: Arc::clone(&gate),
                ceiling: workers,
            },
            InflateProducer {
                registry: Arc::clone(registry),
            },
        )
        .budget(workers)
        .initial_producer_slots(inflate_workers * readers)
        .min_consumer_threads(1)
        .min_producer_slots(1)
        .build()
        .map_err(|error| eprintln!("cuttlefish: thread broker disabled: {error}"))
        .ok()
        .and_then(|broker| {
            broker
                .start()
                .map_err(|error| eprintln!("cuttlefish: thread broker failed to start: {error}"))
                .ok()
        })
    });
    let pool = BatchPool::new(buffers, readers);
    let next_source = AtomicUsize::new(0);
    // Each size is read once, for both the order and the progress total.
    let sizes = input_sizes(paths);
    let mut work_order = (0..paths.len()).collect::<Vec<_>>();
    work_order.sort_unstable_by_key(|&offset| std::cmp::Reverse(sizes[offset].unwrap_or(0)));

    let started = Instant::now();
    let (progress, reporter) = report_progress(&sizes);
    let mut emitters = Vec::with_capacity(workers);
    std::thread::scope(|scope| {
        let _gate_release = ShardingGateRelease {
            gate: &gate,
            ceiling: workers,
        };
        let mut worker_handles = Vec::with_capacity(workers);
        for worker_id in 0..workers {
            let sink = Arc::clone(&sink);
            let pool = &pool;
            let gate = &gate;
            worker_handles.push(scope.spawn(move || {
                let mut worker_stats = PartitionStats::new(graph_count);
                let mut elapsed = Duration::ZERO;
                let mut buckets = sink.deferred_uncolored_emitter();
                let result = (|| -> Result<(), PartitionRunError> {
                    loop {
                        gate.wait_admitted(worker_id);
                        let Some(batch) = pool.take_ready() else {
                            break;
                        };
                        let fragment_started = Instant::now();
                        // Constructed after the blocking take, so pool waits
                        // land between timers and are not charged as work.
                        let mut busy = gate.meter.timer();
                        let outcome = (|| -> Result<(), PartitionRunError> {
                            for fragment in &batch.fragments {
                                let seq =
                                    &batch.bases[fragment.offset..fragment.offset + fragment.len];
                                emit_fragment_seq_weak_superkmer_buckets::<K, PartitionRunError>(
                                    params,
                                    graph_count,
                                    fragment.source_id,
                                    seq,
                                    &mut buckets,
                                    &mut worker_stats,
                                )?;
                                busy.tick();
                            }
                            Ok(())
                        })();
                        drop(busy);
                        elapsed += fragment_started.elapsed();
                        pool.release(batch);
                        outcome?;
                    }
                    Ok(())
                })();
                if result.is_err() {
                    pool.fail();
                }
                result.map(|()| {
                    (
                        PartitionWorkerOutput {
                            stats: worker_stats,
                            elapsed,
                        },
                        buckets,
                    )
                })
            }));
        }

        let mut reader_handles = Vec::with_capacity(readers);
        for _ in 0..readers {
            let pool = &pool;
            let next_source = &next_source;
            let work_order = &work_order;
            let registry = &registry;
            let inflate_pool = &inflate_pool;
            let progress = &progress;
            reader_handles.push(scope.spawn(move || {
                let result = (|| -> Result<(u64, usize), PartitionRunError> {
                    let mut records = 0u64;
                    let mut input_files = 0usize;
                    loop {
                        let order_idx = next_source.fetch_add(1, Ordering::Relaxed);
                        let Some(&offset) = work_order.get(order_idx) else {
                            break;
                        };
                        let source_id = u32::try_from(offset + 1)
                            .map_err(|_| PartitionRunError::TooManySources)?;
                        let mut batch = pool.take_free().ok_or(PartitionRunError::Partition(
                            PartitionError::WorkerDisconnected,
                        ))?;
                        let parsed = crate::input::parse_fragments_borrowed_with_registry(
                            &paths[offset],
                            source_id,
                            K + 1,
                            inflate_workers,
                            inflate_pool.as_ref(),
                            registry.as_ref(),
                            Some(progress),
                            |fragment| {
                                batch.push(fragment);
                                if batch.is_full() {
                                    let replacement = pool.take_free().ok_or(
                                        InputError::Partition(PartitionError::WorkerDisconnected),
                                    )?;
                                    pool.publish(std::mem::replace(&mut batch, replacement));
                                }
                                Ok(())
                            },
                        );
                        // Publish whatever this source produced before deciding
                        // how to treat a failure, so no buffer is leaked.
                        if batch.fragments.is_empty() {
                            pool.release(batch);
                        } else {
                            pool.publish(batch);
                        }
                        match parsed {
                            Ok(parsed) => {
                                records += parsed;
                                input_files += 1;
                            }
                            Err(error) => {
                                handle_source_failure(params, &paths[offset], error)?;
                            }
                        }
                    }
                    Ok((records, input_files))
                })();
                pool.reader_done();
                if result.is_err() {
                    pool.fail();
                }
                result
            }));
        }

        for handle in reader_handles {
            let (records, input_files) = handle
                .join()
                .map_err(|_| PartitionRunError::WorkerPanic)??;
            stats.records += records;
            stats.input_files += input_files;
        }
        // Input is exhausted: admit every parked worker so it can observe the
        // drained pool and exit.
        gate.release_all(workers);
        for handle in worker_handles {
            let (output, buckets) = handle
                .join()
                .map_err(|_| PartitionRunError::WorkerPanic)??;
            worker_elapsed += output.elapsed;
            stats.merge_from(&output.stats);
            emitters.push(buckets);
        }
        Ok::<(), PartitionRunError>(())
    })?;
    drop(reporter);
    if let (Some(running), Some(registry)) = (broker, registry.as_ref()) {
        let consumer_work = gate.meter.work();
        let (producer_nanos, producer_bytes) = registry.cumulative_work();
        match running.finish() {
            Ok(report) => {
                eprintln!(
                    "cuttlefish: thread broker settled at {} shard worker(s) / {} inflate slot(s){}",
                    report.final_consumer_threads,
                    report.final_producer_limit,
                    report
                        .time_to_converge
                        .map_or_else(String::new, |t| format!(" after {:.1}s", t.as_secs_f64())),
                );
                eprintln!(
                    "cuttlefish: thread broker detail: consumer busy {:.1}s / {} item(s), producer busy {:.1}s / {} byte(s), shard trajectory {:?}, inflate trajectory {:?}",
                    consumer_work.busy_nanos as f64 / 1e9,
                    consumer_work.items,
                    producer_nanos as f64 / 1e9,
                    producer_bytes,
                    report.consumer_trajectory,
                    report.producer_trajectory,
                );
            }
            Err(error) => eprintln!("cuttlefish: thread broker: {error}"),
        }
    }
    let parse_elapsed = started.elapsed();
    sink.flush_uncolored_emitters(emitters)?;

    let (bucket_flushes, bucket_flush_elapsed) = sink.flush_stats();
    let bucket_finish_started = Instant::now();
    let bucket_stats = sink.finish()?;
    let bucket_finish_elapsed = bucket_finish_started.elapsed();
    populate_emitted_graph_histogram(&mut stats, &bucket_stats)?;
    Ok(PartitionEmissionStats {
        partition: stats,
        buckets: bucket_stats,
        parse_elapsed,
        worker_elapsed,
        bucket_flush_elapsed,
        bucket_flushes,
        bucket_finish_elapsed,
    })
}

fn emit_uncolored_direct_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
) -> Result<PartitionEmissionStats, PartitionRunError> {
    let sink = SharedBucketSink::create(params, graph_count)?;
    let mut stats = PartitionStats::new(graph_count);
    let mut worker_elapsed = Duration::ZERO;
    let mut parse_elapsed = Duration::ZERO;

    {
        let (source_start, window) = (0, paths);
        let started = Instant::now();
        // Each size is read once, for both the order and the progress total.
        let sizes = input_sizes(window);
        let mut work_order = (0..window.len()).collect::<Vec<_>>();
        work_order.sort_unstable_by_key(|&offset| std::cmp::Reverse(sizes[offset].unwrap_or(0)));
        let next_source = AtomicUsize::new(0);
        let workers = params.partition_workers(window.len());
        eprintln!("cuttlefish: uncolored partition using {workers} worker(s)");
        let mut emitters = Vec::with_capacity(workers);
        let (progress, reporter) = report_progress(&sizes);

        std::thread::scope(|scope| {
            let mut handles = Vec::with_capacity(workers);
            for _ in 0..workers {
                let sink = Arc::clone(&sink);
                let next_source = &next_source;
                let work_order = &work_order;
                let progress = &progress;
                handles.push(scope.spawn(move || {
                    let mut worker_stats = PartitionStats::new(graph_count);
                    let mut elapsed = Duration::ZERO;
                    let mut records = 0u64;
                    let mut input_files = 0usize;
                    let mut buckets = sink.deferred_uncolored_emitter();
                    loop {
                        let order_idx = next_source.fetch_add(1, Ordering::Relaxed);
                        let Some(&offset) = work_order.get(order_idx) else {
                            break;
                        };
                        let source_id = u32::try_from(source_start + offset + 1)
                            .map_err(|_| PartitionRunError::TooManySources)?;
                        match crate::input::parse_fragments_borrowed_with_registry(
                            &window[offset],
                            source_id,
                            K + 1,
                            1,
                            None,
                            None,
                            Some(progress),
                            |fragment| {
                                let fragment_started = Instant::now();
                                emit_fragment_seq_weak_superkmer_buckets::<K, InputError>(
                                    params,
                                    graph_count,
                                    fragment.source_id,
                                    fragment.seq,
                                    &mut buckets,
                                    &mut worker_stats,
                                )?;
                                elapsed += fragment_started.elapsed();
                                Ok(())
                            },
                        ) {
                            Ok(parsed) => {
                                records += parsed;
                                input_files += 1;
                            }
                            Err(error) => {
                                handle_source_failure(params, &window[offset], error)?;
                            }
                        }
                    }
                    Ok::<_, PartitionRunError>((
                        records,
                        input_files,
                        PartitionWorkerOutput {
                            stats: worker_stats,
                            elapsed,
                        },
                        buckets,
                    ))
                }));
            }
            for handle in handles {
                let (records, input_files, output, buckets) = handle
                    .join()
                    .map_err(|_| PartitionRunError::WorkerPanic)??;
                stats.records += records;
                stats.input_files += input_files;
                worker_elapsed += output.elapsed;
                stats.merge_from(&output.stats);
                emitters.push(buckets);
            }
            Ok::<_, PartitionRunError>(())
        })?;
        drop(reporter);
        parse_elapsed += started.elapsed();
        sink.flush_uncolored_emitters(emitters)?;
    }

    let (bucket_flushes, bucket_flush_elapsed) = sink.flush_stats();
    let bucket_finish_started = Instant::now();
    let bucket_stats = sink.finish()?;
    let bucket_finish_elapsed = bucket_finish_started.elapsed();
    populate_emitted_graph_histogram(&mut stats, &bucket_stats)?;
    Ok(PartitionEmissionStats {
        partition: stats,
        buckets: bucket_stats,
        parse_elapsed,
        worker_elapsed,
        bucket_flush_elapsed,
        bucket_flushes,
        bucket_finish_elapsed,
    })
}

/// Default retained-record budget per colored source window. It binds only
/// after a source has been handed over mid-way (a source too large to stage
/// whole); otherwise colored buckets are written as they fill and nothing is
/// retained, so no window closes before the end of the input.
const DEFAULT_COLOR_WINDOW_BYTES: u64 = 12 * 1024 * 1024 * 1024;

fn color_window_bytes(params: &BuildParams) -> u64 {
    if let Some(bytes) = std::env::var("CF3_RS_COLOR_WINDOW_BYTES")
        .ok()
        .and_then(|value| value.parse().ok())
    {
        return bytes;
    }
    // Under an explicit memory budget the window takes a fixed share of it;
    // otherwise the default assumes a machine sized for the corpus.
    match params.max_memory_gb {
        Some(gb) => ((gb as u64) * 1024 * 1024 * 1024 / 6)
            .clamp(1024 * 1024 * 1024, DEFAULT_COLOR_WINDOW_BYTES),
        None => DEFAULT_COLOR_WINDOW_BYTES,
    }
}

/// Releases waiting workers when one exits early through `?` -- the same
/// scope-join deadlock the sharding gate's drop guard prevents.
struct ColorWindowFailGuard<'a> {
    gate: &'a ColorWindowGate,
    armed: bool,
}

impl Drop for ColorWindowFailGuard<'_> {
    fn drop(&mut self) {
        if self.armed {
            self.gate.fail();
        }
    }
}

/// What a colored partition worker should do next.
enum ColorWindowStep {
    /// Parse and scan this source offset.
    Assign(usize),
    /// The window closed: drain local pendings and rendezvous. The bounds are
    /// inclusive source *offsets* of the window.
    Drain {
        first: usize,
        last: usize,
    },
    Done,
}

/// Source-window scheduler for the colored partitioner.
///
/// Sources are assigned in ascending id order; when the sink's retained bytes
/// cross the window budget, assignment stops, every worker drains its local
/// pendings and rendezvouses, and the last arriver flushes the window
/// (`flush_colored_window`), regrouping any source that was handed over
/// mid-way. Color-class hashes need each source's records together in a
/// bucket, not in any order. Workers hand over whole sources, so buckets are
/// normally written as they fill and retain nothing; the window only closes
/// early after a mid-source hand-over, which is when its regrouping matters.
struct ColorWindowGate {
    state: std::sync::Mutex<ColorWindowState>,
    changed: std::sync::Condvar,
    workers: usize,
    budget: u64,
}

struct ColorWindowState {
    next_source: usize,
    total: usize,
    window_first: usize,
    draining_through: Option<usize>,
    arrived: usize,
    epoch: u64,
    failed: bool,
}

impl ColorWindowGate {
    fn new(total: usize, workers: usize, budget: u64) -> Self {
        Self {
            state: std::sync::Mutex::new(ColorWindowState {
                next_source: 0,
                total,
                window_first: 0,
                draining_through: None,
                arrived: 0,
                epoch: 0,
                failed: false,
            }),
            changed: std::sync::Condvar::new(),
            workers,
            budget: budget.max(1),
        }
    }

    fn next(&self, sink: &SharedBucketSink) -> ColorWindowStep {
        let mut state = self.state.lock().unwrap_or_else(|p| p.into_inner());
        if state.failed {
            return ColorWindowStep::Done;
        }
        if let Some(last) = state.draining_through {
            return ColorWindowStep::Drain {
                first: state.window_first,
                last,
            };
        }
        if state.next_source == state.total {
            if state.window_first == state.total {
                return ColorWindowStep::Done;
            }
            let last = state.total - 1;
            state.draining_through = Some(last);
            self.changed.notify_all();
            return ColorWindowStep::Drain {
                first: state.window_first,
                last,
            };
        }
        if sink.colored_staged_bytes() >= self.budget && state.next_source > state.window_first {
            let last = state.next_source - 1;
            state.draining_through = Some(last);
            self.changed.notify_all();
            return ColorWindowStep::Drain {
                first: state.window_first,
                last,
            };
        }
        let offset = state.next_source;
        state.next_source += 1;
        ColorWindowStep::Assign(offset)
    }

    /// Rendezvous after draining. Returns `true` for the one worker that must
    /// run the window flush and then call [`Self::release`]; everyone else
    /// blocks here until the epoch advances.
    fn arrive(&self) -> bool {
        let mut state = self.state.lock().unwrap_or_else(|p| p.into_inner());
        state.arrived += 1;
        if state.arrived == self.workers {
            return true;
        }
        let epoch = state.epoch;
        while state.epoch == epoch && !state.failed {
            state = self.changed.wait(state).unwrap_or_else(|p| p.into_inner());
        }
        false
    }

    fn release(&self, flushed_through: usize) {
        let mut state = self.state.lock().unwrap_or_else(|p| p.into_inner());
        state.window_first = flushed_through + 1;
        state.draining_through = None;
        state.arrived = 0;
        state.epoch += 1;
        self.changed.notify_all();
    }

    fn fail(&self) {
        let mut state = self.state.lock().unwrap_or_else(|p| p.into_inner());
        state.failed = true;
        self.changed.notify_all();
    }
}

fn emit_colored_weak_superkmer_buckets<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    paths: &[PathBuf],
) -> Result<PartitionEmissionStats, PartitionRunError> {
    let sink = SharedBucketSink::create(params, graph_count)?;
    let mut stats = PartitionStats::new(graph_count);
    let mut worker_elapsed = Duration::ZERO;
    let mut parse_elapsed = Duration::ZERO;

    // Sources are processed in ascending id order. Each worker owns a whole
    // source and hands its records over at source boundaries, so every bucket
    // holds each source as one run and the color-class hash is exact; see
    // `ColorWindowGate` for the mid-source fallback.
    {
        let (source_start, window) = (0, paths);
        let parse_started = Instant::now();
        let parse_only_nanos = std::sync::atomic::AtomicU64::new(0);
        let source_drain_nanos = std::sync::atomic::AtomicU64::new(0);
        let barrier_wait_nanos = std::sync::atomic::AtomicU64::new(0);
        let window_flush_nanos = std::sync::atomic::AtomicU64::new(0);
        let window_count = std::sync::atomic::AtomicU64::new(0);
        let workers = params.partition_workers(window.len());
        let gate = ColorWindowGate::new(window.len(), workers, color_window_bytes(params));
        // A worker owns a whole source, which is what keeps each source's
        // records grouped in the buckets. Decompression inside one file has
        // no ordering stake, but the thread budget caps *total* concurrency,
        // so the decode pool gets exactly what the sharding workers leave:
        // few large sources leave most of the budget to decode; many small
        // sources leave none, and stay on the serial decoder regardless via
        // the compressed-size threshold.
        let inflate_workers = params.threads.max(1).saturating_sub(workers).max(1);
        let inflate_pool = (params.threads.max(1) > workers)
            .then(|| {
                rapidgzip_core::DecoderPool::builder()
                    .workers(inflate_workers)
                    .build()
                    .ok()
            })
            .flatten();
        eprintln!(
            "cuttlefish: colored partition using {workers} worker(s), pooled inflate budget {}",
            if inflate_pool.is_some() {
                inflate_workers
            } else {
                0
            },
        );
        let mut emitters = Vec::with_capacity(workers);
        let (progress, reporter) = report_progress(&input_sizes(window));
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for _ in 0..workers {
                let sink = Arc::clone(&sink);
                let gate = &gate;
                let parse_only_nanos = &parse_only_nanos;
                let source_drain_nanos = &source_drain_nanos;
                let barrier_wait_nanos = &barrier_wait_nanos;
                let window_flush_nanos = &window_flush_nanos;
                let window_count = &window_count;
                let inflate_pool = &inflate_pool;
                let progress = &progress;
                handles.push(scope.spawn(move || {
                    let mut worker_stats = PartitionStats::new(graph_count);
                    let mut elapsed = Duration::ZERO;
                    let mut parse_call_elapsed = Duration::ZERO;
                    let mut drain_elapsed = Duration::ZERO;
                    let mut input_files = 0usize;
                    let mut records = 0u64;
                    let mut buckets = sink.emitter();
                    let mut fail_guard = ColorWindowFailGuard { gate, armed: true };
                    loop {
                        let offset = match gate.next(&sink) {
                            ColorWindowStep::Assign(offset) => offset,
                            ColorWindowStep::Drain { first, last } => {
                                let drain_started = Instant::now();
                                buckets.flush_colored_worker_all()?;
                                source_drain_nanos.fetch_add(
                                    drain_started.elapsed().as_nanos() as u64,
                                    Ordering::Relaxed,
                                );
                                let wait_started = Instant::now();
                                if gate.arrive() {
                                    let flush_started = Instant::now();
                                    let flush_result = sink.flush_colored_window(
                                        u32::try_from(source_start + first + 1)
                                            .map_err(|_| PartitionRunError::TooManySources)?,
                                        u32::try_from(source_start + last + 1)
                                            .map_err(|_| PartitionRunError::TooManySources)?,
                                    );
                                    window_flush_nanos.fetch_add(
                                        flush_started.elapsed().as_nanos() as u64,
                                        Ordering::Relaxed,
                                    );
                                    window_count.fetch_add(1, Ordering::Relaxed);
                                    gate.release(last);
                                    flush_result?;
                                } else {
                                    barrier_wait_nanos.fetch_add(
                                        wait_started.elapsed().as_nanos() as u64,
                                        Ordering::Relaxed,
                                    );
                                }
                                continue;
                            }
                            ColorWindowStep::Done => break,
                        };
                        let source_id = u32::try_from(source_start + offset + 1)
                            .map_err(|_| PartitionRunError::TooManySources)?;
                        let parse_call_started = Instant::now();
                        match crate::input::parse_fragments_borrowed_with_registry(
                            &window[offset],
                            source_id,
                            K + 1,
                            inflate_workers,
                            inflate_pool.as_ref(),
                            None,
                            Some(progress),
                            |fragment| {
                                let started = Instant::now();
                                emit_fragment_seq_weak_superkmer_buckets::<K, InputError>(
                                    params,
                                    graph_count,
                                    fragment.source_id,
                                    fragment.seq,
                                    &mut buckets,
                                    &mut worker_stats,
                                )?;
                                elapsed += started.elapsed();
                                Ok(())
                            },
                        ) {
                            Ok(parsed) => {
                                records += parsed;
                                input_files += 1;
                            }
                            Err(error) => {
                                handle_source_failure(params, &window[offset], error)?;
                            }
                        }
                        parse_call_elapsed += parse_call_started.elapsed();
                        let drain_started = Instant::now();
                        buckets.flush_colored_worker_if_required()?;
                        drain_elapsed += drain_started.elapsed();
                    }
                    fail_guard.armed = false;
                    // The parse call interleaves decompression, record
                    // assembly, and the scan callback on one thread; the scan
                    // share is `elapsed`, so call-minus-scan is parse proper.
                    parse_only_nanos.fetch_add(
                        parse_call_elapsed.saturating_sub(elapsed).as_nanos() as u64,
                        Ordering::Relaxed,
                    );
                    source_drain_nanos
                        .fetch_add(drain_elapsed.as_nanos() as u64, Ordering::Relaxed);
                    Ok::<_, PartitionRunError>((
                        records,
                        input_files,
                        PartitionWorkerOutput {
                            stats: worker_stats,
                            elapsed,
                        },
                        buckets,
                    ))
                }));
            }
            for handle in handles {
                let (records, input_files, output, buckets) = handle
                    .join()
                    .map_err(|_| PartitionRunError::WorkerPanic)??;
                stats.records += records;
                stats.input_files += input_files;
                worker_elapsed += output.elapsed;
                stats.merge_from(&output.stats);
                emitters.push(buckets);
            }
            Ok::<_, PartitionRunError>(())
        })?;
        drop(reporter);
        parse_elapsed += parse_started.elapsed();
        eprintln!(
            "cuttlefish: colored partition worker detail: parse-only {:.3}s, drain {:.3}s, barrier wait {:.3}s (worker-seconds)",
            parse_only_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            source_drain_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            barrier_wait_nanos.load(Ordering::Relaxed) as f64 / 1e9,
        );
        eprintln!(
            "cuttlefish: colored window detail: {} window(s), flush wall {:.3}s, source sort {:.3}s (worker-seconds)",
            window_count.load(Ordering::Relaxed),
            window_flush_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            sink.window_sort_seconds(),
        );

        sink.flush_colored_emitters(emitters)?;
    }

    let (bucket_flushes, bucket_flush_elapsed) = sink.flush_stats();
    let bucket_finish_started = Instant::now();
    let bucket_stats = sink.finish()?;
    let bucket_finish_elapsed = bucket_finish_started.elapsed();
    populate_emitted_graph_histogram(&mut stats, &bucket_stats)?;
    Ok(PartitionEmissionStats {
        partition: stats,
        buckets: bucket_stats,
        parse_elapsed,
        worker_elapsed,
        bucket_flush_elapsed,
        bucket_flushes,
        bucket_finish_elapsed,
    })
}

impl PartitionFragmentBatch {
    fn new() -> Self {
        Self {
            fragments: Vec::with_capacity(PARTITION_FRAGMENT_BATCH),
            bases: Vec::with_capacity(PARTITION_BATCH_BASES.min(PARTITION_FRAGMENT_BATCH * 256)),
        }
    }

    fn with_capacity(fragments: usize, bases: usize) -> Self {
        Self {
            fragments: Vec::with_capacity(fragments),
            bases: Vec::with_capacity(bases),
        }
    }

    fn push(&mut self, fragment: BorrowedSequenceFragment<'_>) {
        let offset = self.bases.len();
        self.bases.extend_from_slice(fragment.seq);
        self.fragments.push(PartitionBatchFragment {
            source_id: fragment.source_id,
            offset,
            len: fragment.seq.len(),
        });
    }

    #[inline]
    fn is_full(&self) -> bool {
        self.fragments.len() >= STREAM_BATCH_FRAGMENTS || self.bases.len() >= STREAM_BATCH_BASES
    }

    fn clear(&mut self) {
        self.fragments.clear();
        self.bases.clear();
    }

    /// Empties the batch, and frees a bases buffer that a long fragment grew
    /// far past the batch size: a record free of ambiguity codes is one
    /// fragment, so a chromosome would otherwise leave every buffer it passed
    /// through holding its length.
    fn clear_and_shrink(&mut self) {
        self.clear();
        if self.bases.capacity() > 4 * STREAM_BATCH_BASES {
            self.bases = Vec::with_capacity(STREAM_BATCH_BASES);
        }
    }
}

/// A bounded pool of recyclable fragment batches shared by readers and workers.
///
/// The pool is the backpressure mechanism for the streamed partitioner: readers
/// block when every buffer is in flight, and workers block until a reader
/// publishes one. Buffers are recycled rather than reallocated, so the steady
/// state performs no allocation.
struct BatchPool {
    inner: std::sync::Mutex<BatchPoolInner>,
    ready_available: std::sync::Condvar,
    free_available: std::sync::Condvar,
}

struct BatchPoolInner {
    ready: std::collections::VecDeque<PartitionFragmentBatch>,
    free: Vec<PartitionFragmentBatch>,
    readers: usize,
    failed: bool,
}

impl BatchPool {
    fn new(buffers: usize, readers: usize) -> Self {
        let buffers = buffers.max(1);
        let mut free = Vec::with_capacity(buffers);
        for _ in 0..buffers {
            free.push(PartitionFragmentBatch::with_capacity(
                STREAM_BATCH_FRAGMENTS,
                STREAM_BATCH_BASES,
            ));
        }
        Self {
            inner: std::sync::Mutex::new(BatchPoolInner {
                ready: std::collections::VecDeque::with_capacity(buffers),
                free,
                readers,
                failed: false,
            }),
            ready_available: std::sync::Condvar::new(),
            free_available: std::sync::Condvar::new(),
        }
    }

    /// Claims an empty buffer, blocking until one is recycled.
    ///
    /// Returns `None` once a worker has failed, so readers stop early instead of
    /// blocking forever on a pool nobody is draining.
    fn take_free(&self) -> Option<PartitionFragmentBatch> {
        let mut inner = self.inner.lock().ok()?;
        loop {
            if inner.failed {
                return None;
            }
            if let Some(batch) = inner.free.pop() {
                return Some(batch);
            }
            inner = self.free_available.wait(inner).ok()?;
        }
    }

    /// Claims an empty buffer if one is free, without waiting.
    fn try_take_free(&self) -> Option<PartitionFragmentBatch> {
        let mut inner = self.inner.lock().ok()?;
        if inner.failed {
            return None;
        }
        inner.free.pop()
    }

    /// Claims a filled buffer if one is waiting, without waiting.
    fn try_take_ready(&self) -> Option<PartitionFragmentBatch> {
        let mut inner = self.inner.lock().ok()?;
        if inner.failed {
            return None;
        }
        inner.ready.pop_front()
    }

    /// Whether a worker or reader has failed.
    fn is_failed(&self) -> bool {
        self.inner.lock().map_or(true, |inner| inner.failed)
    }

    fn publish(&self, batch: PartitionFragmentBatch) {
        if let Ok(mut inner) = self.inner.lock() {
            inner.ready.push_back(batch);
            self.ready_available.notify_one();
        }
    }

    /// Claims a filled buffer, blocking until one is published.
    ///
    /// Returns `None` when every reader has finished and the queue has drained.
    fn take_ready(&self) -> Option<PartitionFragmentBatch> {
        let mut inner = self.inner.lock().ok()?;
        loop {
            if let Some(batch) = inner.ready.pop_front() {
                return Some(batch);
            }
            if inner.readers == 0 || inner.failed {
                return None;
            }
            inner = self.ready_available.wait(inner).ok()?;
        }
    }

    fn release(&self, mut batch: PartitionFragmentBatch) {
        batch.clear();
        if let Ok(mut inner) = self.inner.lock() {
            inner.free.push(batch);
            self.free_available.notify_one();
        }
    }

    fn reader_done(&self) {
        if let Ok(mut inner) = self.inner.lock() {
            inner.readers -= 1;
            if inner.readers == 0 {
                self.ready_available.notify_all();
            }
        }
    }

    /// Aborts the pool so both sides unblock after a worker or reader error.
    fn fail(&self) {
        if let Ok(mut inner) = self.inner.lock() {
            inner.failed = true;
        }
        self.ready_available.notify_all();
        self.free_available.notify_all();
    }
}

impl Default for PartitionFragmentBatch {
    fn default() -> Self {
        Self::new()
    }
}

/// How often a partition run reports how much input it has read.
const PROGRESS_INTERVAL: Duration = Duration::from_secs(15);

/// Each input's size when it is a regular file. A pipe's size is not known
/// until it ends, and an input that cannot be inspected has none.
fn input_sizes(paths: &[PathBuf]) -> Vec<Option<u64>> {
    paths
        .iter()
        .map(|path| {
            std::fs::metadata(path)
                .ok()
                .filter(std::fs::Metadata::is_file)
                .map(|meta| meta.len())
        })
        .collect()
}

/// Starts reporting a partition run's progress through input of the given
/// sizes, which come to a known total only when every one is known.
fn report_progress(sizes: &[Option<u64>]) -> (Arc<ReadProgress>, ProgressReporter) {
    let progress = Arc::new(ReadProgress::default());
    let reporter = ProgressReporter::start(
        Arc::clone(&progress),
        sizes.iter().copied().sum(),
        PROGRESS_INTERVAL,
        |line| eprintln!("{line}"),
    );
    (progress, reporter)
}

/// Reports a partition run's read progress every interval until dropped.
///
/// The reports come from a thread of their own, so that one arrives even
/// while every reader is waiting on slow storage.
struct ProgressReporter {
    /// Nothing is sent on it: dropping it stops the reports.
    stop: Option<std::sync::mpsc::Sender<()>>,
    thread: Option<std::thread::JoinHandle<()>>,
}

impl ProgressReporter {
    fn start(
        progress: Arc<ReadProgress>,
        total: Option<u64>,
        interval: Duration,
        mut report: impl FnMut(String) + Send + 'static,
    ) -> Self {
        let (stop, stopped) = std::sync::mpsc::channel();
        let thread = std::thread::Builder::new()
            .name("cf3rs-progress".to_owned())
            .spawn(move || {
                let started = Instant::now();
                while let Err(std::sync::mpsc::RecvTimeoutError::Timeout) =
                    stopped.recv_timeout(interval)
                {
                    report(progress_line(
                        progress.bytes(),
                        progress.records(),
                        total,
                        started.elapsed(),
                    ));
                }
            })
            .map_err(|error| eprintln!("cuttlefish: progress reports disabled: {error}"))
            .ok();
        Self {
            stop: Some(stop),
            thread,
        }
    }
}

impl Drop for ProgressReporter {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// One progress report: the input read so far, against the total when known,
/// with the average rate since reading began.
fn progress_line(bytes: u64, records: u64, total: Option<u64>, elapsed: Duration) -> String {
    let read = match total {
        Some(total) if total > 0 => format!(
            "{} of {} ({}%)",
            decimal_bytes(bytes),
            decimal_bytes(total),
            (u128::from(bytes) * 100 / u128::from(total)).min(100)
        ),
        _ => decimal_bytes(bytes),
    };
    let seconds = elapsed.as_secs_f64();
    let rate = if seconds > 0.0 {
        bytes as f64 / seconds
    } else {
        0.0
    };
    format!(
        "cuttlefish: partition read {read}, {records} record(s), in {seconds:.1}s ({}/s)",
        decimal_bytes(rate as u64)
    )
}

/// A byte count in decimal units, as storage rates are usually given.
fn decimal_bytes(bytes: u64) -> String {
    match bytes {
        1_000_000_000.. => format!("{:.2} GB", bytes as f64 / 1e9),
        1_000_000.. => format!("{:.1} MB", bytes as f64 / 1e6),
        1_000.. => format!("{:.1} kB", bytes as f64 / 1e3),
        _ => format!("{bytes} B"),
    }
}

/// Reports a source that failed to parse, or propagates the failure.
///
/// With `--skip-unreadable` a corrupt input in a large corpus costs a warning
/// rather than the whole build. Records already emitted from the failed source
/// are retained, and its position in the input list is preserved so colored
/// source assignments do not shift.
fn handle_source_failure(
    params: &BuildParams,
    path: &Path,
    error: InputError,
) -> Result<(), PartitionRunError> {
    if !params.skip_unreadable {
        return Err(error.into());
    }
    eprintln!(
        "cuttlefish: skipping unreadable input {}: {error}",
        path.display()
    );
    Ok(())
}

/// Whether to skip the minimizer scan entirely (diagnostic only).
fn parse_only_diagnostic() -> bool {
    static PARSE_ONLY: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *PARSE_ONLY.get_or_init(|| std::env::var_os("CF3_RS_PARSE_ONLY").is_some())
}

/// Whether to skip record packing and bucket writes (diagnostic only).
fn scan_only_diagnostic() -> bool {
    static SCAN_ONLY: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *SCAN_ONLY.get_or_init(|| std::env::var_os("CF3_RS_SCAN_ONLY").is_some())
}

fn emit_fragment_seq_weak_superkmer_buckets<const K: usize, E>(
    params: &BuildParams,
    graph_count: usize,
    source_id: u32,
    seq: &[u8],
    buckets: &mut SharedBucketEmitter,
    stats: &mut PartitionStats,
) -> Result<(), E>
where
    E: From<PartitionError> + From<crate::buckets::BucketError>,
{
    stats.fragments += 1;
    stats.fragment_bases += seq.len() as u64;
    // Diagnostic: `CF3_RS_SCAN_ONLY` performs the minimizer scan without packing
    // or writing records, isolating scan cost from emission cost.
    let scan_only = scan_only_diagnostic();
    // Diagnostic: `CF3_RS_PARSE_ONLY` also skips the minimizer scan, leaving only
    // line assembly and fragment splitting, so the two can be costed apart.
    if parse_only_diagnostic() {
        return Ok(());
    }
    if !scan_only {
        buckets.pack_fragment(seq);
    }
    for_each_valid_weak_superkmer::<K, E, _>(
        seq,
        params.minimizer_len as usize,
        graph_count,
        params.color.then_some(source_id),
        |sk| {
            if !scan_only {
                buckets.add_packed(&sk)?;
            }
            stats.weak_superkmers += 1;
            stats.weak_superkmer_bases += sk.len as u64;
            Ok(())
        },
    )?;
    Ok(())
}

fn populate_emitted_graph_histogram(
    stats: &mut PartitionStats,
    buckets: &BucketEmitStats,
) -> Result<(), PartitionRunError> {
    stats.graph_histogram.fill(0);
    let (_, entries) = crate::buckets::BucketStore::open_dir(&buckets.bucket_dir)?;
    for entry in entries {
        stats.graph_histogram[entry.graph_id] = entry.records;
    }
    Ok(())
}

pub fn partition_inputs<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
) -> Result<PartitionStats, PartitionRunError> {
    params.validate()?;

    let paths = expand_input_paths(params)?;
    let mut stats = PartitionStats::new(graph_count);
    let workers = params.partition_workers(paths.len());
    let chunk_len = paths.len().div_ceil(workers);

    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for (chunk_idx, chunk) in paths.chunks(chunk_len).enumerate() {
            let start_idx = chunk_idx * chunk_len;
            handles.push(scope.spawn(move || {
                let mut worker_stats = PartitionStats::new(graph_count);
                for (offset, path) in chunk.iter().enumerate() {
                    let source_id = u32::try_from(start_idx + offset + 1)
                        .map_err(|_| PartitionRunError::TooManySources)?;
                    let path_stats = partition_path::<K>(params, graph_count, source_id, path)?;
                    worker_stats.merge_from(&path_stats);
                }
                Ok::<PartitionStats, PartitionRunError>(worker_stats)
            }));
        }

        for handle in handles {
            let worker_stats = handle
                .join()
                .map_err(|_| PartitionRunError::WorkerPanic)??;
            stats.merge_from(&worker_stats);
        }
        Ok::<(), PartitionRunError>(())
    })?;

    Ok(stats)
}

fn partition_path<const K: usize>(
    params: &BuildParams,
    graph_count: usize,
    source_id: u32,
    path: &Path,
) -> Result<PartitionStats, PartitionRunError> {
    let mut stats = PartitionStats::new(graph_count);
    stats.input_files = 1;

    let records = parse_fragments(path, source_id, K + 1, |fragment| {
        stats.fragments += 1;
        stats.fragment_bases += fragment.seq.len() as u64;
        for_each_valid_weak_superkmer::<K, InputError, _>(
            &fragment.seq,
            params.minimizer_len as usize,
            graph_count,
            params.color.then_some(fragment.source_id),
            |sk| {
                stats.weak_superkmers += 1;
                stats.weak_superkmer_bases += sk.len as u64;
                stats.graph_histogram[sk.graph_id] += 1;
                Ok(())
            },
        )?;
        Ok(())
    })?;
    stats.records = records;

    Ok(stats)
}

impl WeakSuperKmer {
    #[inline]
    pub fn sequence<'a>(&self, fragment: &'a [u8]) -> &'a [u8] {
        &fragment[self.offset..self.offset + self.len]
    }
}

pub fn partition_fragment<const K: usize>(
    fragment: &[u8],
    minimizer_len: usize,
    graph_count: usize,
    source_id: Option<u32>,
) -> Result<Vec<WeakSuperKmer>, PartitionError> {
    let mut out = Vec::new();
    for_each_weak_superkmer::<K, PartitionError, _>(
        fragment,
        minimizer_len,
        graph_count,
        source_id,
        |sk| {
            out.push(sk);
            Ok(())
        },
    )?;
    Ok(out)
}

fn for_each_weak_superkmer<const K: usize, E, F>(
    fragment: &[u8],
    minimizer_len: usize,
    graph_count: usize,
    source_id: Option<u32>,
    mut visit: F,
) -> Result<(), E>
where
    E: From<PartitionError>,
    F: FnMut(WeakSuperKmer) -> Result<(), E>,
{
    for_each_weak_superkmer_impl::<K, E, _, true>(
        fragment,
        minimizer_len,
        graph_count,
        source_id,
        &mut visit,
    )
}

fn for_each_valid_weak_superkmer<const K: usize, E, F>(
    fragment: &[u8],
    minimizer_len: usize,
    graph_count: usize,
    source_id: Option<u32>,
    mut visit: F,
) -> Result<(), E>
where
    E: From<PartitionError>,
    F: FnMut(WeakSuperKmer) -> Result<(), E>,
{
    for_each_weak_superkmer_impl::<K, E, _, false>(
        fragment,
        minimizer_len,
        graph_count,
        source_id,
        &mut visit,
    )
}

/// Scans a fragment and reports each weak super-k-mer.
///
/// The rolling minimizer window and the super-k-mer boundary state share one
/// loop, as they do in C++. Splitting them across a per-base visitor closure
/// kept the boundary state in a closure environment, so every base reloaded and
/// stored it through memory and paid a call. `visit` now runs once per weak
/// super-k-mer rather than once per base.
#[inline]
fn for_each_weak_superkmer_impl<const K: usize, E, F, const CHECK_BASES: bool>(
    fragment: &[u8],
    minimizer_len: usize,
    graph_count: usize,
    source_id: Option<u32>,
    visit: &mut F,
) -> Result<(), E>
where
    E: From<PartitionError>,
    F: FnMut(WeakSuperKmer) -> Result<(), E>,
{
    if K < 3 || K.is_multiple_of(2) || K > 63 {
        return Err(PartitionError::InvalidK(K).into());
    }
    if minimizer_len == 0 || minimizer_len >= K || minimizer_len > 32 {
        return Err(PartitionError::InvalidMinimizerLen(minimizer_len).into());
    }
    if !graph_count.is_power_of_two() {
        return Err(PartitionError::GraphCountNotPowerOfTwo(graph_count).into());
    }
    if fragment.len() < K + 1 {
        return Ok(());
    }
    if minimizer_len <= crate::window_min::MAX_LMER_LEN {
        return for_each_weak_superkmer_windowed::<K, E, F, CHECK_BASES>(
            fragment,
            minimizer_len,
            graph_count,
            source_id,
            visit,
        );
    }

    let window_k = K - 1;
    let max_super_km1_len = 2 * (K - 1) - minimizer_len;
    let lmers_per_window = window_k - minimizer_len + 1;
    let ring_size = lmers_per_window - 1;
    let mut hashes = [0u64; K];
    let mut prefix_min = [0u64; K];

    let mut fwd = 0u64;
    let mut rev = 0u64;
    // Indexed rather than iterated on purpose. Clippy prefers
    // `fragment.iter().enumerate().take(minimizer_len)` here and
    // `&fragment[minimizer_len..window_k]` below, and both measured slower:
    // over six interleaved pairs of partition-only runs on 10,000 genomes the
    // iterator forms cost about 0.13 s of an 8.05 s phase and were slower in
    // five of six. This is the fused minimizer scan, the hottest loop in the
    // build; the clearer spelling is not worth 1.6% of it.
    #[allow(clippy::needless_range_loop)]
    for idx in 0..minimizer_len {
        let base_bits = partition_base_bits::<CHECK_BASES, E>(fragment[idx])?;
        fwd = (fwd << 2) | base_bits as u64;
        rev |= ((base_bits ^ 0b11) as u64) << (2 * idx);
    }
    let mask = if minimizer_len == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * minimizer_len)) - 1
    };
    let rev_high_shift = 2 * (minimizer_len - 1);

    let mut pivot = ring_size;
    hashes[pivot] = canonical_lmer_hash(fwd, rev);
    #[allow(clippy::needless_range_loop)]
    for idx in minimizer_len..window_k {
        let next_bits = partition_base_bits::<CHECK_BASES, E>(fragment[idx])?;
        fwd = ((fwd << 2) | next_bits as u64) & mask;
        rev = (rev >> 2) | (((next_bits ^ 0b11) as u64) << rev_high_shift);
        pivot -= 1;
        hashes[pivot] = canonical_lmer_hash(fwd, rev);
    }

    reset_min_window(&hashes, &mut prefix_min, ring_size, &mut pivot);
    let mut suffix_min = u64::MAX;

    // Boundary state in locals, so the loop needs no closure environment.
    let mut cur_off = 0usize;
    let mut km1_idx = 0usize;
    let mut cur_g = graph_id(prefix_min[pivot].min(suffix_min), graph_count);
    let mut prev_g = graph_count;

    for &base in &fragment[window_k..] {
        let next_bits = partition_base_bits::<CHECK_BASES, E>(base)?;
        fwd = ((fwd << 2) | next_bits as u64) & mask;
        rev = (rev >> 2) | (((next_bits ^ 0b11) as u64) << rev_high_shift);

        hashes[pivot] = canonical_lmer_hash(fwd, rev);
        suffix_min = suffix_min.min(hashes[pivot]);
        if pivot > 0 {
            pivot -= 1;
        } else {
            reset_min_window(&hashes, &mut prefix_min, ring_size, &mut pivot);
            suffix_min = u64::MAX;
        }

        let len = km1_idx + window_k;
        let next_g = graph_id(prefix_min[pivot].min(suffix_min), graph_count);
        km1_idx += 1;
        if next_g != cur_g || len == max_super_km1_len {
            let next_off = cur_off + km1_idx;
            let left_joined = cur_off > 0;
            visit(WeakSuperKmer {
                graph_id: cur_g,
                offset: cur_off - usize::from(left_joined),
                len: usize::from(left_joined) + len + 1,
                source_id,
                left_discontinuous: left_joined && prev_g != cur_g,
                right_discontinuous: next_g != cur_g,
            })?;

            cur_off = next_off;
            prev_g = cur_g;
            cur_g = next_g;
            km1_idx = 0;
        }
    }

    let len = fragment.len() - cur_off;
    let left_joined = cur_off > 0;
    visit(WeakSuperKmer {
        graph_id: cur_g,
        offset: cur_off - usize::from(left_joined),
        len: usize::from(left_joined) + len,
        source_id,
        left_discontinuous: left_joined && prev_g != cur_g,
        right_discontinuous: false,
    })?;

    Ok(())
}

/// Windows scanned per [`crate::window_min::fill_window_mins`] call: 128 KiB of
/// minima, which stays in L2 while the boundary loop reads it back.
const WINDOW_BLOCK: usize = 32 * 1024;

thread_local! {
    static WINDOW_MINS: std::cell::RefCell<Vec<u32>> = std::cell::RefCell::new(vec![0; WINDOW_BLOCK]);
}

/// [`for_each_weak_superkmer_impl`] for l-mers of at most
/// [`crate::window_min::MAX_LMER_LEN`] bases: the minimum hash of each
/// (k-1)-mer window comes from the vectorized scan in [`crate::window_min`],
/// a block of windows at a time, and this loop only finds where the graph id
/// changes. The boundary rules are those of the scalar scan below.
#[inline(never)]
fn for_each_weak_superkmer_windowed<const K: usize, E, F, const CHECK_BASES: bool>(
    fragment: &[u8],
    minimizer_len: usize,
    graph_count: usize,
    source_id: Option<u32>,
    visit: &mut F,
) -> Result<(), E>
where
    E: From<PartitionError>,
    F: FnMut(WeakSuperKmer) -> Result<(), E>,
{
    if CHECK_BASES {
        for &base in fragment {
            partition_base_bits::<true, E>(base)?;
        }
    }
    let window_k = K - 1;
    let max_super_km1_len = 2 * (K - 1) - minimizer_len;
    let windows = fragment.len() - window_k + 1;
    let mask = graph_count - 1;

    let mut cur_off = 0usize;
    let mut km1_idx = 0usize;
    let mut cur_g = 0usize;
    let mut prev_g = graph_count;
    WINDOW_MINS.with_borrow_mut(|mins| -> Result<(), E> {
        let mut block_start = 0;
        while block_start < windows {
            let len = WINDOW_BLOCK.min(windows - block_start);
            crate::window_min::fill_window_mins(
                fragment,
                minimizer_len,
                window_k,
                block_start,
                &mut mins[..len],
            );
            let mut from = 0;
            if block_start == 0 {
                cur_g = mins[0] as usize & mask;
                from = 1;
            }
            for &min in &mins[from..len] {
                let len = km1_idx + window_k;
                let next_g = min as usize & mask;
                km1_idx += 1;
                if next_g != cur_g || len == max_super_km1_len {
                    let next_off = cur_off + km1_idx;
                    let left_joined = cur_off > 0;
                    visit(WeakSuperKmer {
                        graph_id: cur_g,
                        offset: cur_off - usize::from(left_joined),
                        len: usize::from(left_joined) + len + 1,
                        source_id,
                        left_discontinuous: left_joined && prev_g != cur_g,
                        right_discontinuous: next_g != cur_g,
                    })?;
                    cur_off = next_off;
                    prev_g = cur_g;
                    cur_g = next_g;
                    km1_idx = 0;
                }
            }
            block_start += len;
        }
        Ok(())
    })?;

    let len = fragment.len() - cur_off;
    let left_joined = cur_off > 0;
    visit(WeakSuperKmer {
        graph_id: cur_g,
        offset: cur_off - usize::from(left_joined),
        len: usize::from(left_joined) + len,
        source_id,
        left_discontinuous: left_joined && prev_g != cur_g,
        right_discontinuous: false,
    })
}

fn reset_min_window(hashes: &[u64], prefix_min: &mut [u64], ring_size: usize, pivot: &mut usize) {
    prefix_min[0] = hashes[0];
    for idx in 1..=ring_size {
        prefix_min[idx] = prefix_min[idx - 1].min(hashes[idx]);
    }
    *pivot = ring_size;
}

#[inline(always)]
fn canonical_lmer_hash(fwd: u64, rev: u64) -> u64 {
    wyhash_u64(fwd, 0).min(wyhash_u64(rev, 0))
}

#[inline(always)]
fn partition_base_bits<const CHECK_BASES: bool, E>(base: u8) -> Result<u8, E>
where
    E: From<PartitionError>,
{
    if CHECK_BASES {
        ascii_base_bits(base)
            .ok_or(PartitionError::InvalidBase(base))
            .map_err(E::from)
    } else {
        debug_assert!(ascii_base_bits(base).is_some());
        Ok(valid_ascii_base_bits(base))
    }
}

#[inline]
fn graph_id(hash: u64, graph_count: usize) -> usize {
    hash as usize & (graph_count - 1)
}

#[derive(Debug)]
pub enum PartitionError {
    InvalidK(usize),
    InvalidMinimizerLen(usize),
    GraphCountNotPowerOfTwo(usize),
    InvalidBase(u8),
    Kmer(crate::kmer::KmerError),
    WorkerDisconnected,
}

impl From<crate::kmer::KmerError> for PartitionError {
    fn from(value: crate::kmer::KmerError) -> Self {
        Self::Kmer(value)
    }
}

impl std::fmt::Display for PartitionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidK(k) => write!(f, "invalid k for partitioning: {k}"),
            Self::InvalidMinimizerLen(l) => write!(f, "invalid minimizer length: {l}"),
            Self::GraphCountNotPowerOfTwo(c) => {
                write!(f, "graph count must be a power of two: {c}")
            }
            Self::InvalidBase(b) => {
                write!(f, "invalid base in partition fragment: '{}'", *b as char)
            }
            Self::Kmer(err) => write!(f, "{err}"),
            Self::WorkerDisconnected => write!(f, "partition worker disconnected"),
        }
    }
}

impl std::error::Error for PartitionError {}

impl From<PartitionError> for InputError {
    fn from(value: PartitionError) -> Self {
        Self::Partition(value)
    }
}

#[derive(Debug)]
pub enum PartitionRunError {
    Params(ParamError),
    Input(InputError),
    Partition(PartitionError),
    Bucket(crate::buckets::BucketError),
    TooManySources,
    WorkerPanic,
}

impl From<ParamError> for PartitionRunError {
    fn from(value: ParamError) -> Self {
        Self::Params(value)
    }
}

impl From<InputError> for PartitionRunError {
    fn from(value: InputError) -> Self {
        Self::Input(value)
    }
}

impl From<PartitionError> for PartitionRunError {
    fn from(value: PartitionError) -> Self {
        Self::Partition(value)
    }
}

impl From<crate::buckets::BucketError> for PartitionRunError {
    fn from(value: crate::buckets::BucketError) -> Self {
        Self::Bucket(value)
    }
}

impl std::fmt::Display for PartitionRunError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Params(err) => write!(f, "{err}"),
            Self::Input(err) => write!(f, "{err}"),
            Self::Partition(err) => write!(f, "{err}"),
            Self::Bucket(err) => write!(f, "{err}"),
            Self::TooManySources => write!(f, "too many input sources for 32-bit source IDs"),
            Self::WorkerPanic => write!(f, "partition worker thread panicked"),
        }
    }
}

impl std::error::Error for PartitionRunError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn emits_covering_weak_superkmers() {
        let seq = b"ACGTACGTACGTACGTACGTACGT";
        let parts = partition_fragment::<7>(seq, 3, 128, Some(1)).unwrap();
        assert!(!parts.is_empty());
        assert!(parts.iter().all(|p| p.len >= 7));
        assert_eq!(parts[0].offset, 0);
        assert_eq!(
            parts.last().unwrap().offset + parts.last().unwrap().len,
            seq.len()
        );
        assert!(parts.iter().all(|p| p.source_id == Some(1)));
    }

    /// Every (k-1)-mer must land in the same subgraph whichever strand it is
    /// read from, and the super-k-mers must tile the fragment.
    #[test]
    fn weak_superkmer_graphs_are_strand_invariant() {
        fn reverse_complement(seq: &[u8]) -> Vec<u8> {
            seq.iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    _ => b'A',
                })
                .collect()
        }
        fn graph_by_vertex(seq: &[u8], minimizer_len: usize) -> Vec<(Vec<u8>, usize)> {
            let parts = partition_fragment::<31>(seq, minimizer_len, 16_384, None).unwrap();
            let mut vertices = Vec::new();
            let mut next = 0;
            for (idx, part) in parts.iter().enumerate() {
                // Adjacent super-k-mers share the k-mer across their
                // boundary, so each holds one (k-1)-mer of its neighbour on
                // either joined side.
                let first = part.offset + usize::from(idx > 0);
                assert_eq!(first, next, "super-k-mers must tile the fragment");
                let last = part.offset + part.len - 30 - usize::from(idx + 1 < parts.len());
                for at in first..=last {
                    let vertex = &seq[at..at + 30];
                    let rc = reverse_complement(vertex);
                    vertices.push((vertex.min(&rc[..]).to_vec(), part.graph_id));
                }
                next = last + 1;
            }
            assert_eq!(next, seq.len() - 29);
            vertices.sort();
            vertices.dedup();
            vertices
        }

        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let seq: Vec<u8> = (0..20_000)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 32) as usize & 3]
            })
            .collect();
        let rc = reverse_complement(&seq);
        // 12 takes the vectorized scan; 20 the scalar wyhash scan.
        for minimizer_len in [12, 20] {
            let forward = graph_by_vertex(&seq, minimizer_len);
            // A vertex is in exactly one subgraph.
            assert!(forward.windows(2).all(|pair| pair[0].0 != pair[1].0));
            assert_eq!(forward, graph_by_vertex(&rc, minimizer_len));
        }
    }

    #[test]
    fn rejects_non_power_of_two_graph_count() {
        let err = partition_fragment::<7>(b"ACGTACGT", 3, 127, None).unwrap_err();
        assert!(matches!(err, PartitionError::GraphCountNotPowerOfTwo(127)));
    }

    #[test]
    fn unreadable_input_aborts_unless_skipping_is_requested() {
        let base = std::env::temp_dir().join(format!("cf3rs-skip-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        std::fs::create_dir_all(&base).unwrap();
        let good = base.join("good.fa");
        std::fs::write(&good, b">r1\nACGTACGTACGTACGTACGTACGT\n").unwrap();
        // A zero-byte `.gz` is the exact corruption seen in the wild: the file
        // exists and is listed, but holds nothing to read.
        let bad = base.join("bad.fa.gz");
        std::fs::write(&bad, b"").unwrap();

        let build = |skip: bool, threads: usize| {
            let work = base.join(format!("work-{skip}-{threads}"));
            let _ = std::fs::remove_dir_all(&work);
            std::fs::create_dir_all(&work).unwrap();
            let mut params = BuildParams::new(crate::GraphInput::References, "unused".to_string());
            params.seqs.push(good.to_string_lossy().into_owned());
            params.seqs.push(bad.to_string_lossy().into_owned());
            params.k = 7;
            params.minimizer_len = 3;
            params.threads = threads;
            params.skip_unreadable = skip;
            params.work_dir = work.to_string_lossy().into_owned();
            emit_weak_superkmer_buckets::<7>(&params, 128)
        };

        // `threads = 1` takes the direct path, `threads = 8` the streamed one,
        // because the streamed path engages only when files < workers.
        for threads in [1usize, 8] {
            assert!(
                build(false, threads).is_err(),
                "unreadable input must abort by default at {threads} thread(s)"
            );
            let stats = build(true, threads)
                .unwrap_or_else(|e| panic!("skipping should succeed at {threads} thread(s): {e}"));
            assert_eq!(
                stats.partition.input_files, 1,
                "only the good source counts"
            );
            assert!(stats.partition.weak_superkmers > 0);
        }

        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn streamed_partition_matches_direct_partition() {
        // One input file with four workers selects the streamed path; the direct
        // path is the same partitioner mapping that file onto a single worker.
        let manifest = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
        let input = manifest.join("../../data/refs2.fa");
        assert!(input.exists(), "missing fixture {}", input.display());

        let run = |dir: &std::path::Path| {
            let _ = std::fs::remove_dir_all(dir);
            std::fs::create_dir_all(dir).unwrap();
            let mut params = BuildParams::new(crate::GraphInput::References, "unused".to_string());
            params.seqs.push(input.to_string_lossy().into_owned());
            params.k = 7;
            params.minimizer_len = 3;
            params.threads = 4;
            params.work_dir = dir.to_string_lossy().into_owned();
            let paths = expand_input_paths(&params).unwrap();
            (params, paths)
        };

        let base = std::env::temp_dir().join(format!("cf3rs-stream-{}", std::process::id()));
        let streamed_dir = base.join("streamed");
        let direct_dir = base.join("direct");

        let (params, paths) = run(&streamed_dir);
        assert_eq!(streamed_reader_count(&params, paths.len()), Some(1));
        let streamed =
            emit_uncolored_streamed_weak_superkmer_buckets::<7>(&params, 128, &paths, 1).unwrap();

        let (params, paths) = run(&direct_dir);
        let direct =
            emit_uncolored_direct_weak_superkmer_buckets::<7>(&params, 128, &paths).unwrap();

        assert_eq!(streamed.partition.records, direct.partition.records);
        assert_eq!(streamed.partition.fragments, direct.partition.fragments);
        assert_eq!(
            streamed.partition.fragment_bases,
            direct.partition.fragment_bases
        );
        assert_eq!(
            streamed.partition.weak_superkmers,
            direct.partition.weak_superkmers
        );
        assert_eq!(
            streamed.partition.weak_superkmer_bases,
            direct.partition.weak_superkmer_bases
        );
        // Per-bucket record counts prove every weak super-k-mer reached the same
        // subgraph regardless of which worker packed it.
        assert_eq!(
            streamed.partition.graph_histogram,
            direct.partition.graph_histogram
        );
        assert_eq!(streamed.buckets.bucket_files, direct.buckets.bucket_files);
        assert_eq!(streamed.buckets.bytes_written, direct.buckets.bytes_written);

        let _ = std::fs::remove_dir_all(&base);
    }

    /// A scratch directory of its own for one test.
    fn scratch_dir(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("cf3rs-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    /// Parameters for partitioning `inputs` with `threads` threads into a
    /// fresh work directory, and the inputs as the partitioner lists them.
    fn partition_inputs(
        work_dir: &Path,
        inputs: &[PathBuf],
        threads: usize,
    ) -> (BuildParams, Vec<PathBuf>) {
        let _ = std::fs::remove_dir_all(work_dir);
        std::fs::create_dir_all(work_dir).unwrap();
        let mut params = BuildParams::new(crate::GraphInput::References, "unused".to_string());
        params.seqs.extend(
            inputs
                .iter()
                .map(|path| path.to_string_lossy().into_owned()),
        );
        params.k = 7;
        params.minimizer_len = 3;
        params.threads = threads;
        params.work_dir = work_dir.to_string_lossy().into_owned();
        let paths = expand_input_paths(&params).unwrap();
        (params, paths)
    }

    /// The distinct records of every bucket a run wrote.
    type DistinctRecords = Vec<(usize, Option<u32>, usize, bool, bool, Vec<u8>)>;

    fn distinct_bucket_records(emission: &PartitionEmissionStats) -> DistinctRecords {
        let (store, entries) =
            crate::buckets::BucketStore::open_dir(&emission.buckets.bucket_dir).unwrap();
        let mut records = Vec::new();
        for entry in &entries {
            let mut reader = store.reader(entry).unwrap();
            while let Some(record) = reader.next_record().unwrap() {
                records.push((
                    entry.graph_id,
                    record.source_id,
                    record.len,
                    record.left_discontinuous,
                    record.right_discontinuous,
                    record.label,
                ));
            }
        }
        records.sort();
        records.dedup();
        records
    }

    /// Asserts that two runs partitioned the same input into the same
    /// buckets. A bucket drops a record that repeats one it holds, and which
    /// repeats it catches depends on the order its records arrive in, so the
    /// runs must agree on each bucket's distinct records, not on its count;
    /// the graph is built from those alone.
    fn assert_same_partition(
        label: &str,
        left: &PartitionEmissionStats,
        right: &PartitionEmissionStats,
    ) {
        let (a, b) = (&left.partition, &right.partition);
        assert_eq!(a.input_files, b.input_files, "{label}: input files");
        assert_eq!(a.records, b.records, "{label}: records");
        assert_eq!(a.fragments, b.fragments, "{label}: fragments");
        assert_eq!(
            a.fragment_bases, b.fragment_bases,
            "{label}: fragment bases"
        );
        assert_eq!(
            a.weak_superkmers, b.weak_superkmers,
            "{label}: weak super-k-mers"
        );
        assert_eq!(
            a.weak_superkmer_bases, b.weak_superkmer_bases,
            "{label}: weak super-k-mer bases"
        );
        for emission in [left, right] {
            assert_eq!(
                emission.partition.graph_histogram.iter().sum::<u64>()
                    + emission.buckets.dropped_records,
                emission.partition.weak_superkmers,
                "{label}: every weak super-k-mer is written or dropped as a repeat"
            );
        }
        assert_eq!(
            left.buckets.bucket_files, right.buckets.bucket_files,
            "{label}: bucket files"
        );
        assert_eq!(
            distinct_bucket_records(left),
            distinct_bucket_records(right),
            "{label}: bucket records"
        );
    }

    #[test]
    fn chunked_partition_matches_streamed_partition() {
        use crate::input::test_inputs::{four_line_fastq, long_record_fasta};
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;

        let base = scratch_dir("chunked");
        let write = |name: &str, bytes: &[u8]| {
            let path = base.join(name);
            std::fs::write(&path, bytes).unwrap();
            path
        };
        // Long records among short ones, so that many pieces hold no record
        // start and a long record's fragments come from a single worker.
        let fasta = write(
            "long.fa",
            &(1..=4).flat_map(long_record_fasta).collect::<Vec<_>>(),
        );
        let fastq = write("reads.fq", &four_line_fastq(7, 3000));
        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(&long_record_fasta(9)).unwrap();
        let gzip = write("small.fa.gz", &gzip.finish().unwrap());

        for (name, inputs) in [
            ("fasta", vec![fasta.clone()]),
            ("fastq", vec![fastq.clone()]),
            ("mixed", vec![fasta.clone(), gzip.clone(), fastq.clone()]),
        ] {
            let (params, paths) =
                partition_inputs(&base.join(format!("{name}-streamed")), &inputs, 8);
            assert!(streamed_reader_count(&params, paths.len()).is_some());
            let streamed = emit_uncolored_streamed_weak_superkmer_buckets::<7>(
                &params,
                128,
                &paths,
                paths.len(),
            )
            .unwrap();
            // Pieces of 64 bytes and of 4 KiB, and the default size, which
            // leaves inputs this small whole.
            for chunk_bytes in [Some(64), Some(4096), None] {
                let label = format!("{name} in pieces of {chunk_bytes:?} bytes");
                let (params, paths) = partition_inputs(
                    &base.join(format!("{name}-chunked-{}", chunk_bytes.unwrap_or(0))),
                    &inputs,
                    8,
                );
                let items = plan_chunked_partition(
                    &paths,
                    params.partition_workers(usize::MAX),
                    chunk_bytes,
                )
                .unwrap();
                assert_eq!(
                    items
                        .iter()
                        .any(|item| matches!(item, PartitionItem::Chunk { .. })),
                    chunk_bytes.is_some(),
                    "{label}"
                );
                let chunked = emit_uncolored_chunked_weak_superkmer_buckets::<7>(
                    &params, 128, &paths, &items,
                )
                .unwrap_or_else(|error| panic!("{label}: {error:?}"));
                assert_same_partition(&label, &chunked, &streamed);
            }
        }

        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn batches_give_back_what_a_long_fragment_grew() {
        fn fragment(seq: &[u8]) -> BorrowedSequenceFragment<'_> {
            BorrowedSequenceFragment {
                source_id: 1,
                record_id: 1,
                offset: 0,
                seq,
            }
        }
        let mut batch =
            PartitionFragmentBatch::with_capacity(STREAM_BATCH_FRAGMENTS, STREAM_BATCH_BASES);
        // A chromosome-sized fragment grows the buffer, which is freed.
        batch.push(fragment(&vec![b'A'; 5 * STREAM_BATCH_BASES]));
        batch.clear_and_shrink();
        assert!(batch.fragments.is_empty() && batch.bases.is_empty());
        assert!(batch.bases.capacity() <= 4 * STREAM_BATCH_BASES);
        // A batch that went a little past its size keeps its buffer.
        batch.push(fragment(&vec![b'C'; STREAM_BATCH_BASES - 1]));
        batch.push(fragment(&vec![b'G'; STREAM_BATCH_BASES]));
        let capacity = batch.bases.capacity();
        batch.clear_and_shrink();
        assert!(batch.bases.is_empty());
        assert_eq!(batch.bases.capacity(), capacity);
    }

    #[test]
    fn fastq_that_cannot_be_split_is_partitioned_whole() {
        use crate::input::test_inputs::multi_line_fastq;

        // Wrapped FASTQ, whose quality lines can pass for record starts: a
        // piece cut at one fails to parse, and the input is then read whole.
        let base = scratch_dir("unsplittable");
        let fastq = base.join("wrapped.fq");
        std::fs::write(&fastq, multi_line_fastq(3, 400)).unwrap();
        let inputs = [fastq];
        let (params, paths) = partition_inputs(&base.join("streamed"), &inputs, 8);
        let streamed =
            emit_uncolored_streamed_weak_superkmer_buckets::<7>(&params, 128, &paths, 1).unwrap();

        let mut unsplittable = 0;
        for chunk_bytes in [16, 24, 40, 64, 100, 160] {
            let label = format!("pieces of {chunk_bytes} bytes");
            let (params, paths) =
                partition_inputs(&base.join(format!("chunked-{chunk_bytes}")), &inputs, 8);
            let workers = params.partition_workers(usize::MAX);
            let items = plan_chunked_partition(&paths, workers, Some(chunk_bytes)).unwrap();
            match emit_uncolored_chunked_weak_superkmer_buckets::<7>(&params, 128, &paths, &items) {
                Ok(chunked) => assert_same_partition(&label, &chunked, &streamed),
                Err(ChunkedPartitionError::Unsplittable(_)) => unsplittable += 1,
                Err(error) => panic!("{label}: {error:?}"),
            }
            // Either way, the partitioner as a whole gives the same buckets,
            // in the directory the failed run had started to fill.
            let either = emit_uncolored_chunked_or_streamed_weak_superkmer_buckets::<7>(
                &params,
                128,
                &paths,
                1,
                Some(items),
            )
            .unwrap();
            assert_same_partition(&label, &either, &streamed);
        }
        assert!(unsplittable > 0, "no piece boundary fell on a quality line");

        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn plain_files_are_planned_in_pieces_and_the_rest_whole() {
        use flate2::{Compression, write::GzEncoder};
        use std::io::Write;

        let base = scratch_dir("plan");
        let fasta = base.join("plan.fa");
        let text = b">a\nACGTACGTACGT\n>b\nACGT\n>c\nACGTACGTACGTACGTACGT\n>d\nAC\n";
        std::fs::write(&fasta, text).unwrap();
        let gzip = base.join("plan.fa.gz");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(text).unwrap();
        std::fs::write(&gzip, encoder.finish().unwrap()).unwrap();
        let gzip_len = std::fs::metadata(&gzip).unwrap().len();
        let headerless = base.join("plan.txt");
        std::fs::write(&headerless, b"ACGT\n").unwrap();
        let paths = vec![fasta, gzip, headerless];

        // The FASTA comes in pieces that cover it, and the rest whole, the
        // largest of everything first.
        let items = plan_chunked_partition(&paths, 4, Some(8)).unwrap();
        let mut pieces = items
            .iter()
            .filter_map(|item| match *item {
                PartitionItem::Chunk { file: 0, chunk } => Some(chunk),
                _ => None,
            })
            .collect::<Vec<_>>();
        pieces.sort_by_key(|chunk| chunk.start);
        assert!(pieces.len() > 1);
        assert_eq!(pieces[0].start, 0);
        assert_eq!(pieces[pieces.len() - 1].end, text.len() as u64);
        assert!(pieces.windows(2).all(|pair| pair[0].end == pair[1].start));
        assert_eq!(items.len(), pieces.len() + 2);
        assert!(items.contains(&PartitionItem::Whole {
            file: 1,
            len: gzip_len
        }));
        assert!(items.contains(&PartitionItem::Whole { file: 2, len: 5 }));
        assert!(items.windows(2).all(|pair| pair[0].len() >= pair[1].len()));

        // Default pieces are megabytes long, so small files are read whole.
        let items = plan_chunked_partition(&paths, 4, None).unwrap();
        assert!(
            items
                .iter()
                .all(|item| matches!(item, PartitionItem::Whole { .. }))
        );

        // A pipe, like this directory, needs the streamed reader.
        let streamed = vec![paths[0].clone(), base.clone()];
        assert_eq!(plan_chunked_partition(&streamed, 4, Some(8)), None);

        let _ = std::fs::remove_dir_all(&base);
    }

    #[test]
    fn progress_lines_give_a_share_only_of_a_known_total() {
        let elapsed = Duration::from_secs(50);
        assert_eq!(
            progress_line(6_210_000_000, 1_234_567, Some(15_020_000_000), elapsed),
            "cuttlefish: partition read 6.21 GB of 15.02 GB (41%), 1234567 record(s), in 50.0s (124.2 MB/s)"
        );
        assert_eq!(
            progress_line(6_210_000_000, 1_234_567, None, elapsed),
            "cuttlefish: partition read 6.21 GB, 1234567 record(s), in 50.0s (124.2 MB/s)"
        );
        // An input that grew after it was measured.
        assert!(progress_line(20, 0, Some(10), elapsed).contains(" (100%), "));
        assert_eq!(
            progress_line(0, 0, Some(0), Duration::ZERO),
            "cuttlefish: partition read 0 B, 0 record(s), in 0.0s (0 B/s)"
        );
    }

    #[test]
    fn byte_counts_are_given_in_decimal_units() {
        assert_eq!(decimal_bytes(999), "999 B");
        assert_eq!(decimal_bytes(1_500), "1.5 kB");
        assert_eq!(decimal_bytes(118_300_000), "118.3 MB");
        assert_eq!(decimal_bytes(15_020_000_000), "15.02 GB");
    }

    #[test]
    fn input_total_is_known_only_when_every_input_is_a_regular_file() {
        let dir = std::env::temp_dir().join(format!("cf3rs-input-sizes-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let (first, second) = (dir.join("first.fa"), dir.join("second.fa"));
        std::fs::write(&first, b">r\nACGT\n").unwrap();
        std::fs::write(&second, b">s\nAC\n").unwrap();
        let sizes = input_sizes(&[first.clone(), second]);
        assert_eq!(sizes, [Some(8), Some(6)]);
        assert_eq!(sizes.into_iter().sum::<Option<u64>>(), Some(14));
        // A directory is no regular file, as a pipe is not, and a missing
        // input has no size at all.
        let sizes = input_sizes(&[first, dir.clone(), dir.join("missing.fa")]);
        assert_eq!(sizes, [Some(8), None, None]);
        assert_eq!(sizes.into_iter().sum::<Option<u64>>(), None);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn progress_reporter_reports_until_dropped() {
        let progress = Arc::new(ReadProgress::default());
        progress.add_bytes(1_234);
        let (sender, lines) = std::sync::mpsc::channel();
        let reporter = ProgressReporter::start(
            Arc::clone(&progress),
            Some(2_468),
            Duration::from_millis(5),
            move |line| {
                let _ = sender.send(line);
            },
        );
        let first = lines.recv_timeout(Duration::from_secs(60)).unwrap();
        assert!(
            first
                .starts_with("cuttlefish: partition read 1.2 kB of 2.5 kB (50%), 0 record(s), in "),
            "{first}"
        );
        drop(reporter);
        // The thread has ended, taking its end of the channel with it.
        while lines.try_recv().is_ok() {}
        assert_eq!(
            lines.try_recv(),
            Err(std::sync::mpsc::TryRecvError::Disconnected)
        );
    }

    #[test]
    fn dropping_a_progress_reporter_stops_it_at_once() {
        let started = Instant::now();
        drop(ProgressReporter::start(
            Arc::new(ReadProgress::default()),
            None,
            Duration::from_secs(3600),
            |_| {},
        ));
        assert!(started.elapsed() < Duration::from_secs(60));
    }
}
