//! External discontinuity-graph contraction, expansion, and unitig collation.
//!
//! Local subgraphs emit unitigs whose discontinuity endpoints form a blocked
//! external edge matrix. The production algorithm contracts matrix partitions
//! from high to low, expands path information in the reverse dependency order,
//! maps local labels into maximal-unitig coordinate buckets, and reduces each
//! bucket directly to FASTA.
//!
//! # Performance invariants
//!
//! - Matrix, path-info, label, and color streams remain external-memory data.
//! - Packed records have compile-time size assertions; layout changes require
//!   full compatibility and scale benchmarks.
//! - Worker pools are phase-local and bounded by the user resource policy.
//! - Coordinate fanout adapts to live file-descriptor availability.
//!
//! The file is organized in the same conceptual phases as Cuttlefish 3. See
//! `docs/engineering/module-boundaries.md` for the extraction boundaries used to split
//! this implementation safely over time.

mod resource;
mod writeback;

pub(crate) use resource::{current_open_file_count, open_file_limit};
pub use resource::{raise_open_file_limit, report_process_memory, trim_process_allocations};
use writeback::{Writeback, WritebackStats, WrittenRange};

use crate::DEFAULT_VERTEX_PARTITIONS;
use crate::Side;
use crate::block_io::{Lz4BlockReader, Lz4BlockWriter};
use crate::buckets::{BucketError, BucketLocation, BucketManifestEntry, BucketStore};
use crate::color::{
    ColorError, ColorRepositoryManifest, ColorRunSidecar, ColorRunSidecarWriter,
    ConcurrentColorRepository, ConcurrentColorRunSidecarWriter, UnitigColorRuns, append_color_runs,
    read_unitig_color_runs, reverse_color_runs, reverse_color_runs_in_place,
    write_unitig_color_runs,
};
use crate::dna::{Base, complement_ascii, minimal_rotation, reverse_complement_label};
use crate::hash::{FastBuildHasher, hash_bytes, wyhash_u64};
use crate::kmer::Kmer;
use crate::state::{
    ColorSlot, ColoredCounted, ColoredPresence, Counted, Presence, UnitigColor, VertexState,
};
use crate::subgraph::{LocalSubgraph, LocalSubgraphError, LocalUnitigRef, LocalVertexMap};
use rayon::prelude::*;
use rayon::{ThreadPool, ThreadPoolBuilder};
use std::cell::UnsafeCell;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, VecDeque};
use std::fs::{self, File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::marker::PhantomData;
use std::mem::MaybeUninit;
use std::os::fd::AsRawFd;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::{
    Arc, Condvar, Mutex, MutexGuard, PoisonError,
    atomic::{AtomicU8, AtomicU64, AtomicUsize, Ordering},
    mpsc,
};
use std::time::{Duration, Instant};
use xxhash_rust::xxh3::xxh3_64;

type FastHashMap<K, V> = HashMap<K, V, FastBuildHasher>;
type FastHashSet<T> = HashSet<T, FastBuildHasher>;

fn keep_intermediates() -> bool {
    // Cached: this is consulted once per intermediate-file deletion, and
    // `env::var_os` takes the environment lock on every call.
    static KEEP: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *KEEP.get_or_init(|| std::env::var_os("CF3_RS_KEEP_INTERMEDIATES").is_some())
}

fn remove_serial_file(path: &Path) -> Result<(), SerialCollationError> {
    if keep_intermediates() {
        return Ok(());
    }
    match fs::remove_file(path) {
        Ok(()) => Ok(()),
        Err(source) if source.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(source) => Err(SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        }),
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
/// In-memory local-unitig input used by reference and compatibility paths.
///
/// Production-scale builds use [`ExternalDiscontinuityInputs`] instead.
pub struct DiscontinuityInputs<const K: usize> {
    pub unitigs: Vec<DiscontinuityUnitig<K>>,
    labels: Vec<u8>,
    pub stats: DiscontinuityInputStats,
}

#[derive(Debug)]
/// External-memory handoff from local contraction to global collation.
///
/// Labels, colors, unitigs, and blocked edges remain on disk. The object owns
/// their manifests and removes phase intermediates as they are consumed.
pub struct ExternalDiscontinuityInputs<const K: usize> {
    unitig_path: PathBuf,
    label_path: PathBuf,
    unitigs: usize,
    ranges: Vec<ExternalLocalUnitigRange>,
    edge_matrix: Option<BlockedEdgeMatrix<K>>,
    color_runs: Option<ColorRunSidecar>,
    local_unitig_buckets: Option<Vec<LocalUnitigBucketEntry>>,
    /// Directory holding `local_unitig_buckets`. The map phase is their last
    /// reader, so collation unlinks it rather than leaving tens of gigabytes
    /// in the work directory after the build.
    local_unitig_bucket_dir: Option<PathBuf>,
    trivial_fasta: Option<(PathBuf, u64, u64)>,
    /// Set when `trivial_fasta` is the final output file itself, which local
    /// contraction wrote in place. Collation then appends to it rather than
    /// recreating it and copying the trivial records across.
    trivial_is_output: bool,
    color_repository: Option<ColorRepositoryManifest>,
    pub stats: DiscontinuityInputStats,
}

impl<const K: usize> ExternalDiscontinuityInputs<K> {
    pub fn unitig_count(&self) -> usize {
        self.unitigs
    }

    pub fn color_runs(&self) -> Option<&ColorRunSidecar> {
        self.color_runs.as_ref()
    }

    pub fn color_repository(&self) -> Option<&ColorRepositoryManifest> {
        self.color_repository.as_ref()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ExternalLocalUnitigRange {
    start_unitig: usize,
    unitigs: usize,
    label_start: u64,
    label_len: u64,
    color_start: u64,
}

#[derive(Debug)]
struct LocalUnitigBucketEntry {
    bucket_id: u16,
    unitig_path: PathBuf,
    label_path: PathBuf,
    unitigs: usize,
    colored: bool,
}

struct LocalUnitigBucketWriter {
    bucket_id: u16,
    unitig_path: PathBuf,
    label_path: PathBuf,
    /// Unitig records and color runs, lz4-blocked: the fixed-width records
    /// are mostly padding and small lengths, and compress about 3x.
    unitigs: Lz4BlockWriter<File>,
    /// Labels packed 2 bits per base (see `pack_2bit_extend`), each starting
    /// on a byte boundary, in unitig order.
    labels: BufWriter<File>,
    colored: bool,
    unitig_count: usize,
    packed: Vec<u8>,
}

impl LocalUnitigBucketWriter {
    fn create(dir: &Path, bucket_id: u16, colored: bool) -> Result<Self, DiscontinuityInputError> {
        let unitig_path = dir.join(format!("{bucket_id:03}.unitigs"));
        let label_path = dir.join(format!("{bucket_id:03}.labels"));
        let unitig_file =
            File::create(&unitig_path).map_err(|source| DiscontinuityInputError::Io {
                path: unitig_path.clone(),
                source,
            })?;
        let label_file =
            File::create(&label_path).map_err(|source| DiscontinuityInputError::Io {
                path: label_path.clone(),
                source,
            })?;
        Ok(Self {
            bucket_id,
            unitig_path,
            label_path,
            unitigs: Lz4BlockWriter::new(unitig_file),
            labels: BufWriter::with_capacity(4 * 1024 * 1024, label_file),
            colored,
            unitig_count: 0,
            packed: Vec::new(),
        })
    }

    fn write<const K: usize>(
        &mut self,
        labels: &[u8],
        unitigs: &[DiscontinuityUnitig<K>],
        colors: Option<&UnitigColorRuns>,
    ) -> Result<usize, DiscontinuityInputError> {
        if colors.is_some_and(|runs| runs.unitig_count() != unitigs.len()) {
            return Err(DiscontinuityInputError::MissingColorRuns);
        }
        if self.colored != colors.is_some() {
            return Err(DiscontinuityInputError::MissingColorRuns);
        }
        let base = self.unitig_count;
        // Labels are read back once, sequentially, by the map phase; packing
        // them quarters this stream. Each unitig's label is packed on its own
        // so the reader can take `packed_2bit_len(label_len)` bytes per unitig.
        self.packed.clear();
        for unitig in unitigs {
            let start = unitig.label_start as usize;
            crate::dna::pack_2bit_extend(
                &mut self.packed,
                &labels[start..start + unitig.label_len as usize],
            );
        }
        self.labels
            .write_all(&self.packed)
            .map_err(|source| DiscontinuityInputError::Io {
                path: self.label_path.clone(),
                source,
            })?;
        for (index, unitig) in unitigs.iter().enumerate() {
            write_discontinuity_unitig_record(&mut self.unitigs, &self.unitig_path, unitig)?;
            if let Some(colors) = colors {
                write_unitig_color_runs(&mut self.unitigs, colors.unitig(index)).map_err(
                    |source| DiscontinuityInputError::Io {
                        path: self.unitig_path.clone(),
                        source,
                    },
                )?;
            }
        }
        self.unitig_count += unitigs.len();
        Ok(base)
    }

    fn finish(mut self) -> Result<LocalUnitigBucketEntry, DiscontinuityInputError> {
        self.unitigs
            .flush()
            .map_err(|source| DiscontinuityInputError::Io {
                path: self.unitig_path.clone(),
                source,
            })?;
        self.labels
            .flush()
            .map_err(|source| DiscontinuityInputError::Io {
                path: self.label_path.clone(),
                source,
            })?;
        Ok(LocalUnitigBucketEntry {
            bucket_id: self.bucket_id,
            unitig_path: self.unitig_path,
            label_path: self.label_path,
            unitigs: self.unitig_count,
            colored: self.colored,
        })
    }
}

fn finish_local_unitig_writers(
    writers: Vec<Mutex<LocalUnitigBucketWriter>>,
    threads: usize,
) -> Result<Vec<LocalUnitigBucketEntry>, DiscontinuityInputError> {
    let worker_count = threads.max(1).min(writers.len().max(1));
    let mut work = (0..worker_count).map(|_| Vec::new()).collect::<Vec<_>>();
    for (index, writer) in writers.into_iter().enumerate() {
        work[index % worker_count].push(writer);
    }
    let mut entries = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(worker_count);
        for worker_writers in work {
            handles.push(scope.spawn(move || {
                let mut entries = Vec::with_capacity(worker_writers.len());
                for writer in worker_writers {
                    entries.push(
                        writer
                            .into_inner()
                            .map_err(|_| DiscontinuityInputError::WorkerPanic)?
                            .finish()?,
                    );
                }
                Ok::<_, DiscontinuityInputError>(entries)
            }));
        }
        let mut entries = Vec::new();
        for handle in handles {
            entries.extend(
                handle
                    .join()
                    .map_err(|_| DiscontinuityInputError::WorkerPanic)??,
            );
        }
        Ok::<_, DiscontinuityInputError>(entries)
    })?;
    entries.sort_unstable_by_key(|entry| entry.bucket_id);
    Ok(entries)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
/// Counts collected while converting local bucket graphs to discontinuity input.
pub struct DiscontinuityInputStats {
    pub input_buckets: usize,
    pub weak_superkmers: u64,
    pub local_unitigs: u64,
    pub discontinuity_exits: u64,
    pub unitig_bases: u64,
}

#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DiscontinuityUnitig<const K: usize> {
    pub label_start: u64,
    left_vertex: Kmer<K>,
    right_vertex: Kmer<K>,
    pub label_len: u32,
    flags: u8,
}

const DISCONTINUITY_LEFT_EXIT: u8 = 1 << 0;
const DISCONTINUITY_LEFT_BACK: u8 = 1 << 1;
const DISCONTINUITY_RIGHT_EXIT: u8 = 1 << 2;
const DISCONTINUITY_RIGHT_BACK: u8 = 1 << 3;
const DISCONTINUITY_CYCLE: u8 = 1 << 4;

impl<const K: usize> DiscontinuityInputs<K> {
    pub fn empty(stats: DiscontinuityInputStats) -> Self {
        Self {
            unitigs: Vec::new(),
            labels: Vec::new(),
            stats,
        }
    }

    pub fn from_unitigs(
        unitigs: impl IntoIterator<Item = OwnedDiscontinuityUnitig<K>>,
        stats: DiscontinuityInputStats,
    ) -> Self {
        let mut inputs = Self::empty(stats);
        for unitig in unitigs {
            inputs.push_unitig(unitig);
        }
        inputs
    }

    pub fn push_unitig(&mut self, unitig: OwnedDiscontinuityUnitig<K>) -> usize {
        self.push_unitig_parts(
            &unitig.label,
            unitig.left_exit,
            unitig.right_exit,
            unitig.is_cycle,
        )
    }

    /// As [`Self::push_unitig`], from a borrowed label -- the production emit
    /// path hands labels out of a reused scratch buffer, so taking a slice
    /// here is what keeps that path allocation-free per unitig.
    pub(crate) fn push_unitig_parts(
        &mut self,
        label: &[u8],
        left_exit: Option<DiscontinuityEndpoint<K>>,
        right_exit: Option<DiscontinuityEndpoint<K>>,
        is_cycle: bool,
    ) -> usize {
        let index = self.unitigs.len();
        let label_start = self.labels.len();
        let label_len = label.len();
        assert!(u64::try_from(label_start).is_ok());
        assert!(u32::try_from(label_len).is_ok());
        self.labels.extend_from_slice(label);
        self.unitigs.push(DiscontinuityUnitig {
            label_start: label_start as u64,
            left_vertex: left_exit
                .map(|endpoint| endpoint.vertex)
                .unwrap_or_else(Kmer::zero),
            right_vertex: right_exit
                .map(|endpoint| endpoint.vertex)
                .unwrap_or_else(Kmer::zero),
            label_len: label_len as u32,
            flags: discontinuity_unitig_flags(left_exit, right_exit, is_cycle),
        });
        index
    }

    #[inline]
    pub fn label(&self, unitig_index: usize) -> &[u8] {
        self.unitigs[unitig_index].label(self)
    }

    #[inline]
    pub fn try_label(&self, unitig_index: usize) -> Option<&[u8]> {
        self.unitigs
            .get(unitig_index)
            .map(|unitig| unitig.label(self))
    }
}

impl<const K: usize> DiscontinuityUnitig<K> {
    #[inline]
    pub fn label<'a>(&self, inputs: &'a DiscontinuityInputs<K>) -> &'a [u8] {
        let start = self.label_start as usize;
        let end = start + self.label_len as usize;
        &inputs.labels[start..end]
    }

    #[inline]
    pub fn left_exit(&self) -> Option<DiscontinuityEndpoint<K>> {
        (self.flags & DISCONTINUITY_LEFT_EXIT != 0).then_some(DiscontinuityEndpoint {
            vertex: self.left_vertex,
            side: if self.flags & DISCONTINUITY_LEFT_BACK != 0 {
                Side::Back
            } else {
                Side::Front
            },
        })
    }

    #[inline]
    pub fn right_exit(&self) -> Option<DiscontinuityEndpoint<K>> {
        (self.flags & DISCONTINUITY_RIGHT_EXIT != 0).then_some(DiscontinuityEndpoint {
            vertex: self.right_vertex,
            side: if self.flags & DISCONTINUITY_RIGHT_BACK != 0 {
                Side::Back
            } else {
                Side::Front
            },
        })
    }

    #[inline]
    pub fn is_cycle(&self) -> bool {
        self.flags & DISCONTINUITY_CYCLE != 0
    }
}

struct ExternalDiscontinuityReader<const K: usize> {
    label_file: File,
    unitig_path: PathBuf,
    label_path: PathBuf,
    unitigs: usize,
}

impl<const K: usize> ExternalDiscontinuityReader<K> {
    fn open(inputs: &ExternalDiscontinuityInputs<K>) -> Result<Self, SerialCollationError> {
        let label_file =
            File::open(&inputs.label_path).map_err(|source| SerialCollationError::Io {
                path: inputs.label_path.clone(),
                source,
            })?;
        Ok(Self {
            label_file,
            unitig_path: inputs.unitig_path.clone(),
            label_path: inputs.label_path.clone(),
            unitigs: inputs.unitigs,
        })
    }

    fn read_label(
        &self,
        unitig: &DiscontinuityUnitig<K>,
        scratch: &mut Vec<u8>,
    ) -> Result<(), SerialCollationError> {
        scratch.resize(unitig.label_len as usize, 0);
        self.label_file
            .read_exact_at(scratch, unitig.label_start)
            .map_err(|source| SerialCollationError::Io {
                path: self.label_path.clone(),
                source,
            })
    }

    fn iter(&self) -> Result<ExternalDiscontinuityIter<K>, SerialCollationError> {
        let file = File::open(&self.unitig_path).map_err(|source| SerialCollationError::Io {
            path: self.unitig_path.clone(),
            source,
        })?;
        Ok(ExternalDiscontinuityIter {
            input: BufReader::with_capacity(1024 * 1024, file),
            path: self.unitig_path.clone(),
            remaining: self.unitigs,
        })
    }
}

struct ExternalDiscontinuityIter<const K: usize> {
    input: BufReader<File>,
    path: PathBuf,
    remaining: usize,
}

impl<const K: usize> ExternalDiscontinuityIter<K> {
    fn next_unitig(&mut self) -> Result<DiscontinuityUnitig<K>, SerialCollationError> {
        if self.remaining == 0 {
            return Err(SerialCollationError::MalformedCoordBucket(
                self.path.clone(),
            ));
        }
        self.remaining -= 1;
        read_discontinuity_unitig_from_reader(&mut self.input, &self.path)
    }
}

impl<const K: usize> Iterator for ExternalDiscontinuityIter<K> {
    type Item = Result<DiscontinuityUnitig<K>, SerialCollationError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        Some(self.next_unitig())
    }
}

/// Env-gated lock contention accounting (`CF3_RS_LOCK_PROFILE`).
///
/// Wait is the time from requesting a mutex to acquiring it; hold is the time
/// the guard lives. Totals print at phase finalization when the switch is
/// set, separating "the lock is fought over" from "the work under it is big"
/// -- the distinction the B4 review finding is gated on.
pub(crate) struct LockProfile {
    pub wait_nanos: AtomicU64,
    pub hold_nanos: AtomicU64,
    pub acquisitions: AtomicU64,
}

impl LockProfile {
    pub(crate) const fn new() -> Self {
        Self {
            wait_nanos: AtomicU64::new(0),
            hold_nanos: AtomicU64::new(0),
            acquisitions: AtomicU64::new(0),
        }
    }

    pub(crate) fn report(&self, label: &str) {
        let acquisitions = self.acquisitions.load(Ordering::Relaxed);
        if acquisitions == 0 {
            return;
        }
        eprintln!(
            "cuttlefish: lock profile: {label}: {acquisitions} acquisition(s), wait {:.3}s, hold {:.3}s",
            self.wait_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            self.hold_nanos.load(Ordering::Relaxed) as f64 / 1e9,
        );
    }
}

pub(crate) static EDGE_BUFFER_LOCK_PROFILE: LockProfile = LockProfile::new();

pub(crate) fn lock_profile_diagnostic() -> bool {
    static PROFILE: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *PROFILE.get_or_init(|| std::env::var_os("CF3_RS_LOCK_PROFILE").is_some())
}

/// Measures one wait-then-hold pair when profiling is on; free otherwise.
pub(crate) struct LockWait<'a> {
    profile: &'a LockProfile,
    started: Option<Instant>,
}

impl<'a> LockWait<'a> {
    #[inline]
    pub(crate) fn start(profile: &'a LockProfile) -> Self {
        Self {
            profile,
            started: lock_profile_diagnostic().then(Instant::now),
        }
    }

    /// Call immediately after the guard is acquired; drop the result when the
    /// guard is released (declare it after the guard so it drops first).
    #[inline]
    pub(crate) fn acquired(self) -> Option<LockHold<'a>> {
        self.started.map(|started| {
            self.profile
                .wait_nanos
                .fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
            self.profile.acquisitions.fetch_add(1, Ordering::Relaxed);
            LockHold {
                profile: self.profile,
                acquired: Instant::now(),
            }
        })
    }
}

pub(crate) struct LockHold<'a> {
    profile: &'a LockProfile,
    acquired: Instant,
}

impl Drop for LockHold<'_> {
    fn drop(&mut self) {
        self.profile
            .hold_nanos
            .fetch_add(self.acquired.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }
}

fn read_discontinuity_unitig_from_reader<const K: usize>(
    input: &mut impl Read,
    path: &Path,
) -> Result<DiscontinuityUnitig<K>, SerialCollationError> {
    let mut bytes = [0u8; 8];
    input
        .read_exact(&mut bytes)
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    Ok(DiscontinuityUnitig {
        label_start: 0,
        left_vertex: Kmer::zero(),
        right_vertex: Kmer::zero(),
        label_len: u32::from_le_bytes(bytes[..4].try_into().expect("label length")),
        flags: bytes[4],
    })
}

/// On-disk size of one compact discontinuity-unitig record: the label length,
/// the flag byte, and three bytes of padding.
const EXTERNAL_UNITIG_RECORD_LEN: usize = 8;

#[inline]
fn discontinuity_unitig_flags<const K: usize>(
    left_exit: Option<DiscontinuityEndpoint<K>>,
    right_exit: Option<DiscontinuityEndpoint<K>>,
    is_cycle: bool,
) -> u8 {
    let mut flags = 0u8;
    if let Some(endpoint) = left_exit {
        flags |= DISCONTINUITY_LEFT_EXIT;
        if endpoint.side == Side::Back {
            flags |= DISCONTINUITY_LEFT_BACK;
        }
    }
    if let Some(endpoint) = right_exit {
        flags |= DISCONTINUITY_RIGHT_EXIT;
        if endpoint.side == Side::Back {
            flags |= DISCONTINUITY_RIGHT_BACK;
        }
    }
    if is_cycle {
        flags |= DISCONTINUITY_CYCLE;
    }
    flags
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OwnedDiscontinuityUnitig<const K: usize> {
    pub graph_id: usize,
    pub label: Vec<u8>,
    pub left_exit: Option<DiscontinuityEndpoint<K>>,
    pub right_exit: Option<DiscontinuityEndpoint<K>>,
    pub is_cycle: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct DiscontinuityEndpoint<const K: usize> {
    pub vertex: Kmer<K>,
    pub side: Side,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialEdgeMatrix<const K: usize> {
    vertex_partitions: usize,
    blocks: Vec<Vec<Vec<DiscontinuityEdge<K>>>>,
    stats: SerialEdgeMatrixStats,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SerialEdgeMatrixStats {
    pub edges: u64,
    pub phi_edges: u64,
    pub diagonal_edges: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiscontinuityEdge<const K: usize> {
    pub first: MatrixEndpoint<K>,
    pub second: MatrixEndpoint<K>,
    pub weight: u64,
    pub unitig_bucket: u16,
    pub unitig_index: usize,
    pub unitig_exit_side: Side,
    pub phantom_unitig: Option<DiscontinuityEndpoint<K>>,
    pub swapped: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MatrixEndpoint<const K: usize> {
    Phi,
    Vertex(DiscontinuityEndpoint<K>),
}

impl<const K: usize> SerialEdgeMatrix<K> {
    pub fn new(vertex_partitions: usize) -> Result<Self, SerialEdgeMatrixError> {
        if vertex_partitions == 0 || !vertex_partitions.is_power_of_two() {
            return Err(SerialEdgeMatrixError::InvalidPartitionCount(
                vertex_partitions,
            ));
        }

        let partition_count = vertex_partitions + 1;
        Ok(Self {
            vertex_partitions,
            blocks: vec![vec![Vec::new(); partition_count]; partition_count],
            stats: SerialEdgeMatrixStats::default(),
        })
    }

    pub fn from_inputs(
        inputs: &DiscontinuityInputs<K>,
        vertex_partitions: usize,
    ) -> Result<Self, SerialEdgeMatrixError> {
        let mut matrix = Self::new(vertex_partitions)?;
        for (unitig_index, unitig) in inputs.unitigs.iter().enumerate() {
            match (unitig.left_exit(), unitig.right_exit()) {
                (Some(left), Some(right)) => matrix.add_edge(
                    MatrixEndpoint::Vertex(left),
                    MatrixEndpoint::Vertex(right),
                    1,
                    unitig_index,
                ),
                (Some(endpoint), None) => matrix.add_edge_with_orientation(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(endpoint),
                    1,
                    unitig_index,
                    Side::Front,
                ),
                (None, Some(endpoint)) => matrix.add_edge_with_orientation(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(endpoint),
                    1,
                    unitig_index,
                    Side::Back,
                ),
                (None, None) => {}
            }
        }
        Ok(matrix)
    }

    pub fn add_edge(
        &mut self,
        first: MatrixEndpoint<K>,
        second: MatrixEndpoint<K>,
        weight: u64,
        unitig_index: usize,
    ) {
        self.add_edge_with_orientation(first, second, weight, unitig_index, Side::Back);
    }

    pub fn add_edge_with_orientation(
        &mut self,
        first: MatrixEndpoint<K>,
        second: MatrixEndpoint<K>,
        weight: u64,
        unitig_index: usize,
        unitig_exit_side: Side,
    ) {
        self.add_edge_with_orientation_and_phantom(
            first,
            second,
            weight,
            unitig_index,
            unitig_exit_side,
            None,
        );
    }

    pub fn add_edge_with_orientation_and_phantom(
        &mut self,
        first: MatrixEndpoint<K>,
        second: MatrixEndpoint<K>,
        weight: u64,
        unitig_index: usize,
        unitig_exit_side: Side,
        phantom_unitig: Option<DiscontinuityEndpoint<K>>,
    ) {
        let first_partition = self.partition(first);
        let second_partition = self.partition(second);
        let swapped = first_partition > second_partition;
        let unitig_exit_side = if swapped {
            unitig_exit_side.inverse()
        } else {
            unitig_exit_side
        };
        let (row, col, first, second) = if swapped {
            (second_partition, first_partition, second, first)
        } else {
            (first_partition, second_partition, first, second)
        };

        self.stats.edges += 1;
        if first.is_phi() || second.is_phi() {
            self.stats.phi_edges += 1;
        }
        if row == col {
            self.stats.diagonal_edges += 1;
        }

        self.blocks[row][col].push(DiscontinuityEdge {
            first,
            second,
            weight,
            unitig_bucket: 0,
            unitig_index,
            unitig_exit_side,
            phantom_unitig,
            swapped,
        });
    }

    #[inline]
    pub const fn vertex_partitions(&self) -> usize {
        self.vertex_partitions
    }

    #[inline]
    pub const fn partition_count(&self) -> usize {
        self.vertex_partitions + 1
    }

    #[inline]
    pub const fn stats(&self) -> SerialEdgeMatrixStats {
        self.stats
    }

    #[inline]
    pub fn partition(&self, endpoint: MatrixEndpoint<K>) -> usize {
        match endpoint {
            MatrixEndpoint::Phi => 0,
            MatrixEndpoint::Vertex(endpoint) => {
                ((endpoint.vertex.hash64(0) as usize) & (self.vertex_partitions - 1)) + 1
            }
        }
    }

    #[inline]
    pub fn block(&self, row: usize, col: usize) -> &[DiscontinuityEdge<K>] {
        assert!(row <= col);
        &self.blocks[row][col]
    }

    pub fn edges(&self) -> impl Iterator<Item = &DiscontinuityEdge<K>> {
        self.blocks
            .iter()
            .enumerate()
            .flat_map(|(row, blocks)| blocks[row..].iter())
            .flat_map(|block| block.iter())
    }
}

impl<const K: usize> MatrixEndpoint<K> {
    #[inline]
    pub const fn is_phi(self) -> bool {
        matches!(self, Self::Phi)
    }
}

const BLOCKED_EDGE_WRITE_BUFFER_BYTES: usize = 256 * 1024;

/// A run of one block's bytes inside its container file.
///
/// Always a whole number of records: a block's buffer only ever receives
/// complete `record_len` records and is flushed wholesale, so concatenating a
/// block's extents in write order reproduces its record stream exactly.
/// `len` is 64-bit because adjacent extents coalesce, so a run is not bounded
/// by the write buffer.
#[derive(Debug, Clone, Copy)]
struct BlockExtent {
    offset: u64,
    len: u64,
}

#[derive(Debug, Default)]
struct BlockedEdgeBlock {
    /// Where this block's flushed bytes live, in the order they were written.
    extents: Vec<BlockExtent>,
    edges: usize,
    record_len: usize,
    buffer: Vec<u8>,
}

/// Which axis of the matrix shares a physical file.
///
/// Contraction reads a column and expansion reads a row, so no single choice
/// makes both sequential. Both read their blocks as record-aligned pieces of
/// at most `BLOCK_READ_TASK_BYTES`, sorted by where the pieces lie. Under the
/// favoured axis they all lie in one file, so each worker's share is a
/// sequential sweep; the other axis reads one block from each of many files.
/// Expansion is the heavier phase, so rows are the default.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum EdgeContainerAxis {
    Row,
    Column,
}

fn edge_container_axis() -> EdgeContainerAxis {
    static AXIS: std::sync::OnceLock<EdgeContainerAxis> = std::sync::OnceLock::new();
    *AXIS.get_or_init(
        || match std::env::var("CF3_RS_EDGE_CONTAINER_AXIS").as_deref() {
            Ok("column") => EdgeContainerAxis::Column,
            _ => EdgeContainerAxis::Row,
        },
    )
}

/// How many files the φ row's blocks are spread over under the row axis, one
/// per group of adjacent columns.
///
/// Most edges have a φ endpoint (63% at k = 63 on the HPRC release 2
/// pangenome), so the φ row holds most of the matrix's bytes, and every local
/// subgraph appends to all of its blocks. Kept in one file, like any other
/// row, its writes serialize on that file: a buffered write takes the file's
/// inode lock, so several threads write one file little faster than one does.
/// Spread over several files, the φ row is written in parallel, while each of
/// its blocks still lies in a single file. Nothing reads the φ row as a
/// whole: contraction reads one φ block per column, and expansion reads each
/// partition's φ block alone.
const DEFAULT_PHI_EDGE_FILES: usize = 8;

/// The φ row's file count: `CF3_RS_PHI_EDGE_FILES` overrides
/// `DEFAULT_PHI_EDGE_FILES`, and 1 keeps the φ row in one file like every
/// other row.
fn phi_edge_file_count() -> usize {
    static FILES: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *FILES.get_or_init(|| {
        std::env::var("CF3_RS_PHI_EDGE_FILES")
            .ok()
            .and_then(|value| value.parse().ok())
            .filter(|&files| files > 0)
            .unwrap_or(DEFAULT_PHI_EDGE_FILES)
    })
}

/// Which file each block of the matrix goes to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct EdgeContainerPlan {
    /// Files shared out among the rows (or columns): one each where the
    /// descriptor budget allows, otherwise fewer, taken round-robin.
    axis_files: usize,
    /// Column groups the φ row is split into. The first stays in the row's
    /// own file and each of the others gets a file of its own; 1 when the φ
    /// row is not split.
    phi_groups: usize,
}

impl EdgeContainerPlan {
    /// Plans the files for a matrix of `partition_count` rows within `budget`
    /// descriptors, splitting the φ row into up to `phi_files` column groups.
    ///
    /// The rows come first: the φ row is split only once every row has a file
    /// of its own, and only under the row axis, since under the column axis
    /// its blocks already lie in every column's file. It never has more groups
    /// than it has blocks.
    fn new(
        partition_count: usize,
        axis: EdgeContainerAxis,
        budget: usize,
        phi_files: usize,
    ) -> Self {
        let axis_files = partition_count.min(budget.max(1));
        let phi_groups = if axis == EdgeContainerAxis::Row && axis_files == partition_count {
            phi_files
                .min(partition_count.saturating_sub(1))
                .min(budget.saturating_add(1).saturating_sub(axis_files))
                .max(1)
        } else {
            1
        };
        Self {
            axis_files,
            phi_groups,
        }
    }

    fn files(&self) -> usize {
        self.axis_files + self.phi_groups - 1
    }
}

/// The physical files backing the edge matrix.
///
/// One file per container rather than one per block, cutting a 129x129 matrix
/// from 16,641 files to 129, and to 136 with the φ row in eight. Appends
/// reserve space with an atomic cursor and then pwrite, so no container-wide
/// lock is held and nothing is opened or closed per flush.
#[derive(Debug)]
struct EdgeContainers {
    /// The rows' (or columns') files, then the φ row's other groups' files.
    files: Vec<EdgeContainerFile>,
    axis: EdgeContainerAxis,
    partition_count: usize,
    axis_files: usize,
    phi_groups: usize,
}

#[derive(Debug)]
struct EdgeContainerFile {
    path: PathBuf,
    file: File,
    cursor: AtomicU64,
}

impl EdgeContainers {
    fn create(dir: &Path, partition_count: usize) -> Result<Self, SerialCollationError> {
        // Never a floor: the per-block files this replaced were opened and
        // closed per flush, so a tight limit narrowed the fanout planners
        // rather than failing the build.
        let budget = open_file_limit()
            .saturating_sub(current_open_file_count())
            .saturating_sub(RESERVED_NON_MATRIX_DESCRIPTORS)
            / 2;
        let axis = edge_container_axis();
        let plan = EdgeContainerPlan::new(partition_count, axis, budget, phi_edge_file_count());
        if plan.axis_files < partition_count {
            eprintln!(
                "cuttlefish: descriptor budget allows {} edge-matrix container(s) rather than {partition_count}",
                plan.axis_files
            );
        }
        eprintln!(
            "cuttlefish: edge matrix in {} file(s), the φ row's blocks in {} of them",
            plan.files(),
            plan.phi_groups
        );
        Self::create_with(dir, partition_count, axis, plan)
    }

    fn create_with(
        dir: &Path,
        partition_count: usize,
        axis: EdgeContainerAxis,
        plan: EdgeContainerPlan,
    ) -> Result<Self, SerialCollationError> {
        // Row (or column) `index` keeps the name it has always had; the φ
        // row's other groups are named for row 0 and their group.
        let names = (0..plan.axis_files)
            .map(|index| format!("{index:05}.edge"))
            .chain((1..plan.phi_groups).map(|group| format!("00000-{group:02}.edge")));
        let mut files = Vec::with_capacity(plan.files());
        for name in names {
            let path = dir.join(name);
            let file = OpenOptions::new()
                .create(true)
                .truncate(true)
                .read(true)
                .write(true)
                .open(&path)
                .map_err(|source| SerialCollationError::Io {
                    path: path.clone(),
                    source,
                })?;
            files.push(EdgeContainerFile {
                path,
                file,
                cursor: AtomicU64::new(0),
            });
        }
        Ok(Self {
            files,
            axis,
            partition_count,
            axis_files: plan.axis_files,
            phi_groups: plan.phi_groups,
        })
    }

    #[inline]
    fn container_index(&self, block_index: usize) -> usize {
        let row = block_index / self.partition_count;
        let col = block_index % self.partition_count;
        let axis_index = match self.axis {
            EdgeContainerAxis::Row => {
                if row == 0 && self.phi_groups > 1 {
                    let group = self.phi_group(col);
                    if group != 0 {
                        return self.axis_files + group - 1;
                    }
                }
                row
            }
            EdgeContainerAxis::Column => col,
        };
        // One file per row is the natural mapping and what a normal descriptor
        // limit allows. Under a tight one, rows share files: the cursor is
        // atomic so concurrent appends stay safe, and a shared container only
        // costs read locality, because a row's planned runs simply see the
        // other rows' bytes as gaps.
        axis_index % self.axis_files
    }

    /// The column group of the φ row's block in column `col`. Its blocks are
    /// in columns `1..partition_count`, split into runs of adjacent columns
    /// as even as they divide.
    #[inline]
    fn phi_group(&self, col: usize) -> usize {
        col.saturating_sub(1) * self.phi_groups / (self.partition_count - 1)
    }

    #[inline]
    fn container_for(&self, block_index: usize) -> &EdgeContainerFile {
        &self.files[self.container_index(block_index)]
    }

    /// Appends `bytes` for `block_index`, returning where they landed.
    fn append(
        &self,
        block_index: usize,
        bytes: &[u8],
    ) -> Result<BlockExtent, SerialCollationError> {
        let container = self.container_for(block_index);
        let offset = container
            .cursor
            .fetch_add(bytes.len() as u64, Ordering::Relaxed);
        container
            .file
            .write_all_at(bytes, offset)
            .map_err(|source| SerialCollationError::Io {
                path: container.path.clone(),
                source,
            })?;
        Ok(BlockExtent {
            offset,
            len: bytes.len() as u64,
        })
    }

    /// Reads one run in a single call.
    fn read_run(&self, run: &ContainerRun) -> Result<Vec<u8>, SerialCollationError> {
        let container = &self.files[run.container];
        let mut bytes = vec![0u8; run.len];
        container
            .file
            .read_exact_at(&mut bytes, run.offset)
            .map_err(|source| SerialCollationError::Io {
                path: container.path.clone(),
                source,
            })?;
        Ok(bytes)
    }

    /// Reads every extent of a block on the calling thread, reassembled in
    /// write order.
    ///
    /// Only for small blocks: contraction reads each column's diagonal block
    /// this way. The other blocks are read in parallel tasks; see
    /// `BlockedEdgeMatrix::push_block_read_tasks`. Extents close together
    /// still share a read, and a block's own extents coalesce whenever it
    /// flushed twice with no interleaving writer between.
    fn read_block(
        &self,
        block_index: usize,
        extents: &[BlockExtent],
    ) -> Result<Vec<u8>, SerialCollationError> {
        let container = self.container_for(block_index);
        let total: usize = extents.iter().map(|extent| extent.len as usize).sum();
        let mut bytes = vec![0u8; total];
        for run in plan_container_runs(self.container_index(block_index), extents) {
            // A run holding one whole extent reads straight into place; only a
            // run that merged several needs the intermediate buffer.
            if let [only] = run.extents.as_slice()
                && only.len == run.len
            {
                container
                    .file
                    .read_exact_at(
                        &mut bytes[only.dest_offset..only.dest_offset + only.len],
                        run.offset,
                    )
                    .map_err(|source| SerialCollationError::Io {
                        path: container.path.clone(),
                        source,
                    })?;
                continue;
            }
            let buffer = self.read_run(&run)?;
            for extent in &run.extents {
                bytes[extent.dest_offset..extent.dest_offset + extent.len]
                    .copy_from_slice(&buffer[extent.run_offset..extent.run_offset + extent.len]);
            }
        }
        Ok(bytes)
    }

    fn path_for(&self, block_index: usize) -> PathBuf {
        self.container_for(block_index).path.clone()
    }
}

/// What expanding one partition yields: the phantom records it could not
/// resolve locally, then the edge path-info, inferred-vertex and unresolved
/// counts it accumulated.
type ExpandedPartition<const K: usize> = (
    Vec<(StitchedCoordRecord, DiscontinuityEndpoint<K>)>,
    u64,
    u64,
    u64,
);

/// Which part of row `partition` an expansion read task holds, and so how
/// its edges expand.
#[derive(Debug, Clone, Copy)]
enum ExpansionBlock {
    /// Block `(partition, col)` with `col > partition`: each edge's far
    /// vertex is inferred into `col`'s path-info bucket, and weight-1 edges
    /// emit.
    Row(usize),
    /// Block `(partition, partition)`, the original diagonal edges: weight-1
    /// edges emit.
    Diagonal,
    /// Block `(0, partition)`, the φ edges: weight-1 edges emit.
    Phi,
}

/// What every expansion read task of a partition shares.
struct ExpansionEmitContext<'a, 'w, const K: usize> {
    map: &'a ExpansionPathInfoTable<K>,
    path_info_files: &'a VertexPathInfoFiles,
    edge_writers: &'a ConcurrentStitchedCoordWriters<'w>,
    ranges: &'a [ExternalLocalUnitigRange],
    range_index: &'a ExternalRangeIndex,
    ranges_per_bucket: usize,
    error_path: &'a Path,
    io: &'a ExpansionIoTimes,
}

/// Worker time the expansion edge pass spends in I/O, summed over its
/// workers, in nanoseconds, for the phase log.
#[derive(Default)]
struct ExpansionIoTimes {
    /// Reading the tasks' bytes from the edge matrix's files.
    block_reads: AtomicU64,
    /// Opening, writing and closing later partitions' path-info files, to
    /// append the path-info a row task inferred. A file kept open is only
    /// written.
    append_opens: AtomicU64,
    append_writes: AtomicU64,
    append_closes: AtomicU64,
    appends: AtomicU64,
    appended_bytes: AtomicU64,
    /// Handing the emitted path records to their buckets' writers, waits
    /// for a bucket's lock and its writes included.
    path_record_writes: AtomicU64,
}

impl ExpansionIoTimes {
    fn add(counter: &AtomicU64, elapsed: Duration) {
        counter.fetch_add(
            u64::try_from(elapsed.as_nanos()).unwrap_or(u64::MAX),
            Ordering::Relaxed,
        );
    }

    fn seconds(counter: &AtomicU64) -> f64 {
        counter.load(Ordering::Relaxed) as f64 / 1e9
    }
}

/// One expansion worker's reusable buffers.
struct ExpansionScratch {
    /// A file task's bytes.
    read: Vec<u8>,
    /// Path-info records of the vertices a row task inferred, all for its
    /// block's column.
    vertex_records: Vec<u8>,
    /// Emitted path records, staged per bucket.
    path_records: Vec<Vec<StitchedCoordRecord>>,
    /// The buckets `path_records` holds records for.
    used_path_buckets: Vec<usize>,
}

/// Descriptors left for everything the edge matrix shares the build with:
/// the bucket containers still open for reading, local-unitig buckets, stitch
/// writers and the coordinate-bucket fanout.
const RESERVED_NON_MATRIX_DESCRIPTORS: usize = 192;

/// Runs merge across gaps below this. Reading a short gap costs less than a
/// second syscall and a second seek.
const CONTAINER_READ_GAP_BYTES: u64 = 1024 * 1024;

/// Runs are capped here so a merged run's transient buffer stays bounded.
const CONTAINER_RUN_BYTES: u64 = 16 * 1024 * 1024;

/// Where one extent's bytes sit inside a planned run.
#[derive(Debug, Clone, Copy)]
struct RunExtent {
    /// Offset of these bytes within the run's buffer.
    run_offset: usize,
    /// Offset of these bytes within the block, reassembled in write order.
    dest_offset: usize,
    len: usize,
}

/// One contiguous span of a container to be read in a single call.
#[derive(Debug)]
struct ContainerRun {
    container: usize,
    offset: u64,
    len: usize,
    extents: Vec<RunExtent>,
}

/// Plans the reads of one block's `extents`, which lie in the container
/// `container`: extents close together merge into one run, read in a single
/// call.
fn plan_container_runs(container: usize, extents: &[BlockExtent]) -> Vec<ContainerRun> {
    let mut placed = Vec::new();
    let mut dest_offset = 0usize;
    for extent in extents {
        if extent.len != 0 {
            placed.push((extent.offset, extent.len, dest_offset));
        }
        dest_offset += extent.len as usize;
    }
    placed.sort_unstable_by_key(|(offset, ..)| *offset);

    let mut runs: Vec<ContainerRun> = Vec::new();
    for (offset, len, dest_offset) in placed {
        let end = offset + len;
        // Reservations within a container are disjoint, so the sorted extents
        // never overlap and `offset >= run_end` always holds.
        let merge = runs.last().is_some_and(|run| {
            let run_end = run.offset + run.len as u64;
            offset >= run_end
                && offset - run_end <= CONTAINER_READ_GAP_BYTES
                && end - run.offset <= CONTAINER_RUN_BYTES
        });
        if merge && let Some(run) = runs.last_mut() {
            let run_offset = (offset - run.offset) as usize;
            run.len = (end - run.offset) as usize;
            run.extents.push(RunExtent {
                run_offset,
                dest_offset,
                len: len as usize,
            });
        } else {
            runs.push(ContainerRun {
                container,
                offset,
                len: len as usize,
                extents: vec![RunExtent {
                    run_offset: 0,
                    dest_offset,
                    len: len as usize,
                }],
            });
        }
    }
    runs
}

#[derive(Debug)]
struct BlockedEdgeMatrix<const K: usize> {
    dir: PathBuf,
    vertex_partitions: usize,
    containers: Arc<EdgeContainers>,
    blocks: Vec<BlockedEdgeBlock>,
    stats: SerialEdgeMatrixStats,
    phantom: PhantomData<[(); K]>,
}

struct PreparedBlockedEdge {
    block: usize,
    bytes: [u8; 74],
    phi: bool,
    diagonal: bool,
}

enum BlockedReadTask<'a> {
    File {
        file: &'a File,
        path: &'a Path,
        offset: u64,
        len: usize,
    },
    Memory(&'a [u8]),
}

/// The most bytes one block read task covers: a whole number of records, so
/// a task's bytes never split one.
const BLOCK_READ_TASK_BYTES: usize = 1024 * 1024;

/// A [`BlockedReadTask`] with the block part it holds and where its bytes
/// live.
struct KeyedReadTask<'a, T> {
    /// `(container, offset)` for a task in a file, and `(usize::MAX, 0)` for
    /// one in a block's unflushed buffer, so sorting puts files first, each
    /// front to back.
    key: (usize, u64),
    tag: T,
    record_len: usize,
    source: BlockedReadTask<'a>,
}

impl BlockedReadTask<'_> {
    /// The task's bytes: read into `scratch` from its file, or its buffer
    /// slice as it is.
    fn bytes<'b>(&'b self, scratch: &'b mut [u8]) -> Result<&'b [u8], SerialCollationError> {
        match *self {
            Self::File {
                file,
                path,
                offset,
                len,
            } => {
                file.read_exact_at(&mut scratch[..len], offset)
                    .map_err(|source| SerialCollationError::Io {
                        path: path.to_path_buf(),
                        source,
                    })?;
                Ok(&scratch[..len])
            }
            Self::Memory(bytes) => Ok(bytes),
        }
    }
}

struct ConcurrentBlockedAppend {
    /// Extents this block owns. Their order need not be the order the edges
    /// were appended in: local contraction's writer threads can finish two of
    /// one block's buffers out of order. Nothing reads a block as a sequence.
    /// Contraction reads a column's extents sorted by file offset and scans
    /// them in parallel, and expansion processes a row's blocks in parallel
    /// chunks, so a block is a multiset of records, as it already was across
    /// the interleaved appends of concurrent workers.
    ///
    /// Every `.lock()` on these mutexes swallows poison with `into_inner()`.
    /// That is sound only because the release profile sets `panic = "abort"`:
    /// a worker cannot panic mid-append and leave a half-written buffer for
    /// the next writer to extend, which would silently break the
    /// extents-plus-buffer == edges * record_len invariant. A future move
    /// away from abort-on-panic must revisit every such site.
    extents: Mutex<Vec<BlockExtent>>,
    record_len: usize,
    buffer: Mutex<Vec<u8>>,
    edges: AtomicUsize,
}

struct ConcurrentBlockedEdgeWriters {
    containers: Arc<EdgeContainers>,
    partition_count: usize,
    blocks: Vec<ConcurrentBlockedAppend>,
    phi_edges: AtomicU64,
    diagonal_edges: AtomicU64,
    /// A block's buffer is written out once the next record would take it past
    /// this many bytes: `BLOCKED_EDGE_WRITE_BUFFER_BYTES` outside tests.
    buffer_bytes: usize,
    /// The writer threads' queue, when there are writer threads. Only local
    /// contraction runs them; see `EdgeSpillQueue`.
    spills: Option<EdgeSpillQueue>,
}

impl ConcurrentBlockedEdgeWriters {
    #[cfg(test)]
    /// Appends a single prepared edge. The production writers batch, so only tests reach this.
    /// Single-edge append, kept for tests that build a matrix by hand; the
    /// production path always batches through `add_prepared_edges`.
    #[cfg(test)]
    fn add(&self, edge: &PreparedBlockedEdge) -> Result<(), SerialCollationError> {
        let block = &self.blocks[edge.block];
        let mut buffer = block
            .buffer
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        if buffer.len() + block.record_len > self.buffer_bytes {
            self.spill(edge.block, &mut buffer)?;
        }
        buffer.extend_from_slice(&edge.bytes[..block.record_len]);
        block.edges.fetch_add(1, Ordering::Relaxed);
        Ok(())
    }

    fn new<const K: usize>(matrix: &BlockedEdgeMatrix<K>) -> Self {
        Self {
            partition_count: matrix.partition_count(),
            containers: Arc::clone(&matrix.containers),
            blocks: matrix
                .blocks
                .iter()
                .map(|block| ConcurrentBlockedAppend {
                    extents: Mutex::new(Vec::new()),
                    record_len: block.record_len,
                    buffer: Mutex::new(Vec::new()),
                    edges: AtomicUsize::new(0),
                })
                .collect(),
            phi_edges: AtomicU64::new(0),
            diagonal_edges: AtomicU64::new(0),
            buffer_bytes: BLOCKED_EDGE_WRITE_BUFFER_BYTES,
            spills: None,
        }
    }

    /// Gives these writers a queue for `writers` writer threads, which the
    /// caller runs with `run_spill_writer`. With none, each worker writes its
    /// own full buffers, still outside the block's lock.
    fn with_spill_writers(mut self, workers: usize, writers: usize) -> Self {
        if writers > 0 {
            // Two buffers in flight per worker and one per writer before a
            // worker waits for one: room for the φ row's blocks, which tend
            // to fill together, to queue at once.
            let capacity = 2 * workers.max(1) + writers;
            self.spills = Some(EdgeSpillQueue::new(capacity, self.buffer_bytes));
        }
        self
    }

    fn add_batch(&self, edges: &[PreparedBlockedEdge]) -> Result<(), SerialCollationError> {
        if edges.is_empty() {
            return Ok(());
        }
        let block = &self.blocks[edges[0].block];
        let wait = LockWait::start(&EDGE_BUFFER_LOCK_PROFILE);
        let mut buffer = block
            .buffer
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        let _hold = wait.acquired();
        for edge in edges {
            debug_assert_eq!(edge.block, edges[0].block);
            if buffer.len() + block.record_len > self.buffer_bytes {
                self.spill(edges[0].block, &mut buffer)?;
            }
            buffer.extend_from_slice(&edge.bytes[..block.record_len]);
        }
        block.edges.fetch_add(edges.len(), Ordering::Relaxed);
        Ok(())
    }

    /// Appends one subgraph's edges, rebased onto its unitigs.
    ///
    /// A block's lock is held only to copy records into its buffer. A full
    /// buffer is swapped for the worker's empty `scratch.spare` and written
    /// once the lock is released: by a writer thread when there are any, else
    /// by this worker. A write that blocks therefore holds up only the thread
    /// doing it, where it used to hold the block's lock, and every subgraph
    /// appends to all of the φ row's blocks.
    ///
    /// Edges are grouped by block with a counting sort rather than by sorting
    /// the 88-byte prepared edges, and blocks are visited in the order the
    /// subgraph first names them, so workers do not all walk the φ row in
    /// the same order.
    fn add_prepared_edges<const K: usize>(
        &self,
        edges: &[PreparedBlockedEdge],
        unitig_base: usize,
        unitig_bucket: u16,
        scratch: &mut EdgeAppendScratch,
    ) -> Result<(), SerialCollationError> {
        if edges.is_empty() {
            return Ok(());
        }
        scratch.group(edges, self.blocks.len());
        let EdgeAppendScratch {
            order, runs, spare, ..
        } = scratch;
        if spare.is_none() {
            *spare = Some(Vec::with_capacity(self.buffer_bytes));
        }
        let unitig_off = blocked_edge_unitig_offset::<K>();
        let mut phi = 0u64;
        let mut diagonal = 0u64;
        let mut start = 0;
        for &(block_id, end) in runs.iter() {
            let block = &self.blocks[block_id];
            let run = &order[start..end];
            start = end;
            let mut next = 0;
            while next < run.len() {
                let mut full = None;
                {
                    let wait = LockWait::start(&EDGE_BUFFER_LOCK_PROFILE);
                    let mut buffer = block.buffer.lock().unwrap_or_else(PoisonError::into_inner);
                    let _hold = wait.acquired();
                    let first = next;
                    while next < run.len() {
                        if buffer.len() + block.record_len > self.buffer_bytes {
                            // One swap per hold. Should the fresh buffer fill
                            // as well, the lock is released to hand off the
                            // first and fetch another spare.
                            if full.is_some() {
                                break;
                            }
                            let fresh = spare.take().expect("a spare buffer is held between swaps");
                            full = Some(std::mem::replace(&mut *buffer, fresh));
                        }
                        let edge = &edges[run[next]];
                        let mut bytes = edge.bytes;
                        add_unitig_base_to_encoded_edge::<K>(&mut bytes, unitig_off, unitig_base);
                        set_encoded_edge_unitig_bucket::<K>(&mut bytes, unitig_bucket);
                        buffer.extend_from_slice(&bytes[..block.record_len]);
                        // Counted here rather than in two further passes over `edges`.
                        phi += u64::from(edge.phi);
                        diagonal += u64::from(edge.diagonal);
                        next += 1;
                    }
                    block.edges.fetch_add(next - first, Ordering::Relaxed);
                }
                if let Some(full) = full {
                    self.write_out(block_id, full, spare)?;
                }
            }
        }
        self.phi_edges.fetch_add(phi, Ordering::Relaxed);
        self.diagonal_edges.fetch_add(diagonal, Ordering::Relaxed);
        Ok(())
    }

    /// Writes out a full buffer swapped out of `block_id`, and leaves an empty
    /// buffer in `spare`. With writer threads, the full buffer is queued for
    /// them in exchange for an emptied one, which once the queue is full means
    /// waiting for a writer. Without, this thread writes it and keeps it,
    /// emptied, as its spare.
    fn write_out(
        &self,
        block_id: usize,
        mut full: Vec<u8>,
        spare: &mut Option<Vec<u8>>,
    ) -> Result<(), SerialCollationError> {
        let empty = match &self.spills {
            Some(queue) => queue
                .exchange(block_id, full)
                .map_err(|EdgeSpillFailed| self.spill_failed_error())?,
            None => {
                self.spill(block_id, &mut full)?;
                full
            }
        };
        *spare = Some(empty);
        Ok(())
    }

    /// What a worker returns when a writer thread has failed. The writer's
    /// own error is the one reported: see `take_spill_error`.
    fn spill_failed_error(&self) -> SerialCollationError {
        SerialCollationError::Io {
            path: self.containers.path_for(0),
            source: std::io::Error::other("an edge-matrix writer thread failed"),
        }
    }

    /// A writer thread: writes queued buffers until the queue is closed and
    /// empty. After any writer fails, the rest of the queue is handed back
    /// unwritten, so that no worker waits for an empty buffer that never comes.
    fn run_spill_writer(&self) {
        let Some(queue) = &self.spills else {
            return;
        };
        while let Some((block_id, mut buffer, failed)) = queue.next_full() {
            if !failed {
                let started = Instant::now();
                let bytes = buffer.len() as u64;
                match self.spill(block_id, &mut buffer) {
                    Ok(()) => queue.record_write(bytes, started.elapsed()),
                    Err(err) => queue.fail(err),
                }
            }
            buffer.clear();
            queue.give_back(buffer);
        }
    }

    /// Queues every block's partly filled buffer, so that the writer threads
    /// write the last of the matrix in parallel. Call once the workers have
    /// stopped, and before closing the queue.
    fn queue_partial_buffers(&self) {
        let Some(queue) = &self.spills else {
            return;
        };
        for (block_id, block) in self.blocks.iter().enumerate() {
            let buffer =
                std::mem::take(&mut *block.buffer.lock().unwrap_or_else(PoisonError::into_inner));
            if !buffer.is_empty() && queue.push_final(block_id, buffer).is_err() {
                // A writer failed; that error is the one to report.
                return;
            }
        }
    }

    /// The first error a writer thread hit, if any. It outranks any worker's
    /// error, which may only say that a writer failed.
    fn take_spill_error(&self) -> Option<SerialCollationError> {
        self.spills.as_ref().and_then(EdgeSpillQueue::take_error)
    }

    fn finish_into<const K: usize>(
        &self,
        matrix: &mut BlockedEdgeMatrix<K>,
    ) -> Result<(), SerialCollationError> {
        let mut edges = 0u64;
        for (block_index, (block, target)) in self.blocks.iter().zip(&mut matrix.blocks).enumerate()
        {
            let mut buffer = block
                .buffer
                .lock()
                .unwrap_or_else(|poison| poison.into_inner());
            if !buffer.is_empty() {
                self.spill(block_index, &mut buffer)?;
            }
            // Contraction builds a second writer set over a matrix that local
            // contraction already filled, so these extents extend what is there
            // rather than replacing it.
            for extent in std::mem::take(
                &mut *block
                    .extents
                    .lock()
                    .unwrap_or_else(|poison| poison.into_inner()),
            ) {
                push_coalesced_extent(&mut target.extents, extent);
            }
            target.edges = block.edges.load(Ordering::Relaxed);
            edges += target.edges as u64;
        }
        matrix.stats.edges = edges;
        matrix.stats.phi_edges = self.phi_edges.load(Ordering::Relaxed);
        matrix.stats.diagonal_edges = self.diagonal_edges.load(Ordering::Relaxed);
        Ok(())
    }

    /// Hands one block's flushed bytes *and* its edge count to the matrix.
    ///
    /// Both must move together. Under the old per-block-file design the
    /// appender wrote to the very path the matrix block already knew, via
    /// `O_APPEND`, so the count was the only thing that had to be transferred.
    /// Now the container holds the bytes and only the matrix's extent list can
    /// find them again, so transferring one without the other silently loses
    /// every edge reinserted during contraction.
    ///
    /// Flush the matrix's own buffer before calling this: extents are read back
    /// in list order, so the merged list must follow write order.
    fn merge_block_into<const K: usize>(
        &self,
        matrix: &mut BlockedEdgeMatrix<K>,
        row: usize,
        col: usize,
    ) -> Result<usize, SerialCollationError> {
        let block_index = row * self.partition_count + col;
        self.flush_block(block_index)?;
        let block = &self.blocks[block_index];
        let target = &mut matrix.blocks[block_index];
        for extent in std::mem::take(
            &mut *block
                .extents
                .lock()
                .unwrap_or_else(|poison| poison.into_inner()),
        ) {
            push_coalesced_extent(&mut target.extents, extent);
        }
        let added = block.edges.swap(0, Ordering::Relaxed);
        target.edges += added;
        debug_assert_eq!(
            target.extents.iter().map(|e| e.len as usize).sum::<usize>() + target.buffer.len(),
            target.edges * target.record_len,
            "block {block_index} extents and edge count disagree after merge",
        );
        Ok(added)
    }

    /// Appends a block's staged bytes to its container and records the extent.
    ///
    /// A block that flushes twice with nothing interleaved lands its bytes
    /// contiguously, so the extents merge and every later read of that block
    /// issues one call instead of two.
    fn spill(&self, block_index: usize, buffer: &mut Vec<u8>) -> Result<(), SerialCollationError> {
        if buffer.is_empty() {
            return Ok(());
        }
        let extent = self.containers.append(block_index, buffer)?;
        let mut extents = self.blocks[block_index]
            .extents
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        push_coalesced_extent(&mut extents, extent);
        buffer.clear();
        Ok(())
    }

    fn flush_block(&self, block_id: usize) -> Result<(), SerialCollationError> {
        let block = &self.blocks[block_id];
        let mut buffer = block
            .buffer
            .lock()
            .unwrap_or_else(|poison| poison.into_inner());
        if !buffer.is_empty() {
            self.spill(block_id, &mut buffer)?;
        }
        Ok(())
    }
}

/// Records `extent`, extending the previous one when the bytes are adjacent.
fn push_coalesced_extent(extents: &mut Vec<BlockExtent>, extent: BlockExtent) {
    match extents.last_mut() {
        Some(last) if last.offset + last.len == extent.offset => last.len += extent.len,
        _ => extents.push(extent),
    }
}

/// A local-contraction worker's scratch for appending its edges, kept from
/// one subgraph to the next.
#[derive(Default)]
struct EdgeAppendScratch {
    /// Per-block edge counts while grouping; all zero between calls.
    counts: Vec<usize>,
    /// Indices of the edges being appended, grouped by block.
    order: Vec<usize>,
    /// Each block the edges name, with the end of its group in `order`, in
    /// the order the edges first name it.
    runs: Vec<(usize, usize)>,
    /// This worker's empty buffer, swapped for a block's full one under the
    /// block's lock, so that the full one is written after the lock is
    /// released.
    spare: Option<Vec<u8>>,
}

impl EdgeAppendScratch {
    /// Groups `edges` by block with a counting sort, filling `order` and
    /// `runs`.
    fn group(&mut self, edges: &[PreparedBlockedEdge], blocks: usize) {
        if self.counts.len() < blocks {
            self.counts.resize(blocks, 0);
        }
        self.runs.clear();
        for edge in edges {
            let count = &mut self.counts[edge.block];
            if *count == 0 {
                self.runs.push((edge.block, 0));
            }
            *count += 1;
        }
        // Each count becomes the start of its group...
        let mut offset = 0;
        for &(block, _) in &self.runs {
            offset += std::mem::replace(&mut self.counts[block], offset);
        }
        self.order.clear();
        self.order.resize(edges.len(), 0);
        for (index, edge) in edges.iter().enumerate() {
            let next = &mut self.counts[edge.block];
            self.order[*next] = index;
            *next += 1;
        }
        // ...and, once every edge is placed, its end, which goes to `runs`
        // while the count goes back to zero.
        for (block, end) in &mut self.runs {
            *end = std::mem::take(&mut self.counts[*block]);
        }
    }
}

/// Full edge-matrix buffers on their way to the writer threads, and emptied
/// ones on their way back to the workers.
///
/// Local contraction's workers all append to the same block buffers. Most
/// edges have a φ endpoint, so every subgraph appends to all of the φ row's
/// blocks, which once shared one container file (see `DEFAULT_PHI_EDGE_FILES`).
/// A worker used to write a full buffer while holding its block's lock, so
/// the other workers waited for that write, and for the file's own lock
/// behind it. On the HPRC release 2 pangenome at k = 63 and 192 threads,
/// workers spent 1,299 s waiting for the φ row's locks, against 21 s at 64
/// threads. Now a worker swaps an empty buffer in under the lock and, once it
/// is released, queues the full one in exchange for an emptied one. A slow
/// write then holds up only its writer thread, and the workers only once the
/// queue is full.
///
/// A worker that finds the queue full waits for a writer rather than write
/// the buffer itself. Where storage throttles its writers, as a network
/// filesystem does, the kernel pauses each writing thread, and a worker's own
/// write was paused far longer than the queue stayed full.
struct EdgeSpillQueue {
    state: Mutex<EdgeSpillState>,
    /// Wakes a writer when a buffer is queued or the queue closes.
    queued: Condvar,
    /// Wakes a worker when a buffer comes back, a writer fails or the queue
    /// closes.
    returned: Condvar,
    /// How many buffers the queue makes. Once every one is queued or being
    /// written, a worker waits for one to come back. A worker's spare is its
    /// own, and an exchange trades one buffer for another, so these are the
    /// buffers in flight.
    capacity: usize,
    buffer_bytes: usize,
    written_buffers: AtomicU64,
    written_bytes: AtomicU64,
    write_nanos: AtomicU64,
    wait_nanos: AtomicU64,
}

#[derive(Default)]
struct EdgeSpillState {
    full: VecDeque<(usize, Vec<u8>)>,
    free: Vec<Vec<u8>>,
    allocated: usize,
    closed: bool,
    failed: Option<SerialCollationError>,
    peak_queued: usize,
}

/// A writer thread failed; its error is in the queue.
struct EdgeSpillFailed;

impl EdgeSpillQueue {
    fn new(capacity: usize, buffer_bytes: usize) -> Self {
        Self {
            state: Mutex::new(EdgeSpillState::default()),
            queued: Condvar::new(),
            returned: Condvar::new(),
            capacity: capacity.max(1),
            buffer_bytes,
            written_buffers: AtomicU64::new(0),
            written_bytes: AtomicU64::new(0),
            write_nanos: AtomicU64::new(0),
            wait_nanos: AtomicU64::new(0),
        }
    }

    fn lock(&self) -> MutexGuard<'_, EdgeSpillState> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Queues a worker's full buffer and returns an empty one in its place: a
    /// returned one, or a new one while fewer than `capacity` have been made.
    /// Otherwise waits until a writer returns one. Fails once a writer has
    /// failed or the queue is closed, which leaves no writer to return one.
    fn exchange(&self, block: usize, buffer: Vec<u8>) -> Result<Vec<u8>, EdgeSpillFailed> {
        let mut state = self.lock();
        if state.failed.is_some() || state.closed {
            return Err(EdgeSpillFailed);
        }
        state.full.push_back((block, buffer));
        state.peak_queued = state.peak_queued.max(state.full.len());
        self.queued.notify_one();
        let mut waited = None;
        let empty = loop {
            if let Some(empty) = state.free.pop() {
                break Some(empty);
            }
            if state.allocated < self.capacity {
                state.allocated += 1;
                break None;
            }
            if state.failed.is_some() || state.closed {
                return Err(EdgeSpillFailed);
            }
            waited.get_or_insert_with(Instant::now);
            state = self
                .returned
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
        };
        drop(state);
        if let Some(started) = waited {
            self.wait_nanos
                .fetch_add(duration_nanos(started.elapsed()), Ordering::Relaxed);
        }
        Ok(empty.unwrap_or_else(|| Vec::with_capacity(self.buffer_bytes)))
    }

    /// Queues a block's last, partly filled buffer once the workers are done.
    /// These are left out of the queue's peak, which describes the workers.
    fn push_final(&self, block: usize, buffer: Vec<u8>) -> Result<(), EdgeSpillFailed> {
        let mut state = self.lock();
        if state.failed.is_some() || state.closed {
            return Err(EdgeSpillFailed);
        }
        state.full.push_back((block, buffer));
        drop(state);
        self.queued.notify_one();
        Ok(())
    }

    /// The next full buffer and whether a writer has failed, or `None` once
    /// the queue is closed and empty.
    fn next_full(&self) -> Option<(usize, Vec<u8>, bool)> {
        let mut state = self.lock();
        loop {
            if let Some((block, buffer)) = state.full.pop_front() {
                return Some((block, buffer, state.failed.is_some()));
            }
            if state.closed {
                return None;
            }
            state = self
                .queued
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
        }
    }

    /// Returns an emptied buffer for the workers. Beyond `capacity` free
    /// buffers, which only the final partly filled ones can bring, it is
    /// dropped instead, as no worker could take that many.
    fn give_back(&self, buffer: Vec<u8>) {
        let mut state = self.lock();
        if state.free.len() < self.capacity {
            state.free.push(buffer);
        }
        drop(state);
        self.returned.notify_one();
    }

    fn record_write(&self, bytes: u64, elapsed: Duration) {
        self.written_buffers.fetch_add(1, Ordering::Relaxed);
        self.written_bytes.fetch_add(bytes, Ordering::Relaxed);
        self.write_nanos
            .fetch_add(duration_nanos(elapsed), Ordering::Relaxed);
    }

    fn fail(&self, err: SerialCollationError) {
        self.lock().failed.get_or_insert(err);
        self.returned.notify_all();
    }

    fn close(&self) {
        self.lock().closed = true;
        self.queued.notify_all();
        self.returned.notify_all();
    }

    fn take_error(&self) -> Option<SerialCollationError> {
        self.lock().failed.take()
    }

    /// The phase log's line on the writer threads.
    fn report(&self, writers: usize) -> String {
        format!(
            "cuttlefish: local edge writers: {writers} thread(s) wrote {} buffer(s), {:.3} GB, in {:.3}s; workers waited {:.3}s for an empty buffer; at most {} queued",
            self.written_buffers.load(Ordering::Relaxed),
            self.written_bytes.load(Ordering::Relaxed) as f64 / 1e9,
            self.write_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            self.wait_nanos.load(Ordering::Relaxed) as f64 / 1e9,
            self.lock().peak_queued,
        )
    }
}

/// Closes the writer threads' queue when dropped, so that they stop however
/// the scope running them is left.
struct CloseEdgeSpills<'a>(Option<&'a EdgeSpillQueue>);

impl Drop for CloseEdgeSpills<'_> {
    fn drop(&mut self) {
        if let Some(queue) = self.0 {
            queue.close();
        }
    }
}

#[inline]
fn duration_nanos(elapsed: Duration) -> u64 {
    elapsed.as_nanos().min(u128::from(u64::MAX)) as u64
}

/// Writer threads for local contraction's edge matrix: one per 16 workers,
/// at least one and at most eight. `CF3_RS_LOCAL_EDGE_WRITERS` overrides the
/// count; 0 leaves each worker to write its own full buffers, still outside
/// the block's lock.
fn local_edge_writer_count(workers: usize) -> usize {
    static WRITERS: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    WRITERS
        .get_or_init(|| {
            std::env::var("CF3_RS_LOCAL_EDGE_WRITERS")
                .ok()
                .and_then(|value| value.parse().ok())
        })
        .unwrap_or_else(|| (workers / 16).clamp(1, 8))
}

impl<const K: usize> BlockedEdgeMatrix<K> {
    #[cfg(test)]
    /// Adds prepared edges whose unitig indices are already absolute. Used by the dual-writer test.
    /// Appends edges whose unitig indices are already global, which only a
    /// test constructs; the build always rebases per bucket.
    #[cfg(test)]
    fn add_prepared_edges_absolute(
        &mut self,
        edges: &[PreparedBlockedEdge],
    ) -> Result<(), SerialCollationError> {
        let containers = Arc::clone(&self.containers);
        for edge in edges {
            let block = &mut self.blocks[edge.block];
            if block.buffer.len() + block.record_len > BLOCKED_EDGE_WRITE_BUFFER_BYTES {
                flush_blocked_edge_block(&containers, edge.block, block)?;
            }
            block
                .buffer
                .extend_from_slice(&edge.bytes[..block.record_len]);
            block.edges += 1;
            self.stats.edges += 1;
            self.stats.phi_edges += u64::from(edge.phi);
            self.stats.diagonal_edges += u64::from(edge.diagonal);
        }
        Ok(())
    }

    fn create(dir: &Path, vertex_partitions: usize) -> Result<Self, SerialCollationError> {
        Self::create_with_containers(dir, vertex_partitions, EdgeContainers::create)
    }

    /// `create`, with the files made by `containers`, given the directory and
    /// the partition count; tests use it to choose the layout.
    fn create_with_containers(
        dir: &Path,
        vertex_partitions: usize,
        containers: impl FnOnce(&Path, usize) -> Result<EdgeContainers, SerialCollationError>,
    ) -> Result<Self, SerialCollationError> {
        if dir.exists() {
            fs::remove_dir_all(dir).map_err(|source| SerialCollationError::Io {
                path: dir.to_path_buf(),
                source,
            })?;
        }
        fs::create_dir_all(dir).map_err(|source| SerialCollationError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let partition_count = vertex_partitions + 1;
        let record_len = discontinuity_edge_record_len::<K>();
        let containers = Arc::new(containers(dir, partition_count)?);
        let mut blocks = Vec::with_capacity(partition_count * partition_count);
        blocks.resize_with(partition_count * partition_count, || BlockedEdgeBlock {
            record_len,
            ..BlockedEdgeBlock::default()
        });
        Ok(Self {
            dir: dir.to_path_buf(),
            vertex_partitions,
            containers,
            blocks,
            stats: SerialEdgeMatrixStats::default(),
            phantom: PhantomData,
        })
    }

    #[inline]
    fn partition_count(&self) -> usize {
        self.vertex_partitions + 1
    }

    #[inline]
    fn block_index(&self, row: usize, col: usize) -> usize {
        row * self.partition_count() + col
    }

    fn add_prepared_edges(
        &mut self,
        edges: &[PreparedBlockedEdge],
        unitig_base: usize,
    ) -> Result<(), SerialCollationError> {
        let unitig_off = blocked_edge_unitig_offset::<K>();
        let containers = Arc::clone(&self.containers);
        for edge in edges {
            let mut bytes = edge.bytes;
            add_unitig_base_to_encoded_edge::<K>(&mut bytes, unitig_off, unitig_base);
            let block = &mut self.blocks[edge.block];
            if block.buffer.len() + block.record_len > BLOCKED_EDGE_WRITE_BUFFER_BYTES {
                flush_blocked_edge_block(&containers, edge.block, block)?;
            }
            block.buffer.extend_from_slice(&bytes[..block.record_len]);
            block.edges += 1;
            self.stats.edges += 1;
            self.stats.phi_edges += u64::from(edge.phi);
            self.stats.diagonal_edges += u64::from(edge.diagonal);
        }
        Ok(())
    }

    /// Flushes one block's buffer. Contraction flushes a whole column at once
    /// in `flush_blocked_column`, so only tests flush a single block.
    #[cfg(test)]
    fn flush_block(&mut self, row: usize, col: usize) -> Result<(), SerialCollationError> {
        let idx = self.block_index(row, col);
        let containers = Arc::clone(&self.containers);
        flush_blocked_edge_block(&containers, idx, &mut self.blocks[idx])
    }

    fn flush_all(&mut self) -> Result<(), SerialCollationError> {
        let containers = Arc::clone(&self.containers);
        for (index, block) in self.blocks.iter_mut().enumerate() {
            flush_blocked_edge_block(&containers, index, block)?;
        }
        Ok(())
    }

    fn flush_all_with_threads(&mut self, threads: usize) -> Result<(), SerialCollationError> {
        let workers = threads.max(1).min(self.blocks.len());
        if workers == 1 {
            return self.flush_all();
        }
        let chunk = self.blocks.len().div_ceil(workers);
        let containers = Arc::clone(&self.containers);
        std::thread::scope(|scope| {
            let containers = &containers;
            let mut handles = Vec::with_capacity(workers);
            for (group, blocks) in self.blocks.chunks_mut(chunk).enumerate() {
                let base = group * chunk;
                handles.push(scope.spawn(move || {
                    for (offset, block) in blocks.iter_mut().enumerate() {
                        flush_blocked_edge_block(containers, base + offset, block)?;
                    }
                    Ok::<_, SerialCollationError>(())
                }));
            }
            for handle in handles {
                handle
                    .join()
                    .map_err(|_| SerialCollationError::WorkerPanic)??;
            }
            Ok(())
        })
    }

    fn read_flushed_block(
        &self,
        row: usize,
        col: usize,
    ) -> Result<Vec<DiscontinuityEdge<K>>, SerialCollationError> {
        let idx = self.block_index(row, col);
        let block = &self.blocks[idx];
        if block.edges == 0 {
            return Ok(Vec::new());
        }
        let bytes = self.containers.read_block(idx, &block.extents)?;
        if bytes.len() + block.buffer.len() != block.edges * block.record_len {
            return Err(SerialCollationError::MalformedCoordBucket(
                self.containers.path_for(idx),
            ));
        }
        let mut records = Vec::with_capacity(block.edges);
        for encoded in bytes.chunks_exact(block.record_len) {
            records.push(decode_discontinuity_edge::<K>(encoded));
        }
        for encoded in block.buffer.chunks_exact(block.record_len) {
            records.push(decode_discontinuity_edge::<K>(encoded));
        }
        Ok(records)
    }

    /// Appends tasks that together read every record of block `block_id`,
    /// each tagged `tag`: record-aligned pieces of its extents of at most
    /// `BLOCK_READ_TASK_BYTES`, then its unflushed buffer in pieces of the
    /// same size.
    ///
    /// Extents already name an offset and length inside an open container,
    /// so no file is opened and no size is stat'd. Sort the tasks by `key`
    /// before running them: rayon splits a task vector into contiguous
    /// ranges, so ordering by where the bytes live is what gives each worker
    /// a sequential sweep.
    fn push_block_read_tasks<'a, T: Copy>(
        &'a self,
        block_id: usize,
        tag: T,
        tasks: &mut Vec<KeyedReadTask<'a, T>>,
    ) -> Result<(), SerialCollationError> {
        let block = &self.blocks[block_id];
        let record_len = block.record_len;
        let malformed =
            || SerialCollationError::MalformedCoordBucket(self.containers.path_for(block_id));
        let flushed: usize = block.extents.iter().map(|e| e.len as usize).sum();
        let expected = block
            .edges
            .checked_mul(record_len)
            .and_then(|bytes| bytes.checked_sub(block.buffer.len()))
            .ok_or_else(malformed)?;
        // Every extent is a whole number of records, as is `bytes_per_task`,
        // so sub-chunking keeps records aligned.
        if flushed != expected
            || block
                .extents
                .iter()
                .any(|extent| !(extent.len as usize).is_multiple_of(record_len))
        {
            return Err(malformed());
        }
        let bytes_per_task = (BLOCK_READ_TASK_BYTES / record_len).max(1) * record_len;
        let container_index = self.containers.container_index(block_id);
        let container = self.containers.container_for(block_id);
        for extent in &block.extents {
            let mut done = 0usize;
            while done < extent.len as usize {
                let len = bytes_per_task.min(extent.len as usize - done);
                let offset = extent.offset + done as u64;
                tasks.push(KeyedReadTask {
                    key: (container_index, offset),
                    tag,
                    record_len,
                    source: BlockedReadTask::File {
                        file: &container.file,
                        path: &container.path,
                        offset,
                        len,
                    },
                });
                done += len;
            }
        }
        tasks.extend(
            block
                .buffer
                .chunks(bytes_per_task)
                .map(|chunk| KeyedReadTask {
                    key: (usize::MAX, 0),
                    tag,
                    record_len,
                    source: BlockedReadTask::Memory(chunk),
                }),
        );
        Ok(())
    }
}

#[derive(Debug)]
struct ExternalBlockedContraction<const K: usize> {
    vertex_partitions: usize,
    expansion_matrix: BlockedEdgeMatrix<K>,
    pub compressed_diagonal_edges: Vec<Vec<DiscontinuityEdge<K>>>,
    meta_vertex_dir: PathBuf,
    meta_vertex_count: u64,
    meta_vertices_per_partition: Vec<usize>,
    stats: FullSerialContractionStats,
}

#[derive(Default)]
struct BlockedContractTimings {
    flush: Duration,
    diagonal: Duration,
    read: Duration,
    scan: Duration,
    /// Wall time of the scan/diagonal `join`. Comparing this against `scan` and
    /// `diagonal` separately shows how much of the serial diagonal walk the
    /// concurrent scan actually hides.
    join: Duration,
    /// Serial per-partition setup: stat'ing every column block and building the
    /// read-task list.
    tasks: Duration,
    /// Collecting the scan tasks' outputs: their meta-vertex segments and
    /// claimed slots are moved, not copied.
    gather: Duration,
    finish: Duration,
}

fn flush_blocked_edge_block(
    containers: &EdgeContainers,
    block_index: usize,
    block: &mut BlockedEdgeBlock,
) -> Result<(), SerialCollationError> {
    if block.buffer.is_empty() {
        return Ok(());
    }
    let extent = containers.append(block_index, &block.buffer)?;
    push_coalesced_extent(&mut block.extents, extent);
    block.buffer.clear();
    Ok(())
}

// The k <= 31 edge record is 24 bytes: two endpoint words, the u16 weight,
// the u32 local unitig index, and a u16 holding the local unitig bucket under
// the exit-side, swapped and phantom flags. An endpoint word is the vertex's
// 62 bits with its side in bit 62, or all ones for phi; a vertex never sets
// bit 63, so no vertex collides with phi.
const COMPACT_EDGE_SIDE_BIT: u32 = 62;
const COMPACT_EDGE_VERTEX_MASK: u64 = (1 << COMPACT_EDGE_SIDE_BIT) - 1;
const COMPACT_EDGE_EXIT_BIT: u32 = 13;
const COMPACT_EDGE_SWAPPED_BIT: u32 = 14;
const COMPACT_EDGE_PHANTOM_BIT: u32 = 15;
const COMPACT_EDGE_BUCKET_MASK: u16 = (1 << COMPACT_EDGE_EXIT_BIT) - 1;
const _: () = assert!(MAX_LOCAL_UNITIG_BUCKETS < COMPACT_EDGE_BUCKET_MASK as usize);

#[inline(always)]
fn decode_compact_endpoint<const K: usize>(bits: u64) -> MatrixEndpoint<K> {
    if bits == u64::MAX {
        MatrixEndpoint::Phi
    } else {
        MatrixEndpoint::Vertex(DiscontinuityEndpoint {
            vertex: Kmer::from_bits(u128::from(bits & COMPACT_EDGE_VERTEX_MASK)),
            side: if bits >> COMPACT_EDGE_SIDE_BIT == 0 {
                Side::Front
            } else {
                Side::Back
            },
        })
    }
}

fn encode_discontinuity_edge<const K: usize>(edge: &DiscontinuityEdge<K>) -> [u8; 74] {
    let mut bytes = [0u8; 74];
    if K <= 31 {
        let endpoint_bits = |endpoint: MatrixEndpoint<K>| match endpoint {
            MatrixEndpoint::Phi => u64::MAX,
            MatrixEndpoint::Vertex(endpoint) => {
                (endpoint.vertex.as_u128() as u64)
                    | (u64::from(endpoint.side == Side::Back) << COMPACT_EDGE_SIDE_BIT)
            }
        };
        bytes[..8].copy_from_slice(&endpoint_bits(edge.first).to_le_bytes());
        bytes[8..16].copy_from_slice(&endpoint_bits(edge.second).to_le_bytes());
        let weight = u16::try_from(edge.weight).expect("discontinuity edge weight fits u16");
        bytes[16..18].copy_from_slice(&weight.to_le_bytes());
        let unitig_index = if edge.unitig_index == usize::MAX {
            u32::MAX
        } else {
            u32::try_from(edge.unitig_index).expect("local unitig index fits compact edge")
        };
        bytes[18..22].copy_from_slice(&unitig_index.to_le_bytes());
        assert!(
            edge.unitig_bucket <= COMPACT_EDGE_BUCKET_MASK,
            "local unitig bucket fits compact edge"
        );
        let tail = edge.unitig_bucket
            | (u16::from(edge.unitig_exit_side == Side::Back) << COMPACT_EDGE_EXIT_BIT)
            | (u16::from(edge.swapped) << COMPACT_EDGE_SWAPPED_BIT)
            | (u16::from(edge.phantom_unitig.is_some()) << COMPACT_EDGE_PHANTOM_BIT);
        bytes[22..24].copy_from_slice(&tail.to_le_bytes());
        return bytes;
    }
    let kmer_bytes = discontinuity_edge_kmer_bytes::<K>();
    let endpoint_len = kmer_bytes + 2;
    encode_matrix_endpoint(edge.first, &mut bytes[0..endpoint_len], kmer_bytes);
    encode_matrix_endpoint(
        edge.second,
        &mut bytes[endpoint_len..2 * endpoint_len],
        kmer_bytes,
    );
    let weight_off = 2 * endpoint_len;
    let unitig_off = weight_off + 8;
    let flags_off = unitig_off + 8;
    bytes[weight_off..unitig_off].copy_from_slice(&edge.weight.to_le_bytes());
    bytes[unitig_off..flags_off].copy_from_slice(&(edge.unitig_index as u64).to_le_bytes());
    bytes[flags_off] = edge.unitig_exit_side as u8;
    bytes[flags_off + 1] = u8::from(edge.swapped);
    if let Some(endpoint) = edge.phantom_unitig {
        bytes[flags_off + 2] = 1;
        let phantom_off = flags_off + 3;
        bytes[phantom_off..phantom_off + kmer_bytes]
            .copy_from_slice(&endpoint.vertex.as_u128().to_le_bytes()[..kmer_bytes]);
        bytes[phantom_off + kmer_bytes] = endpoint.side as u8;
    }
    let bucket_off = discontinuity_edge_record_len::<K>() - 2;
    bytes[bucket_off..bucket_off + 2].copy_from_slice(&edge.unitig_bucket.to_le_bytes());
    bytes
}

fn encode_matrix_endpoint<const K: usize>(
    endpoint: MatrixEndpoint<K>,
    dst: &mut [u8],
    kmer_bytes: usize,
) {
    if let MatrixEndpoint::Vertex(endpoint) = endpoint {
        dst[0] = 1;
        dst[1..1 + kmer_bytes]
            .copy_from_slice(&endpoint.vertex.as_u128().to_le_bytes()[..kmer_bytes]);
        dst[1 + kmer_bytes] = endpoint.side as u8;
    }
}

fn decode_discontinuity_edge<const K: usize>(bytes: &[u8]) -> DiscontinuityEdge<K> {
    if K <= 31 {
        let read_u64 = |range: std::ops::Range<usize>| {
            u64::from_le_bytes(bytes[range].try_into().expect("eight-byte edge field"))
        };
        let tail = u16::from_le_bytes(bytes[22..24].try_into().unwrap());
        let first = decode_compact_endpoint::<K>(read_u64(0..8));
        let second = decode_compact_endpoint::<K>(read_u64(8..16));
        let raw_unitig = u32::from_le_bytes(bytes[18..22].try_into().unwrap());
        let phantom_unitig = if tail & (1 << COMPACT_EDGE_PHANTOM_BIT) == 0 {
            None
        } else {
            match (first, second) {
                (MatrixEndpoint::Vertex(endpoint), MatrixEndpoint::Phi)
                | (MatrixEndpoint::Phi, MatrixEndpoint::Vertex(endpoint)) => Some(endpoint),
                _ => None,
            }
        };
        return DiscontinuityEdge {
            first,
            second,
            weight: u64::from(u16::from_le_bytes(bytes[16..18].try_into().unwrap())),
            unitig_bucket: tail & COMPACT_EDGE_BUCKET_MASK,
            unitig_index: if raw_unitig == u32::MAX {
                usize::MAX
            } else {
                raw_unitig as usize
            },
            unitig_exit_side: if tail & (1 << COMPACT_EDGE_EXIT_BIT) == 0 {
                Side::Front
            } else {
                Side::Back
            },
            phantom_unitig,
            swapped: tail & (1 << COMPACT_EDGE_SWAPPED_BIT) != 0,
        };
    }
    let kmer_bytes = discontinuity_edge_kmer_bytes::<K>();
    let endpoint_len = kmer_bytes + 2;
    let endpoint = |src: &[u8]| {
        if src[0] == 0 {
            MatrixEndpoint::Phi
        } else {
            let mut bits = [0u8; 16];
            bits[..kmer_bytes].copy_from_slice(&src[1..1 + kmer_bytes]);
            MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(u128::from_le_bytes(bits)),
                side: decode_side(src[1 + kmer_bytes]),
            })
        }
    };
    let weight_off = 2 * endpoint_len;
    let unitig_off = weight_off + 8;
    let flags_off = unitig_off + 8;
    let mut weight = [0u8; 8];
    weight.copy_from_slice(&bytes[weight_off..unitig_off]);
    let mut unitig = [0u8; 8];
    unitig.copy_from_slice(&bytes[unitig_off..flags_off]);
    let phantom_unitig = (bytes[flags_off + 2] != 0).then(|| {
        let phantom_off = flags_off + 3;
        let mut bits = [0u8; 16];
        bits[..kmer_bytes].copy_from_slice(&bytes[phantom_off..phantom_off + kmer_bytes]);
        DiscontinuityEndpoint {
            vertex: Kmer::from_bits(u128::from_le_bytes(bits)),
            side: decode_side(bytes[phantom_off + kmer_bytes]),
        }
    });
    DiscontinuityEdge {
        first: endpoint(&bytes[0..endpoint_len]),
        second: endpoint(&bytes[endpoint_len..2 * endpoint_len]),
        weight: u64::from_le_bytes(weight),
        unitig_bucket: u16::from_le_bytes(
            bytes[discontinuity_edge_record_len::<K>() - 2..discontinuity_edge_record_len::<K>()]
                .try_into()
                .unwrap(),
        ),
        unitig_index: u64::from_le_bytes(unitig) as usize,
        unitig_exit_side: decode_side(bytes[flags_off]),
        phantom_unitig,
        swapped: bytes[flags_off + 1] != 0,
    }
}

#[inline]
fn decode_partition_incoming<const K: usize>(
    bytes: &[u8],
) -> Option<(Kmer<K>, PartitionOtherEnd<K>)> {
    if K <= 31 {
        let first = u64::from_le_bytes(bytes[..8].try_into().unwrap());
        let second = u64::from_le_bytes(bytes[8..16].try_into().unwrap());
        let MatrixEndpoint::Vertex(current) = decode_compact_endpoint::<K>(second) else {
            return None;
        };
        return Some((
            current.vertex,
            PartitionOtherEnd {
                endpoint: decode_compact_endpoint::<K>(first),
                side_at_current: current.side,
                weight: u64::from(u16::from_le_bytes(bytes[16..18].try_into().unwrap())),
                in_same_part: false,
                processed: false,
            },
        ));
    }
    let kmer_bytes = discontinuity_edge_kmer_bytes::<K>();
    let endpoint_len = kmer_bytes + 2;
    let decode_endpoint = |src: &[u8]| {
        if src[0] == 0 {
            MatrixEndpoint::Phi
        } else {
            let mut bits = [0u8; 16];
            bits[..kmer_bytes].copy_from_slice(&src[1..1 + kmer_bytes]);
            MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(u128::from_le_bytes(bits)),
                side: decode_side(src[1 + kmer_bytes]),
            })
        }
    };
    let lower = decode_endpoint(&bytes[..endpoint_len]);
    let MatrixEndpoint::Vertex(current) = decode_endpoint(&bytes[endpoint_len..2 * endpoint_len])
    else {
        return None;
    };
    let weight_off = 2 * endpoint_len;
    let mut weight = [0u8; 8];
    weight.copy_from_slice(&bytes[weight_off..weight_off + 8]);
    Some((
        current.vertex,
        PartitionOtherEnd {
            endpoint: lower,
            side_at_current: current.side,
            weight: u64::from_le_bytes(weight),
            in_same_part: false,
            processed: false,
        },
    ))
}

#[inline]
const fn discontinuity_edge_kmer_bytes<const K: usize>() -> usize {
    (2 * K).div_ceil(8)
}

#[inline]
const fn discontinuity_edge_record_len<const K: usize>() -> usize {
    if K <= 31 {
        24
    } else {
        // Two (present, kmer, side) endpoints, the 8-byte weight, the 8-byte
        // unitig index, three flag bytes, the (kmer, side) phantom endpoint,
        // and the trailing 2-byte unitig bucket:
        // 2*(kb+2) + 8 + 8 + 3 + (kb+1) + 2.
        3 * discontinuity_edge_kmer_bytes::<K>() + 26
    }
}

#[inline]
const fn blocked_edge_unitig_offset<const K: usize>() -> usize {
    if K <= 31 {
        18
    } else {
        2 * (discontinuity_edge_kmer_bytes::<K>() + 2) + 8
    }
}

fn add_unitig_base_to_encoded_edge<const K: usize>(
    bytes: &mut [u8; 74],
    unitig_off: usize,
    unitig_base: usize,
) {
    if K <= 31 {
        let local = u32::from_le_bytes(bytes[unitig_off..unitig_off + 4].try_into().unwrap());
        if local != u32::MAX {
            let index = unitig_base
                .checked_add(local as usize)
                .and_then(|index| u32::try_from(index).ok())
                .expect("global local-unitig index fits compact edge");
            bytes[unitig_off..unitig_off + 4].copy_from_slice(&index.to_le_bytes());
        }
    } else {
        let local = u64::from_le_bytes(bytes[unitig_off..unitig_off + 8].try_into().unwrap());
        if local != u64::MAX {
            let index = unitig_base + local as usize;
            bytes[unitig_off..unitig_off + 8].copy_from_slice(&(index as u64).to_le_bytes());
        }
    }
}

#[inline]
fn set_encoded_edge_unitig_bucket<const K: usize>(bytes: &mut [u8; 74], bucket: u16) {
    let offset = discontinuity_edge_record_len::<K>() - 2;
    let value = if K <= 31 {
        // The compact bucket field shares its u16 with the edge flags.
        assert!(
            bucket <= COMPACT_EDGE_BUCKET_MASK,
            "local unitig bucket fits compact edge"
        );
        let tail = u16::from_le_bytes([bytes[offset], bytes[offset + 1]]);
        (tail & !COMPACT_EDGE_BUCKET_MASK) | bucket
    } else {
        bucket
    };
    bytes[offset..offset + 2].copy_from_slice(&value.to_le_bytes());
}

#[inline]
fn decode_side(value: u8) -> Side {
    if value == Side::Front as u8 {
        Side::Front
    } else {
        Side::Back
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialContraction {
    pub components: Vec<SerialComponent>,
    pub stats: SerialContractionStats,
}

pub const DISCONTINUITY_PARALLELIZATION_OPPORTUNITIES: &[&str] = &[
    "diagonal block compression per partition can run concurrently with non-diagonal column scans",
    "non-diagonal blocks in a partition column can be scanned independently with a shared vertex table",
    "compressed diagonal-chain edges can be processed independently after the column scan",
    "false-phantom filtering is a parallel scan over unprocessed partition-table entries",
    "different output edge/meta-vertex buckets can use batched thread-local buffers before external-memory flush",
];

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DiagonalCompression<const K: usize> {
    pub partition: usize,
    pub edges: Vec<DiscontinuityEdge<K>>,
    pub expansion_edges: Vec<DiscontinuityEdge<K>>,
    pub meta_vertices: Vec<SerialMetaVertex<K>>,
    pub stats: DiagonalCompressionStats,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialMetaVertex<const K: usize> {
    pub vertex: Kmer<K>,
    pub partition: usize,
    pub entry_side: Side,
    pub weight: u64,
    pub is_cycle: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct DiagonalCompressionStats {
    pub input_edges: u64,
    pub compressed_edges: u64,
    pub meta_vertices: u64,
    pub isolated_cordless_cycles: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PartitionContraction<const K: usize> {
    pub partition: usize,
    pub edges: Vec<DiscontinuityEdge<K>>,
    pub expansion_edges: Vec<DiscontinuityEdge<K>>,
    pub compressed_diagonal_edges: Vec<DiscontinuityEdge<K>>,
    pub meta_vertices: Vec<SerialMetaVertex<K>>,
    pub stats: PartitionContractionStats,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct PartitionContractionStats {
    pub input_non_diagonal_edges: u64,
    pub compressed_diagonal_edges: u64,
    pub output_edges: u64,
    pub meta_vertices: u64,
    pub phantom_edges: u64,
    pub isolated_cordless_cycles: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FullSerialDiscontinuityContraction<const K: usize> {
    pub vertex_partitions: usize,
    pub final_edges: Vec<DiscontinuityEdge<K>>,
    pub expansion_edges: Vec<DiscontinuityEdge<K>>,
    pub expansion_matrix: SerialEdgeMatrix<K>,
    pub compressed_diagonal_edges: Vec<Vec<DiscontinuityEdge<K>>>,
    pub meta_vertices: Vec<SerialMetaVertex<K>>,
    pub partitions: Vec<PartitionContraction<K>>,
    pub stats: FullSerialContractionStats,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct FullSerialContractionStats {
    pub partitions: u64,
    pub input_edges: u64,
    pub partition_output_edges: u64,
    pub reinserted_edges: u64,
    pub final_edges: u64,
    pub meta_vertices: u64,
    pub phantom_edges: u64,
    pub isolated_cordless_cycles: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PathInfo<const K: usize> {
    pub path_id: Kmer<K>,
    pub rank: u64,
    pub exit_side: Side,
    pub is_cycle: bool,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VertexPathInfo<const K: usize> {
    pub vertex: Kmer<K>,
    pub info: PathInfo<K>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EdgePathInfo<const K: usize> {
    pub unitig_index: usize,
    pub phantom_unitig: Option<DiscontinuityEndpoint<K>>,
    pub info: PathInfo<K>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialExpansion<const K: usize> {
    pub vertices: Vec<VertexPathInfo<K>>,
    pub edges: Vec<EdgePathInfo<K>>,
    pub stats: SerialExpansionStats,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SerialExpansionStats {
    pub seed_vertices: u64,
    pub inferred_vertices: u64,
    pub edge_path_infos: u64,
    pub unresolved_edges: u64,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialCollation {
    pub unitigs: Vec<Vec<u8>>,
    pub stats: SerialCollationStats,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SerialCollationStats {
    pub input_path_infos: u64,
    pub emitted_unitigs: u64,
    pub emitted_bases: u64,
    pub missing_unitig_labels: u64,
    pub direct_local_unitigs: u64,
    pub stitched_discontinuity_unitigs: u64,
}

#[derive(Debug)]
pub enum SerialCollationError {
    Io {
        path: std::path::PathBuf,
        source: std::io::Error,
    },
    MalformedCoordBucket(std::path::PathBuf),
    WorkerPanic,
    Color(ColorError),
}

impl std::fmt::Display for SerialCollationError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Io { path, source } => write!(f, "{}: {source}", path.display()),
            Self::MalformedCoordBucket(path) => {
                write!(
                    f,
                    "malformed stitched coordinate bucket: {}",
                    path.display()
                )
            }
            Self::WorkerPanic => write!(f, "stitched coordinate worker thread panicked"),
            Self::Color(err) => write!(f, "{err}"),
        }
    }
}

impl std::error::Error for SerialCollationError {}

impl From<ColorError> for SerialCollationError {
    fn from(value: ColorError) -> Self {
        Self::Color(value)
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SerialComponent {
    pub endpoints: usize,
    pub edges: u64,
    pub weight: u64,
    pub phi_edges: u64,
    pub cyclic: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct SerialContractionStats {
    pub input_edges: u64,
    pub components: u64,
    pub phi_edges: u64,
    pub cyclic_components: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct EndpointKey<const K: usize>(MatrixEndpoint<K>);

/// Contracts discontinuity-graph partitions in Cuttlefish's high-to-low order.
///
/// The name is retained for API compatibility; production methods use
/// phase-local parallel workers and a blocked external matrix.
pub struct SerialDiscontinuityContractor;

struct PartitionColumnScan<const K: usize> {
    table: FastHashMap<Kmer<K>, PartitionOtherEnd<K>>,
    edges: Vec<DiscontinuityEdge<K>>,
    meta_vertices: Vec<SerialMetaVertex<K>>,
    input_non_diagonal_edges: u64,
}

struct PartitionColumnScanOutput<const K: usize> {
    edges: Vec<DiscontinuityEdge<K>>,
    meta_vertices: Vec<SerialMetaVertex<K>>,
    input_non_diagonal_edges: u64,
}

/// What one scan task of the blocked contraction collects while it absorbs
/// edges into the partition table.
struct PartitionAbsorbOutput<const K: usize> {
    /// Edges joined at a vertex, ready for their blocks.
    edges: Vec<PreparedBlockedEdge>,
    meta_vertices: Vec<SerialMetaVertex<K>>,
    /// The table slots this task claimed. The sweep reads exactly these and
    /// empties them for the next column.
    claimed: Vec<usize>,
}

/// The blocked contraction's column scan, gathered from its tasks.
struct BlockedColumnScan<const K: usize> {
    /// Each task's meta-vertices, in task order.
    meta_segments: Vec<Vec<SerialMetaVertex<K>>>,
    /// Each task's claimed table slots; disjoint, since a slot is claimed once
    /// per column.
    claimed_slots: Vec<Vec<usize>>,
    input_non_diagonal_edges: u64,
}

/// One column of the blocked contraction, as `finish_atomic_partition`
/// leaves it.
struct BlockedPartitionContraction<const K: usize> {
    edges: Vec<DiscontinuityEdge<K>>,
    expansion_edges: Vec<DiscontinuityEdge<K>>,
    compressed_diagonal_edges: Vec<DiscontinuityEdge<K>>,
    /// The column's meta-vertices as segments, in the order their dense path
    /// ids follow.
    meta_segments: Vec<Vec<SerialMetaVertex<K>>>,
    stats: PartitionContractionStats,
}

impl SerialDiscontinuityContractor {
    pub fn compress_diagonal_block<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
    ) -> DiagonalCompression<K> {
        let mut ends = FastHashMap::with_hasher(FastBuildHasher::default());
        Self::compress_diagonal_block_with_ends(matrix, partition, &mut ends)
    }

    fn compress_diagonal_block_with_ends<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
        ends: &mut FastHashMap<Kmer<K>, DiagonalOtherEnd<K>>,
    ) -> DiagonalCompression<K> {
        assert!(partition > 0 && partition < matrix.partition_count());

        let diagonal_edges = matrix.block(partition, partition);
        ends.clear();
        ends.reserve(diagonal_edges.len().saturating_mul(2));
        let mut expansion_edges = Vec::with_capacity(diagonal_edges.len());
        let mut meta_vertices = Vec::new();
        let mut isolated_cordless_cycles = 0u64;

        for edge in diagonal_edges {
            let (x, y) = match (edge.first, edge.second) {
                (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) => (x, y),
                _ => continue,
            };

            let end_x = ends.get(&x.vertex).copied();
            let end_y = ends.get(&y.vertex).copied();

            let u = end_x
                .map(|end| DiscontinuityEndpoint {
                    vertex: end.vertex,
                    side: end.side_at_vertex,
                })
                .unwrap_or(x);
            let v = end_y
                .map(|end| DiscontinuityEndpoint {
                    vertex: end.vertex,
                    side: end.side_at_vertex,
                })
                .unwrap_or(y);
            let weight =
                end_x.map_or(0, |end| end.weight) + edge.weight + end_y.map_or(0, |end| end.weight);

            // Each check recomputes a full k-mer hash, and this loop visits
            // every diagonal edge; debug builds (which CI runs) keep it.
            debug_assert_eq!(matrix.partition(MatrixEndpoint::Vertex(u)), partition);
            debug_assert_eq!(matrix.partition(MatrixEndpoint::Vertex(v)), partition);

            if u.vertex == v.vertex {
                ends.insert(
                    u.vertex,
                    DiagonalOtherEnd {
                        vertex: Kmer::zero(),
                        side_at_vertex: Side::Back,
                        side_at_current: Side::Front,
                        weight: 1,
                        unitig_index: 0,
                        unitig_exit_side: Side::Back,
                        is_phi: true,
                    },
                );
                meta_vertices.push(SerialMetaVertex {
                    vertex: u.vertex,
                    partition,
                    entry_side: Side::Front.inverse(),
                    weight: 1,
                    is_cycle: true,
                });
                isolated_cordless_cycles += 1;
            } else if u.vertex == y.vertex && v.vertex == x.vertex {
                ends.insert(
                    u.vertex,
                    DiagonalOtherEnd {
                        vertex: Kmer::zero(),
                        side_at_vertex: Side::Back,
                        side_at_current: u.side.inverse(),
                        weight: 1,
                        unitig_index: 0,
                        unitig_exit_side: Side::Back,
                        is_phi: true,
                    },
                );
                ends.insert(
                    v.vertex,
                    DiagonalOtherEnd {
                        vertex: Kmer::zero(),
                        side_at_vertex: Side::Back,
                        side_at_current: v.side.inverse(),
                        weight: 1,
                        unitig_index: 0,
                        unitig_exit_side: Side::Back,
                        is_phi: true,
                    },
                );
                meta_vertices.push(SerialMetaVertex {
                    vertex: u.vertex,
                    partition,
                    entry_side: u.side,
                    weight: 1,
                    is_cycle: true,
                });
                isolated_cordless_cycles += 1;
            } else {
                expansion_edges.push(DiscontinuityEdge {
                    first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                        vertex: u.vertex,
                        side: u.side,
                    }),
                    second: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                        vertex: v.vertex,
                        side: v.side,
                    }),
                    weight,
                    unitig_bucket: if weight == 1 { edge.unitig_bucket } else { 0 },
                    unitig_index: if weight == 1 { edge.unitig_index } else { 0 },
                    unitig_exit_side: if weight == 1 {
                        edge.unitig_exit_side
                    } else {
                        Side::Back
                    },
                    phantom_unitig: None,
                    swapped: false,
                });
                ends.insert(
                    u.vertex,
                    DiagonalOtherEnd {
                        vertex: v.vertex,
                        side_at_vertex: v.side,
                        side_at_current: u.side,
                        weight,
                        unitig_index: 0,
                        unitig_exit_side: Side::Back,
                        is_phi: false,
                    },
                );
                ends.insert(
                    v.vertex,
                    DiagonalOtherEnd {
                        vertex: u.vertex,
                        side_at_vertex: u.side,
                        side_at_current: v.side,
                        weight,
                        unitig_index: 0,
                        unitig_exit_side: Side::Back,
                        is_phi: false,
                    },
                );
            }
        }

        let mut compressed_edges = Vec::new();
        for (&vertex, &end) in ends.iter() {
            if end.is_phi {
                continue;
            }

            if vertex < end.vertex {
                let Some(reverse) = ends.get(&end.vertex) else {
                    continue;
                };
                if reverse.vertex == vertex {
                    compressed_edges.push(DiscontinuityEdge {
                        first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                            vertex,
                            side: end.side_at_current,
                        }),
                        second: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                            vertex: end.vertex,
                            side: end.side_at_vertex,
                        }),
                        weight: end.weight,
                        unitig_bucket: 0,
                        unitig_index: end.unitig_index,
                        unitig_exit_side: end.unitig_exit_side,
                        phantom_unitig: None,
                        swapped: false,
                    });
                }
            }
        }
        DiagonalCompression {
            partition,
            stats: DiagonalCompressionStats {
                input_edges: diagonal_edges.len() as u64,
                compressed_edges: compressed_edges.len() as u64,
                meta_vertices: meta_vertices.len() as u64,
                isolated_cordless_cycles,
            },
            edges: compressed_edges,
            expansion_edges,
            meta_vertices,
        }
    }

    pub fn contract_partition<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
    ) -> PartitionContraction<K> {
        Self::contract_partition_with_threads(matrix, partition, 1)
    }

    pub fn contract_partition_with_threads<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
        threads: usize,
    ) -> PartitionContraction<K> {
        assert!(partition > 0 && partition < matrix.partition_count());

        let (diagonal, scan) = if threads > 1 {
            std::thread::scope(|scope| {
                let diagonal = scope.spawn(|| Self::compress_diagonal_block(matrix, partition));
                let scan = Self::scan_partition_column(matrix, partition);
                (
                    diagonal
                        .join()
                        .expect("diagonal compression worker panicked"),
                    scan,
                )
            })
        } else {
            (
                Self::compress_diagonal_block(matrix, partition),
                Self::scan_partition_column(matrix, partition),
            )
        };

        let mut table = scan.table;
        let mut edges = scan.edges;
        let mut expansion_edges = Vec::new();
        let mut meta_vertices = scan.meta_vertices;
        meta_vertices.extend(diagonal.meta_vertices);
        let mut phantom_edges = 0u64;

        // Parallelization note: compressed diagonal-chain edges are independent
        // after the non-diagonal table is built. The serial loop makes false
        // phantom creation explicit for tests.
        for edge in &diagonal.edges {
            let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) = (edge.first, edge.second)
            else {
                continue;
            };

            table.entry(x.vertex).or_insert_with(|| {
                phantom_edges += 1;
                let phantom = DiscontinuityEndpoint {
                    vertex: x.vertex,
                    side: x.side.inverse(),
                };
                expansion_edges.push(join_other_ends_with_phantom(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(phantom),
                    1,
                    Some(phantom),
                ));
                PartitionOtherEnd {
                    endpoint: MatrixEndpoint::Phi,
                    side_at_current: x.side.inverse(),
                    weight: 1,
                    in_same_part: false,
                    processed: false,
                }
            });

            table.entry(y.vertex).or_insert_with(|| {
                phantom_edges += 1;
                let phantom = DiscontinuityEndpoint {
                    vertex: y.vertex,
                    side: y.side.inverse(),
                };
                expansion_edges.push(join_other_ends_with_phantom(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(phantom),
                    1,
                    Some(phantom),
                ));
                PartitionOtherEnd {
                    endpoint: MatrixEndpoint::Phi,
                    side_at_current: y.side.inverse(),
                    weight: 1,
                    in_same_part: false,
                    processed: false,
                }
            });

            let x_end = table.get(&x.vertex).copied().unwrap();
            let y_end = table.get(&y.vertex).copied().unwrap();
            if x_end.endpoint.is_phi() && y_end.endpoint.is_phi() {
                meta_vertices.push(two_weight_meta_vertex(
                    x.vertex,
                    partition,
                    x.side.inverse(),
                    x_end.weight,
                    edge.weight + y_end.weight,
                    false,
                ));
            } else {
                edges.push(join_other_ends(
                    x_end.endpoint,
                    y_end.endpoint,
                    x_end.weight + edge.weight + y_end.weight,
                ));
            }

            if let Some(end) = table.get_mut(&x.vertex) {
                end.processed = true;
            }
            if let Some(end) = table.get_mut(&y.vertex) {
                end.processed = true;
            }
        }

        // Parallelization note: this is a scan over table entries in C++.
        let unprocessed = table
            .iter()
            .filter_map(|(&vertex, &end)| (!end.processed).then_some((vertex, end)))
            .collect::<Vec<_>>();
        for (vertex, end) in unprocessed {
            phantom_edges += 1;
            let phantom = DiscontinuityEndpoint {
                vertex,
                side: end.side_at_current.inverse(),
            };
            expansion_edges.push(join_other_ends_with_phantom(
                MatrixEndpoint::Phi,
                MatrixEndpoint::Vertex(phantom),
                1,
                Some(phantom),
            ));

            if end.endpoint.is_phi() {
                meta_vertices.push(two_weight_meta_vertex(
                    vertex,
                    partition,
                    end.side_at_current,
                    end.weight,
                    1,
                    false,
                ));
            } else {
                edges.push(join_other_ends(
                    MatrixEndpoint::Phi,
                    end.endpoint,
                    1 + end.weight,
                ));
            }
        }

        edges.sort_by_key(|edge| {
            (
                endpoint_sort_key(edge.first),
                endpoint_sort_key(edge.second),
                edge.weight,
            )
        });
        meta_vertices.sort_by_key(|meta| {
            (
                meta.partition,
                meta.vertex.as_u128(),
                meta.entry_side as u8,
                meta.weight,
                meta.is_cycle,
            )
        });

        PartitionContraction {
            partition,
            compressed_diagonal_edges: diagonal.expansion_edges,
            expansion_edges,
            stats: PartitionContractionStats {
                input_non_diagonal_edges: scan.input_non_diagonal_edges,
                compressed_diagonal_edges: diagonal.stats.compressed_edges,
                output_edges: edges.len() as u64,
                meta_vertices: meta_vertices.len() as u64,
                phantom_edges,
                isolated_cordless_cycles: diagonal.stats.isolated_cordless_cycles,
            },
            edges,
            meta_vertices,
        }
    }

    fn scan_partition_column<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
    ) -> PartitionColumnScan<K> {
        let column_edges = (0..partition)
            .map(|row| matrix.block(row, partition).len())
            .sum::<usize>();
        let mut table = FastHashMap::<Kmer<K>, PartitionOtherEnd<K>>::with_capacity_and_hasher(
            column_edges,
            FastBuildHasher::default(),
        );
        let mut edges = Vec::with_capacity(column_edges / 2);
        let mut meta_vertices = Vec::new();
        let mut input_non_diagonal_edges = 0u64;

        // Parallelization note: the C++ implementation scans blocks in this
        // column concurrently against a shared table. This scan is now isolated
        // from diagonal compression and can be split by row range next.
        for row in 0..partition {
            for edge in matrix.block(row, partition) {
                let (lower, current) = match endpoint_in_partition(matrix, edge, partition) {
                    Some(pair) => pair,
                    None => continue,
                };
                input_non_diagonal_edges += 1;

                let incoming = PartitionOtherEnd {
                    endpoint: lower,
                    side_at_current: current.side,
                    weight: edge.weight,
                    in_same_part: false,
                    processed: false,
                };

                absorb_partition_other_end(
                    current.vertex,
                    incoming,
                    partition,
                    &mut table,
                    &mut edges,
                    &mut meta_vertices,
                );
            }
        }

        PartitionColumnScan {
            table,
            edges,
            meta_vertices,
            input_non_diagonal_edges,
        }
    }

    fn scan_partition_column_into<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
        table: &mut FastHashMap<Kmer<K>, PartitionOtherEnd<K>>,
    ) -> PartitionColumnScanOutput<K> {
        table.clear();
        let column_edges = (0..partition)
            .map(|row| matrix.block(row, partition).len())
            .sum::<usize>();
        table.reserve(column_edges.saturating_sub(table.capacity()));
        let mut edges = Vec::with_capacity(column_edges / 2);
        let mut meta_vertices = Vec::new();
        let mut input_non_diagonal_edges = 0u64;

        for row in 0..partition {
            for edge in matrix.block(row, partition) {
                let (lower, current) = match endpoint_in_partition(matrix, edge, partition) {
                    Some(pair) => pair,
                    None => continue,
                };
                input_non_diagonal_edges += 1;

                let incoming = PartitionOtherEnd {
                    endpoint: lower,
                    side_at_current: current.side,
                    weight: edge.weight,
                    in_same_part: false,
                    processed: false,
                };

                absorb_partition_other_end(
                    current.vertex,
                    incoming,
                    partition,
                    table,
                    &mut edges,
                    &mut meta_vertices,
                );
            }
        }

        PartitionColumnScanOutput {
            edges,
            meta_vertices,
            input_non_diagonal_edges,
        }
    }

    fn contract_partition_with_reusable_table<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        partition: usize,
        threads: usize,
        table: &mut FastHashMap<Kmer<K>, PartitionOtherEnd<K>>,
    ) -> PartitionContraction<K> {
        assert!(partition > 0 && partition < matrix.partition_count());

        let (diagonal, scan) = if threads > 1 {
            std::thread::scope(|scope| {
                let diagonal = scope.spawn(|| Self::compress_diagonal_block(matrix, partition));
                let scan = Self::scan_partition_column_into(matrix, partition, table);
                (
                    diagonal
                        .join()
                        .expect("diagonal compression worker panicked"),
                    scan,
                )
            })
        } else {
            (
                Self::compress_diagonal_block(matrix, partition),
                Self::scan_partition_column_into(matrix, partition, table),
            )
        };

        let mut edges = scan.edges;
        let mut expansion_edges = Vec::new();
        let mut meta_vertices = scan.meta_vertices;
        meta_vertices.extend(diagonal.meta_vertices);
        let mut phantom_edges = 0u64;

        for edge in &diagonal.edges {
            let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) = (edge.first, edge.second)
            else {
                continue;
            };

            table.entry(x.vertex).or_insert_with(|| {
                phantom_edges += 1;
                let phantom = DiscontinuityEndpoint {
                    vertex: x.vertex,
                    side: x.side.inverse(),
                };
                expansion_edges.push(join_other_ends_with_phantom(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(phantom),
                    1,
                    Some(phantom),
                ));
                PartitionOtherEnd {
                    endpoint: MatrixEndpoint::Phi,
                    side_at_current: x.side.inverse(),
                    weight: 1,
                    in_same_part: false,
                    processed: false,
                }
            });

            table.entry(y.vertex).or_insert_with(|| {
                phantom_edges += 1;
                let phantom = DiscontinuityEndpoint {
                    vertex: y.vertex,
                    side: y.side.inverse(),
                };
                expansion_edges.push(join_other_ends_with_phantom(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(phantom),
                    1,
                    Some(phantom),
                ));
                PartitionOtherEnd {
                    endpoint: MatrixEndpoint::Phi,
                    side_at_current: y.side.inverse(),
                    weight: 1,
                    in_same_part: false,
                    processed: false,
                }
            });

            let x_end = table.get(&x.vertex).copied().unwrap();
            let y_end = table.get(&y.vertex).copied().unwrap();
            if x_end.endpoint.is_phi() && y_end.endpoint.is_phi() {
                meta_vertices.push(two_weight_meta_vertex(
                    x.vertex,
                    partition,
                    x.side.inverse(),
                    x_end.weight,
                    edge.weight + y_end.weight,
                    false,
                ));
            } else {
                edges.push(join_other_ends(
                    x_end.endpoint,
                    y_end.endpoint,
                    x_end.weight + edge.weight + y_end.weight,
                ));
            }

            if let Some(end) = table.get_mut(&x.vertex) {
                end.processed = true;
            }
            if let Some(end) = table.get_mut(&y.vertex) {
                end.processed = true;
            }
        }

        for (&vertex, &end) in table.iter() {
            if end.processed {
                continue;
            }
            phantom_edges += 1;
            let phantom = DiscontinuityEndpoint {
                vertex,
                side: end.side_at_current.inverse(),
            };
            expansion_edges.push(join_other_ends_with_phantom(
                MatrixEndpoint::Phi,
                MatrixEndpoint::Vertex(phantom),
                1,
                Some(phantom),
            ));

            if end.endpoint.is_phi() {
                meta_vertices.push(two_weight_meta_vertex(
                    vertex,
                    partition,
                    end.side_at_current,
                    end.weight,
                    1,
                    false,
                ));
            } else {
                edges.push(join_other_ends(
                    MatrixEndpoint::Phi,
                    end.endpoint,
                    1 + end.weight,
                ));
            }
        }

        PartitionContraction {
            partition,
            compressed_diagonal_edges: diagonal.expansion_edges,
            expansion_edges,
            stats: PartitionContractionStats {
                input_non_diagonal_edges: scan.input_non_diagonal_edges,
                compressed_diagonal_edges: diagonal.stats.compressed_edges,
                output_edges: edges.len() as u64,
                meta_vertices: meta_vertices.len() as u64,
                phantom_edges,
                isolated_cordless_cycles: diagonal.stats.isolated_cordless_cycles,
            },
            edges,
            meta_vertices,
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn contract_blocked_partition_atomic<const K: usize>(
        matrix: &mut BlockedEdgeMatrix<K>,
        appenders: &ConcurrentBlockedEdgeWriters,
        diagonal_matrix: &mut SerialEdgeMatrix<K>,
        partition: usize,
        threads: usize,
        table: &PartitionTable<K>,
        diagonal_ends: &mut FastHashMap<Kmer<K>, DiagonalOtherEnd<K>>,
        pool: &ThreadPool,
        timings: &mut BlockedContractTimings,
    ) -> Result<(BlockedPartitionContraction<K>, u64), SerialCollationError> {
        let phase = Instant::now();
        Self::flush_blocked_column(matrix, appenders, partition, pool)?;
        timings.flush += phase.elapsed();
        // The table needs no clearing: the previous column's sweep emptied
        // every slot that column claimed.

        let diagonal_read_started = Instant::now();
        let diagonal_edges = matrix.read_flushed_block(partition, partition)?;
        diagonal_matrix.blocks[partition][partition] = diagonal_edges;
        let diagonal_read_elapsed = diagonal_read_started.elapsed();

        let setup_started = Instant::now();
        let record_len = discontinuity_edge_record_len::<K>();
        let bytes_per_task = (BLOCK_READ_TASK_BYTES / record_len).max(1) * record_len;
        // The column is never materialised: tasks are read, decoded,
        // contracted and emitted through reusable per-worker buffers, which is
        // what took contraction from 13.76 s to 9.02 s at scale.
        let mut ordered = Vec::new();
        for row in 0..partition {
            let block_id = matrix.block_index(row, partition);
            if matrix.blocks[block_id].edges != 0 {
                matrix.push_block_read_tasks(block_id, (), &mut ordered)?;
            }
        }
        // A block's own extents are already offset-ordered -- the container
        // cursor only grows -- so the sort matters when several blocks of the
        // column share one file, which is exactly the column axis.
        ordered.sort_unstable_by_key(|task| task.key);
        let tasks = ordered
            .into_iter()
            .map(|task| task.source)
            .collect::<Vec<_>>();
        timings.tasks += setup_started.elapsed();
        let join_started = Instant::now();
        let ((outputs, scan_elapsed), (diagonal, diagonal_elapsed)) = pool.install(|| {
            rayon::join(
                || {
                    let scan_started = Instant::now();
                    let outputs = tasks
                        .into_par_iter()
                        .map_init(
                            || vec![0u8; bytes_per_task],
                            |scratch, task| {
                                let bytes = task.bytes(scratch)?;
                                let mut absorbed = PartitionAbsorbOutput {
                                    edges: Vec::with_capacity(bytes.len() / record_len / 2),
                                    meta_vertices: Vec::new(),
                                    claimed: Vec::new(),
                                };
                                let mut input_edges = 0u64;
                                for encoded in bytes.chunks_exact(record_len) {
                                    let Some((vertex, incoming)) =
                                        decode_partition_incoming::<K>(encoded)
                                    else {
                                        continue;
                                    };
                                    input_edges += 1;
                                    table.absorb_prepared(
                                        vertex,
                                        incoming,
                                        partition,
                                        matrix.vertex_partitions,
                                        &mut absorbed,
                                    );
                                }
                                let emitted =
                                    emit_prepared_edge_batch(&mut absorbed.edges, appenders)?;
                                Ok::<_, SerialCollationError>((
                                    absorbed.meta_vertices,
                                    absorbed.claimed,
                                    input_edges,
                                    emitted,
                                ))
                            },
                        )
                        .collect::<Result<Vec<_>, SerialCollationError>>();
                    (outputs, scan_started.elapsed())
                },
                || {
                    let diagonal_started = Instant::now();
                    let diagonal = Self::compress_diagonal_block_with_ends(
                        diagonal_matrix,
                        partition,
                        diagonal_ends,
                    );
                    (diagonal, diagonal_started.elapsed())
                },
            )
        });
        let join_elapsed = join_started.elapsed();
        let outputs = outputs?;
        diagonal_matrix.blocks[partition][partition].clear();
        timings.join += join_elapsed;
        timings.scan += scan_elapsed;
        timings.diagonal += diagonal_read_elapsed + diagonal_elapsed;
        let gather_started = Instant::now();
        // Each task's meta-vertices stay in the task's own vector. Written in
        // task order, the segments get the same dense path ids a single
        // concatenated vector would, without a partition's worth of copying.
        let mut meta_segments = Vec::with_capacity(outputs.len());
        let mut claimed_slots = Vec::with_capacity(outputs.len());
        let mut input_non_diagonal_edges = 0;
        let mut pre_reinserted_edges = 0u64;
        for (local_meta, local_claimed, local_input, local_emitted) in outputs {
            if !local_meta.is_empty() {
                meta_segments.push(local_meta);
            }
            if !local_claimed.is_empty() {
                claimed_slots.push(local_claimed);
            }
            input_non_diagonal_edges += local_input;
            pre_reinserted_edges += local_emitted;
        }
        let scan = BlockedColumnScan {
            meta_segments,
            claimed_slots,
            input_non_diagonal_edges,
        };
        timings.gather += gather_started.elapsed();
        let phase = Instant::now();
        let mut contracted =
            Self::finish_atomic_partition(partition, threads, table, pool, diagonal, scan);
        timings.finish += phase.elapsed();
        contracted.stats.output_edges += pre_reinserted_edges;
        Ok((contracted, pre_reinserted_edges))
    }

    /// Writes out everything still buffered for column `partition`, then
    /// hands the appenders' extents over to the matrix.
    ///
    /// Each block's own buffer flushes before its appender's, so the merged
    /// extent list stays in write order. The column's blocks lie in separate
    /// files, one per row under the default axis, so the blocks flush in
    /// parallel; the hand-over that follows touches no file.
    fn flush_blocked_column<const K: usize>(
        matrix: &mut BlockedEdgeMatrix<K>,
        appenders: &ConcurrentBlockedEdgeWriters,
        partition: usize,
        pool: &ThreadPool,
    ) -> Result<(), SerialCollationError> {
        let stride = matrix.partition_count();
        let containers = Arc::clone(&matrix.containers);
        let column = matrix
            .blocks
            .chunks_mut(stride)
            .take(partition + 1)
            .enumerate()
            .map(|(row, blocks)| (row * stride + partition, &mut blocks[partition]))
            .collect::<Vec<_>>();
        pool.install(|| {
            column.into_par_iter().try_for_each(|(block_index, block)| {
                flush_blocked_edge_block(&containers, block_index, block)?;
                appenders.flush_block(block_index)
            })
        })?;
        for row in 0..=partition {
            let added = appenders.merge_block_into(matrix, row, partition)?;
            if added != 0 {
                matrix.stats.edges += added as u64;
                matrix.stats.phi_edges += u64::from(row == 0) * added as u64;
                matrix.stats.diagonal_edges += u64::from(row == partition) * added as u64;
            }
        }
        Ok(())
    }

    fn finish_atomic_partition<const K: usize>(
        partition: usize,
        threads: usize,
        table: &PartitionTable<K>,
        pool: &ThreadPool,
        diagonal: DiagonalCompression<K>,
        scan: BlockedColumnScan<K>,
    ) -> BlockedPartitionContraction<K> {
        let mut edges = Vec::new();
        let mut expansion_edges = Vec::new();
        // The diagonal's and the sweep's meta-vertices follow the scan's as
        // segments of their own, in the order one vector would have held them.
        let mut meta_segments = scan.meta_segments;
        if !diagonal.meta_vertices.is_empty() {
            meta_segments.push(diagonal.meta_vertices);
        }
        let mut phantom_edges = 0u64;

        let diagonal_chunk = diagonal.edges.len().div_ceil(threads.max(1)).max(1);
        let diagonal_outputs = pool.install(|| {
            diagonal
                .edges
                .par_chunks(diagonal_chunk)
                .map(|diagonal_edges| {
                    let mut local_edges = Vec::new();
                    let mut local_expansion = Vec::new();
                    let mut local_meta = Vec::new();
                    let mut local_phantoms = 0u64;
                    for edge in diagonal_edges {
                        let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) =
                            (edge.first, edge.second)
                        else {
                            continue;
                        };
                        let x_stored = table.get(x.vertex);
                        let y_stored = table.get(y.vertex);
                        let endpoint = |vertex: DiscontinuityEndpoint<K>| PartitionOtherEnd {
                            endpoint: MatrixEndpoint::Phi,
                            side_at_current: vertex.side.inverse(),
                            weight: 1,
                            in_same_part: false,
                            processed: true,
                        };
                        let x_end = x_stored.unwrap_or_else(|| endpoint(x));
                        let y_end = y_stored.unwrap_or_else(|| endpoint(y));
                        for (stored, endpoint) in [(x_stored, x), (y_stored, y)] {
                            if stored.is_none() {
                                local_phantoms += 1;
                                let phantom = DiscontinuityEndpoint {
                                    vertex: endpoint.vertex,
                                    side: endpoint.side.inverse(),
                                };
                                local_expansion.push(join_other_ends_with_phantom(
                                    MatrixEndpoint::Phi,
                                    MatrixEndpoint::Vertex(phantom),
                                    1,
                                    Some(phantom),
                                ));
                            }
                        }
                        if x_end.endpoint.is_phi() && y_end.endpoint.is_phi() {
                            local_meta.push(two_weight_meta_vertex(
                                x.vertex,
                                partition,
                                x.side.inverse(),
                                x_end.weight,
                                edge.weight + y_end.weight,
                                false,
                            ));
                        } else {
                            local_edges.push(join_other_ends(
                                x_end.endpoint,
                                y_end.endpoint,
                                x_end.weight + edge.weight + y_end.weight,
                            ));
                        }
                        if x_stored.is_some() {
                            table.mark_processed(x.vertex);
                        }
                        if y_stored.is_some() {
                            table.mark_processed(y.vertex);
                        }
                    }
                    (local_edges, local_expansion, local_meta, local_phantoms)
                })
                .collect::<Vec<_>>()
        });
        for (local_edges, local_expansion, local_meta, local_phantoms) in diagonal_outputs {
            edges.extend(local_edges);
            expansion_edges.extend(local_expansion);
            if !local_meta.is_empty() {
                meta_segments.push(local_meta);
            }
            phantom_edges += local_phantoms;
        }

        let phantom_outputs = table.drain_claimed(&scan.claimed_slots, pool, |entries| {
            let mut local_edges = Vec::new();
            let mut local_expansion = Vec::new();
            let mut local_meta = Vec::new();
            let mut local_phantoms = 0u64;
            for (vertex, end) in entries {
                if end.processed {
                    continue;
                }
                local_phantoms += 1;
                let phantom = DiscontinuityEndpoint {
                    vertex,
                    side: end.side_at_current.inverse(),
                };
                local_expansion.push(join_other_ends_with_phantom(
                    MatrixEndpoint::Phi,
                    MatrixEndpoint::Vertex(phantom),
                    1,
                    Some(phantom),
                ));
                if end.endpoint.is_phi() {
                    local_meta.push(two_weight_meta_vertex(
                        vertex,
                        partition,
                        end.side_at_current,
                        end.weight,
                        1,
                        false,
                    ));
                } else {
                    local_edges.push(join_other_ends(
                        MatrixEndpoint::Phi,
                        end.endpoint,
                        1 + end.weight,
                    ));
                }
            }
            (local_edges, local_expansion, local_meta, local_phantoms)
        });
        for (local_edges, local_expansion, local_meta, local_phantoms) in phantom_outputs {
            edges.extend(local_edges);
            expansion_edges.extend(local_expansion);
            if !local_meta.is_empty() {
                meta_segments.push(local_meta);
            }
            phantom_edges += local_phantoms;
        }
        let meta_vertices = meta_segments.iter().map(Vec::len).sum::<usize>();
        BlockedPartitionContraction {
            compressed_diagonal_edges: diagonal.expansion_edges,
            expansion_edges,
            stats: PartitionContractionStats {
                input_non_diagonal_edges: scan.input_non_diagonal_edges,
                compressed_diagonal_edges: diagonal.stats.compressed_edges,
                output_edges: edges.len() as u64,
                meta_vertices: meta_vertices as u64,
                phantom_edges,
                isolated_cordless_cycles: diagonal.stats.isolated_cordless_cycles,
            },
            edges,
            meta_segments,
        }
    }

    pub fn contract_all_partitions<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
    ) -> FullSerialDiscontinuityContraction<K> {
        Self::contract_all_partitions_with_threads(matrix, 1)
    }

    pub fn contract_all_partitions_with_threads<const K: usize>(
        matrix: &SerialEdgeMatrix<K>,
        threads: usize,
    ) -> FullSerialDiscontinuityContraction<K> {
        Self::contract_all_partitions_owned(matrix.clone(), threads)
    }

    fn contract_all_partitions_owned<const K: usize>(
        working: SerialEdgeMatrix<K>,
        threads: usize,
    ) -> FullSerialDiscontinuityContraction<K> {
        Self::contract_all_partitions_owned_impl::<K, true>(working, threads)
    }

    fn contract_blocked_external<const K: usize>(
        mut working: BlockedEdgeMatrix<K>,
        threads: usize,
    ) -> Result<ExternalBlockedContraction<K>, SerialCollationError> {
        let setup_started = Instant::now();
        let partition_count = working.partition_count();
        let total_partitions = partition_count - 1;
        let mut compressed_diagonal_edges =
            (0..partition_count).map(|_| Vec::new()).collect::<Vec<_>>();
        let meta_vertex_dir = working.dir.join("contracted-meta-path-info");
        if meta_vertex_dir.exists() {
            fs::remove_dir_all(&meta_vertex_dir).map_err(|source| SerialCollationError::Io {
                path: meta_vertex_dir.clone(),
                source,
            })?;
        }
        fs::create_dir_all(&meta_vertex_dir).map_err(|source| SerialCollationError::Io {
            path: meta_vertex_dir.clone(),
            source,
        })?;
        let mut meta_writer = MetaVertexBucketWriter::<K>::spawn(&meta_vertex_dir)?;
        let mut meta_vertex_count = 0u64;
        let mut meta_vertices_per_partition = vec![0usize; partition_count];
        let mut diagonal_ends =
            FastHashMap::<Kmer<K>, DiagonalOtherEnd<K>>::with_hasher(FastBuildHasher::default());
        let mut column = SerialEdgeMatrix::new(working.vertex_partitions)
            .map_err(|_| SerialCollationError::MalformedCoordBucket(working.dir.clone()))?;
        let max_partition_vertices = (1..partition_count)
            .map(|col| {
                let column_edges = (0..=col)
                    .map(|row| working.blocks[working.block_index(row, col)].edges)
                    .sum::<usize>();
                column_edges + working.blocks[working.block_index(col, col)].edges
            })
            .max()
            .unwrap_or(1);
        let table = PartitionTable::<K>::with_max_entries(max_partition_vertices);
        let contraction_pool = ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()
            .map_err(|_| SerialCollationError::WorkerPanic)?;
        let appenders = ConcurrentBlockedEdgeWriters::new(&working);
        let setup_elapsed = setup_started.elapsed();
        eprintln!(
            "cuttlefish: contraction table setup {:.3}s; max entries {}, capacity {}, slot {} byte(s)",
            setup_elapsed.as_secs_f64(),
            max_partition_vertices,
            table.slot_count(),
            table.slot_bytes(),
        );
        let mut stats = FullSerialContractionStats {
            input_edges: working.stats.edges,
            ..FullSerialContractionStats::default()
        };
        let started = Instant::now();
        let mut partition_contract_elapsed = Duration::default();
        let mut reinsert_elapsed = Duration::default();
        let mut direct_timings = BlockedContractTimings::default();
        let mut meta_write_elapsed = Duration::default();
        eprintln!(
            "cuttlefish: contracting {} blocked discontinuity partition(s) with {} worker(s)",
            total_partitions, threads
        );

        for (completed, partition) in (1..partition_count).rev().enumerate() {
            let phase_started = Instant::now();
            let (mut contracted, pre_reinserted_edges) = Self::contract_blocked_partition_atomic(
                &mut working,
                &appenders,
                &mut column,
                partition,
                threads,
                &table,
                &mut diagonal_ends,
                &contraction_pool,
                &mut direct_timings,
            )?;
            partition_contract_elapsed += phase_started.elapsed();
            stats.partition_output_edges += contracted.stats.output_edges;
            stats.phantom_edges += contracted.stats.phantom_edges;
            stats.isolated_cordless_cycles += contracted.stats.isolated_cordless_cycles;
            stats.reinserted_edges += pre_reinserted_edges;
            compressed_diagonal_edges[partition] =
                std::mem::take(&mut contracted.compressed_diagonal_edges);

            let phase_started = Instant::now();
            let vertex_partitions = working.vertex_partitions;
            let reinserted = contraction_pool.install(|| {
                let (expansion_result, reinsert_result) = rayon::join(
                    || {
                        emit_contracted_edge_chunks(
                            contracted.expansion_edges,
                            vertex_partitions,
                            None,
                            &appenders,
                        )
                    },
                    || {
                        emit_contracted_edge_chunks(
                            contracted.edges,
                            vertex_partitions,
                            Some(partition),
                            &appenders,
                        )
                    },
                );
                expansion_result?;
                reinsert_result
            })?;
            stats.reinserted_edges += reinserted;
            reinsert_elapsed += phase_started.elapsed();
            let meta_write_started = Instant::now();
            let partition_meta_vertices = contracted.stats.meta_vertices;
            meta_writer.submit(MetaVertexBucketJob {
                bucket_id: partition,
                path_id_base: meta_vertex_count,
                segments: contracted.meta_segments,
            })?;
            meta_write_elapsed += meta_write_started.elapsed();
            meta_vertex_count += partition_meta_vertices;
            meta_vertices_per_partition[partition] += partition_meta_vertices as usize;
            for row in &mut column.blocks[..=partition] {
                row[partition].clear();
            }
            column.stats = SerialEdgeMatrixStats::default();
            report_discontinuity_contraction_progress(completed + 1, total_partitions, started);
        }
        let flush_started = Instant::now();
        for row in 0..partition_count {
            for col in row..partition_count {
                let added = appenders.merge_block_into(&mut working, row, col)?;
                if added != 0 {
                    working.stats.edges += added as u64;
                    working.stats.phi_edges += u64::from(row == 0) * added as u64;
                    working.stats.diagonal_edges += u64::from(row == col) * added as u64;
                }
            }
        }
        working.flush_all_with_threads(threads)?;
        let block_flush_elapsed = flush_started.elapsed();
        // Expansion reads the meta-vertex buckets, so the writer must be done.
        let meta_wait_started = Instant::now();
        let meta_writer_busy = meta_writer.finish()?;
        meta_write_elapsed += meta_wait_started.elapsed();
        eprintln!(
            "cuttlefish: blocked contraction detail: setup {:.3}s, partition contraction {:.3}s, reinsertion {:.3}s, meta write {:.3}s (writer thread busy {:.3}s), block flush {:.3}s",
            setup_elapsed.as_secs_f64(),
            partition_contract_elapsed.as_secs_f64(),
            reinsert_elapsed.as_secs_f64(),
            meta_write_elapsed.as_secs_f64(),
            meta_writer_busy.as_secs_f64(),
            block_flush_elapsed.as_secs_f64(),
        );
        {
            eprintln!(
                "cuttlefish: fused contraction phases: column flush {:.3}s, diagonal {:.3}s, raw read {:.3}s, table scan {:.3}s, scan/diagonal join wall {:.3}s, task setup {:.3}s, gather {:.3}s, finalize {:.3}s",
                direct_timings.flush.as_secs_f64(),
                direct_timings.diagonal.as_secs_f64(),
                direct_timings.read.as_secs_f64(),
                direct_timings.scan.as_secs_f64(),
                direct_timings.join.as_secs_f64(),
                direct_timings.tasks.as_secs_f64(),
                direct_timings.gather.as_secs_f64(),
                direct_timings.finish.as_secs_f64(),
            );
        }
        stats.partitions = total_partitions as u64;
        stats.meta_vertices = meta_vertex_count;
        Ok(ExternalBlockedContraction {
            vertex_partitions: working.vertex_partitions,
            expansion_matrix: working,
            compressed_diagonal_edges,
            meta_vertex_dir,
            meta_vertex_count,
            meta_vertices_per_partition,
            stats,
        })
    }

    fn contract_all_partitions_owned_impl<const K: usize, const SORT_EXPANSION_EDGES: bool>(
        mut working: SerialEdgeMatrix<K>,
        threads: usize,
    ) -> FullSerialDiscontinuityContraction<K> {
        let mut partitions = Vec::new();
        let mut final_edges = Vec::new();
        let mut meta_vertices = Vec::new();
        let mut compressed_diagonal_edges = (0..working.partition_count())
            .map(|_| Vec::new())
            .collect::<Vec<_>>();
        let mut reusable_table =
            FastHashMap::<Kmer<K>, PartitionOtherEnd<K>>::with_hasher(FastBuildHasher::default());
        let mut stats = FullSerialContractionStats {
            input_edges: working.stats().edges,
            ..FullSerialContractionStats::default()
        };
        let total_partitions = working.partition_count().saturating_sub(1);
        let started = Instant::now();
        if total_partitions >= 16 {
            eprintln!(
                "cuttlefish: contracting {} discontinuity partition(s) with {} worker(s)",
                total_partitions, threads
            );
        }

        for (completed, partition) in (1..working.partition_count()).rev().enumerate() {
            let mut contracted = if SORT_EXPANSION_EDGES {
                Self::contract_partition_with_threads(&working, partition, threads)
            } else {
                Self::contract_partition_with_reusable_table(
                    &working,
                    partition,
                    threads,
                    &mut reusable_table,
                )
            };
            stats.partition_output_edges += contracted.stats.output_edges;
            stats.phantom_edges += contracted.stats.phantom_edges;
            stats.isolated_cordless_cycles += contracted.stats.isolated_cordless_cycles;
            if !SORT_EXPANSION_EDGES && contracted.partition < compressed_diagonal_edges.len() {
                compressed_diagonal_edges[contracted.partition] =
                    std::mem::take(&mut contracted.compressed_diagonal_edges);
            }
            for edge in &contracted.expansion_edges {
                working.add_edge_with_orientation_and_phantom(
                    edge.first,
                    edge.second,
                    edge.weight,
                    edge.unitig_index,
                    edge.unitig_exit_side,
                    edge.phantom_unitig,
                );
            }

            for edge in &contracted.edges {
                if max_endpoint_partition(&working, edge.first, edge.second) < partition {
                    working.add_edge_with_orientation_and_phantom(
                        edge.first,
                        edge.second,
                        edge.weight,
                        edge.unitig_index,
                        edge.unitig_exit_side,
                        edge.phantom_unitig,
                    );
                    stats.reinserted_edges += 1;
                } else if SORT_EXPANSION_EDGES {
                    final_edges.push(edge.clone());
                }
            }

            meta_vertices.extend(contracted.meta_vertices.iter().cloned());
            if SORT_EXPANSION_EDGES {
                if contracted.partition < compressed_diagonal_edges.len() {
                    compressed_diagonal_edges[contracted.partition] =
                        contracted.compressed_diagonal_edges.clone();
                }
                partitions.push(contracted);
            }
            report_discontinuity_contraction_progress(completed + 1, total_partitions, started);
        }

        if SORT_EXPANSION_EDGES {
            final_edges.sort_by_key(|edge| {
                (
                    endpoint_sort_key(edge.first),
                    endpoint_sort_key(edge.second),
                    edge.weight,
                )
            });
            meta_vertices.sort_by_key(|meta| {
                (
                    meta.partition,
                    meta.vertex.as_u128(),
                    meta.entry_side as u8,
                    meta.weight,
                    meta.is_cycle,
                )
            });
        }

        stats.partitions = total_partitions as u64;
        stats.final_edges = final_edges.len() as u64;
        stats.meta_vertices = meta_vertices.len() as u64;

        let expansion_edges = if SORT_EXPANSION_EDGES {
            let mut expansion_edges = working.edges().cloned().collect::<Vec<_>>();
            expansion_edges.sort_by_key(|edge| {
                (
                    endpoint_sort_key(edge.first),
                    endpoint_sort_key(edge.second),
                    edge.weight,
                    edge.unitig_index,
                )
            });
            expansion_edges
        } else {
            Vec::new()
        };

        FullSerialDiscontinuityContraction {
            vertex_partitions: working.vertex_partitions(),
            final_edges,
            expansion_edges,
            expansion_matrix: working,
            compressed_diagonal_edges,
            meta_vertices,
            partitions,
            stats,
        }
    }

    pub fn contract<const K: usize>(matrix: &SerialEdgeMatrix<K>) -> SerialContraction {
        let mut endpoint_ids = FastHashMap::<EndpointKey<K>, usize>::with_capacity_and_hasher(
            matrix.stats.edges as usize * 2,
            FastBuildHasher::default(),
        );
        let mut adjacency = Vec::<Vec<(usize, u64, bool)>>::new();

        for edge in matrix.edges() {
            let first = endpoint_id(&mut endpoint_ids, &mut adjacency, edge.first);
            let second = endpoint_id(&mut endpoint_ids, &mut adjacency, edge.second);
            let phi_edge = edge.first.is_phi() || edge.second.is_phi();
            adjacency[first].push((second, edge.weight, phi_edge));
            adjacency[second].push((first, edge.weight, phi_edge));
        }

        let mut seen = vec![false; adjacency.len()];
        let mut components = Vec::new();
        for start in 0..adjacency.len() {
            if seen[start] {
                continue;
            }

            let mut stack = vec![start];
            let mut vertices = FastHashSet::default();
            let mut edge_visits = 0u64;
            let mut weight_visits = 0u64;
            let mut phi_visits = 0u64;
            seen[start] = true;

            while let Some(v) = stack.pop() {
                vertices.insert(v);
                for &(next, weight, phi_edge) in &adjacency[v] {
                    edge_visits += 1;
                    weight_visits += weight;
                    phi_visits += u64::from(phi_edge);
                    if !seen[next] {
                        seen[next] = true;
                        stack.push(next);
                    }
                }
            }

            let edges = edge_visits / 2;
            let phi_edges = phi_visits / 2;
            let cyclic = edges > 0 && vertices.iter().all(|&v| adjacency[v].len() == 2);
            components.push(SerialComponent {
                endpoints: vertices.len(),
                edges,
                weight: weight_visits / 2,
                phi_edges,
                cyclic,
            });
        }

        components.sort_by_key(|component| {
            (
                std::cmp::Reverse(component.edges),
                std::cmp::Reverse(component.weight),
                component.endpoints,
            )
        });

        let stats = SerialContractionStats {
            input_edges: matrix.stats.edges,
            components: components.len() as u64,
            phi_edges: matrix.stats.phi_edges,
            cyclic_components: components
                .iter()
                .filter(|component| component.cyclic)
                .count() as u64,
        };

        SerialContraction { components, stats }
    }
}

/// Expands contracted meta-vertices into path information for local unitigs.
pub struct SerialDiscontinuityExpander;

impl SerialDiscontinuityExpander {
    pub fn infer<const K: usize>(
        source: PathInfo<K>,
        source_side: Side,
        target_side: Side,
        weight: u64,
    ) -> PathInfo<K> {
        let rank = if source_side == source.exit_side {
            source.rank + weight
        } else {
            source.rank.saturating_sub(weight)
        };
        let exit_side = if source_side == source.exit_side {
            target_side.inverse()
        } else {
            target_side
        };

        PathInfo {
            path_id: source.path_id,
            rank,
            exit_side,
            is_cycle: source.is_cycle,
        }
    }

    #[inline(always)]
    fn infer_compact(
        source: CompactExpansionPathInfo,
        source_side: Side,
        target_side: Side,
        weight: u64,
    ) -> CompactExpansionPathInfo {
        let rank = if source_side == source.exit_side() {
            source.rank() + weight
        } else {
            source.rank().saturating_sub(weight)
        };
        let exit_side = if source_side == source.exit_side() {
            target_side.inverse()
        } else {
            target_side
        };
        CompactExpansionPathInfo::new(source.path_id, rank, exit_side, source.is_cycle())
    }

    /// Expands every edge of row `partition` that the path-info table can now
    /// resolve, in one parallel pass over three kinds of block: the row's own
    /// blocks, whose far vertices are inferred and appended to their
    /// partitions' path-info buckets, and the original diagonal and φ
    /// blocks, which only emit.
    ///
    /// Each task reads its own record-aligned piece of a block and expands it
    /// at once, as contraction's column scan does, so no block is read whole
    /// by one thread first; on a pangenome of 15 Gbp at k = 63 the φ block
    /// alone averages about 180 MB a partition. Records are decoded in place,
    /// never materialised as `DiscontinuityEdge<K>` blocks, which cost 2.46 s
    /// against 0.17 s at k = 55 when the wide arm did. Nothing here writes
    /// the table, so the three kinds share the pass.
    ///
    /// Returns what the partition yielded and the time spent planning its
    /// reads.
    fn expand_partition_edges<const K: usize>(
        matrix: &BlockedEdgeMatrix<K>,
        partition: usize,
        context: &ExpansionEmitContext<'_, '_, K>,
        pool: &ThreadPool,
    ) -> Result<(ExpandedPartition<K>, Duration), SerialCollationError> {
        let setup_started = Instant::now();
        let mut ordered = Vec::new();
        for col in partition + 1..matrix.partition_count() {
            let block_id = matrix.block_index(partition, col);
            if matrix.blocks[block_id].edges != 0 {
                matrix.push_block_read_tasks(block_id, ExpansionBlock::Row(col), &mut ordered)?;
            }
        }
        for (block_id, kind) in [
            (
                matrix.block_index(partition, partition),
                ExpansionBlock::Diagonal,
            ),
            (matrix.block_index(0, partition), ExpansionBlock::Phi),
        ] {
            if matrix.blocks[block_id].edges != 0 {
                matrix.push_block_read_tasks(block_id, kind, &mut ordered)?;
            }
        }
        ordered.sort_unstable_by_key(|task| task.key);
        let setup_elapsed = setup_started.elapsed();
        let bucket_count = context.edge_writers.writers.len();
        let outputs = pool.install(|| {
            ordered
                .into_par_iter()
                .map_init(
                    || ExpansionScratch {
                        read: vec![0u8; BLOCK_READ_TASK_BYTES],
                        vertex_records: Vec::new(),
                        path_records: (0..bucket_count).map(|_| Vec::new()).collect(),
                        used_path_buckets: Vec::new(),
                    },
                    |scratch, task| Self::expand_read_task(task, scratch, context),
                )
                .collect::<Result<Vec<_>, SerialCollationError>>()
        })?;
        let mut phantoms = Vec::new();
        let mut unresolved = 0;
        let mut inferred = 0;
        let mut emitted = 0;
        for (local_phantoms, local_unresolved, local_inferred, local_emitted) in outputs {
            phantoms.extend(local_phantoms);
            unresolved += local_unresolved;
            inferred += local_inferred;
            emitted += local_emitted;
        }
        Ok(((phantoms, unresolved, inferred, emitted), setup_elapsed))
    }

    /// Expands one read task of `expand_partition_edges`.
    fn expand_read_task<const K: usize>(
        task: KeyedReadTask<'_, ExpansionBlock>,
        scratch: &mut ExpansionScratch,
        context: &ExpansionEmitContext<'_, '_, K>,
    ) -> Result<ExpandedPartition<K>, SerialCollationError> {
        let ExpansionScratch {
            read,
            vertex_records,
            path_records,
            used_path_buckets,
        } = scratch;
        let read_started = Instant::now();
        let bytes = task.source.bytes(read)?;
        ExpansionIoTimes::add(&context.io.block_reads, read_started.elapsed());
        let map = context.map;
        let error_path = context.error_path;
        vertex_records.clear();
        debug_assert!(used_path_buckets.is_empty());
        let mut phantoms = Vec::new();
        let mut unresolved = 0u64;
        let mut inferred = 0u64;
        let mut emitted = 0u64;
        for encoded in bytes.chunks_exact(task.record_len) {
            let edge = decode_discontinuity_edge::<K>(encoded);
            let record = match task.tag {
                ExpansionBlock::Row(_) => {
                    let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) =
                        (edge.first, edge.second)
                    else {
                        continue;
                    };
                    let Some(x_info) = map.get_compact(x.vertex) else {
                        unresolved += 1;
                        continue;
                    };
                    let y_info = Self::infer_compact(x_info, x.side, y.side, edge.weight);
                    if y_info.rank() > 0 {
                        append_encoded_compact_vertex_path_info::<K>(
                            vertex_records,
                            y.vertex,
                            y_info,
                        );
                        inferred += 1;
                    }
                    if edge.weight != 1 {
                        continue;
                    }
                    stitched_record_from_compact_edge_path_info(
                        &edge,
                        compact_edge_path_info(&edge, x_info, y_info),
                        error_path,
                    )?
                }
                ExpansionBlock::Diagonal => {
                    if edge.weight != 1 {
                        continue;
                    }
                    let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) =
                        (edge.first, edge.second)
                    else {
                        continue;
                    };
                    if K <= 31 {
                        let Some(x_info) = map.get_compact(x.vertex) else {
                            unresolved += 1;
                            continue;
                        };
                        let y_info = Self::infer_compact(x_info, x.side, y.side, edge.weight);
                        stitched_record_from_compact_edge_path_info(
                            &edge,
                            compact_edge_path_info(&edge, x_info, y_info),
                            error_path,
                        )?
                    } else {
                        let Some(x_info) = map.get(x.vertex) else {
                            unresolved += 1;
                            continue;
                        };
                        let y_info = Self::infer(x_info, x.side, y.side, edge.weight);
                        stitched_record_from_edge_path_info(
                            &edge,
                            edge_path_info(&edge, x_info, y_info),
                            error_path,
                        )?
                    }
                }
                ExpansionBlock::Phi => {
                    if edge.weight != 1 {
                        continue;
                    }
                    let (MatrixEndpoint::Phi, MatrixEndpoint::Vertex(v)) =
                        (edge.first, edge.second)
                    else {
                        continue;
                    };
                    if K <= 31 {
                        let Some(v_info) = map.get_compact(v.vertex) else {
                            unresolved += 1;
                            continue;
                        };
                        stitched_record_from_compact_edge_path_info(
                            &edge,
                            compact_phi_edge_path_info(&edge, v_info),
                            error_path,
                        )?
                    } else {
                        let Some(v_info) = map.get(v.vertex) else {
                            unresolved += 1;
                            continue;
                        };
                        stitched_record_from_edge_path_info(
                            &edge,
                            phi_edge_path_info(&edge, v_info),
                            error_path,
                        )?
                    }
                }
            };
            emitted += 1;
            if let Some(phantom) = edge.phantom_unitig {
                phantoms.push((record, phantom));
            } else {
                let bucket_id = edge_path_info_bucket(
                    &edge,
                    context.ranges,
                    context.range_index,
                    context.ranges_per_bucket,
                )
                .ok_or_else(|| {
                    SerialCollationError::MalformedCoordBucket(error_path.to_path_buf())
                })?;
                let bucket = &mut path_records[bucket_id];
                if bucket.is_empty() {
                    used_path_buckets.push(bucket_id);
                }
                bucket.push(record);
            }
        }
        if let ExpansionBlock::Row(col) = task.tag
            && !vertex_records.is_empty()
        {
            context
                .path_info_files
                .append(col, vertex_records, context.io)?;
        }
        let started = Instant::now();
        for bucket_id in used_path_buckets.drain(..) {
            context
                .edge_writers
                .write_path_records(bucket_id, &path_records[bucket_id])?;
            path_records[bucket_id].clear();
        }
        ExpansionIoTimes::add(&context.io.path_record_writes, started.elapsed());
        Ok((phantoms, unresolved, inferred, emitted))
    }

    pub fn expand<const K: usize>(
        contraction: &FullSerialDiscontinuityContraction<K>,
    ) -> SerialExpansion<K> {
        Self::expand_impl(contraction, false)
    }

    fn expand_cpp_ordered_external_to_range_buckets<const K: usize>(
        contraction: &mut ExternalBlockedContraction<K>,
        ranges: &[ExternalLocalUnitigRange],
        ranges_per_bucket: usize,
        bucket_count: usize,
        error_path: &Path,
        expansion_dir: &Path,
        threads: usize,
    ) -> Result<RangeBucketedExpansion<K>, SerialCollationError> {
        if expansion_dir.exists() {
            fs::remove_dir_all(expansion_dir).map_err(|source| SerialCollationError::Io {
                path: expansion_dir.to_path_buf(),
                source,
            })?;
        }
        fs::create_dir_all(expansion_dir).map_err(|source| SerialCollationError::Io {
            path: expansion_dir.to_path_buf(),
            source,
        })?;
        let expansion_pool = ThreadPoolBuilder::new()
            .num_threads(threads.max(1))
            .build()
            .map_err(|_| SerialCollationError::WorkerPanic)?;

        let partition_count = contraction.vertex_partitions + 1;
        let meta_vertices_per_partition = &contraction.meta_vertices_per_partition;
        let seed_vertices = contraction.meta_vertex_count;

        // The caller drops `contraction` as soon as expansion returns, so move
        // the per-partition diagonal edges instead of deep-copying them.
        let mut diagonal_by_partition = std::mem::take(&mut contraction.compressed_diagonal_edges);
        diagonal_by_partition.resize_with(partition_count, Vec::new);
        let matrix = &contraction.expansion_matrix;
        let edge_path_info_dir = expansion_dir.join("P_e");
        fs::create_dir_all(&edge_path_info_dir).map_err(|source| SerialCollationError::Io {
            path: edge_path_info_dir.clone(),
            source,
        })?;
        let edge_writeback = writeback::choice_for(&edge_path_info_dir).and_then(|reason| {
            let started = Writeback::start(PATH_RECORD_WRITEBACK_WINDOW);
            if started.is_some() {
                eprintln!(
                    "cuttlefish: expansion starts writing its path records back as it writes them, at most {} MiB in flight: {reason}",
                    PATH_RECORD_WRITEBACK_WINDOW >> 20,
                );
            }
            started
        });
        let edge_writers = ConcurrentStitchedCoordWriters::new(
            &edge_path_info_dir,
            bucket_count,
            threads,
            edge_writeback,
        );
        let mut path_info_files = VertexPathInfoFiles::for_expansion(
            &contraction.meta_vertex_dir,
            partition_count,
            bucket_count,
            &expansion_pool,
        )?;
        let mut path_info_closer = BackgroundFileCloser::default();
        let range_index = ExternalRangeIndex::new(ranges);
        let mut phantom_records = Vec::new();
        let mut unresolved_edges = 0u64;
        let mut inferred_vertices = 0u64;
        let mut edge_path_infos = 0u64;
        let max_partition_entries = (1..partition_count)
            .map(|partition| {
                let incoming = (1..partition)
                    .map(|row| matrix.blocks[matrix.block_index(row, partition)].edges)
                    .sum::<usize>();
                let diagonal = matrix.blocks[matrix.block_index(partition, partition)].edges;
                incoming + 2 * diagonal + meta_vertices_per_partition[partition]
            })
            .max()
            .unwrap_or(1);
        let map = ExpansionPathInfoTable::<K>::with_max_entries(max_partition_entries);
        eprintln!(
            "cuttlefish: expansion table max entries {}, capacity {}, slot {} byte(s)",
            max_partition_entries,
            map.capacity(),
            map.slot_size(),
        );
        let mut read_planning_elapsed = Duration::default();
        let mut path_info_load_elapsed = Duration::default();
        let mut path_info_read_elapsed = Duration::default();
        let mut path_info_insert_elapsed = Duration::default();
        let mut path_info_clear_elapsed = Duration::default();
        let mut compressed_diagonal_elapsed = Duration::default();
        let mut edge_pass_elapsed = Duration::default();
        let io_times = ExpansionIoTimes::default();
        let expansion_work_started = Instant::now();

        // Indexes several per-partition arrays and drives the matrix by
        // partition id, so the counter is the subject here, not an iterator.
        #[allow(clippy::needless_range_loop)]
        for partition in 1..partition_count {
            let phase_started = Instant::now();
            map.clear();
            path_info_clear_elapsed += phase_started.elapsed();
            path_info_files.load_into::<K>(
                partition,
                error_path,
                &map,
                &expansion_pool,
                &mut path_info_closer,
                &mut path_info_read_elapsed,
                &mut path_info_insert_elapsed,
            )?;
            path_info_load_elapsed += phase_started.elapsed();

            let phase_started = Instant::now();
            for edge in diagonal_by_partition[partition].iter().rev() {
                let (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) =
                    (edge.first, edge.second)
                else {
                    continue;
                };

                if K <= 31 {
                    if let Some(y_info) = map.get_compact(y.vertex) {
                        let x_info = Self::infer_compact(y_info, y.side, x.side, edge.weight);
                        if x_info.rank() > 0 && map.insert_compact(x.vertex, x_info) {
                            inferred_vertices += 1;
                        }
                    } else if let Some(x_info) = map.get_compact(x.vertex) {
                        let y_info = Self::infer_compact(x_info, x.side, y.side, edge.weight);
                        if y_info.rank() > 0 && map.insert_compact(y.vertex, y_info) {
                            inferred_vertices += 1;
                        }
                    } else {
                        unresolved_edges += 1;
                    }
                } else if let Some(y_info) = map.get(y.vertex) {
                    let x_info = Self::infer(y_info, y.side, x.side, edge.weight);
                    if x_info.rank > 0 && map.insert(x.vertex, x_info) {
                        inferred_vertices += 1;
                    }
                } else if let Some(x_info) = map.get(x.vertex) {
                    let y_info = Self::infer(x_info, x.side, y.side, edge.weight);
                    if y_info.rank > 0 && map.insert(y.vertex, y_info) {
                        inferred_vertices += 1;
                    }
                } else {
                    unresolved_edges += 1;
                }
            }
            compressed_diagonal_elapsed += phase_started.elapsed();

            let phase_started = Instant::now();
            let context = ExpansionEmitContext {
                map: &map,
                path_info_files: &path_info_files,
                edge_writers: &edge_writers,
                ranges,
                range_index: &range_index,
                ranges_per_bucket,
                error_path,
                io: &io_times,
            };
            let ((local_phantoms, local_unresolved, local_inferred, local_edge_infos), planning) =
                Self::expand_partition_edges(matrix, partition, &context, &expansion_pool)?;
            read_planning_elapsed += planning;
            phantom_records.extend(local_phantoms);
            unresolved_edges += local_unresolved;
            inferred_vertices += local_inferred;
            edge_path_infos += local_edge_infos;
            edge_pass_elapsed += phase_started.elapsed();
        }

        // Every partition has loaded its file, so none is open but those still
        // closing.
        drop(path_info_files);
        let closes_started = Instant::now();
        let (closed_files, close_time) = path_info_closer.finish();
        if closed_files > 0 {
            eprintln!(
                "cuttlefish: expansion closed its {} path-info file(s) on background threads, {:.3}s summed; waited {:.3}s after the last partition",
                closed_files,
                close_time.as_secs_f64(),
                closes_started.elapsed().as_secs_f64(),
            );
        }
        eprintln!(
            "cuttlefish: blocked expansion detail: read planning {:.3}s, propagation/emission {:.3}s",
            read_planning_elapsed.as_secs_f64(),
            expansion_work_started
                .elapsed()
                .saturating_sub(read_planning_elapsed)
                .as_secs_f64()
        );
        eprintln!(
            "cuttlefish: path-info load phases: clear {:.3}s, read {:.3}s, decode/insert {:.3}s",
            path_info_clear_elapsed.as_secs_f64(),
            path_info_read_elapsed.as_secs_f64(),
            path_info_insert_elapsed.as_secs_f64(),
        );
        eprintln!(
            "cuttlefish: blocked expansion phases: path-info load {:.3}s, compressed diagonal {:.3}s, row, diagonal and phi edges {:.3}s",
            path_info_load_elapsed.as_secs_f64(),
            compressed_diagonal_elapsed.as_secs_f64(),
            edge_pass_elapsed.as_secs_f64(),
        );
        eprintln!(
            "cuttlefish: blocked expansion edge I/O, summed over workers: block reads {:.3}s, path-info appends {:.3}s (open {:.3}s, write {:.3}s, close {:.3}s; {} appends, {:.1} MB), path records {:.3}s",
            ExpansionIoTimes::seconds(&io_times.block_reads),
            ExpansionIoTimes::seconds(&io_times.append_opens)
                + ExpansionIoTimes::seconds(&io_times.append_writes)
                + ExpansionIoTimes::seconds(&io_times.append_closes),
            ExpansionIoTimes::seconds(&io_times.append_opens),
            ExpansionIoTimes::seconds(&io_times.append_writes),
            ExpansionIoTimes::seconds(&io_times.append_closes),
            io_times.appends.load(Ordering::Relaxed),
            io_times.appended_bytes.load(Ordering::Relaxed) as f64 / 1e6,
            ExpansionIoTimes::seconds(&io_times.path_record_writes),
        );
        let finish_started = Instant::now();
        let (mut record_manifest, writeback) = edge_writers.finish(&expansion_pool)?;
        eprintln!(
            "cuttlefish: expansion wrote out and closed its {} path-record file(s) in {:.3}s",
            record_manifest.len(),
            finish_started.elapsed().as_secs_f64(),
        );
        if let Some(stats) = writeback {
            eprintln!(
                "cuttlefish: path-record writeback started for {} range(s), {:.1} MB, while expanding; waited {:.3}s to keep within the window; {} range(s), {:.1} MB, left to the closes; {} call(s) refused",
                stats.started,
                stats.started_bytes as f64 / 1e6,
                stats.waited.as_secs_f64(),
                stats.left,
                stats.left_bytes as f64 / 1e6,
                stats.errors,
            );
        }
        record_manifest.sort_by(|left, right| {
            left.bucket_id
                .cmp(&right.bucket_id)
                .then_with(|| left.path.cmp(&right.path))
        });

        Ok(RangeBucketedExpansion {
            stats: SerialExpansionStats {
                seed_vertices,
                inferred_vertices,
                edge_path_infos,
                unresolved_edges,
            },
            records: Vec::new(),
            record_manifest,
            phantom_records,
        })
    }

    fn expand_impl<const K: usize>(
        contraction: &FullSerialDiscontinuityContraction<K>,
        include_original_edges: bool,
    ) -> SerialExpansion<K> {
        let mut vertex_info = FastHashMap::<Kmer<K>, PathInfo<K>>::with_capacity_and_hasher(
            contraction.meta_vertices.len(),
            FastBuildHasher::default(),
        );
        let mut edges = Vec::new();
        let mut unresolved_edges = 0u64;

        for (index, meta) in contraction.meta_vertices.iter().enumerate() {
            // Same dense-id substitution as `write_meta_vertex_bucket`:
            // wide path ids must survive the u64 stitched-coordinate field.
            let path_id = if K <= 31 {
                meta.vertex
            } else {
                Kmer::from_bits(index as u128)
            };
            vertex_info.insert(
                meta.vertex,
                PathInfo {
                    path_id,
                    rank: meta.weight,
                    exit_side: meta.entry_side,
                    is_cycle: meta.is_cycle,
                },
            );
        }
        let seed_vertices = vertex_info.len() as u64;

        let mut expansion_edges =
            if include_original_edges && !contraction.expansion_edges.is_empty() {
                contraction.expansion_edges.clone()
            } else {
                contraction.final_edges.clone()
            };
        expansion_edges.sort_by_key(|edge| {
            (
                endpoint_sort_key(edge.first),
                endpoint_sort_key(edge.second),
                edge.weight,
                edge.unitig_index,
            )
        });

        let mut changed = true;
        while changed {
            changed = false;
            for edge in &expansion_edges {
                match (edge.first, edge.second) {
                    (MatrixEndpoint::Phi, MatrixEndpoint::Vertex(v))
                    | (MatrixEndpoint::Vertex(v), MatrixEndpoint::Phi) => {
                        if edge.weight == 1
                            && let Some(&info) = vertex_info.get(&v.vertex)
                        {
                            edges.push(EdgePathInfo {
                                unitig_index: edge.unitig_index,
                                phantom_unitig: edge.phantom_unitig,
                                info: phi_edge_path_info(edge, info),
                            });
                        }
                    }
                    (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y)) => {
                        let x_info = vertex_info.get(&x.vertex).copied();
                        let y_info = vertex_info.get(&y.vertex).copied();
                        match (x_info, y_info) {
                            (Some(x_info), None) => {
                                let inferred = Self::infer(x_info, x.side, y.side, edge.weight);
                                if inferred.rank > 0 {
                                    vertex_info.insert(y.vertex, inferred);
                                    changed = true;
                                }
                            }
                            (None, Some(y_info)) => {
                                let inferred = Self::infer(y_info, y.side, x.side, edge.weight);
                                if inferred.rank > 0 {
                                    vertex_info.insert(x.vertex, inferred);
                                    changed = true;
                                }
                            }
                            (Some(x_info), Some(y_info))
                                if edge.weight == 1 && x_info.path_id == y_info.path_id =>
                            {
                                edges.push(EdgePathInfo {
                                    unitig_index: edge.unitig_index,
                                    phantom_unitig: edge.phantom_unitig,
                                    info: edge_path_info(edge, x_info, y_info),
                                });
                            }
                            _ => {}
                        }
                    }
                    _ => {}
                }
            }
        }

        for edge in &expansion_edges {
            match (edge.first, edge.second) {
                (MatrixEndpoint::Phi, MatrixEndpoint::Vertex(v))
                | (MatrixEndpoint::Vertex(v), MatrixEndpoint::Phi)
                    if !vertex_info.contains_key(&v.vertex) =>
                {
                    unresolved_edges += 1;
                }
                (MatrixEndpoint::Vertex(x), MatrixEndpoint::Vertex(y))
                    if !vertex_info.contains_key(&x.vertex)
                        || !vertex_info.contains_key(&y.vertex) =>
                {
                    unresolved_edges += 1;
                }
                _ => {}
            }
        }

        edges.sort_by_key(|edge| {
            (
                edge.unitig_index,
                edge.info.path_id.as_u128(),
                edge.info.rank,
                edge.info.exit_side as u8,
            )
        });
        edges.dedup();

        let mut vertices = vertex_info
            .into_iter()
            .map(|(vertex, info)| VertexPathInfo { vertex, info })
            .collect::<Vec<_>>();
        vertices.sort_by_key(|entry| {
            (
                entry.vertex.as_u128(),
                entry.info.path_id.as_u128(),
                entry.info.rank,
                entry.info.exit_side as u8,
            )
        });

        SerialExpansion {
            stats: SerialExpansionStats {
                seed_vertices,
                inferred_vertices: (vertices.len() as u64).saturating_sub(seed_vertices),
                edge_path_infos: edges.len() as u64,
                unresolved_edges,
            },
            vertices,
            edges,
        }
    }
}

/// Maps expanded path information and reduces maximal-unitig coordinate buckets.
///
/// Despite the historical name, this collator handles both uncolored and
/// colored external inputs.
pub struct SerialUncoloredCollator;

impl SerialUncoloredCollator {
    pub fn collate<const K: usize>(
        inputs: &DiscontinuityInputs<K>,
        expansion: &SerialExpansion<K>,
    ) -> SerialCollation {
        Self::collate_with_threads(inputs, expansion, 1)
    }

    pub fn collate_with_threads<const K: usize>(
        inputs: &DiscontinuityInputs<K>,
        expansion: &SerialExpansion<K>,
        threads: usize,
    ) -> SerialCollation {
        eprintln!(
            "cuttlefish: collating {} path edge info record(s) against {} local unitig(s)",
            expansion.edges.len(),
            inputs.unitigs.len()
        );
        let mut records = Vec::<CollationRecord<K>>::new();
        let mut missing_unitig_labels = 0u64;
        let mut path_unitigs = vec![false; inputs.unitigs.len()];

        let collect_started = Instant::now();
        for edge in &expansion.edges {
            let Some(label) = inputs.try_label(edge.unitig_index) else {
                missing_unitig_labels += 1;
                continue;
            };
            path_unitigs[edge.unitig_index] = true;
            records.push(CollationRecord {
                info: edge.info,
                label: label.to_vec(),
            });
        }
        eprintln!(
            "cuttlefish: collation collected path records in {:.3}s",
            collect_started.elapsed().as_secs_f64()
        );

        let record_sort_started = Instant::now();
        records.sort_by_key(|record| {
            (
                record.info.path_id.as_u128(),
                record.info.rank,
                record.info.exit_side as u8,
            )
        });
        eprintln!(
            "cuttlefish: collation sorted path records in {:.3}s",
            record_sort_started.elapsed().as_secs_f64()
        );

        let expanded_started = Instant::now();
        let mut expanded_unitigs = Vec::new();
        let mut start = 0;
        while start < records.len() {
            let path_id = records[start].info.path_id;
            let is_cycle = records[start].info.is_cycle;
            let mut end = start + 1;
            while end < records.len() && records[end].info.path_id == path_id {
                end += 1;
            }

            let mut label = Vec::new();
            if end - start == 2
                && !is_cycle
                && records[start].info.rank == 0
                && records[start + 1].info.rank == 0
            {
                append_or_init::<K>(
                    &mut label,
                    oriented_label(
                        &records[start].label,
                        records[start].info.exit_side == Side::Front,
                    ),
                );
                append_or_init::<K>(
                    &mut label,
                    oriented_label(
                        &records[start + 1].label,
                        records[start + 1].info.exit_side != Side::Front,
                    ),
                );
            } else {
                for record in &records[start..end] {
                    append_or_init::<K>(
                        &mut label,
                        oriented_label(&record.label, record.info.exit_side == Side::Front),
                    );
                }
            }

            if is_cycle && label.len() >= K {
                label.truncate(label.len() - (K - 1));
            }

            expanded_unitigs.push(canonical_label(label));
            start = end;
        }
        expanded_unitigs.sort_unstable();
        expanded_unitigs.dedup();
        eprintln!(
            "cuttlefish: collation built expanded path unitigs in {:.3}s",
            expanded_started.elapsed().as_secs_f64()
        );
        eprintln!(
            "cuttlefish: collated {} expanded path unitig(s)",
            expanded_unitigs.len()
        );

        let stitch_started = Instant::now();
        let mut stitched_unitigs = stitch_discontinuity_paths::<K>(inputs, &[], threads);
        stitched_unitigs.sort_unstable();
        stitched_unitigs.dedup();
        let stitched_discontinuity_unitigs = stitched_unitigs.len() as u64;
        eprintln!(
            "cuttlefish: collation stitched discontinuity paths in {:.3}s",
            stitch_started.elapsed().as_secs_f64()
        );
        eprintln!(
            "cuttlefish: added {} stitched discontinuity unitig(s)",
            stitched_discontinuity_unitigs
        );

        let suppress_started = Instant::now();
        let suppressed_expanded =
            suppress_labels_contained_in_sources(&mut expanded_unitigs, &stitched_unitigs, threads);
        eprintln!(
            "cuttlefish: collation suppressed contained expanded labels in {:.3}s",
            suppress_started.elapsed().as_secs_f64()
        );
        if suppressed_expanded > 0 {
            eprintln!(
                "cuttlefish: suppressed {} expanded path unitig(s) contained in stitched paths",
                suppressed_expanded
            );
        }

        let mut unitigs = Vec::with_capacity(
            expanded_unitigs.len() + stitched_unitigs.len() + inputs.unitigs.len(),
        );
        let mut unitig_origins = Vec::new();
        let merge_started = Instant::now();
        for unitig in expanded_unitigs {
            unitigs.push(unitig);
            unitig_origins.push("expanded");
        }
        for unitig in stitched_unitigs {
            unitigs.push(unitig);
            unitig_origins.push("stitched");
        }

        let mut direct_local_unitigs = 0u64;
        for (index, unitig) in inputs.unitigs.iter().enumerate() {
            if !path_unitigs[index] && unitig.left_exit().is_none() && unitig.right_exit().is_none()
            {
                unitigs.push(canonical_label(unitig.label(inputs).to_vec()));
                unitig_origins.push("direct");
                direct_local_unitigs += 1;
            }
        }
        eprintln!(
            "cuttlefish: collation merged direct local unitigs in {:.3}s",
            merge_started.elapsed().as_secs_f64()
        );
        eprintln!(
            "cuttlefish: added {} direct local unitig(s)",
            direct_local_unitigs
        );

        let final_sort_started = Instant::now();
        unitigs = bucketed_maximal_unitig_reduce(unitigs, threads);
        eprintln!(
            "cuttlefish: collation bucket reduce completed in {:.3}s",
            final_sort_started.elapsed().as_secs_f64()
        );

        SerialCollation {
            stats: SerialCollationStats {
                input_path_infos: expansion.edges.len() as u64,
                emitted_unitigs: unitigs.len() as u64,
                emitted_bases: unitigs.iter().map(|unitig| unitig.len() as u64).sum(),
                missing_unitig_labels,
                direct_local_unitigs,
                stitched_discontinuity_unitigs,
            },
            unitigs,
        }
    }

    pub fn collate_external_stitched_to_fasta_with_threads_in_dir<const K: usize>(
        inputs: &mut ExternalDiscontinuityInputs<K>,
        threads: usize,
        coord_dir: &Path,
        final_dir: &Path,
        output_path: &Path,
    ) -> Result<SerialCollationStats, SerialCollationError> {
        eprintln!(
            "cuttlefish: collating {} local unitig(s) by external discontinuity-end stitching",
            inputs.unitig_count()
        );

        let spill_started = Instant::now();
        let colored = inputs.color_runs.is_some()
            || inputs
                .local_unitig_buckets
                .as_ref()
                .is_some_and(|buckets| buckets.iter().any(|bucket| bucket.colored));
        let mut direct_local_unitigs = 0u64;
        let trivial_started = Instant::now();
        let trivial = inputs.trivial_fasta.take();
        let mut final_buckets = if inputs.trivial_is_output {
            // Local contraction already wrote these records into the output.
            let (records, bases) = trivial.map_or((0, 0), |(_, records, bases)| (records, bases));
            direct_local_unitigs = records;
            FinalUnitigBucketWriters::adopt_direct(output_path, colored, records, bases)?
        } else {
            let mut writers = FinalUnitigBucketWriters::create_direct(output_path, colored)?;
            if let Some((path, records, bases)) = trivial {
                writers.append_direct_fasta_file(&path, records, bases)?;
                remove_serial_file(&path)?;
                direct_local_unitigs = records;
            }
            writers
        };
        let trivial_elapsed = trivial_started.elapsed();
        let result = collate_external_cpp_path_info_to_final_buckets::<K>(
            inputs,
            threads,
            coord_dir,
            &mut final_buckets,
        )?;
        direct_local_unitigs += result.direct_local_unitigs;
        let direct_local_complete = result.direct_local_unitigs_complete;
        let stitched_discontinuity_unitigs = result.stitched_unitigs;

        let fallback_started = Instant::now();
        if !direct_local_complete {
            let reader = ExternalDiscontinuityReader::open(inputs)?;
            let mut color_reader = None;
            let mut range_index = 0usize;
            let mut scratch = Vec::new();
            for (unitig_index, unitig) in reader.iter()?.enumerate() {
                let unitig = unitig?;
                if inputs
                    .ranges
                    .get(range_index)
                    .is_some_and(|range| range.start_unitig == unitig_index)
                {
                    color_reader = inputs
                        .color_runs
                        .as_ref()
                        .map(|sidecar| sidecar.reader_at(inputs.ranges[range_index].color_start))
                        .transpose()?;
                    range_index += 1;
                }
                let colors = color_reader
                    .as_mut()
                    .map(|reader| reader.read_next())
                    .transpose()?;
                if unitig.left_exit().is_none() && unitig.right_exit().is_none() {
                    reader.read_label(&unitig, &mut scratch)?;
                    let reverse = reverse_complement_is_less(&scratch);
                    let label = canonical_label(scratch.clone());
                    if let Some(mut colors) = colors {
                        if reverse {
                            colors = reverse_color_runs(
                                &colors,
                                (unitig.label_len as usize - K + 1) as u32,
                            );
                        }
                        final_buckets.write_colored_label(&label, &colors)?;
                    } else {
                        final_buckets.write_label(&label)?;
                    }
                    direct_local_unitigs += 1;
                }
            }
        }
        let fallback_elapsed = fallback_started.elapsed();
        let cleanup_started = Instant::now();
        if !keep_intermediates() {
            remove_serial_file(&inputs.unitig_path)?;
            remove_serial_file(&inputs.label_path)?;
            if let Some(sidecar) = inputs.color_runs.as_ref() {
                remove_serial_file(&sidecar.run_path)?;
            }
        }
        let cleanup_elapsed = cleanup_started.elapsed();
        let finish_started = Instant::now();
        let manifest = final_buckets.finish()?;
        eprintln!(
            "cuttlefish: collation serial detail: trivial-fasta adopt/copy {:.3}s (in-place {}), direct-local fallback {:.3}s (ran {}), cleanup {:.3}s, finish {:.3}s",
            trivial_elapsed.as_secs_f64(),
            inputs.trivial_is_output,
            fallback_elapsed.as_secs_f64(),
            !direct_local_complete,
            cleanup_elapsed.as_secs_f64(),
            finish_started.elapsed().as_secs_f64(),
        );
        eprintln!(
            "cuttlefish: external collation stitched and spilled final-label candidates in {:.3}s",
            spill_started.elapsed().as_secs_f64()
        );
        eprintln!(
            "cuttlefish: added {} stitched discontinuity unitig(s)",
            stitched_discontinuity_unitigs
        );
        eprintln!(
            "cuttlefish: added {} direct local unitig(s)",
            direct_local_unitigs
        );

        let reduce_started = Instant::now();
        let (emitted_unitigs, emitted_bases) =
            reduce_final_unitig_buckets_to_fasta(&manifest, output_path)?;
        if !keep_intermediates() {
            let _ = fs::remove_dir(coord_dir);
            let _ = fs::remove_dir(final_dir);
        }
        eprintln!(
            "cuttlefish: collation external bucket reduce and FASTA write completed in {:.3}s",
            reduce_started.elapsed().as_secs_f64()
        );

        Ok(SerialCollationStats {
            input_path_infos: 0,
            emitted_unitigs,
            emitted_bases,
            missing_unitig_labels: 0,
            direct_local_unitigs,
            stitched_discontinuity_unitigs,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct CollationRecord<const K: usize> {
    info: PathInfo<K>,
    label: Vec<u8>,
}

fn append_or_init<const K: usize>(label: &mut Vec<u8>, next: Vec<u8>) {
    if label.is_empty() {
        label.extend_from_slice(&next);
    } else {
        label.extend_from_slice(&next[K..]);
    }
}

fn oriented_label(label: &[u8], reverse_complement: bool) -> Vec<u8> {
    if reverse_complement {
        reverse_complement_label(label)
    } else {
        label.to_vec()
    }
}

fn canonical_label(label: Vec<u8>) -> Vec<u8> {
    if reverse_complement_is_less(&label) {
        reverse_complement_label(&label)
    } else {
        label
    }
}

fn bucketed_maximal_unitig_reduce(mut unitigs: Vec<Vec<u8>>, threads: usize) -> Vec<Vec<u8>> {
    if unitigs.len() <= 2048 {
        unitigs.sort_unstable();
        unitigs.dedup();
        return unitigs;
    }

    let bucket_count = (threads.max(1) * 1024)
        .next_power_of_two()
        .clamp(1024, 16_384);
    let bucket_mask = bucket_count - 1;
    let mut buckets = (0..bucket_count).map(|_| Vec::new()).collect::<Vec<_>>();
    for unitig in unitigs {
        let bucket = (hash_bytes(&unitig, 0) as usize) & bucket_mask;
        buckets[bucket].push(unitig);
    }

    let workers = threads.max(1).min(bucket_count);
    if workers == 1 {
        for bucket in &mut buckets {
            bucket.sort_unstable();
            bucket.dedup();
        }
    } else {
        let chunk_size = bucket_count.div_ceil(workers);
        std::thread::scope(|scope| {
            for chunk in buckets.chunks_mut(chunk_size) {
                scope.spawn(move || {
                    for bucket in chunk {
                        bucket.sort_unstable();
                        bucket.dedup();
                    }
                });
            }
        });
    }

    let total = buckets.iter().map(Vec::len).sum();
    let mut reduced = Vec::with_capacity(total);
    for mut bucket in buckets {
        reduced.append(&mut bucket);
    }
    reduced
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct FinalUnitigBucketEntry {
    bucket_id: usize,
    path: PathBuf,
    records: u64,
    bases: u64,
    colored: bool,
    direct_output: bool,
}

struct FinalUnitigBucketWriters {
    dir: PathBuf,
    bucket_mask: usize,
    next_bucket: usize,
    writers: Vec<Option<FinalUnitigBucketWriter>>,
    records: Vec<u64>,
    bases: Vec<u64>,
    open_writers: usize,
    colored: bool,
    direct_output: Option<BufWriter<File>>,
    direct_output_path: Option<PathBuf>,
    /// Reused across records so the per-unitig header costs no allocation.
    direct_header_scratch: Vec<u8>,
    direct_records: u64,
    direct_record_id_highwater: u64,
    direct_bases: u64,
}

impl FinalUnitigBucketWriters {
    fn create_direct(output_path: &Path, colored: bool) -> Result<Self, SerialCollationError> {
        let file = File::create(output_path).map_err(|source| SerialCollationError::Io {
            path: output_path.to_path_buf(),
            source,
        })?;
        Ok(Self {
            dir: output_path.parent().unwrap_or(Path::new(".")).to_path_buf(),
            bucket_mask: 0,
            next_bucket: 0,
            writers: Vec::new(),
            records: Vec::new(),
            bases: Vec::new(),
            open_writers: 0,
            colored,
            direct_output: Some(BufWriter::with_capacity(8 * 1024 * 1024, file)),
            direct_output_path: Some(output_path.to_path_buf()),
            direct_header_scratch: Vec::new(),
            direct_records: 0,
            direct_record_id_highwater: 0,
            direct_bases: 0,
        })
    }

    /// Reopens an output file that local contraction already seeded with
    /// `records` trivial unitigs, so collation appends past them.
    fn adopt_direct(
        output_path: &Path,
        colored: bool,
        records: u64,
        bases: u64,
    ) -> Result<Self, SerialCollationError> {
        let mut file = OpenOptions::new()
            .write(true)
            .open(output_path)
            .map_err(|source| SerialCollationError::Io {
                path: output_path.to_path_buf(),
                source,
            })?;
        // The seed was written with positioned writes, which leave the file
        // cursor at zero; buffered appends must resume past what is there.
        file.seek(SeekFrom::End(0))
            .map_err(|source| SerialCollationError::Io {
                path: output_path.to_path_buf(),
                source,
            })?;
        Ok(Self {
            dir: output_path.parent().unwrap_or(Path::new(".")).to_path_buf(),
            bucket_mask: 0,
            next_bucket: 0,
            writers: Vec::new(),
            records: Vec::new(),
            bases: Vec::new(),
            open_writers: 0,
            colored,
            direct_output: Some(BufWriter::with_capacity(8 * 1024 * 1024, file)),
            direct_output_path: Some(output_path.to_path_buf()),
            direct_header_scratch: Vec::new(),
            direct_records: records,
            direct_record_id_highwater: records,
            direct_bases: bases,
        })
    }

    fn write_label(&mut self, label: &[u8]) -> Result<(), SerialCollationError> {
        if self.direct_output.is_some() {
            return self.write_direct_record(label, &[]);
        }
        let bucket_id = self.next_bucket;
        self.next_bucket = (self.next_bucket + 1) & self.bucket_mask;
        if self.writers[bucket_id].is_none() {
            self.evict_writer_if_needed(bucket_id)?;
            self.writers[bucket_id] = Some(FinalUnitigBucketWriter::open(
                &self.dir,
                bucket_id,
                self.colored,
            )?);
            self.open_writers += 1;
        }
        self.writers[bucket_id]
            .as_mut()
            .expect("final unitig bucket writer was just created")
            .write_record(label, &[])?;
        self.records[bucket_id] += 1;
        self.bases[bucket_id] += label.len() as u64;
        Ok(())
    }

    fn write_colored_label(
        &mut self,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        if !self.colored {
            return Err(SerialCollationError::MalformedCoordBucket(self.dir.clone()));
        }
        if self.direct_output.is_some() {
            return self.write_direct_record(label, colors);
        }
        let bucket_id = self.next_bucket;
        self.next_bucket = (self.next_bucket + 1) & self.bucket_mask;
        if self.writers[bucket_id].is_none() {
            self.evict_writer_if_needed(bucket_id)?;
            self.writers[bucket_id] =
                Some(FinalUnitigBucketWriter::open(&self.dir, bucket_id, true)?);
            self.open_writers += 1;
        }
        self.writers[bucket_id]
            .as_mut()
            .expect("final unitig bucket writer was just created")
            .write_record(label, colors)?;
        self.records[bucket_id] += 1;
        self.bases[bucket_id] += label.len() as u64;
        Ok(())
    }

    fn write_direct_record(
        &mut self,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        self.direct_records += 1;
        self.direct_record_id_highwater += 1;
        self.direct_bases += label.len() as u64;
        // The path is only needed to build an error, so borrow it on the failure
        // path instead of cloning a `PathBuf` for every unitig.
        let header = &mut self.direct_header_scratch;
        header.clear();
        header.reserve(4 + colors.len() * 12);
        header.extend_from_slice(b">0");
        for color in colors {
            header.push(b' ');
            append_decimal_u64(header, color.raw());
        }
        header.push(b'\n');
        let out = self.direct_output.as_mut().expect("direct output exists");
        out.write_all(header)
            .and_then(|_| out.write_all(label))
            .and_then(|_| out.write_all(b"\n"))
            .map_err(|source| SerialCollationError::Io {
                path: self
                    .direct_output_path
                    .clone()
                    .expect("direct output path exists"),
                source,
            })
    }

    fn write_direct_batch(
        &mut self,
        bytes: &[u8],
        records: u64,
        bases: u64,
    ) -> Result<(), SerialCollationError> {
        self.direct_output
            .as_mut()
            .expect("direct output exists")
            .write_all(bytes)
            .map_err(|source| SerialCollationError::Io {
                path: self
                    .direct_output_path
                    .clone()
                    .expect("direct output path exists"),
                source,
            })?;
        self.direct_records += records;
        self.direct_bases += bases;
        Ok(())
    }

    fn append_direct_fasta_file(
        &mut self,
        path: &Path,
        records: u64,
        bases: u64,
    ) -> Result<(), SerialCollationError> {
        let file = File::open(path).map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        std::io::copy(
            &mut BufReader::with_capacity(8 * 1024 * 1024, file),
            self.direct_output.as_mut().expect("direct output exists"),
        )
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
        self.direct_records += records;
        self.direct_record_id_highwater += records;
        self.direct_bases += bases;
        Ok(())
    }

    fn prepare_parallel_direct_output(
        &mut self,
    ) -> Result<(File, PathBuf, u64), SerialCollationError> {
        let path = self
            .direct_output_path
            .clone()
            .expect("direct output path exists");
        let output = self.direct_output.as_mut().expect("direct output exists");
        output.flush().map_err(|source| SerialCollationError::Io {
            path: path.clone(),
            source,
        })?;
        let file = output
            .get_ref()
            .try_clone()
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        let offset = file
            .metadata()
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?
            .len();
        Ok((file, path, offset))
    }

    fn evict_writer_if_needed(
        &mut self,
        requested_bucket_id: usize,
    ) -> Result<(), SerialCollationError> {
        if self.open_writers < MAX_OPEN_STITCH_ENDPOINT_WRITERS {
            return Ok(());
        }
        let evict_bucket_id = self
            .writers
            .iter()
            .enumerate()
            .find_map(|(bucket_id, writer)| {
                (bucket_id != requested_bucket_id && writer.is_some()).then_some(bucket_id)
            })
            .unwrap_or(requested_bucket_id);
        if let Some(mut writer) = self.writers[evict_bucket_id].take() {
            writer.flush()?;
            self.open_writers -= 1;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<Vec<FinalUnitigBucketEntry>, SerialCollationError> {
        if let Some(mut output) = self.direct_output.take() {
            output.flush().map_err(|source| SerialCollationError::Io {
                path: self
                    .direct_output_path
                    .clone()
                    .expect("direct output path exists"),
                source,
            })?;
            return Ok(vec![FinalUnitigBucketEntry {
                bucket_id: 0,
                path: self.direct_output_path.expect("direct output path exists"),
                records: self.direct_records,
                bases: self.direct_bases,
                colored: self.colored,
                direct_output: true,
            }]);
        }
        let mut manifest = Vec::new();
        for writer in self.writers.iter_mut().flatten() {
            writer.flush()?;
        }
        for (bucket_id, &records) in self.records.iter().enumerate() {
            if records != 0 {
                manifest.push(FinalUnitigBucketEntry {
                    bucket_id,
                    path: self.dir.join(format!("{bucket_id:05}.fub")),
                    records,
                    bases: self.bases[bucket_id],
                    colored: self.colored,
                    direct_output: false,
                });
            }
        }
        manifest.sort_by_key(|entry| entry.bucket_id);
        Ok(manifest)
    }
}

struct FinalUnitigBucketWriter {
    path: PathBuf,
    out: BufWriter<File>,
    colored: bool,
}

impl FinalUnitigBucketWriter {
    fn open(dir: &Path, bucket_id: usize, colored: bool) -> Result<Self, SerialCollationError> {
        let path = dir.join(format!("{bucket_id:05}.fub"));
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        Ok(Self {
            path,
            out: BufWriter::with_capacity(FINAL_UNITIG_BUCKET_WRITE_BUFFER, file),
            colored,
        })
    }

    fn write_record(
        &mut self,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        let len = u32::try_from(label.len())
            .map_err(|_| SerialCollationError::MalformedCoordBucket(self.path.clone()))?;
        self.out
            .write_all(&len.to_le_bytes())
            .and_then(|_| {
                if self.colored {
                    let count = u32::try_from(colors.len())
                        .map_err(|_| std::io::Error::from(std::io::ErrorKind::InvalidData))?;
                    self.out.write_all(&count.to_le_bytes())?;
                }
                self.out.write_all(label)
            })
            .and_then(|_| {
                if self.colored {
                    for color in colors {
                        self.out.write_all(&color.raw().to_le_bytes())?;
                    }
                }
                Ok(())
            })
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        Ok(())
    }

    fn flush(&mut self) -> Result<(), SerialCollationError> {
        self.out.flush().map_err(|source| SerialCollationError::Io {
            path: self.path.clone(),
            source,
        })
    }
}

fn reduce_final_unitig_buckets_to_fasta(
    manifest: &[FinalUnitigBucketEntry],
    output_path: &Path,
) -> Result<(u64, u64), SerialCollationError> {
    if let [entry] = manifest
        && entry.direct_output
    {
        if entry.path != output_path {
            return Err(SerialCollationError::MalformedCoordBucket(
                entry.path.clone(),
            ));
        }
        return Ok((entry.records, entry.bases));
    }
    let file = File::create(output_path).map_err(|source| SerialCollationError::Io {
        path: output_path.to_path_buf(),
        source,
    })?;
    let mut out = file;
    let mut fasta_buffer = Vec::with_capacity(8 * 1024 * 1024);
    let mut emitted = 0u64;
    let mut bases = 0u64;

    for entry in manifest {
        let bucket = read_final_unitig_bucket(entry)?;
        remove_serial_file(&entry.path)?;
        let bytes = &bucket.bytes;
        for (label_start, label_len, color_start, color_count) in bucket.labels {
            let label = &bytes[label_start..label_start + label_len];
            emitted += 1;
            bases += label.len() as u64;
            fasta_buffer.extend_from_slice(b">0");
            for color in &bucket.colors[color_start..color_start + color_count] {
                fasta_buffer.push(b' ');
                append_decimal_u64(&mut fasta_buffer, color.raw());
            }
            fasta_buffer.push(b'\n');
            fasta_buffer.extend_from_slice(label);
            fasta_buffer.push(b'\n');
            if fasta_buffer.len() >= 8 * 1024 * 1024 {
                out.write_all(&fasta_buffer)
                    .map_err(|source| SerialCollationError::Io {
                        path: output_path.to_path_buf(),
                        source,
                    })?;
                fasta_buffer.clear();
            }
        }
    }

    out.write_all(&fasta_buffer)
        .map_err(|source| SerialCollationError::Io {
            path: output_path.to_path_buf(),
            source,
        })?;

    out.flush().map_err(|source| SerialCollationError::Io {
        path: output_path.to_path_buf(),
        source,
    })?;
    Ok((emitted, bases))
}

#[inline]
fn append_decimal_u64(output: &mut Vec<u8>, mut value: u64) {
    let mut digits = [0u8; 20];
    let mut start = digits.len();
    loop {
        start -= 1;
        digits[start] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    output.extend_from_slice(&digits[start..]);
}

struct FinalUnitigBucketData {
    bytes: Vec<u8>,
    labels: Vec<(usize, usize, usize, usize)>,
    colors: Vec<UnitigColor>,
}

fn read_final_unitig_bucket(
    entry: &FinalUnitigBucketEntry,
) -> Result<FinalUnitigBucketData, SerialCollationError> {
    let bytes = fs::read(&entry.path).map_err(|source| SerialCollationError::Io {
        path: entry.path.clone(),
        source,
    })?;
    let mut labels = Vec::with_capacity(entry.records as usize);
    let mut colors = Vec::new();
    let mut cursor = 0usize;
    for _ in 0..entry.records {
        let len_end = cursor
            .checked_add(4)
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
        let len_bytes = bytes
            .get(cursor..len_end)
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
        let len =
            u32::from_le_bytes(len_bytes.try_into().expect("four-byte label length")) as usize;
        let color_count = if entry.colored {
            let count_end = len_end + 4;
            let count_bytes = bytes
                .get(len_end..count_end)
                .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
            cursor = count_end;
            u32::from_le_bytes(count_bytes.try_into().expect("four-byte color count")) as usize
        } else {
            cursor = len_end;
            0
        };
        let label_end = cursor
            .checked_add(len)
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
        bytes
            .get(cursor..label_end)
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
        let label_start = cursor;
        cursor = label_end;
        let color_start = colors.len();
        for _ in 0..color_count {
            let color_end = cursor + 8;
            let raw = bytes
                .get(cursor..color_end)
                .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
            let raw = u64::from_le_bytes(raw.try_into().expect("eight-byte unitig color"));
            colors.push(UnitigColor::new(
                (raw & 0xff_ffff) as u32,
                crate::state::ColorCoordinate::from_u40(raw >> 24),
            ));
            cursor = color_end;
        }
        labels.push((label_start, len, color_start, color_count));
    }
    if cursor != bytes.len() {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.path.clone(),
        ));
    }
    Ok(FinalUnitigBucketData {
        bytes,
        labels,
        colors,
    })
}

fn reverse_complement_is_less(label: &[u8]) -> bool {
    for (idx, &base) in label.iter().enumerate() {
        let rc_base = complement_ascii(label[label.len() - 1 - idx]);
        if rc_base != base {
            return rc_base < base;
        }
    }
    false
}

fn suppress_labels_contained_in_sources(
    labels: &mut Vec<Vec<u8>>,
    sources: &[Vec<u8>],
    threads: usize,
) -> usize {
    if labels.is_empty() || sources.is_empty() {
        return 0;
    }

    let mut lengths = labels.iter().map(Vec::len).collect::<Vec<_>>();
    lengths.sort_unstable();
    lengths.dedup();

    let mut patterns_by_len = FastHashMap::<usize, FastHashMap<u128, Vec<usize>>>::default();
    for &len in &lengths {
        let mut patterns = FastHashMap::<u128, Vec<usize>>::default();
        for (index, label) in labels
            .iter()
            .enumerate()
            .filter(|(_, label)| label.len() == len)
        {
            patterns.entry(hash_label(label)).or_default().push(index);
        }
        patterns_by_len.insert(len, patterns);
    }

    let powers = lengths
        .iter()
        .map(|&len| {
            (
                len,
                (hash_pow(HASH_BASE_1, len), hash_pow(HASH_BASE_2, len)),
            )
        })
        .collect::<FastHashMap<_, _>>();

    let workers = threads.max(1).min(sources.len().max(1));
    let mut keep = vec![true; labels.len()];
    if workers == 1 {
        for source in sources {
            mark_contained_candidates_for_haystack(
                source,
                &lengths,
                &patterns_by_len,
                &powers,
                labels,
                &mut keep,
            );
            let reverse = reverse_complement_label(source);
            mark_contained_candidates_for_haystack(
                &reverse,
                &lengths,
                &patterns_by_len,
                &powers,
                labels,
                &mut keep,
            );
        }
    } else {
        let chunk_len = sources.len().div_ceil(workers);
        let local_keeps = std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for chunk in sources.chunks(chunk_len) {
                let lengths = &lengths;
                let patterns_by_len = &patterns_by_len;
                let powers = &powers;
                let labels = &*labels;
                handles.push(scope.spawn(move || {
                    let mut local_keep = vec![true; labels.len()];
                    for source in chunk {
                        mark_contained_candidates_for_haystack(
                            source,
                            lengths,
                            patterns_by_len,
                            powers,
                            labels,
                            &mut local_keep,
                        );
                        let reverse = reverse_complement_label(source);
                        mark_contained_candidates_for_haystack(
                            &reverse,
                            lengths,
                            patterns_by_len,
                            powers,
                            labels,
                            &mut local_keep,
                        );
                    }
                    local_keep
                }));
            }

            handles
                .into_iter()
                .map(|handle| handle.join().expect("stitched-containment worker panicked"))
                .collect::<Vec<_>>()
        });
        for local_keep in local_keeps {
            for (dst, src) in keep.iter_mut().zip(local_keep) {
                *dst &= src;
            }
        }
    }

    let before = labels.len();
    let mut idx = 0usize;
    labels.retain(|_| {
        let retain = keep[idx];
        idx += 1;
        retain
    });
    before - labels.len()
}

const HASH_BASE_1: u64 = 1_099_511_628_211;
const HASH_BASE_2: u64 = 1_000_000_007;

fn mark_contained_candidates_for_haystack(
    haystack: &[u8],
    lengths: &[usize],
    patterns_by_len: &FastHashMap<usize, FastHashMap<u128, Vec<usize>>>,
    powers: &FastHashMap<usize, (u64, u64)>,
    unitigs: &[Vec<u8>],
    keep: &mut [bool],
) {
    if haystack.is_empty() {
        return;
    }
    let mut prefix1 = Vec::with_capacity(haystack.len() + 1);
    let mut prefix2 = Vec::with_capacity(haystack.len() + 1);
    prefix1.push(0u64);
    prefix2.push(0u64);
    for &base in haystack {
        let code = hash_base_code(base);
        prefix1.push(
            prefix1
                .last()
                .copied()
                .unwrap()
                .wrapping_mul(HASH_BASE_1)
                .wrapping_add(code),
        );
        prefix2.push(
            prefix2
                .last()
                .copied()
                .unwrap()
                .wrapping_mul(HASH_BASE_2)
                .wrapping_add(code),
        );
    }

    for &len in lengths {
        if len >= haystack.len() {
            continue;
        }
        let Some(patterns) = patterns_by_len.get(&len) else {
            continue;
        };
        let Some(&(pow1, pow2)) = powers.get(&len) else {
            continue;
        };
        for start in 0..=haystack.len() - len {
            let end = start + len;
            let h1 = prefix1[end].wrapping_sub(prefix1[start].wrapping_mul(pow1));
            let h2 = prefix2[end].wrapping_sub(prefix2[start].wrapping_mul(pow2));
            let hash = ((h1 as u128) << 64) | h2 as u128;
            let Some(indices) = patterns.get(&hash) else {
                continue;
            };
            let window = &haystack[start..end];
            for &index in indices {
                if keep[index] && unitigs[index].as_slice() == window {
                    keep[index] = false;
                }
            }
        }
    }
}

fn hash_label(label: &[u8]) -> u128 {
    let mut h1 = 0u64;
    let mut h2 = 0u64;
    for &base in label {
        let code = hash_base_code(base);
        h1 = h1.wrapping_mul(HASH_BASE_1).wrapping_add(code);
        h2 = h2.wrapping_mul(HASH_BASE_2).wrapping_add(code);
    }
    ((h1 as u128) << 64) | h2 as u128
}

fn hash_pow(base: u64, len: usize) -> u64 {
    let mut pow = 1u64;
    for _ in 0..len {
        pow = pow.wrapping_mul(base);
    }
    pow
}

fn hash_base_code(base: u8) -> u64 {
    match base {
        b'A' => 1,
        b'C' => 2,
        b'G' => 3,
        b'T' => 4,
        _ => 5,
    }
}

fn phi_edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    vertex_info: PathInfo<K>,
) -> PathInfo<K> {
    let rank = if vertex_info.rank == 1 {
        0
    } else {
        vertex_info.rank
    };
    let exit_side = if rank == 0 {
        edge.unitig_exit_side
    } else {
        edge.unitig_exit_side.inverse()
    };

    PathInfo {
        path_id: vertex_info.path_id,
        rank,
        exit_side,
        is_cycle: vertex_info.is_cycle,
    }
}

#[inline(always)]
fn compact_phi_edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    vertex_info: CompactExpansionPathInfo,
) -> CompactExpansionPathInfo {
    compact_phi_edge_path_info_with_exit(edge.unitig_exit_side, vertex_info)
}

#[inline(always)]
fn compact_phi_edge_path_info_with_exit(
    unitig_exit_side: Side,
    vertex_info: CompactExpansionPathInfo,
) -> CompactExpansionPathInfo {
    let rank = if vertex_info.rank() == 1 {
        0
    } else {
        vertex_info.rank()
    };
    let exit_side = if rank == 0 {
        unitig_exit_side
    } else {
        unitig_exit_side.inverse()
    };
    CompactExpansionPathInfo::new(vertex_info.path_id, rank, exit_side, vertex_info.is_cycle())
}

fn edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    first_info: PathInfo<K>,
    second_info: PathInfo<K>,
) -> PathInfo<K> {
    let rank = first_info.rank.min(second_info.rank);
    let exit_side = if rank == first_info.rank {
        edge.unitig_exit_side
    } else {
        edge.unitig_exit_side.inverse()
    };

    PathInfo {
        path_id: first_info.path_id,
        rank,
        exit_side,
        is_cycle: first_info.is_cycle,
    }
}

#[inline(always)]
fn compact_edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    first_info: CompactExpansionPathInfo,
    second_info: CompactExpansionPathInfo,
) -> CompactExpansionPathInfo {
    compact_edge_path_info_with_exit(edge.unitig_exit_side, first_info, second_info)
}

#[inline(always)]
fn compact_edge_path_info_with_exit(
    unitig_exit_side: Side,
    first_info: CompactExpansionPathInfo,
    second_info: CompactExpansionPathInfo,
) -> CompactExpansionPathInfo {
    let rank = first_info.rank().min(second_info.rank());
    let exit_side = if rank == first_info.rank() {
        unitig_exit_side
    } else {
        unitig_exit_side.inverse()
    };
    CompactExpansionPathInfo::new(first_info.path_id, rank, exit_side, first_info.is_cycle())
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct HalfEnd {
    unitig_index: u32,
}

impl HalfEnd {
    #[inline]
    fn unitig_index(self) -> usize {
        self.unitig_index as usize
    }
}

#[inline]
fn reverse_for_stitch_node(node: usize) -> bool {
    node & 1 == 1
}

const STITCH_NO_NODE: u32 = u32::MAX;

#[inline]
fn stitch_node(node: usize) -> u32 {
    u32::try_from(node).expect("stitch node index exceeds u32")
}

#[inline]
fn stitch_node_index(node: u32) -> usize {
    node as usize
}

#[derive(Debug, Clone, Copy, Default)]
struct StitchVertexEnds {
    fronts: [u32; 2],
    backs: [u32; 2],
    nodes: [u32; 2],
    front_len: u8,
    back_len: u8,
    total_len: u8,
}

impl StitchVertexEnds {
    fn push(&mut self, side: Side, node: u32) {
        if self.total_len < 2 {
            self.nodes[self.total_len as usize] = node;
        }
        self.total_len = self.total_len.saturating_add(1);

        match side {
            Side::Front => {
                if self.front_len < 2 {
                    self.fronts[self.front_len as usize] = node;
                }
                self.front_len = self.front_len.saturating_add(1);
            }
            Side::Back => {
                if self.back_len < 2 {
                    self.backs[self.back_len as usize] = node;
                }
                self.back_len = self.back_len.saturating_add(1);
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct StitchEndpointRecord<const K: usize> {
    vertex: Kmer<K>,
    side: Side,
    node: u32,
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct StitchEndpointBucketEntry {
    path: PathBuf,
    records: u64,
}

const MAX_OPEN_STITCH_ENDPOINT_WRITERS: usize = 512;

struct StitchEndpointBucketWriters {
    dir: PathBuf,
    bucket_mask: usize,
    writers: Vec<Option<StitchEndpointBucketWriter>>,
    records: Vec<u64>,
    open_writers: usize,
}

impl StitchEndpointBucketWriters {
    fn create(dir: &Path, threads: usize) -> Result<Self, SerialCollationError> {
        if dir.exists() {
            fs::remove_dir_all(dir).map_err(|source| SerialCollationError::Io {
                path: dir.to_path_buf(),
                source,
            })?;
        }
        fs::create_dir_all(dir).map_err(|source| SerialCollationError::Io {
            path: dir.to_path_buf(),
            source,
        })?;
        let bucket_count = stitch_endpoint_bucket_count(threads);
        let mut writers = Vec::with_capacity(bucket_count);
        writers.resize_with(bucket_count, || None);
        Ok(Self {
            dir: dir.to_path_buf(),
            bucket_mask: bucket_count - 1,
            writers,
            records: vec![0; bucket_count],
            open_writers: 0,
        })
    }

    fn write_record<const K: usize>(
        &mut self,
        record: &StitchEndpointRecord<K>,
    ) -> Result<(), SerialCollationError> {
        let bits = record.vertex.as_u128();
        let bucket_id = (hash_bytes(&bits.to_le_bytes(), 0) as usize) & self.bucket_mask;
        if self.writers[bucket_id].is_none() {
            self.evict_writer_if_needed(bucket_id)?;
            self.writers[bucket_id] = Some(StitchEndpointBucketWriter::open(
                &self.dir,
                bucket_id,
                self.records[bucket_id],
            )?);
            self.open_writers += 1;
        }
        let writer = self.writers[bucket_id]
            .as_mut()
            .expect("stitch endpoint bucket writer was just created");
        writer.write_record(bits, record.side, record.node)?;
        self.records[bucket_id] += 1;
        Ok(())
    }

    fn evict_writer_if_needed(
        &mut self,
        requested_bucket_id: usize,
    ) -> Result<(), SerialCollationError> {
        if self.open_writers < MAX_OPEN_STITCH_ENDPOINT_WRITERS {
            return Ok(());
        }
        let evict_bucket_id = self
            .writers
            .iter()
            .enumerate()
            .find_map(|(bucket_id, writer)| {
                (bucket_id != requested_bucket_id && writer.is_some()).then_some(bucket_id)
            })
            .unwrap_or(requested_bucket_id);
        if let Some(mut writer) = self.writers[evict_bucket_id].take() {
            writer.flush()?;
            self.open_writers -= 1;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<Vec<StitchEndpointBucketEntry>, SerialCollationError> {
        let mut manifest = Vec::new();
        for writer in self.writers.iter_mut().flatten() {
            writer.flush()?;
        }
        for (bucket_id, &records) in self.records.iter().enumerate() {
            if records != 0 {
                manifest.push(StitchEndpointBucketEntry {
                    path: self.dir.join(format!("{bucket_id:05}.seb")),
                    records,
                });
            }
        }
        Ok(manifest)
    }
}

struct StitchEndpointBucketWriter {
    path: PathBuf,
    out: BufWriter<File>,
    records: u64,
}

impl StitchEndpointBucketWriter {
    fn open(dir: &Path, bucket_id: usize, records: u64) -> Result<Self, SerialCollationError> {
        let path = dir.join(format!("{bucket_id:05}.seb"));
        let file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&path)
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        Ok(Self {
            path,
            out: BufWriter::with_capacity(STITCH_COORD_SHARD_WRITE_BUFFER, file),
            records,
        })
    }

    fn write_record(
        &mut self,
        vertex_bits: u128,
        side: Side,
        node: u32,
    ) -> Result<(), SerialCollationError> {
        let side = match side {
            Side::Front => 0u8,
            Side::Back => 1u8,
        };
        let mut bytes = [0u8; 21];
        bytes[..16].copy_from_slice(&vertex_bits.to_le_bytes());
        bytes[16] = side;
        bytes[17..21].copy_from_slice(&node.to_le_bytes());
        self.out
            .write_all(&bytes)
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        self.records += 1;
        Ok(())
    }

    fn flush(&mut self) -> Result<(), SerialCollationError> {
        self.out.flush().map_err(|source| SerialCollationError::Io {
            path: self.path.clone(),
            source,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct StitchedCoordRecord {
    path_id: u64,
    rank: u64,
    unitig_index: u32,
    reverse: bool,
    is_cycle: bool,
}

#[derive(Clone, Copy)]
struct DenseLocalPathInfo {
    path_id: u64,
    rank_and_flags: u64,
}

impl DenseLocalPathInfo {
    const EMPTY: Self = Self {
        path_id: 0,
        rank_and_flags: u64::MAX,
    };

    fn to_record(self, unitig_index: usize) -> Option<StitchedCoordRecord> {
        (self.rank_and_flags != u64::MAX).then_some(StitchedCoordRecord {
            path_id: self.path_id,
            rank: self.rank_and_flags >> 2,
            unitig_index: unitig_index as u32,
            reverse: self.rank_and_flags & 1 != 0,
            is_cycle: self.rank_and_flags & 2 != 0,
        })
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct StitchedCoordBucketEntry {
    bucket_id: usize,
    records: u64,
    path: PathBuf,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct MaterializedStitchedCoordRecord {
    path_id: u64,
    rank: u64,
    label_offset: u64,
    label_len: u32,
    reverse: bool,
    is_cycle: bool,
    color_index: u32,
    color_count: u32,
}

/// Bits a stitched-coordinate record gives a path rank, the position of a
/// local unitig along its maximal unitig.
///
/// C++ keeps the rank in its 16-bit `weight_t`, and so did these records,
/// which a single random sequence of about 650 kbp outgrows at k = 31: a
/// maximal unitig there has a local unitig for every 10 or so bases. 24 bits
/// order about 16.8 million of them.
const PATH_RANK_BITS: u32 = 24;
const MAX_PATH_RANK: u64 = (1 << PATH_RANK_BITS) - 1;

#[cold]
fn path_rank_error(path: &Path, rank: u64) -> SerialCollationError {
    SerialCollationError::Io {
        path: path.to_path_buf(),
        source: std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "a maximal unitig is too long: local unitig rank {rank} exceeds the \
                 {PATH_RANK_BITS}-bit maximum {MAX_PATH_RANK}"
            ),
        ),
    }
}

#[repr(C)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct LoadedMaterializedStitchedCoordRecord {
    path_id: u64,
    label_offset_low: u32,
    color_start: u32,
    /// The rank's low 16 bits; the top byte of `flags` holds the rest.
    rank_low: u16,
    label_len: u16,
    color_count: u16,
    flags: u16,
}

const _: () = assert!(std::mem::size_of::<LoadedMaterializedStitchedCoordRecord>() == 24);

impl LoadedMaterializedStitchedCoordRecord {
    const REVERSE_FLAG: u16 = 1;
    const CYCLE_FLAG: u16 = 1 << 1;
    // The upper 14 flag bits widen the label offset (bits 2-7) and the rank
    // (bits 8-15) without growing this 24-byte native disk/sort record.
    // Offsets address a bucket, not a path, and labels are packed 2 bits per
    // base, so 38 bits address 2^40 local unitig bases in one bucket.
    const LABEL_OFFSET_BITS: u32 = 38;
    const MAX_LABEL_OFFSET: u64 = (1 << Self::LABEL_OFFSET_BITS) - 1;
    const LABEL_OFFSET_HIGH_SHIFT: u32 = 2;
    const LABEL_OFFSET_HIGH_MASK: u16 =
        ((1 << (Self::LABEL_OFFSET_BITS - 32)) - 1) << Self::LABEL_OFFSET_HIGH_SHIFT;
    const RANK_HIGH_SHIFT: u32 = 8;

    /// The flag bits that carry a label offset's and a rank's high bits.
    #[inline(always)]
    fn high_bits(label_offset: u64, rank: u64) -> u16 {
        debug_assert!(label_offset <= Self::MAX_LABEL_OFFSET && rank <= MAX_PATH_RANK);
        (((label_offset >> 32) as u16) << Self::LABEL_OFFSET_HIGH_SHIFT)
            | (((rank >> 16) as u16) << Self::RANK_HIGH_SHIFT)
    }

    #[inline(always)]
    fn label_offset(self) -> u64 {
        u64::from(self.label_offset_low)
            | (u64::from(
                (self.flags & Self::LABEL_OFFSET_HIGH_MASK) >> Self::LABEL_OFFSET_HIGH_SHIFT,
            ) << 32)
    }

    #[inline(always)]
    fn rank(self) -> u32 {
        u32::from(self.rank_low) | (u32::from(self.flags >> Self::RANK_HIGH_SHIFT) << 16)
    }

    #[inline]
    fn set_label_offset(&mut self, offset: u64, path: &Path) -> Result<(), SerialCollationError> {
        if offset > Self::MAX_LABEL_OFFSET {
            return Err(materialized_label_offset_error(path, offset));
        }
        self.label_offset_low = offset as u32;
        self.flags = (self.flags & !Self::LABEL_OFFSET_HIGH_MASK)
            | (((offset >> 32) as u16) << Self::LABEL_OFFSET_HIGH_SHIFT);
        Ok(())
    }

    #[inline]
    fn rebase_label_offset(&mut self, base: u64, path: &Path) -> Result<(), SerialCollationError> {
        // The first (usually only) disk shard already addresses this buffer.
        // Avoid rewriting every record's offset and flags in that common case.
        if base == 0 {
            return Ok(());
        }
        let offset = self
            .label_offset()
            .checked_add(base)
            .ok_or_else(|| materialized_label_offset_error(path, u64::MAX))?;
        self.set_label_offset(offset, path)
    }

    #[inline(always)]
    fn reverse(self) -> bool {
        self.flags & Self::REVERSE_FLAG != 0
    }

    #[inline(always)]
    fn is_cycle(self) -> bool {
        self.flags & Self::CYCLE_FLAG != 0
    }

    #[inline(always)]
    fn color_count(self) -> u32 {
        u32::from(self.color_count)
    }

    /// `None` when the rank is past [`MAX_PATH_RANK`].
    #[allow(clippy::too_many_arguments)]
    fn new(
        path_id: u64,
        rank: u64,
        label_offset: u32,
        label_len: u32,
        reverse: bool,
        is_cycle: bool,
        color_start: u32,
        color_count: u32,
    ) -> Option<Self> {
        if rank > MAX_PATH_RANK {
            return None;
        }
        Some(Self {
            path_id,
            label_offset_low: label_offset,
            color_start,
            rank_low: rank as u16,
            label_len: u16::try_from(label_len)
                .expect("materialized label length fits C++ uni_len_t"),
            color_count: u16::try_from(color_count)
                .expect("materialized color count fits C++ uni_len_t"),
            flags: (u16::from(reverse) * Self::REVERSE_FLAG)
                | (u16::from(is_cycle) * Self::CYCLE_FLAG)
                | Self::high_bits(0, rank),
        })
    }
}

#[cold]
fn materialized_label_offset_error(path: &Path, offset: u64) -> SerialCollationError {
    SerialCollationError::Io {
        path: path.to_path_buf(),
        source: std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "materialized label offset {offset} exceeds the {}-bit maximum {}",
                LoadedMaterializedStitchedCoordRecord::LABEL_OFFSET_BITS,
                LoadedMaterializedStitchedCoordRecord::MAX_LABEL_OFFSET,
            ),
        ),
    }
}

// Validate the whole destination before appending or reserving its storage.
// The last byte can have MAX_LABEL_OFFSET, so the length may be one larger.
fn checked_materialized_label_bytes(
    base: u64,
    added: u64,
    path: &Path,
) -> Result<u64, SerialCollationError> {
    let total = base
        .checked_add(added)
        .ok_or_else(|| materialized_label_offset_error(path, u64::MAX))?;
    if total > LoadedMaterializedStitchedCoordRecord::MAX_LABEL_OFFSET + 1 {
        return Err(materialized_label_offset_error(path, total - 1));
    }
    Ok(total)
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct MaterializedStitchedCoordBucketEntry {
    bucket_id: usize,
    records: u64,
    label_bytes: u64,
    coord_path: PathBuf,
    label_path: PathBuf,
    color_path: Option<PathBuf>,
    color_runs: u64,
}

// V4 widens the rank to 30 bits. A V3 rank was 16 bits wide.
const STITCH_COORD_MAGIC: &[u8; 8] = b"CF3SCB4\0";
// The high label-offset bits are in flags since V3. Reject V2: release
// writers could already have truncated offsets, even when record lengths look
// valid. V5 moves the top 8 of those 14 bits to the rank, as does the narrow
// V2 layout.
const MATERIALIZED_STITCH_COORD_MAGIC: &[u8; 8] = b"CF3MCB5\0";
/// Uncolored shards drop the color index and count, which uncolored records
/// never set, and store only the other 18 bytes of each record.
const MATERIALIZED_STITCH_COORD_NARROW_MAGIC: &[u8; 8] = b"CF3MCU2\0";
const MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN: usize = 18;
const STITCH_COORD_HEADER_LEN: u64 = 32;
/// Edge path-info record: path id (u64), local unitig index (u32), and
/// `rank << 2 | cycle << 1 | reverse` (u32). Writers keep the rank within
/// [`MAX_PATH_RANK`], which the materialized record can hold.
const STITCH_PATH_INFO_RECORD_LEN: u64 = 16;
const STITCH_COORD_RECORD_LEN: u64 = 24;
const FINAL_UNITIG_BUCKET_WRITE_BUFFER: usize = 128 * 1024;
const STITCH_COORD_SHARD_WRITE_BUFFER: usize = 1024 * 1024;
const STITCH_COORD_RECORD_WRITE_BUFFER: usize = 1024 * 1024;
/// Bytes of expansion's path records in flight to the server at once, when
/// [`Writeback`] sends them early: 32 record buffers. On a single-connection
/// NFS mount that moved about 1.1 GB/s, that is about 30 ms of transfer for a
/// read to queue behind.
const PATH_RECORD_WRITEBACK_WINDOW: u64 = 32 * STITCH_COORD_RECORD_WRITE_BUFFER as u64;
/// Buffer per stream -- coordinates, labels, colors -- of one materialized
/// max-unitig shard writer. There is a writer per coordinate bucket, 1024 of
/// them, all live for the whole map phase, so this is multiplied by roughly
/// 3000: at 1 MiB it held about 3 GB at the colored map peak regardless of
/// thread count.
const MATERIALIZED_SHARD_STREAM_BUFFER: usize = 128 * 1024;
/// Bytes a materialized shard stream gathers before the map hands them to
/// [`Writeback`]: a call per mebibyte rather than per stream buffer.
const MATERIALIZED_WRITEBACK_RANGE: u64 = 1024 * 1024;
/// Bytes of the map's coordinate buckets in flight to the server at once,
/// when [`Writeback`] sends them early: as for expansion's path records.
const MATERIALIZED_WRITEBACK_WINDOW: u64 = PATH_RECORD_WRITEBACK_WINDOW;

fn materialized_shard_stream_buffer() -> usize {
    static BYTES: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *BYTES.get_or_init(|| {
        std::env::var("CF3_RS_MCOORD_STREAM_BUFFER")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .filter(|bytes| *bytes >= 4096)
            .unwrap_or(MATERIALIZED_SHARD_STREAM_BUFFER)
    })
}

/// [`materialized_shard_stream_buffer`] as a block size, which the block
/// format caps; the tuning variable may ask for more, for the plain buffers.
fn materialized_shard_block_bytes() -> usize {
    materialized_shard_stream_buffer().min(crate::block_io::MAX_BLOCK_BYTES)
}
const EDGE_PATH_INFO_WORKER_BUFFER: usize = 128 * 1024;
const STITCH_COORD_REVERSE_FLAG: u8 = 1;
const STITCH_COORD_CYCLE_FLAG: u8 = 2;
const MAX_OPEN_STITCH_PATH_INFO_WRITERS: usize = 768;
/// Cuttlefish's maximal-unitig coordinate fanout before descriptor adaptation.
const DEFAULT_MAX_UNITIG_COORD_BUCKETS: usize = 1024;
/// Ceiling on the estimated distinct color count used to size the color table.
const DEFAULT_EXPECTED_COLOR_CEILING: u64 = 48 * 1024 * 1024;
/// Worker count at or above which the narrower coordinate fanout is used.
const HIGH_THREAD_COORD_BUCKET_THRESHOLD: usize = 128;
/// Coordinate fanout used at high worker counts on small graphs.
const HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS: usize = 256;
/// Largest per-bucket local-unitig base count for which the narrow fanout pays.
///
/// Calibrated against measured colored runs at 256 threads: 10,000 Salmonella
/// assemblies produce 1.21e10 local unitig bases, or 47M per bucket at the
/// narrow fanout, and prefer it; 149,998 produce 4.38e10, or 171M per bucket,
/// and prefer the wide fanout by 33% of peak memory. The threshold sits between.
const MAX_NARROW_COORD_BUCKET_BASES: u64 = 64 * 1024 * 1024;
const MAX_OPEN_MATERIALIZED_STITCH_WRITERS_PER_SHARD: usize = 8;
const STITCH_PATH_INFO_BUCKET_TARGET: usize = 32;
fn stitch_discontinuity_paths<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    skip_unitigs: &[bool],
    threads: usize,
) -> Vec<Vec<u8>> {
    stitch_discontinuity_paths_impl::<K>(inputs, skip_unitigs, threads, None)
        .expect("in-memory discontinuity stitching cannot fail")
}

struct ExternalCppPathInfoCollation {
    stitched_unitigs: u64,
    direct_local_unitigs: u64,
    direct_local_unitigs_complete: bool,
}

/// Threads used to unlink a spent intermediate directory in the background.
///
/// The directories involved hold tens of thousands of multi-megabyte files, and
/// releasing their extents is syscall-bound rather than CPU-bound, so a handful
/// of threads saturates the filesystem without competing for the cores that the
/// map and reduce phases are using.
const BACKGROUND_UNLINK_WORKERS: usize = 8;

/// Removes `dir` and its contents on background threads.
///
/// The edge matrix and the expansion buckets are each several seconds of
/// unlinking at every thread count, and nothing downstream reads them once the
/// phase that produced them is done. Removing them concurrently keeps that cost
/// off the critical path; the caller joins the handle before it returns so the
/// work directory is still clean when the build finishes.
pub(crate) fn spawn_background_dir_removal(dir: PathBuf) -> std::thread::JoinHandle<()> {
    std::thread::spawn(move || {
        let Ok(entries) = fs::read_dir(&dir) else {
            let _ = fs::remove_dir_all(&dir);
            return;
        };
        let paths: Vec<PathBuf> = entries.flatten().map(|entry| entry.path()).collect();
        let next = AtomicUsize::new(0);
        let workers = paths.len().clamp(1, BACKGROUND_UNLINK_WORKERS);
        std::thread::scope(|scope| {
            for _ in 0..workers {
                scope.spawn(|| {
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(path) = paths.get(index) else {
                            break;
                        };
                        if fs::remove_file(path).is_err() {
                            let _ = fs::remove_dir_all(path);
                        }
                    }
                });
            }
        });
        let _ = fs::remove_dir_all(&dir);
    })
}

fn collate_external_cpp_path_info_to_final_buckets<const K: usize>(
    inputs: &mut ExternalDiscontinuityInputs<K>,
    threads: usize,
    coord_dir: &Path,
    final_buckets: &mut FinalUnitigBucketWriters,
) -> Result<ExternalCppPathInfoCollation, SerialCollationError> {
    eprintln!("cuttlefish: deriving discontinuity path-info by C++-style contraction/expansion");

    let matrix_started = Instant::now();
    let matrix = inputs
        .edge_matrix
        .take()
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(inputs.unitig_path.clone()))?;
    let matrix_dir = matrix.dir.clone();
    eprintln!(
        "cuttlefish: discontinuity edge matrix handed off in {:.3}s; {} edge(s), {} phi edge(s), {} diagonal edge(s)",
        matrix_started.elapsed().as_secs_f64(),
        matrix.stats.edges,
        matrix.stats.phi_edges,
        matrix.stats.diagonal_edges
    );

    let contract_started = Instant::now();
    report_process_memory("before C++-style discontinuity contraction");
    let mut contraction =
        SerialDiscontinuityContractor::contract_blocked_external(matrix, threads)?;
    report_process_memory("after C++-style discontinuity contraction");
    eprintln!(
        "cuttlefish: discontinuity graph contracted in {:.3}s; {} meta-vertices, {} final edge(s), {} reinserted edge(s)",
        contract_started.elapsed().as_secs_f64(),
        contraction.stats.meta_vertices,
        contraction.stats.final_edges,
        contraction.stats.reinserted_edges
    );
    let (ranges_per_bucket, path_info_bucket_count) = if let Some(buckets) =
        inputs.local_unitig_buckets.as_ref()
    {
        (1, buckets.len().max(1))
    } else {
        let ranges_per_bucket = ranges_per_path_info_bucket(inputs.ranges.len(), threads.max(1));
        (
            ranges_per_bucket,
            inputs.ranges.len().div_ceil(ranges_per_bucket).max(1),
        )
    };
    let expansion_dir = coord_dir.with_file_name(format!(
        "{}.cpp-expansion",
        coord_dir
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or("coord")
    ));
    let expand_started = Instant::now();
    report_process_memory("before C++-style discontinuity expansion");
    let expansion = SerialDiscontinuityExpander::expand_cpp_ordered_external_to_range_buckets(
        &mut contraction,
        &inputs.ranges,
        ranges_per_bucket,
        path_info_bucket_count,
        &inputs.unitig_path,
        &expansion_dir,
        threads,
    )?;
    report_process_memory("after C++-style discontinuity expansion");
    eprintln!(
        "cuttlefish: contracted graph expanded in {:.3}s; {} path-info edge record(s), {} unresolved edge(s)",
        expand_started.elapsed().as_secs_f64(),
        expansion.stats.edge_path_infos,
        expansion.stats.unresolved_edges
    );
    drop(contraction);
    let matrix_reclaim = spawn_background_dir_removal(matrix_dir);
    trim_process_allocations();
    report_process_memory("after discontinuity contraction release");

    let map_started = Instant::now();
    report_process_memory("before C++-style path-info map");
    let materialized = map_external_cpp_path_info_buckets_to_max_unitig_buckets::<K>(
        inputs,
        coord_dir,
        threads,
        ranges_per_bucket,
        expansion,
        final_buckets,
    )?;
    report_process_memory("after C++-style path-info map");
    let expansion_reclaim = spawn_background_dir_removal(expansion_dir);
    // The map phase was the last reader of the local unitig buckets.
    let local_unitig_reclaim = inputs
        .local_unitig_bucket_dir
        .take()
        .filter(|_| !keep_intermediates())
        .map(spawn_background_dir_removal);
    eprintln!(
        "cuttlefish: C++-style path-info map completed in {:.3}s",
        map_started.elapsed().as_secs_f64()
    );
    let reduce_started = Instant::now();
    report_process_memory("before C++-style path-info reduce");
    let emitted = reduce_materialized_stitched_coord_bucket_files_to_final::<K>(
        &materialized.manifest,
        &materialized.retained,
        threads,
        final_buckets,
    )?;
    report_process_memory("after C++-style path-info reduce");
    eprintln!(
        "cuttlefish: C++-style path-info reduce {:.3}s",
        reduce_started.elapsed().as_secs_f64()
    );
    let reclaim_started = Instant::now();
    let _ = matrix_reclaim.join();
    let _ = expansion_reclaim.join();
    if let Some(handle) = local_unitig_reclaim {
        let _ = handle.join();
    }
    eprintln!(
        "cuttlefish: waited {:.3}s for background intermediate removal",
        reclaim_started.elapsed().as_secs_f64()
    );
    Ok(ExternalCppPathInfoCollation {
        stitched_unitigs: emitted,
        direct_local_unitigs: materialized.direct_local_unitigs,
        direct_local_unitigs_complete: materialized.direct_local_unitigs_complete,
    })
}

fn prepare_unitig_blocked_edge<const K: usize>(
    unitig: &DiscontinuityUnitig<K>,
    unitig_index: usize,
    vertex_partitions: usize,
) -> Option<PreparedBlockedEdge> {
    let mut edge = match (unitig.left_exit(), unitig.right_exit()) {
        (Some(left), Some(right)) => DiscontinuityEdge {
            first: MatrixEndpoint::Vertex(left),
            second: MatrixEndpoint::Vertex(right),
            weight: 1,
            unitig_bucket: 0,
            unitig_index,
            unitig_exit_side: Side::Back,
            phantom_unitig: None,
            swapped: false,
        },
        (Some(endpoint), None) => DiscontinuityEdge {
            first: MatrixEndpoint::Phi,
            second: MatrixEndpoint::Vertex(endpoint),
            weight: 1,
            unitig_bucket: 0,
            unitig_index,
            unitig_exit_side: Side::Front,
            phantom_unitig: None,
            swapped: false,
        },
        (None, Some(endpoint)) => DiscontinuityEdge {
            first: MatrixEndpoint::Phi,
            second: MatrixEndpoint::Vertex(endpoint),
            weight: 1,
            unitig_bucket: 0,
            unitig_index,
            unitig_exit_side: Side::Back,
            phantom_unitig: None,
            swapped: false,
        },
        (None, None) => return None,
    };
    let first_partition = edge_matrix_partition(vertex_partitions, edge.first);
    let second_partition = edge_matrix_partition(vertex_partitions, edge.second);
    if first_partition > second_partition {
        std::mem::swap(&mut edge.first, &mut edge.second);
        edge.unitig_exit_side = edge.unitig_exit_side.inverse();
        edge.swapped = true;
    }
    let row = first_partition.min(second_partition);
    let col = first_partition.max(second_partition);
    Some(PreparedBlockedEdge {
        block: row * (vertex_partitions + 1) + col,
        bytes: encode_discontinuity_edge(&edge),
        phi: row == 0,
        diagonal: row == col,
    })
}

fn prepare_existing_blocked_edge<const K: usize>(
    mut edge: DiscontinuityEdge<K>,
    vertex_partitions: usize,
) -> PreparedBlockedEdge {
    let first_partition = edge_matrix_partition(vertex_partitions, edge.first);
    let second_partition = edge_matrix_partition(vertex_partitions, edge.second);
    if first_partition > second_partition {
        std::mem::swap(&mut edge.first, &mut edge.second);
        edge.unitig_exit_side = edge.unitig_exit_side.inverse();
        edge.swapped = !edge.swapped;
    }
    let row = first_partition.min(second_partition);
    let col = first_partition.max(second_partition);
    PreparedBlockedEdge {
        block: row * (vertex_partitions + 1) + col,
        bytes: encode_discontinuity_edge(&edge),
        phi: row == 0,
        diagonal: row == col,
    }
}

fn emit_contracted_edge_chunks<const K: usize>(
    edges: Vec<DiscontinuityEdge<K>>,
    vertex_partitions: usize,
    max_partition_exclusive: Option<usize>,
    appenders: &ConcurrentBlockedEdgeWriters,
) -> Result<u64, SerialCollationError> {
    const EDGES_PER_BATCH: usize = 8 * 1024;
    edges
        .par_chunks(EDGES_PER_BATCH)
        .map(|chunk| {
            let mut prepared = Vec::with_capacity(chunk.len());
            for edge in chunk {
                if let Some(limit) = max_partition_exclusive {
                    let first = edge_matrix_partition(vertex_partitions, edge.first);
                    let second = edge_matrix_partition(vertex_partitions, edge.second);
                    if first.max(second) >= limit {
                        continue;
                    }
                }
                prepared.push(prepare_existing_blocked_edge(
                    edge.clone(),
                    vertex_partitions,
                ));
            }
            prepared.sort_unstable_by_key(|edge| edge.block);
            let mut start = 0;
            while start < prepared.len() {
                let block = prepared[start].block;
                let mut end = start + 1;
                while end < prepared.len() && prepared[end].block == block {
                    end += 1;
                }
                appenders.add_batch(&prepared[start..end])?;
                start = end;
            }
            Ok::<_, SerialCollationError>(prepared.len() as u64)
        })
        .try_reduce(|| 0, |left, right| Ok(left + right))
}

fn emit_prepared_edge_batch(
    prepared: &mut [PreparedBlockedEdge],
    appenders: &ConcurrentBlockedEdgeWriters,
) -> Result<u64, SerialCollationError> {
    prepared.sort_unstable_by_key(|edge| edge.block);
    let mut start = 0;
    while start < prepared.len() {
        let block = prepared[start].block;
        let mut end = start + 1;
        while end < prepared.len() && prepared[end].block == block {
            end += 1;
        }
        appenders.add_batch(&prepared[start..end])?;
        start = end;
    }
    Ok(prepared.len() as u64)
}

fn serial_collation_to_input_error(error: SerialCollationError) -> DiscontinuityInputError {
    match error {
        SerialCollationError::Io { path, source } => DiscontinuityInputError::Io { path, source },
        SerialCollationError::MalformedCoordBucket(path) => DiscontinuityInputError::Io {
            path,
            source: std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "malformed blocked edge matrix",
            ),
        },
        SerialCollationError::WorkerPanic => DiscontinuityInputError::WorkerPanic,
        SerialCollationError::Color(err) => DiscontinuityInputError::Color(err),
    }
}

struct ExternalCppPathInfoMaterialized {
    manifest: Vec<MaterializedStitchedCoordBucketEntry>,
    retained: Vec<Vec<PendingMaterializedBucket>>,
    direct_local_unitigs: u64,
    direct_local_unitigs_complete: bool,
}

struct RangeBucketedExpansion<const K: usize> {
    stats: SerialExpansionStats,
    records: Vec<Vec<StitchedCoordRecord>>,
    record_manifest: Vec<StitchedCoordBucketEntry>,
    phantom_records: Vec<(StitchedCoordRecord, DiscontinuityEndpoint<K>)>,
}

const VERTEX_PATH_INFO_WRITE_BUFFER: usize = 1024 * 1024;

#[inline]
const fn vertex_path_info_record_len<const K: usize>() -> usize {
    if K <= 31 {
        std::mem::size_of::<CompactVertexPathInfoRecord>()
    } else {
        2 * discontinuity_edge_kmer_bytes::<K>() + 9
    }
}

/// A `.pv` record at k <= 31: vertex, path id, and `rank << 2 | exit side |
/// cycle << 1` in 32 bits. Packed to 20 bytes; fields are only ever copied
/// out by value.
#[repr(C, packed(4))]
#[derive(Clone, Copy)]
struct CompactVertexPathInfoRecord {
    vertex: u64,
    path_id: u64,
    rank_and_flags: u32,
}

const _: () = assert!(std::mem::size_of::<CompactVertexPathInfoRecord>() == 20);

/// Packs a vertex path rank and its flags into the compact record's field.
/// Ranks count unitigs along a path, far below the 2^30 this allows.
#[inline]
fn compact_rank_and_flags(rank: u64, flags: u64) -> u32 {
    u32::try_from((rank << 2) | flags).expect("vertex path rank fits in 30 bits")
}

/// Descriptors expansion leaves free beyond its path-info files and
/// path-record writers, for whatever else the process opens meanwhile.
const PATH_INFO_SPARE_DESCRIPTORS: usize = 64;

/// Descriptors expansion needs to keep its path-info files open: the files,
/// the path-record writers it opens as their buckets first fill, and a spare
/// margin.
fn path_info_descriptors_needed(path_info_files: usize, path_record_writers: usize) -> usize {
    path_info_files
        .saturating_add(path_record_writers)
        .saturating_add(PATH_INFO_SPARE_DESCRIPTORS)
}

/// The partitions' path-info files during expansion. A row task appends the
/// path-info it infers for a later partition to that partition's file, and
/// each partition loads its file at its turn.
///
/// When the descriptor budget allows, every file is opened once, at the
/// start: an append reserves its range with the file's atomic end and writes
/// there, as the edge matrix's containers do, and the partition loads through
/// the same handle, with the end as the file's length. Otherwise each append
/// opens the file, appends to it and closes it, and each load opens it. On
/// NFS, opening a file that other threads are appending to is slow: the
/// per-append opens took most of the edge pass's worker time there.
struct VertexPathInfoFiles {
    dir: PathBuf,
    /// Indexed by partition. `None` once the partition has loaded its file,
    /// and for every partition when appends open the file each time.
    open: Vec<Option<OpenVertexPathInfoFile>>,
}

struct OpenVertexPathInfoFile {
    path: PathBuf,
    file: File,
    /// The file's length so far: where the next append lands.
    end: AtomicU64,
}

impl VertexPathInfoFiles {
    /// Keeps partitions `1..partition_count`'s files open if the descriptors
    /// left allow it, and logs whether they do.
    fn for_expansion(
        dir: &Path,
        partition_count: usize,
        path_record_writers: usize,
        pool: &ThreadPool,
    ) -> Result<Self, SerialCollationError> {
        let files = partition_count.saturating_sub(1);
        let free = open_file_limit().saturating_sub(current_open_file_count());
        let needed = path_info_descriptors_needed(files, path_record_writers);
        let keep_open = free >= needed;
        let started = Instant::now();
        let opened = Self::open(dir, partition_count, keep_open, pool)?;
        if keep_open {
            eprintln!(
                "cuttlefish: expansion keeps its {files} path-info file(s) open, opened in {:.3}s",
                started.elapsed().as_secs_f64()
            );
        } else {
            eprintln!(
                "cuttlefish: descriptor budget leaves {free} free, short of the {needed} needed to keep expansion's {files} path-info file(s) open; each append opens its file"
            );
        }
        Ok(opened)
    }

    /// Opens partitions `1..partition_count`'s files on `pool` if
    /// `keep_open`, creating those contraction wrote no meta-vertices to;
    /// otherwise opens none.
    fn open(
        dir: &Path,
        partition_count: usize,
        keep_open: bool,
        pool: &ThreadPool,
    ) -> Result<Self, SerialCollationError> {
        let mut open = Vec::with_capacity(partition_count);
        open.resize_with(partition_count, || None);
        if keep_open {
            let files = pool.install(|| {
                (1..partition_count)
                    .into_par_iter()
                    .map(|partition| {
                        let path = vertex_path_info_bucket_path(dir, partition);
                        let io_error = |source| SerialCollationError::Io {
                            path: path.clone(),
                            source,
                        };
                        // Not truncated: it holds the partition's meta-vertices.
                        let file = OpenOptions::new()
                            .read(true)
                            .write(true)
                            .create(true)
                            .truncate(false)
                            .open(&path)
                            .map_err(io_error)?;
                        let end = file.metadata().map_err(io_error)?.len();
                        Ok(OpenVertexPathInfoFile {
                            path,
                            file,
                            end: AtomicU64::new(end),
                        })
                    })
                    .collect::<Result<Vec<_>, SerialCollationError>>()
            })?;
            for (slot, file) in open.iter_mut().skip(1).zip(files) {
                *slot = Some(file);
            }
        }
        Ok(Self {
            dir: dir.to_path_buf(),
            open,
        })
    }

    /// Appends `records`, whole path-info records, to `partition`'s file.
    fn append(
        &self,
        partition: usize,
        records: &[u8],
        io: &ExpansionIoTimes,
    ) -> Result<(), SerialCollationError> {
        if let Some(open) = self.open.get(partition).and_then(Option::as_ref) {
            let started = Instant::now();
            let offset = open.end.fetch_add(records.len() as u64, Ordering::Relaxed);
            open.file
                .write_all_at(records, offset)
                .map_err(|source| SerialCollationError::Io {
                    path: open.path.clone(),
                    source,
                })?;
            ExpansionIoTimes::add(&io.append_writes, started.elapsed());
        } else {
            let path = vertex_path_info_bucket_path(&self.dir, partition);
            let started = Instant::now();
            let mut file = OpenOptions::new()
                .create(true)
                .append(true)
                .open(&path)
                .map_err(|source| SerialCollationError::Io {
                    path: path.clone(),
                    source,
                })?;
            let opened = Instant::now();
            file.write_all(records)
                .map_err(|source| SerialCollationError::Io { path, source })?;
            let written = Instant::now();
            // Timed on its own: on NFS, a close waits for the file's writes
            // to reach the server.
            drop(file);
            ExpansionIoTimes::add(&io.append_opens, opened.duration_since(started));
            ExpansionIoTimes::add(&io.append_writes, written.duration_since(opened));
            ExpansionIoTimes::add(&io.append_closes, written.elapsed());
        }
        io.appends.fetch_add(1, Ordering::Relaxed);
        io.appended_bytes
            .fetch_add(records.len() as u64, Ordering::Relaxed);
        Ok(())
    }

    /// Loads `partition`'s path-info into `map`. A file kept open is read
    /// through its handle, up to its end, and then handed to `closer`.
    #[allow(clippy::too_many_arguments)]
    fn load_into<const K: usize>(
        &mut self,
        partition: usize,
        malformed_path: &Path,
        map: &ExpansionPathInfoTable<K>,
        pool: &ThreadPool,
        closer: &mut BackgroundFileCloser,
        read_elapsed: &mut Duration,
        insert_elapsed: &mut Duration,
    ) -> Result<(), SerialCollationError> {
        let Some(OpenVertexPathInfoFile { path, file, end }) =
            self.open.get_mut(partition).and_then(Option::take)
        else {
            return read_vertex_path_info_bucket_into::<K>(
                &self.dir,
                partition,
                malformed_path,
                map,
                pool,
                read_elapsed,
                insert_elapsed,
            );
        };
        let loaded = load_vertex_path_info_into::<K>(
            &file,
            &path,
            end.into_inner(),
            malformed_path,
            map,
            pool,
            read_elapsed,
            insert_elapsed,
        );
        closer.close(file);
        loaded
    }
}

/// Closes files on threads of their own, each as it is handed over: on NFS,
/// a close waits until the file's pending writes reach the server.
#[derive(Default)]
struct BackgroundFileCloser {
    closing: Vec<std::thread::JoinHandle<Duration>>,
}

impl BackgroundFileCloser {
    fn close(&mut self, file: File) {
        // A thread that cannot start drops its closure, and the file is
        // closed here instead.
        if let Ok(handle) = std::thread::Builder::new()
            .name("file-closer".to_owned())
            .spawn(move || {
                let started = Instant::now();
                drop(file);
                started.elapsed()
            })
        {
            self.closing.push(handle);
        }
    }

    /// Waits for every close, and returns how many there were and their
    /// summed time.
    fn finish(mut self) -> (usize, Duration) {
        let count = self.closing.len();
        let time = self
            .closing
            .drain(..)
            .map(|handle| handle.join().unwrap_or_default())
            .sum();
        (count, time)
    }
}

impl Drop for BackgroundFileCloser {
    /// After an error elsewhere, still waits for the closes, so no file is
    /// open once expansion returns.
    fn drop(&mut self) {
        for handle in self.closing.drain(..) {
            let _ = handle.join();
        }
    }
}

fn vertex_path_info_bucket_path(dir: &Path, bucket_id: usize) -> PathBuf {
    dir.join(format!("{bucket_id:05}.pv"))
}

fn encoded_vertex_path_info_record<const K: usize>(record: &VertexPathInfo<K>) -> [u8; 41] {
    if K <= 31 {
        let mut bytes = [0u8; 41];
        bytes[..8].copy_from_slice(&(record.vertex.as_u128() as u64).to_le_bytes());
        bytes[8..16].copy_from_slice(&(record.info.path_id.as_u128() as u64).to_le_bytes());
        let flags =
            u64::from(record.info.exit_side == Side::Back) | (u64::from(record.info.is_cycle) << 1);
        bytes[16..20]
            .copy_from_slice(&compact_rank_and_flags(record.info.rank, flags).to_le_bytes());
        return bytes;
    }
    let kmer_bytes = discontinuity_edge_kmer_bytes::<K>();
    let path_off = kmer_bytes;
    let rank_off = 2 * kmer_bytes;
    let flags_off = rank_off + 8;
    let mut bytes = [0u8; 41];
    bytes[..kmer_bytes].copy_from_slice(&record.vertex.as_u128().to_le_bytes()[..kmer_bytes]);
    bytes[path_off..rank_off]
        .copy_from_slice(&record.info.path_id.as_u128().to_le_bytes()[..kmer_bytes]);
    bytes[rank_off..flags_off].copy_from_slice(&record.info.rank.to_le_bytes());
    let mut flags = 0u8;
    if record.info.exit_side == Side::Back {
        flags |= 1;
    }
    if record.info.is_cycle {
        flags |= 2;
    }
    bytes[flags_off] = flags;
    bytes
}

/// Writes one partition's meta-vertices as vertex path-info records, from
/// the segments contraction collected them in.
///
/// A path's identifier must survive the `u64` field of the stitched
/// coordinate records downstream. The meta-vertex k-mer itself only fits for
/// K <= 31, so the wide arms replace it with a dense id: `path_id_base` is
/// the count of meta-vertices written by preceding partitions, and each
/// record adds its position across the segments, giving every path a unique
/// small integer. Path ids are only ever compared, sorted, and hashed, never
/// decoded back into a vertex, so the substitution is invisible downstream.
fn write_meta_vertex_bucket<const K: usize>(
    dir: &Path,
    bucket_id: usize,
    segments: &[Vec<SerialMetaVertex<K>>],
    path_id_base: u64,
) -> Result<(), SerialCollationError> {
    if segments.iter().all(Vec::is_empty) {
        return Ok(());
    }
    let path = vertex_path_info_bucket_path(dir, bucket_id);
    let io_error = |source| SerialCollationError::Io {
        path: path.clone(),
        source,
    };
    let file = File::create(&path).map_err(io_error)?;
    let record_len = vertex_path_info_record_len::<K>();
    let mut writer = BufWriter::with_capacity(VERTEX_PATH_INFO_WRITE_BUFFER, file);
    for (index, meta) in segments.iter().flatten().enumerate() {
        let path_id = if K <= 31 {
            meta.vertex
        } else {
            Kmer::from_bits(u128::from(path_id_base) + index as u128)
        };
        let record = VertexPathInfo {
            vertex: meta.vertex,
            info: PathInfo {
                path_id,
                rank: meta.weight,
                exit_side: meta.entry_side,
                is_cycle: meta.is_cycle,
            },
        };
        writer
            .write_all(&encoded_vertex_path_info_record(&record)[..record_len])
            .map_err(io_error)?;
    }
    writer.flush().map_err(io_error)
}

/// One partition's meta-vertices for the background writer.
struct MetaVertexBucketJob<const K: usize> {
    bucket_id: usize,
    path_id_base: u64,
    /// The column's segments, in the order their dense path ids follow.
    segments: Vec<Vec<SerialMetaVertex<K>>>,
}

/// Buckets queued for the meta-vertex writer before contraction waits for
/// it. Room to fall a column behind and catch up, while at most this many
/// partitions' meta-vertices wait in memory.
const META_VERTEX_WRITE_QUEUE: usize = 2;

/// Writes the blocked contraction's meta-vertex buckets on a thread of its
/// own, so the next column does not wait for them.
///
/// One thread, because a bucket is one file and buffered writes to one file
/// serialize on its inode lock anyway. Nothing reads a bucket until
/// expansion, and contraction joins the thread with `finish` before it
/// returns.
struct MetaVertexBucketWriter<const K: usize> {
    sender: Option<mpsc::SyncSender<MetaVertexBucketJob<K>>>,
    handle: Option<std::thread::JoinHandle<Result<Duration, SerialCollationError>>>,
}

impl<const K: usize> MetaVertexBucketWriter<K> {
    fn spawn(dir: &Path) -> Result<Self, SerialCollationError> {
        let (sender, receiver) =
            mpsc::sync_channel::<MetaVertexBucketJob<K>>(META_VERTEX_WRITE_QUEUE);
        let thread_dir = dir.to_path_buf();
        let handle = std::thread::Builder::new()
            .name("meta-vertex-writer".to_owned())
            .spawn(move || {
                let mut busy = Duration::ZERO;
                for job in receiver {
                    let started = Instant::now();
                    write_meta_vertex_bucket(
                        &thread_dir,
                        job.bucket_id,
                        &job.segments,
                        job.path_id_base,
                    )?;
                    // Freed here, off the contracting thread.
                    drop(job);
                    busy += started.elapsed();
                }
                Ok(busy)
            })
            .map_err(|source| SerialCollationError::Io {
                path: dir.to_path_buf(),
                source,
            })?;
        Ok(Self {
            sender: Some(sender),
            handle: Some(handle),
        })
    }

    /// Queues one bucket, waiting only while the queue is full.
    fn submit(&mut self, job: MetaVertexBucketJob<K>) -> Result<(), SerialCollationError> {
        let Some(sender) = self.sender.as_ref() else {
            return Err(SerialCollationError::WorkerPanic);
        };
        if sender.send(job).is_ok() {
            return Ok(());
        }
        // The writer only hangs up after an error: report that error.
        self.join()?;
        Err(SerialCollationError::WorkerPanic)
    }

    /// Waits for every queued bucket to be written, and returns how long the
    /// writer was busy.
    fn finish(mut self) -> Result<Duration, SerialCollationError> {
        self.join()
    }

    fn join(&mut self) -> Result<Duration, SerialCollationError> {
        // Hanging up ends the writer's loop once the queue is empty.
        self.sender = None;
        let handle = self
            .handle
            .take()
            .ok_or(SerialCollationError::WorkerPanic)?;
        handle
            .join()
            .map_err(|_| SerialCollationError::WorkerPanic)?
    }
}

impl<const K: usize> Drop for MetaVertexBucketWriter<K> {
    /// After an error elsewhere, lets the writer finish what is queued and
    /// stop, so no bucket is still being written once contraction returns.
    fn drop(&mut self) {
        if self.handle.is_some() {
            let _ = self.join();
        }
    }
}

#[inline(always)]
fn append_encoded_compact_vertex_path_info<const K: usize>(
    output: &mut Vec<u8>,
    vertex: Kmer<K>,
    info: CompactExpansionPathInfo,
) {
    if K > 31 {
        // The vertex needs the full width even though the path id does not,
        // and the bucket reader picks its layout by K, so wide records must go
        // out in the wide form.
        let record = VertexPathInfo {
            vertex,
            info: PathInfo {
                path_id: Kmer::from_bits(u128::from(info.path_id)),
                rank: info.rank(),
                exit_side: info.exit_side(),
                is_cycle: info.is_cycle(),
            },
        };
        output.extend_from_slice(
            &encoded_vertex_path_info_record(&record)[..vertex_path_info_record_len::<K>()],
        );
        return;
    }
    output.extend_from_slice(&(vertex.as_u128() as u64).to_le_bytes());
    output.extend_from_slice(&info.path_id.to_le_bytes());
    output.extend_from_slice(
        &compact_rank_and_flags(info.rank_and_flags >> 2, info.rank_and_flags & 3).to_le_bytes(),
    );
}

fn decoded_vertex_path_info_record<const K: usize>(bytes: &[u8]) -> VertexPathInfo<K> {
    if K <= 31 {
        let vertex = u64::from_le_bytes(bytes[..8].try_into().expect("u64 vertex field"));
        let path_id = u64::from_le_bytes(bytes[8..16].try_into().expect("u64 path field"));
        let rank_and_flags = u64::from(u32::from_le_bytes(
            bytes[16..20].try_into().expect("u32 rank field"),
        ));
        return VertexPathInfo {
            vertex: Kmer::from_bits(vertex as u128),
            info: PathInfo {
                path_id: Kmer::from_bits(path_id as u128),
                rank: rank_and_flags >> 2,
                exit_side: if rank_and_flags & 1 == 0 {
                    Side::Front
                } else {
                    Side::Back
                },
                is_cycle: rank_and_flags & 2 != 0,
            },
        };
    }
    let kmer_bytes = discontinuity_edge_kmer_bytes::<K>();
    let path_off = kmer_bytes;
    let rank_off = 2 * kmer_bytes;
    let flags_off = rank_off + 8;
    let mut vertex = [0u8; 16];
    vertex[..kmer_bytes].copy_from_slice(&bytes[..kmer_bytes]);
    let mut path_id = [0u8; 16];
    path_id[..kmer_bytes].copy_from_slice(&bytes[path_off..rank_off]);
    let mut rank = [0u8; 8];
    rank.copy_from_slice(&bytes[rank_off..flags_off]);
    let flags = bytes[flags_off];
    VertexPathInfo {
        vertex: Kmer::from_bits(u128::from_le_bytes(vertex)),
        info: PathInfo {
            path_id: Kmer::from_bits(u128::from_le_bytes(path_id)),
            rank: u64::from_le_bytes(rank),
            exit_side: if flags & 1 == 0 {
                Side::Front
            } else {
                Side::Back
            },
            is_cycle: flags & 2 != 0,
        },
    }
}

/// Opens bucket `bucket_id`'s path-info file in `dir`, if there is one, and
/// loads it into `map`.
fn read_vertex_path_info_bucket_into<const K: usize>(
    dir: &Path,
    bucket_id: usize,
    malformed_path: &Path,
    map: &ExpansionPathInfoTable<K>,
    pool: &ThreadPool,
    read_elapsed: &mut Duration,
    insert_elapsed: &mut Duration,
) -> Result<(), SerialCollationError> {
    let path = vertex_path_info_bucket_path(dir, bucket_id);
    let file = match File::open(&path) {
        Ok(file) => file,
        Err(source) if source.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(source) => return Err(SerialCollationError::Io { path, source }),
    };
    let byte_len = file
        .metadata()
        .map_err(|source| SerialCollationError::Io {
            path: path.clone(),
            source,
        })?
        .len();
    load_vertex_path_info_into::<K>(
        &file,
        &path,
        byte_len,
        malformed_path,
        map,
        pool,
        read_elapsed,
        insert_elapsed,
    )
}

/// Loads the first `byte_len` bytes of `file`, a path-info file at `path`,
/// into `map`, its workers each reading whole-record chunks.
#[allow(clippy::too_many_arguments)]
fn load_vertex_path_info_into<const K: usize>(
    file: &File,
    path: &Path,
    byte_len: u64,
    malformed_path: &Path,
    map: &ExpansionPathInfoTable<K>,
    pool: &ThreadPool,
    read_elapsed: &mut Duration,
    insert_elapsed: &mut Duration,
) -> Result<(), SerialCollationError> {
    let record_len = vertex_path_info_record_len::<K>();
    let byte_len = usize::try_from(byte_len)
        .map_err(|_| SerialCollationError::MalformedCoordBucket(malformed_path.to_path_buf()))?;
    if !byte_len.is_multiple_of(record_len) {
        return Err(SerialCollationError::MalformedCoordBucket(
            malformed_path.to_path_buf(),
        ));
    }
    if K <= 31 {
        let records_per_chunk = (1024 * 1024 / record_len).max(1);
        let record_count = byte_len / record_len;
        let next_record = AtomicUsize::new(0);
        let worker_count = pool.current_num_threads().max(1).min(record_count.max(1));
        let worker_times = pool.install(|| {
            (0..worker_count)
                .into_par_iter()
                .map(|_| {
                    let empty = CompactVertexPathInfoRecord {
                        vertex: 0,
                        path_id: 0,
                        rank_and_flags: 0,
                    };
                    let mut records = vec![empty; records_per_chunk];
                    let mut read_time = Duration::default();
                    let mut insert_time = Duration::default();
                    loop {
                        let start = next_record.fetch_add(records_per_chunk, Ordering::Relaxed);
                        if start >= record_count {
                            break;
                        }
                        let count = records_per_chunk.min(record_count - start);
                        let bytes = unsafe {
                            std::slice::from_raw_parts_mut(
                                records.as_mut_ptr().cast::<u8>(),
                                count * record_len,
                            )
                        };
                        let started = Instant::now();
                        file.read_exact_at(bytes, (start * record_len) as u64)
                            .map_err(|source| SerialCollationError::Io {
                                path: path.to_path_buf(),
                                source,
                            })?;
                        read_time += started.elapsed();
                        let started = Instant::now();
                        for &record in &records[..count] {
                            map.insert_compact_record(record);
                        }
                        insert_time += started.elapsed();
                    }
                    Ok::<_, SerialCollationError>((read_time, insert_time))
                })
                .collect::<Result<Vec<_>, SerialCollationError>>()
        })?;
        let total_read = worker_times.iter().map(|times| times.0).sum::<Duration>();
        let total_insert = worker_times.iter().map(|times| times.1).sum::<Duration>();
        *read_elapsed += total_read / worker_count as u32;
        *insert_elapsed += total_insert / worker_count as u32;
        return Ok(());
    }
    // Wide records have no fixed in-memory layout to read straight into, but
    // they are fixed-width on disk, so workers still claim whole-record
    // chunks and each reads its own: no thread reads the bucket alone first.
    let records_per_chunk = (1024 * 1024 / record_len).max(1);
    let record_count = byte_len / record_len;
    let chunk_count = record_count.div_ceil(records_per_chunk);
    if chunk_count == 0 {
        return Ok(());
    }
    let next_record = AtomicUsize::new(0);
    let worker_count = pool.current_num_threads().max(1).min(chunk_count);
    let worker_times = pool.install(|| {
        (0..worker_count)
            .into_par_iter()
            .map(|_| {
                let mut bytes = vec![0u8; records_per_chunk * record_len];
                let mut read_time = Duration::default();
                let mut insert_time = Duration::default();
                loop {
                    let start = next_record.fetch_add(records_per_chunk, Ordering::Relaxed);
                    if start >= record_count {
                        break;
                    }
                    let count = records_per_chunk.min(record_count - start);
                    let chunk = &mut bytes[..count * record_len];
                    let started = Instant::now();
                    file.read_exact_at(chunk, (start * record_len) as u64)
                        .map_err(|source| SerialCollationError::Io {
                            path: path.to_path_buf(),
                            source,
                        })?;
                    read_time += started.elapsed();
                    let started = Instant::now();
                    for record in chunk.chunks_exact(record_len) {
                        map.insert_encoded(record);
                    }
                    insert_time += started.elapsed();
                }
                Ok::<_, SerialCollationError>((read_time, insert_time))
            })
            .collect::<Result<Vec<_>, SerialCollationError>>()
    })?;
    let total_read = worker_times.iter().map(|times| times.0).sum::<Duration>();
    let total_insert = worker_times.iter().map(|times| times.1).sum::<Duration>();
    *read_elapsed += total_read / worker_count as u32;
    *insert_elapsed += total_insert / worker_count as u32;
    Ok(())
}

#[inline]
fn edge_path_info_bucket<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    ranges: &[ExternalLocalUnitigRange],
    range_index: &ExternalRangeIndex,
    ranges_per_bucket: usize,
) -> Option<usize> {
    if edge.unitig_bucket != 0 {
        Some(edge.unitig_bucket as usize - 1)
    } else {
        range_index
            .find(ranges, edge.unitig_index)
            .map(|range_id| range_id / ranges_per_bucket)
    }
}

fn stitched_record_from_edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    info: PathInfo<K>,
    error_path: &Path,
) -> Result<StitchedCoordRecord, SerialCollationError> {
    let path_id = u64::try_from(info.path_id.as_u128())
        .map_err(|_| SerialCollationError::MalformedCoordBucket(error_path.to_path_buf()))?;
    let unitig_index = u32::try_from(edge.unitig_index)
        .map_err(|_| SerialCollationError::MalformedCoordBucket(error_path.to_path_buf()))?;
    Ok(StitchedCoordRecord {
        path_id,
        rank: info.rank,
        unitig_index,
        reverse: info.exit_side == Side::Front,
        is_cycle: info.is_cycle,
    })
}

#[inline(always)]
fn stitched_record_from_compact_edge_path_info<const K: usize>(
    edge: &DiscontinuityEdge<K>,
    info: CompactExpansionPathInfo,
    error_path: &Path,
) -> Result<StitchedCoordRecord, SerialCollationError> {
    let unitig_index = u32::try_from(edge.unitig_index)
        .map_err(|_| SerialCollationError::MalformedCoordBucket(error_path.to_path_buf()))?;
    Ok(StitchedCoordRecord {
        path_id: info.path_id,
        rank: info.rank(),
        unitig_index,
        reverse: info.exit_side() == Side::Front,
        is_cycle: info.is_cycle(),
    })
}

fn map_external_cpp_path_info_buckets_to_max_unitig_buckets<const K: usize>(
    inputs: &ExternalDiscontinuityInputs<K>,
    coord_dir: &Path,
    threads: usize,
    ranges_per_bucket: usize,
    expansion: RangeBucketedExpansion<K>,
    final_buckets: &mut FinalUnitigBucketWriters,
) -> Result<ExternalCppPathInfoMaterialized, SerialCollationError> {
    const DIRECT_FINAL_BATCH_RECORDS: usize = 4096;
    if coord_dir.exists() {
        fs::remove_dir_all(coord_dir).map_err(|source| SerialCollationError::Io {
            path: coord_dir.to_path_buf(),
            source,
        })?;
    }
    fs::create_dir_all(coord_dir).map_err(|source| SerialCollationError::Io {
        path: coord_dir.to_path_buf(),
        source,
    })?;

    let colored = inputs.color_runs.is_some()
        || inputs
            .local_unitig_buckets
            .as_ref()
            .is_some_and(|buckets| buckets.iter().any(|bucket| bucket.colored));
    let (max_unitig_bucket_count, mapping_threads, open_writer_limit) =
        materialized_coordinate_plan(
            open_file_limit(),
            current_open_file_count(),
            threads,
            colored,
            inputs.stats.unitig_bases,
        );
    eprintln!(
        "cuttlefish: materializing final coordinates into {max_unitig_bucket_count} bucket(s) with {mapping_threads} mapping worker(s), {open_writer_limit} open writer(s); {} local unitig base(s)",
        inputs.stats.unitig_bases
    );
    let max_unitig_bucket_mask = max_unitig_bucket_count - 1;
    let shared_writers = SharedMaterializedWriters::new(
        coord_dir,
        max_unitig_bucket_count,
        open_writer_limit,
        !colored,
        coordinate_bucket_writeback(coord_dir, max_unitig_bucket_count, open_writer_limit),
        mapping_threads,
    );
    let mut phantom_writers =
        SharedMaterializedBatch::new(&shared_writers, max_unitig_bucket_count);
    for (record, phantom) in expansion.phantom_records {
        let label = phantom_unitig_label(phantom);
        let bucket_id = stitched_coord_bucket(record.path_id, max_unitig_bucket_mask);
        phantom_writers.write_materialized_record(bucket_id, &record, &label)?;
    }
    phantom_writers.finish()?;

    let mut manifest = Vec::new();
    let mut direct_local_unitigs = 0u64;
    let path_info_manifest = expansion.record_manifest;
    if let Some(local_buckets) = inputs.local_unitig_buckets.as_ref() {
        direct_local_unitigs = map_local_unitig_buckets_to_max_unitig_buckets::<K>(
            inputs,
            local_buckets,
            path_info_manifest,
            mapping_threads,
            max_unitig_bucket_mask,
            &shared_writers,
            final_buckets,
        )?;
        let materialized = shared_writers.finish()?;
        manifest = materialized.manifest;
        manifest.sort_by(|left, right| {
            left.bucket_id
                .cmp(&right.bucket_id)
                .then_with(|| left.coord_path.cmp(&right.coord_path))
        });
        return Ok(ExternalCppPathInfoMaterialized {
            manifest,
            retained: materialized.retained,
            direct_local_unitigs,
            direct_local_unitigs_complete: true,
        });
    }
    // The external expansion hands its path-info over as files only. Map every
    // range bucket from them even when there are none: a graph without
    // discontinuity edges still has all of its local unitigs to emit, and
    // this is where they are emitted.
    if !path_info_manifest.is_empty() || expansion.records.is_empty() {
        let path_info_bucket_count = inputs.ranges.len().div_ceil(ranges_per_bucket).max(1);
        let mut groups = vec![Vec::<StitchedCoordBucketEntry>::new(); path_info_bucket_count];
        for entry in path_info_manifest {
            if entry.bucket_id >= groups.len() {
                return Err(SerialCollationError::MalformedCoordBucket(entry.path));
            }
            groups[entry.bucket_id].push(entry);
        }

        let workers = mapping_threads.max(1).min(groups.len().max(1));
        if workers == 1 || groups.len() < 2 {
            let mut writers =
                SharedMaterializedBatch::new(&shared_writers, max_unitig_bucket_count);
            for (bucket_id, group) in groups.iter().enumerate() {
                let records = read_stitched_coord_bucket_group(group)?;
                let mut emit_direct =
                    |unitig: FinalUnitigRecord| -> Result<(), SerialCollationError> {
                        if unitig.colors.is_empty() {
                            final_buckets.write_label(&unitig.label)?;
                        } else {
                            final_buckets.write_colored_label(&unitig.label, &unitig.colors)?;
                        }
                        direct_local_unitigs += 1;
                        Ok(())
                    };
                map_external_cpp_path_info_range_bucket_owned::<K, _, _>(
                    inputs,
                    max_unitig_bucket_mask,
                    ranges_per_bucket,
                    bucket_id,
                    records,
                    &mut writers,
                    &mut emit_direct,
                )?;
            }
            writers.finish()?;
        } else {
            let next_bucket = AtomicUsize::new(0);
            let next_direct_record = AtomicU64::new(final_buckets.direct_record_id_highwater + 1);
            let (tx, rx) =
                mpsc::sync_channel::<Result<EncodedFinalBatch, SerialCollationError>>(workers * 2);
            let mut first_error = None;
            std::thread::scope(|scope| {
                let mut handles = Vec::new();
                for _worker_id in 0..workers {
                    let next_bucket = &next_bucket;
                    let next_direct_record = &next_direct_record;
                    let groups = &groups;
                    let tx = tx.clone();
                    let shared_writers = &shared_writers;
                    handles.push(scope.spawn(move || {
                        let mut writers =
                            SharedMaterializedBatch::new(shared_writers, max_unitig_bucket_count);
                        let mut direct_batch = Vec::with_capacity(DIRECT_FINAL_BATCH_RECORDS);
                        let mut emit_direct =
                            |unitig: FinalUnitigRecord| -> Result<(), SerialCollationError> {
                                direct_batch.push(unitig);
                                if direct_batch.len() >= DIRECT_FINAL_BATCH_RECORDS {
                                    let batch = std::mem::take(&mut direct_batch);
                                    let first_record = next_direct_record
                                        .fetch_add(batch.len() as u64, Ordering::Relaxed);
                                    tx.send(Ok(encode_final_unitig_batch(batch, first_record)))
                                        .map_err(|_| SerialCollationError::WorkerPanic)?;
                                }
                                Ok(())
                            };

                        loop {
                            let bucket_id = next_bucket.fetch_add(1, Ordering::Relaxed);
                            let Some(group) = groups.get(bucket_id) else {
                                break;
                            };
                            let records = read_stitched_coord_bucket_group(group)?;
                            map_external_cpp_path_info_range_bucket_owned::<K, _, _>(
                                inputs,
                                max_unitig_bucket_mask,
                                ranges_per_bucket,
                                bucket_id,
                                records,
                                &mut writers,
                                &mut emit_direct,
                            )?;
                        }
                        if !direct_batch.is_empty() {
                            let first_record = next_direct_record
                                .fetch_add(direct_batch.len() as u64, Ordering::Relaxed);
                            tx.send(Ok(encode_final_unitig_batch(direct_batch, first_record)))
                                .map_err(|_| SerialCollationError::WorkerPanic)?;
                        }
                        writers.finish()
                    }));
                }
                drop(tx);

                for result in rx {
                    match result {
                        Ok(batch) if first_error.is_none() => {
                            if let Err(err) = final_buckets.write_direct_batch(
                                &batch.bytes,
                                batch.records,
                                batch.bases,
                            ) {
                                first_error = Some(err);
                            } else {
                                direct_local_unitigs += batch.records;
                            }
                        }
                        Ok(_) => {}
                        Err(err) if first_error.is_none() => first_error = Some(err),
                        Err(_) => {}
                    }
                }

                for handle in handles {
                    handle
                        .join()
                        .map_err(|_| SerialCollationError::WorkerPanic)??;
                }
                Ok::<_, SerialCollationError>(())
            })?;
            final_buckets.direct_record_id_highwater =
                next_direct_record.load(Ordering::Relaxed).saturating_sub(1);
            if let Some(err) = first_error {
                return Err(err);
            }
        }

        let materialized = shared_writers.finish()?;
        manifest = materialized.manifest;
        manifest.sort_by(|left, right| {
            left.bucket_id
                .cmp(&right.bucket_id)
                .then_with(|| left.coord_path.cmp(&right.coord_path))
        });
        return Ok(ExternalCppPathInfoMaterialized {
            manifest,
            retained: materialized.retained,
            direct_local_unitigs,
            direct_local_unitigs_complete: true,
        });
    }

    let path_info_records = expansion.records;
    let workers = threads.max(1).min(path_info_records.len().max(1));

    if workers == 1 || path_info_records.len() < 2 {
        let mut writers = MaterializedStitchedCoordShardWriters::new(
            coord_dir,
            0,
            max_unitig_bucket_count,
            !colored,
        );
        for (bucket_id, records) in path_info_records.iter().enumerate() {
            let mut emit_direct = |unitig: FinalUnitigRecord| -> Result<(), SerialCollationError> {
                if unitig.colors.is_empty() {
                    final_buckets.write_label(&unitig.label)?;
                } else {
                    final_buckets.write_colored_label(&unitig.label, &unitig.colors)?;
                }
                direct_local_unitigs += 1;
                Ok(())
            };
            map_external_cpp_path_info_range_bucket::<K, _, _>(
                inputs,
                max_unitig_bucket_mask,
                ranges_per_bucket,
                bucket_id,
                records,
                &mut writers,
                &mut emit_direct,
            )?;
        }
        manifest.extend(writers.finish()?);
    } else {
        let next_bucket = AtomicUsize::new(0);
        let (tx, rx) =
            mpsc::sync_channel::<Result<Vec<FinalUnitigRecord>, SerialCollationError>>(workers * 2);
        let mut first_error = None;
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for worker_id in 0..workers {
                let next_bucket = &next_bucket;
                let path_info_records = &path_info_records;
                let tx = tx.clone();
                handles.push(scope.spawn(move || {
                    let mut writers = MaterializedStitchedCoordShardWriters::new(
                        coord_dir,
                        worker_id,
                        max_unitig_bucket_count,
                        !colored,
                    );
                    let mut direct_batch = Vec::with_capacity(256);
                    let mut emit_direct =
                        |unitig: FinalUnitigRecord| -> Result<(), SerialCollationError> {
                            direct_batch.push(unitig);
                            if direct_batch.len() >= 256 {
                                let batch = std::mem::take(&mut direct_batch);
                                tx.send(Ok(batch))
                                    .map_err(|_| SerialCollationError::WorkerPanic)?;
                            }
                            Ok(())
                        };

                    loop {
                        let bucket_id = next_bucket.fetch_add(1, Ordering::Relaxed);
                        let Some(records) = path_info_records.get(bucket_id) else {
                            break;
                        };
                        map_external_cpp_path_info_range_bucket::<K, _, _>(
                            inputs,
                            max_unitig_bucket_mask,
                            ranges_per_bucket,
                            bucket_id,
                            records,
                            &mut writers,
                            &mut emit_direct,
                        )?;
                    }
                    if !direct_batch.is_empty() {
                        tx.send(Ok(direct_batch))
                            .map_err(|_| SerialCollationError::WorkerPanic)?;
                    }
                    writers.finish()
                }));
            }
            drop(tx);

            for result in rx {
                match result {
                    Ok(unitigs) if first_error.is_none() => {
                        for unitig in unitigs {
                            let write = if unitig.colors.is_empty() {
                                final_buckets.write_label(&unitig.label)
                            } else {
                                final_buckets.write_colored_label(&unitig.label, &unitig.colors)
                            };
                            if let Err(err) = write {
                                first_error = Some(err);
                                break;
                            }
                            direct_local_unitigs += 1;
                        }
                    }
                    Ok(_) => {}
                    Err(err) if first_error.is_none() => first_error = Some(err),
                    Err(_) => {}
                }
            }

            for handle in handles {
                manifest.extend(
                    handle
                        .join()
                        .map_err(|_| SerialCollationError::WorkerPanic)??,
                );
            }
            Ok::<_, SerialCollationError>(())
        })?;
        if let Some(err) = first_error {
            return Err(err);
        }
    }

    let materialized = shared_writers.finish()?;
    manifest.extend(materialized.manifest);
    manifest.sort_by(|left, right| {
        left.bucket_id
            .cmp(&right.bucket_id)
            .then_with(|| left.coord_path.cmp(&right.coord_path))
    });
    Ok(ExternalCppPathInfoMaterialized {
        manifest,
        retained: materialized.retained,
        direct_local_unitigs,
        direct_local_unitigs_complete: true,
    })
}

fn map_local_unitig_buckets_to_max_unitig_buckets<const K: usize>(
    inputs: &ExternalDiscontinuityInputs<K>,
    local_buckets: &[LocalUnitigBucketEntry],
    path_info_manifest: Vec<StitchedCoordBucketEntry>,
    threads: usize,
    max_unitig_bucket_mask: usize,
    shared_writers: &SharedMaterializedWriters<'_>,
    final_buckets: &mut FinalUnitigBucketWriters,
) -> Result<u64, SerialCollationError> {
    const DIRECT_FINAL_BATCH_RECORDS: usize = 4096;
    let mut groups = (0..local_buckets.len())
        .map(|_| Vec::<StitchedCoordBucketEntry>::new())
        .collect::<Vec<_>>();
    for entry in path_info_manifest {
        let Some(group) = groups.get_mut(entry.bucket_id) else {
            return Err(SerialCollationError::MalformedCoordBucket(entry.path));
        };
        group.push(entry);
    }

    let workers = threads.max(1).min(local_buckets.len().max(1));
    let next_bucket = AtomicUsize::new(0);
    let next_direct_record = AtomicU64::new(final_buckets.direct_record_id_highwater + 1);
    let (tx, rx) =
        mpsc::sync_channel::<Result<EncodedFinalBatch, SerialCollationError>>(workers * 2);
    let mut direct_local_unitigs = 0u64;
    let mut first_error = None;
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..workers {
            let tx = tx.clone();
            let next_bucket = &next_bucket;
            let next_direct_record = &next_direct_record;
            let groups = &groups;
            handles.push(scope.spawn(move || {
                let mut writers =
                    SharedMaterializedBatch::new(shared_writers, max_unitig_bucket_mask + 1);
                let mut path_info = Vec::new();
                let mut direct_batch = None::<DirectFinalBatchBuilder>;
                let mut emit_direct =
                    |label: &[u8], colors: &[UnitigColor]| -> Result<(), SerialCollationError> {
                        let batch = direct_batch.get_or_insert_with(|| {
                            let first_record = next_direct_record
                                .fetch_add(DIRECT_FINAL_BATCH_RECORDS as u64, Ordering::Relaxed);
                            DirectFinalBatchBuilder::new(first_record)
                        });
                        batch.push(label, colors);
                        if batch.records as usize >= DIRECT_FINAL_BATCH_RECORDS {
                            tx.send(Ok(direct_batch.take().expect("batch exists").finish()))
                                .map_err(|_| SerialCollationError::WorkerPanic)?;
                        }
                        Ok(())
                    };
                loop {
                    let bucket_index = next_bucket.fetch_add(1, Ordering::Relaxed);
                    let Some(bucket) = local_buckets.get(bucket_index) else {
                        break;
                    };
                    read_stitched_coord_bucket_group_dense(
                        &groups[bucket_index],
                        bucket.unitigs,
                        &bucket.unitig_path,
                        &mut path_info,
                    )?;
                    map_local_unitig_bucket::<K, _, _>(
                        inputs,
                        bucket,
                        &path_info,
                        max_unitig_bucket_mask,
                        &mut writers,
                        &mut emit_direct,
                    )?;
                }
                if let Some(direct_batch) = direct_batch {
                    tx.send(Ok(direct_batch.finish()))
                        .map_err(|_| SerialCollationError::WorkerPanic)?;
                }
                writers.finish()
            }));
        }
        drop(tx);
        for result in rx {
            match result {
                Ok(batch) if first_error.is_none() => {
                    if let Err(err) =
                        final_buckets.write_direct_batch(&batch.bytes, batch.records, batch.bases)
                    {
                        first_error = Some(err);
                    } else {
                        direct_local_unitigs += batch.records;
                    }
                }
                Ok(_) => {}
                Err(err) if first_error.is_none() => first_error = Some(err),
                Err(_) => {}
            }
        }
        for handle in handles {
            if let Err(err) = handle
                .join()
                .map_err(|_| SerialCollationError::WorkerPanic)?
                && first_error.is_none()
            {
                first_error = Some(err);
            }
        }
        Ok::<_, SerialCollationError>(())
    })?;
    final_buckets.direct_record_id_highwater =
        next_direct_record.load(Ordering::Relaxed).saturating_sub(1);
    if let Some(err) = first_error {
        return Err(err);
    }
    Ok(direct_local_unitigs)
}

fn map_local_unitig_bucket<const K: usize, F, W>(
    inputs: &ExternalDiscontinuityInputs<K>,
    bucket: &LocalUnitigBucketEntry,
    path_info_by_unitig: &[DenseLocalPathInfo],
    max_unitig_bucket_mask: usize,
    writers: &mut W,
    emit_direct: &mut F,
) -> Result<(), SerialCollationError>
where
    F: FnMut(&[u8], &[UnitigColor]) -> Result<(), SerialCollationError>,
    W: MaterializedRecordSink,
{
    let unitig_file =
        File::open(&bucket.unitig_path).map_err(|source| SerialCollationError::Io {
            path: bucket.unitig_path.clone(),
            source,
        })?;
    let label_file = File::open(&bucket.label_path).map_err(|source| SerialCollationError::Io {
        path: bucket.label_path.clone(),
        source,
    })?;
    let mut unitig_input = Lz4BlockReader::new(unitig_file);
    let mut label_input = BufReader::with_capacity(4 * 1024 * 1024, label_file);
    let mut label = Vec::new();
    let mut packed = Vec::new();
    let mut colors = Vec::new();
    let mut discard = vec![0u8; 64 * 1024];

    for (unitig_index, &dense_record) in path_info_by_unitig.iter().enumerate() {
        let unitig =
            read_discontinuity_unitig_from_reader::<K>(&mut unitig_input, &bucket.unitig_path)?;
        let has_colors = bucket.colored;
        if has_colors {
            read_unitig_color_runs(&mut unitig_input, &mut colors).map_err(|source| {
                SerialCollationError::Io {
                    path: bucket.unitig_path.clone(),
                    source,
                }
            })?;
        }
        if let Some(record) = dense_record.to_record(unitig_index) {
            read_packed_label(
                &mut label_input,
                &bucket.label_path,
                &mut packed,
                &mut label,
                unitig.label_len as usize,
            )?;
            let max_bucket = stitched_coord_bucket(record.path_id, max_unitig_bucket_mask);
            write_external_materialized_record(
                writers,
                max_bucket,
                &record,
                &label,
                has_colors.then_some(colors.as_slice()),
            )?;
        } else if unitig.left_exit().is_none() && unitig.right_exit().is_none() {
            read_packed_label(
                &mut label_input,
                &bucket.label_path,
                &mut packed,
                &mut label,
                unitig.label_len as usize,
            )?;
            let reverse = reverse_complement_is_less(&label);
            if reverse {
                let reversed_label = reverse_complement_label(&label);
                let reversed_colors = if has_colors && !colors.is_empty() {
                    reverse_color_runs(&colors, (unitig.label_len as usize - K + 1) as u32)
                } else {
                    Vec::new()
                };
                emit_direct(&reversed_label, &reversed_colors)?;
            } else {
                let direct_colors = if has_colors { colors.as_slice() } else { &[] };
                emit_direct(&label, direct_colors)?;
            }
        } else {
            read_and_discard_exact(
                &mut label_input,
                &bucket.label_path,
                &mut discard,
                crate::dna::packed_2bit_len(unitig.label_len as usize) as u64,
            )?;
        }
    }
    // Every record and label has been consumed; anything left over means the
    // bucket does not match the path-info that indexed it.
    if !block_stream_ended(&mut unitig_input, &bucket.unitig_path)? {
        return Err(SerialCollationError::MalformedCoordBucket(
            bucket.unitig_path.clone(),
        ));
    }
    let mut extra = [0u8; 1];
    let label_tail = label_input
        .read(&mut extra)
        .map_err(|source| SerialCollationError::Io {
            path: bucket.label_path.clone(),
            source,
        })?;
    if label_tail != 0 {
        return Err(SerialCollationError::MalformedCoordBucket(
            bucket.label_path.clone(),
        ));
    }
    let _ = inputs;
    Ok(())
}

/// Reads one packed local-unitig label and unpacks it into `label`.
fn read_packed_label(
    input: &mut impl Read,
    path: &Path,
    packed: &mut Vec<u8>,
    label: &mut Vec<u8>,
    len: usize,
) -> Result<(), SerialCollationError> {
    packed.resize(crate::dna::packed_2bit_len(len), 0);
    input
        .read_exact(packed)
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    label.clear();
    crate::dna::unpack_2bit_extend(label, packed, len);
    Ok(())
}

fn phantom_unitig_label<const K: usize>(endpoint: DiscontinuityEndpoint<K>) -> Vec<u8> {
    let label = endpoint.vertex.to_ascii_string().into_bytes();
    if endpoint.side == Side::Front {
        label
    } else {
        reverse_complement_label(&label)
    }
}

fn stitch_discontinuity_paths_impl<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    skip_unitigs: &[bool],
    threads: usize,
    coord_dir: Option<&Path>,
) -> Result<Vec<Vec<u8>>, SerialCollationError> {
    let endpoint_dir = coord_dir.map(|dir| dir.join("endpoints"));
    let mut endpoint_writers = endpoint_dir
        .as_deref()
        .map(|dir| StitchEndpointBucketWriters::create(dir, threads))
        .transpose()?;
    let build_started = Instant::now();
    let mut half_ends = Vec::<HalfEnd>::new();
    let mut endpoint_records = if endpoint_writers.is_none() {
        Some(Vec::<StitchEndpointRecord<K>>::new())
    } else {
        None
    };

    for (unitig_index, unitig) in inputs.unitigs.iter().enumerate() {
        if skip_unitigs.get(unitig_index).copied().unwrap_or(false) {
            continue;
        }
        if unitig.left_exit().is_none() && unitig.right_exit().is_none() {
            continue;
        }

        let (left_endpoint, right_endpoint) = endpoints_by_label_end(unitig);
        let left_node = half_ends.len();
        half_ends.push(HalfEnd {
            unitig_index: u32::try_from(unitig_index).expect("unitig index exceeds u32"),
        });
        if let Some(endpoint) = left_endpoint {
            let record = StitchEndpointRecord {
                vertex: endpoint.vertex,
                side: endpoint.side,
                node: stitch_node(left_node),
            };
            if let Some(writers) = &mut endpoint_writers {
                writers.write_record(&record)?;
            } else {
                endpoint_records
                    .as_mut()
                    .expect("in-memory endpoint records are enabled")
                    .push(record);
            }
        }
        let right_node = half_ends.len();
        half_ends.push(HalfEnd {
            unitig_index: u32::try_from(unitig_index).expect("unitig index exceeds u32"),
        });
        if let Some(endpoint) = right_endpoint {
            let record = StitchEndpointRecord {
                vertex: endpoint.vertex,
                side: endpoint.side,
                node: stitch_node(right_node),
            };
            if let Some(writers) = &mut endpoint_writers {
                writers.write_record(&record)?;
            } else {
                endpoint_records
                    .as_mut()
                    .expect("in-memory endpoint records are enabled")
                    .push(record);
            }
        }
    }
    let half_end_elapsed = build_started.elapsed();

    let mut join_neighbor = vec![STITCH_NO_NODE; half_ends.len()];

    let endpoint_sort_started = Instant::now();
    let endpoint_manifest = endpoint_writers
        .map(StitchEndpointBucketWriters::finish)
        .transpose()?;
    let mut endpoint_records = endpoint_records.unwrap_or_default();
    if endpoint_manifest.is_none() {
        endpoint_records.sort_unstable_by_key(|record| record.vertex.as_u128());
    }
    let endpoint_sort_elapsed = endpoint_sort_started.elapsed();
    let endpoint_join_started = Instant::now();
    if let Some(manifest) = &endpoint_manifest {
        join_neighbors_from_endpoint_buckets::<K>(manifest, &mut join_neighbor, threads)?;
    } else {
        join_neighbors_from_sorted_endpoints(&endpoint_records, &mut join_neighbor);
    }
    let endpoint_join_elapsed = endpoint_join_started.elapsed();
    drop(endpoint_records);
    trim_process_allocations();

    let component_started = Instant::now();
    let component_starts = stitch_component_starts_from_neighbors(&half_ends, &join_neighbor);
    let component_elapsed = component_started.elapsed();
    let walk_started = Instant::now();
    let mut unitigs = if let Some(coord_dir) = coord_dir {
        let manifest = write_stitched_coord_buckets(
            coord_dir,
            threads,
            &half_ends,
            &join_neighbor,
            &component_starts,
        )?;
        reduce_stitched_coord_bucket_files::<K>(inputs, &manifest, threads)?
    } else {
        stitch_simple_components_labels_with_threads(
            inputs,
            &half_ends,
            &join_neighbor,
            &component_starts,
            threads,
        )
    };
    let walk_elapsed = walk_started.elapsed();

    let sort_started = Instant::now();
    unitigs = bucketed_maximal_unitig_reduce(unitigs, threads);
    let sort_elapsed = sort_started.elapsed();
    eprintln!(
        "cuttlefish: stitch detail: half-ends {:.3}s, endpoint sort {:.3}s, endpoint join {:.3}s, components {:.3}s, component walk {:.3}s, bucket reduce {:.3}s",
        half_end_elapsed.as_secs_f64(),
        endpoint_sort_elapsed.as_secs_f64(),
        endpoint_join_elapsed.as_secs_f64(),
        component_elapsed.as_secs_f64(),
        walk_elapsed.as_secs_f64(),
        sort_elapsed.as_secs_f64()
    );
    Ok(unitigs)
}

fn join_neighbors_from_endpoint_buckets<const K: usize>(
    manifest: &[StitchEndpointBucketEntry],
    join_neighbor: &mut [u32],
    threads: usize,
) -> Result<(), SerialCollationError> {
    let workers = threads.max(1).min(manifest.len().max(1));
    if workers == 1 || manifest.len() < 2 {
        for entry in manifest {
            let mut records = read_stitch_endpoint_bucket::<K>(entry)?;
            records.sort_unstable_by_key(|record| record.vertex.as_u128());
            join_neighbors_from_sorted_endpoint_assignments(&records, join_neighbor);
        }
        return Ok(());
    }

    let next_entry = AtomicUsize::new(0);
    let join_writer = JoinNeighborWriter::new(join_neighbor);
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..workers {
            let next_entry = &next_entry;
            let join_writer = &join_writer;
            handles.push(scope.spawn(move || {
                loop {
                    let entry_idx = next_entry.fetch_add(1, Ordering::Relaxed);
                    let Some(entry) = manifest.get(entry_idx) else {
                        break;
                    };
                    let mut records = read_stitch_endpoint_bucket::<K>(entry)?;
                    records.sort_unstable_by_key(|record| record.vertex.as_u128());
                    join_writer.write_sorted_endpoint_assignments(&records);
                }
                Ok::<_, SerialCollationError>(())
            }));
        }

        for handle in handles {
            handle
                .join()
                .map_err(|_| SerialCollationError::WorkerPanic)??;
        }
        Ok::<_, SerialCollationError>(())
    })
}

struct JoinNeighborWriter {
    ptr: *mut u32,
    len: usize,
}

// Endpoint buckets are partitioned by vertex, so each stitch node's join slot is
// assigned by at most one worker. The wrapper lets workers fill those disjoint
// slots without materializing a second global assignment vector.
unsafe impl Sync for JoinNeighborWriter {}

impl JoinNeighborWriter {
    fn new(join_neighbor: &mut [u32]) -> Self {
        Self {
            ptr: join_neighbor.as_mut_ptr(),
            len: join_neighbor.len(),
        }
    }

    fn write_sorted_endpoint_assignments<const K: usize>(
        &self,
        endpoint_records: &[StitchEndpointRecord<K>],
    ) {
        let mut start = 0;
        while start < endpoint_records.len() {
            let vertex = endpoint_records[start].vertex;
            let mut end = start + 1;
            while end < endpoint_records.len() && endpoint_records[end].vertex == vertex {
                end += 1;
            }

            let mut ends = StitchVertexEnds::default();
            for record in &endpoint_records[start..end] {
                ends.push(record.side, record.node);
            }
            if ends.front_len == 1 && ends.back_len == 1 {
                self.write(ends.fronts[0], ends.backs[0]);
                self.write(ends.backs[0], ends.fronts[0]);
            } else if ends.total_len == 2 {
                self.write(ends.nodes[0], ends.nodes[1]);
                self.write(ends.nodes[1], ends.nodes[0]);
            }
            start = end;
        }
    }

    fn write(&self, node: u32, neighbor: u32) {
        let index = stitch_node_index(node);
        debug_assert!(index < self.len);
        if index < self.len {
            unsafe {
                *self.ptr.add(index) = neighbor;
            }
        }
    }
}

fn read_stitch_endpoint_bucket<const K: usize>(
    entry: &StitchEndpointBucketEntry,
) -> Result<Vec<StitchEndpointRecord<K>>, SerialCollationError> {
    let file = File::open(&entry.path).map_err(|source| SerialCollationError::Io {
        path: entry.path.clone(),
        source,
    })?;
    let mut input = BufReader::with_capacity(1024 * 1024, file);
    let mut records = Vec::with_capacity(entry.records as usize);
    let mut vertex_bytes = [0u8; 16];
    let mut side_byte = [0u8; 1];
    let mut node_bytes = [0u8; 4];
    for _ in 0..entry.records {
        input
            .read_exact(&mut vertex_bytes)
            .and_then(|_| input.read_exact(&mut side_byte))
            .and_then(|_| input.read_exact(&mut node_bytes))
            .map_err(|source| SerialCollationError::Io {
                path: entry.path.clone(),
                source,
            })?;
        let side = match side_byte[0] {
            0 => Side::Front,
            1 => Side::Back,
            _ => {
                return Err(SerialCollationError::MalformedCoordBucket(
                    entry.path.clone(),
                ));
            }
        };
        records.push(StitchEndpointRecord {
            vertex: Kmer::from_bits(u128::from_le_bytes(vertex_bytes)),
            side,
            node: u32::from_le_bytes(node_bytes),
        });
    }

    let mut trailing = [0u8; 1];
    if input
        .read(&mut trailing)
        .map_err(|source| SerialCollationError::Io {
            path: entry.path.clone(),
            source,
        })?
        != 0
    {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.path.clone(),
        ));
    }

    Ok(records)
}

fn join_neighbors_from_sorted_endpoints<const K: usize>(
    endpoint_records: &[StitchEndpointRecord<K>],
    join_neighbor: &mut [u32],
) {
    join_neighbors_from_sorted_endpoint_assignments(endpoint_records, join_neighbor);
}

fn join_neighbors_from_sorted_endpoint_assignments<const K: usize>(
    endpoint_records: &[StitchEndpointRecord<K>],
    join_neighbor: &mut [u32],
) {
    let mut start = 0;
    while start < endpoint_records.len() {
        let vertex = endpoint_records[start].vertex;
        let mut end = start + 1;
        while end < endpoint_records.len() && endpoint_records[end].vertex == vertex {
            end += 1;
        }

        let mut ends = StitchVertexEnds::default();
        for record in &endpoint_records[start..end] {
            ends.push(record.side, record.node);
        }
        if ends.front_len == 1 && ends.back_len == 1 {
            join_neighbor[stitch_node_index(ends.fronts[0])] = ends.backs[0];
            join_neighbor[stitch_node_index(ends.backs[0])] = ends.fronts[0];
        } else if ends.total_len == 2 {
            join_neighbor[stitch_node_index(ends.nodes[0])] = ends.nodes[1];
            join_neighbor[stitch_node_index(ends.nodes[1])] = ends.nodes[0];
        }
        start = end;
    }
}

fn stitch_component_starts_from_neighbors(
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
) -> Vec<usize> {
    debug_assert_eq!(half_ends.len(), join_neighbor.len());
    debug_assert_eq!(half_ends.len() % 2, 0);
    let mut visited = vec![0u8; half_ends.len().div_ceil(2)];
    let mut starts = Vec::new();

    for node in 0..join_neighbor.len() {
        if join_neighbor[node] != STITCH_NO_NODE {
            continue;
        }
        let unitig_pair = node >> 1;
        if visited[unitig_pair] != 0 {
            continue;
        }
        mark_neighbor_component(join_neighbor, node, &mut visited);
        starts.push(node);
    }

    for node in (0..join_neighbor.len()).step_by(2) {
        let unitig_pair = node >> 1;
        if visited[unitig_pair] != 0 {
            continue;
        }
        mark_neighbor_component(join_neighbor, node, &mut visited);
        starts.push(node);
    }

    starts
}

fn mark_neighbor_component(join_neighbor: &[u32], start: usize, visited: &mut [u8]) {
    let mut current = start;
    loop {
        let unitig_pair = current >> 1;
        if visited[unitig_pair] != 0 {
            break;
        }
        visited[unitig_pair] = 1;

        let other = current ^ 1;
        let next = join_neighbor[other];
        if next == STITCH_NO_NODE || stitch_node_index(next) == start {
            break;
        }
        current = stitch_node_index(next);
    }
}

fn stitch_simple_components_labels_with_threads<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
    starts: &[usize],
    threads: usize,
) -> Vec<Vec<u8>> {
    let workers = threads.max(1).min(starts.len().max(1));
    if workers == 1 || starts.len() < 1024 {
        let mut unitigs = Vec::new();
        for &start in starts {
            if let Some(label) =
                walk_simple_stitched_component_label(inputs, half_ends, join_neighbor, start)
            {
                unitigs.push(label);
            }
        }
        return unitigs;
    }

    let chunk_size = starts.len().div_ceil(workers);
    let worker_unitigs = std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for chunk in starts.chunks(chunk_size) {
            handles.push(scope.spawn(move || {
                let mut unitigs = Vec::new();
                for &start in chunk {
                    if let Some(label) = walk_simple_stitched_component_label(
                        inputs,
                        half_ends,
                        join_neighbor,
                        start,
                    ) {
                        unitigs.push(label);
                    }
                }
                unitigs
            }));
        }

        let mut worker_unitigs = Vec::new();
        for handle in handles {
            worker_unitigs.push(handle.join().expect("stitch label worker panicked"));
        }
        worker_unitigs
    });

    let total = worker_unitigs.iter().map(Vec::len).sum();
    let mut unitigs = Vec::with_capacity(total);
    for mut worker in worker_unitigs {
        unitigs.append(&mut worker);
    }
    unitigs
}

fn walk_simple_stitched_component_label<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
    start: usize,
) -> Option<Vec<u8>> {
    let mut current = start;
    let mut label = Vec::new();
    let mut is_cycle = false;

    loop {
        let unitig = &inputs.unitigs[half_ends[current].unitig_index()];
        let unitig_label = unitig.label(inputs);
        let reverse = reverse_for_stitch_node(current);
        let mut append_reverse = reverse;
        if !label.is_empty() && !labels_overlap_oriented_fast::<K>(&label, unitig_label, reverse) {
            let alternate = oriented_label(unitig_label, !reverse);
            if labels_overlap::<K>(&label, &alternate) {
                append_reverse = !reverse;
            }
        }
        append_or_init_oriented_fast::<K>(&mut label, unitig_label, append_reverse);

        let other = current ^ 1;
        let next = join_neighbor[other];
        if next == STITCH_NO_NODE {
            break;
        }
        if stitch_node_index(next) == start {
            is_cycle = true;
            break;
        }
        current = stitch_node_index(next);
    }

    if label.len() < K {
        None
    } else if is_cycle {
        Some(normalize_stitched_cycle::<K>(&label))
    } else {
        Some(canonical_label(label))
    }
}

fn write_stitched_coord_buckets(
    coord_dir: &Path,
    threads: usize,
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
    starts: &[usize],
) -> Result<Vec<StitchedCoordBucketEntry>, SerialCollationError> {
    if coord_dir.exists() {
        fs::remove_dir_all(coord_dir).map_err(|source| SerialCollationError::Io {
            path: coord_dir.to_path_buf(),
            source,
        })?;
    }
    fs::create_dir_all(coord_dir).map_err(|source| SerialCollationError::Io {
        path: coord_dir.to_path_buf(),
        source,
    })?;

    let bucket_count = stitched_coord_bucket_count(threads);
    let bucket_mask = bucket_count - 1;
    let workers = threads.max(1).min(starts.len().max(1));

    let mut manifest = if workers == 1 || starts.len() < 1024 {
        write_neighbor_stitched_coord_shards(
            coord_dir,
            0,
            bucket_count,
            bucket_mask,
            half_ends,
            join_neighbor,
            starts,
            0,
        )?
    } else {
        let chunk_size = starts.len().div_ceil(workers);
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for (chunk_index, chunk) in starts.chunks(chunk_size).enumerate() {
                let base_path_id = (chunk_index * chunk_size) as u64;
                handles.push(scope.spawn(move || {
                    write_neighbor_stitched_coord_shards(
                        coord_dir,
                        chunk_index,
                        bucket_count,
                        bucket_mask,
                        half_ends,
                        join_neighbor,
                        chunk,
                        base_path_id,
                    )
                }));
            }

            let mut manifest = Vec::new();
            for handle in handles {
                manifest.extend(
                    handle
                        .join()
                        .map_err(|_| SerialCollationError::WorkerPanic)??,
                );
            }
            Ok::<_, SerialCollationError>(manifest)
        })?
    };
    manifest.sort_by(|left, right| {
        left.bucket_id
            .cmp(&right.bucket_id)
            .then_with(|| left.path.cmp(&right.path))
    });

    Ok(manifest)
}

#[allow(clippy::too_many_arguments)]
fn write_neighbor_stitched_coord_shards(
    coord_dir: &Path,
    worker_id: usize,
    bucket_count: usize,
    bucket_mask: usize,
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
    starts: &[usize],
    base_path_id: u64,
) -> Result<Vec<StitchedCoordBucketEntry>, SerialCollationError> {
    let mut writers = StitchedCoordShardWriters::new(coord_dir, worker_id, bucket_count);
    let mut records = Vec::new();
    for (offset, &start) in starts.iter().enumerate() {
        records.clear();
        let path_id = base_path_id + offset as u64;
        walk_simple_stitched_component_coords(
            half_ends,
            join_neighbor,
            start,
            path_id,
            &mut records,
        );
        writers.write_path_records(stitched_coord_bucket(path_id, bucket_mask), &records)?;
    }
    writers.finish()
}

fn ranges_per_path_info_bucket(range_count: usize, workers: usize) -> usize {
    let target_buckets = range_count.div_ceil(STITCH_PATH_INFO_BUCKET_TARGET).max(1);
    // Range-bucket writers are shared across workers, so the descriptor limit
    // applies to the global bucket set rather than independently per worker.
    // Dividing it by worker count produced multi-gigabyte sort batches at
    // HumGut scale.
    let _ = workers;
    let bucket_count = target_buckets.clamp(1, MAX_OPEN_STITCH_PATH_INFO_WRITERS);
    range_count.div_ceil(bucket_count).max(1)
}

struct ExternalRangeIndex {
    page_starts: Vec<usize>,
}

impl ExternalRangeIndex {
    const PAGE_SHIFT: usize = 16;

    fn new(ranges: &[ExternalLocalUnitigRange]) -> Self {
        let unitigs = ranges
            .last()
            .map_or(0, |range| range.start_unitig + range.unitigs);
        let page_count = unitigs.div_ceil(1 << Self::PAGE_SHIFT);
        let mut page_starts = Vec::with_capacity(page_count);
        let mut range_id = 0;
        for page in 0..page_count {
            let unitig = page << Self::PAGE_SHIFT;
            while range_id + 1 < ranges.len() && ranges[range_id + 1].start_unitig <= unitig {
                range_id += 1;
            }
            page_starts.push(range_id);
        }
        Self { page_starts }
    }

    #[inline(always)]
    fn find(&self, ranges: &[ExternalLocalUnitigRange], unitig_index: usize) -> Option<usize> {
        let mut range_id = *self.page_starts.get(unitig_index >> Self::PAGE_SHIFT)?;
        while range_id + 1 < ranges.len() && ranges[range_id + 1].start_unitig <= unitig_index {
            range_id += 1;
        }
        let range = ranges.get(range_id)?;
        (unitig_index < range.start_unitig + range.unitigs).then_some(range_id)
    }
}

fn map_external_cpp_path_info_range_bucket<const K: usize, F, W>(
    inputs: &ExternalDiscontinuityInputs<K>,
    bucket_mask: usize,
    ranges_per_bucket: usize,
    path_info_bucket_id: usize,
    path_info_records: &[StitchedCoordRecord],
    writers: &mut W,
    emit_direct_local: &mut F,
) -> Result<(), SerialCollationError>
where
    F: FnMut(FinalUnitigRecord) -> Result<(), SerialCollationError>,
    W: MaterializedRecordSink,
{
    map_external_cpp_path_info_range_bucket_owned(
        inputs,
        bucket_mask,
        ranges_per_bucket,
        path_info_bucket_id,
        path_info_records.to_vec(),
        writers,
        emit_direct_local,
    )
}

fn map_external_cpp_path_info_range_bucket_owned<const K: usize, F, W>(
    inputs: &ExternalDiscontinuityInputs<K>,
    bucket_mask: usize,
    ranges_per_bucket: usize,
    path_info_bucket_id: usize,
    mut path_info: Vec<StitchedCoordRecord>,
    writers: &mut W,
    emit_direct_local: &mut F,
) -> Result<(), SerialCollationError>
where
    F: FnMut(FinalUnitigRecord) -> Result<(), SerialCollationError>,
    W: MaterializedRecordSink,
{
    let range_start = path_info_bucket_id
        .checked_mul(ranges_per_bucket)
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(inputs.unitig_path.clone()))?;
    let range_end = (range_start + ranges_per_bucket).min(inputs.ranges.len());
    let Some(first_range) = inputs.ranges.get(range_start) else {
        if path_info.is_empty() {
            return Ok(());
        }
        return Err(SerialCollationError::MalformedCoordBucket(
            inputs.unitig_path.clone(),
        ));
    };
    let last_range = inputs
        .ranges
        .get(range_end.saturating_sub(1))
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(inputs.unitig_path.clone()))?;
    let start_unitig = first_range.start_unitig;
    let end_unitig = last_range.start_unitig + last_range.unitigs;
    let unitig_span = end_unitig
        .checked_sub(start_unitig)
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(inputs.unitig_path.clone()))?;

    path_info.sort_unstable_by_key(|record| record.unitig_index);
    for pair in path_info.windows(2) {
        if pair[0].unitig_index == pair[1].unitig_index {
            return Err(SerialCollationError::MalformedCoordBucket(
                inputs.unitig_path.clone(),
            ));
        }
    }
    for record in &path_info {
        let unitig_index = record.unitig_index as usize;
        if unitig_index < start_unitig || unitig_index >= end_unitig {
            return Err(SerialCollationError::MalformedCoordBucket(
                inputs.unitig_path.clone(),
            ));
        }
    }

    let unitig_file =
        File::open(&inputs.unitig_path).map_err(|source| SerialCollationError::Io {
            path: inputs.unitig_path.clone(),
            source,
        })?;
    let mut unitig_input = BufReader::with_capacity(1024 * 1024, unitig_file);
    unitig_input
        .seek(SeekFrom::Start(
            (start_unitig * EXTERNAL_UNITIG_RECORD_LEN) as u64,
        ))
        .map_err(|source| SerialCollationError::Io {
            path: inputs.unitig_path.clone(),
            source,
        })?;
    let label_file = File::open(&inputs.label_path).map_err(|source| SerialCollationError::Io {
        path: inputs.label_path.clone(),
        source,
    })?;
    let mut label_input = BufReader::with_capacity(1024 * 1024, label_file);
    label_input
        .seek(SeekFrom::Start(first_range.label_start))
        .map_err(|source| SerialCollationError::Io {
            path: inputs.label_path.clone(),
            source,
        })?;
    let mut label = Vec::new();
    let mut discard = vec![0u8; 64 * 1024];
    let mut record_idx = 0usize;
    let mut color_reader = inputs
        .color_runs
        .as_ref()
        .map(|sidecar| sidecar.reader_at(first_range.color_start))
        .transpose()?;
    let mut colors = Vec::new();
    let mut current_range = range_start;

    for unitig_index in start_unitig..end_unitig {
        if inputs
            .ranges
            .get(current_range)
            .is_some_and(|range| range.start_unitig == unitig_index)
        {
            let range = &inputs.ranges[current_range];
            label_input
                .seek(SeekFrom::Start(range.label_start))
                .map_err(|source| SerialCollationError::Io {
                    path: inputs.label_path.clone(),
                    source,
                })?;
            color_reader = inputs
                .color_runs
                .as_ref()
                .map(|sidecar| sidecar.reader_at(range.color_start))
                .transpose()?;
            current_range += 1;
        }
        let unitig: DiscontinuityUnitig<K> =
            read_discontinuity_unitig_from_reader(&mut unitig_input, &inputs.unitig_path)?;
        let has_colors = if let Some(reader) = color_reader.as_mut() {
            reader.read_next_into(&mut colors)?;
            true
        } else {
            false
        };
        let record = path_info
            .get(record_idx)
            .filter(|record| record.unitig_index as usize == unitig_index);
        if let Some(record) = record {
            label.resize(unitig.label_len as usize, 0);
            label_input
                .read_exact(&mut label)
                .map_err(|source| SerialCollationError::Io {
                    path: inputs.label_path.clone(),
                    source,
                })?;
            let bucket_id = stitched_coord_bucket(record.path_id, bucket_mask);
            write_external_materialized_record(
                writers,
                bucket_id,
                record,
                &label,
                has_colors.then_some(colors.as_slice()),
            )?;
            record_idx += 1;
        } else if unitig.left_exit().is_none() && unitig.right_exit().is_none() {
            label.resize(unitig.label_len as usize, 0);
            label_input
                .read_exact(&mut label)
                .map_err(|source| SerialCollationError::Io {
                    path: inputs.label_path.clone(),
                    source,
                })?;
            let reverse = reverse_complement_is_less(&label);
            let label = if reverse {
                reverse_complement_label(&label)
            } else {
                label.clone()
            };
            let mut direct_colors = if has_colors {
                std::mem::take(&mut colors)
            } else {
                Vec::new()
            };
            if reverse {
                reverse_color_runs_in_place(
                    &mut direct_colors,
                    (unitig.label_len as usize - K + 1) as u32,
                );
            }
            emit_direct_local(FinalUnitigRecord {
                label,
                colors: direct_colors,
            })?;
        } else {
            read_and_discard_exact(
                &mut label_input,
                &inputs.label_path,
                &mut discard,
                unitig.label_len as u64,
            )?;
        }
    }
    if record_idx != path_info.len() {
        return Err(SerialCollationError::MalformedCoordBucket(
            inputs.unitig_path.clone(),
        ));
    }
    debug_assert_eq!(unitig_span, end_unitig - start_unitig);
    Ok(())
}

fn write_external_materialized_record<W: MaterializedRecordSink>(
    writers: &mut W,
    bucket_id: usize,
    record: &StitchedCoordRecord,
    label: &[u8],
    colors: Option<&[UnitigColor]>,
) -> Result<(), SerialCollationError> {
    if let Some(colors) = colors {
        writers.write_materialized_colored_record(bucket_id, record, label, colors)
    } else {
        writers.write_materialized_record(bucket_id, record, label)
    }
}

fn read_and_discard_exact(
    input: &mut BufReader<File>,
    path: &Path,
    scratch: &mut [u8],
    mut len: u64,
) -> Result<(), SerialCollationError> {
    while len != 0 {
        let chunk_len = scratch.len().min(len as usize);
        input
            .read_exact(&mut scratch[..chunk_len])
            .map_err(|source| SerialCollationError::Io {
                path: path.to_path_buf(),
                source,
            })?;
        len -= chunk_len as u64;
    }
    Ok(())
}

struct MaterializedStitchedCoordShardWriters<'a> {
    coord_dir: &'a Path,
    worker_id: usize,
    narrow: bool,
    writers: Vec<Option<MaterializedStitchedCoordShardWriter>>,
    open_writers: usize,
}

trait MaterializedRecordSink {
    fn write_materialized_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
    ) -> Result<(), SerialCollationError>;

    fn write_materialized_colored_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError>;
}

impl MaterializedRecordSink for MaterializedStitchedCoordShardWriters<'_> {
    fn write_materialized_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
    ) -> Result<(), SerialCollationError> {
        MaterializedStitchedCoordShardWriters::write_materialized_record(
            self, bucket_id, record, label,
        )
    }

    fn write_materialized_colored_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        self.ensure_writer(bucket_id)?;
        self.writers[bucket_id]
            .as_mut()
            .expect("bucket writer was just created")
            .write_colored_record(record, label, colors)
    }
}

struct SharedMaterializedWriters<'a> {
    /// Early writeback of the writers' streams. Declared first, so a drop
    /// stops it before the writers' files close.
    writeback: Option<Writeback>,
    coord_dir: &'a Path,
    /// Write uncolored shards with the narrow record layout.
    narrow: bool,
    writers: Vec<Mutex<Option<MaterializedStitchedCoordShardWriter>>>,
    retained: Vec<Mutex<Vec<PendingMaterializedBucket>>>,
    open_cache: Mutex<OpenMaterializedWriterCache>,
    /// Threads that finish the writers.
    finish_workers: usize,
}

struct OpenMaterializedWriterCache {
    open: usize,
    limit: usize,
    eviction_cursor: usize,
}

/// Plans the maximal-unitig coordinate fanout, mapping workers, and the number
/// of shard writers that may be open at once.
///
/// Bucket count and descriptor use are deliberately decoupled. Cuttlefish uses
/// 1024 max-unitig buckets, and shrinking that fanout makes every bucket larger,
/// which raises reduce-phase memory. Writers are instead opened lazily and
/// evicted by [`OpenMaterializedWriterCache`], so the fanout can be preserved
/// while only `open_writers` descriptors are live. The fanout is reduced only
/// when even a minimal open set cannot coexist with the mapping workers.
fn materialized_coordinate_plan(
    file_limit: usize,
    open_files: usize,
    threads: usize,
    colored: bool,
    unitig_bases: u64,
) -> (usize, usize, usize) {
    let threads = threads.max(1);
    let writer_files = if colored { 3 } else { 2 };
    // Reducing the fanout is preferable to evicting writers. A mapping worker
    // scatters every batch across all buckets, so a writer cache smaller than the
    // bucket count thrashes: on the colored 10,000-genome workload at 256
    // threads, keeping 1024 buckets with 147 open writers took 52.6 s, while
    // reducing to 128 fully-open buckets took 39.7 s. Fewer, larger buckets also
    // used less memory here (19.5 GB versus 22.5 GB), because the reducer sizes
    // its per-worker workspaces from the largest bucket.
    let mut buckets = coordinate_bucket_target(threads, unitig_bases);
    loop {
        let writer_descriptors = buckets.saturating_mul(writer_files);
        let mapping_workers = file_limit
            .saturating_sub(open_files.saturating_add(writer_descriptors))
            .checked_div(2)
            .unwrap_or(0)
            .min(threads);
        if mapping_workers == threads || buckets == 1 {
            return (buckets, mapping_workers.max(1), buckets);
        }
        buckets /= 2;
    }
}

/// Returns the maximal-unitig coordinate fanout to attempt before descriptor
/// adaptation. `CF3_RS_MCOORD_BUCKETS` overrides it for measurement.
///
/// Two opposing costs decide this. A wide fanout costs per-bucket staging and a
/// writer in every mapping worker, which favours fewer buckets at high worker
/// counts. But the reducer sizes its per-worker workspaces from the *largest
/// bucket*, so halving the fanout doubles that workspace in every worker, which
/// favours more buckets as the graph grows.
///
/// The second effect dominates at scale, and it is a function of bucket size
/// rather than thread count. On the colored 10,000-genome workload at 256
/// threads, 256 buckets was 6.2% faster and used 21% less memory than 1024. On
/// 149,998 genomes the same reduction cost 33% *more* memory (74.9 GB against
/// 50.3 GB) for no time difference at all. The fanout is therefore narrowed only
/// while buckets stay small, and widened back as the graph grows.
fn coordinate_bucket_target(threads: usize, unitig_bases: u64) -> usize {
    if let Some(buckets) = std::env::var("CF3_RS_MCOORD_BUCKETS")
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|value| value.is_power_of_two())
    {
        return buckets;
    }
    if threads < HIGH_THREAD_COORD_BUCKET_THRESHOLD {
        return DEFAULT_MAX_UNITIG_COORD_BUCKETS;
    }
    // Keep the narrow fanout only while each bucket stays under the target size;
    // otherwise fall back to Cuttlefish's 1024 so reduce workspaces stay small.
    let narrow_bucket_bases = unitig_bases / HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS as u64;
    if narrow_bucket_bases <= MAX_NARROW_COORD_BUCKET_BASES {
        HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS
    } else {
        DEFAULT_MAX_UNITIG_COORD_BUCKETS
    }
}

/// Local-unitig buckets owned privately by each contraction worker.
///
/// The map phase builds a dense path-info array with one 16-byte entry per local
/// unitig *in the bucket it is processing*, and holds one such array per worker.
/// With one bucket per worker that total is `local_unitigs * 16` regardless of
/// thread count — 18.2 GB on 149,998 Salmonella assemblies, which produce
/// 1,136,040,479 local unitigs. Giving each worker several private buckets
/// divides that by the oversubscription factor while keeping bucket ownership
/// worker-exclusive, so the writer mutexes stay uncontended.
const LOCAL_UNITIG_BUCKETS_PER_WORKER: usize = 8;
/// Ceiling on total local-unitig buckets.
///
/// Each bucket owns two files, so the oversubscription that is nearly free at 64
/// workers costs measurable time at 256. Capping the total keeps most of the
/// memory saving without the file churn: on 149,998 assemblies at 256 threads,
/// 2048 buckets cost 3.3% wall time against 1024.
const MAX_LOCAL_UNITIG_BUCKETS: usize = 1024;

fn local_unitig_bucket_plan(file_limit: usize, open_files: usize, workers: usize) -> usize {
    if workers <= 1 {
        return 0;
    }
    // A contraction worker holds one weak-super-kmer reader and can transiently
    // open one blocked-edge append file. A local bucket owns two output files.
    let concurrent_worker_files = workers.saturating_mul(2);
    let affordable =
        file_limit.saturating_sub(open_files.saturating_add(concurrent_worker_files)) / 2;
    // Keep whole per-worker groups so ownership stays exclusive; fall back to one
    // bucket per worker, and then to fewer, when descriptors are scarce.
    let per_worker =
        (MAX_LOCAL_UNITIG_BUCKETS / workers.max(1)).clamp(1, LOCAL_UNITIG_BUCKETS_PER_WORKER);
    let desired = workers.saturating_mul(per_worker);
    if affordable >= desired {
        return desired;
    }
    let per_worker = (affordable / workers.max(1)).max(1);
    affordable.min(workers.saturating_mul(per_worker))
}

#[derive(Default)]
struct PendingMaterializedBucket {
    records: Vec<LoadedMaterializedStitchedCoordRecord>,
    labels: Vec<u8>,
    colors: Vec<UnitigColor>,
}

impl<'a> SharedMaterializedWriters<'a> {
    /// `writeback` is kept only if every writer can stay open: an evicted
    /// writer's descriptor could be reused while its ranges wait in the queue.
    fn new(
        coord_dir: &'a Path,
        bucket_count: usize,
        open_limit: usize,
        narrow: bool,
        writeback: Option<Writeback>,
        finish_workers: usize,
    ) -> Self {
        let limit = open_limit.clamp(1, bucket_count.max(1));
        Self {
            writeback: writeback.filter(|_| limit >= bucket_count),
            coord_dir,
            narrow,
            writers: (0..bucket_count).map(|_| Mutex::new(None)).collect(),
            retained: (0..bucket_count).map(|_| Mutex::new(Vec::new())).collect(),
            open_cache: Mutex::new(OpenMaterializedWriterCache {
                open: 0,
                limit,
                eviction_cursor: 0,
            }),
            finish_workers: finish_workers.max(1),
        }
    }

    fn ensure_writer_open(
        &self,
        bucket_id: usize,
        writer: &mut Option<MaterializedStitchedCoordShardWriter>,
    ) -> Result<(), SerialCollationError> {
        if writer.as_ref().is_some_and(|writer| writer.is_open()) {
            return Ok(());
        }
        loop {
            let mut cache = self
                .open_cache
                .lock()
                .map_err(|_| SerialCollationError::WorkerPanic)?;
            if cache.open < cache.limit {
                if let Some(writer) = writer.as_mut() {
                    writer.ensure_open()?;
                } else {
                    *writer = Some(MaterializedStitchedCoordShardWriter::create_with_layout(
                        self.coord_dir,
                        0,
                        bucket_id,
                        self.narrow,
                    )?);
                }
                cache.open += 1;
                return Ok(());
            }

            let start = cache.eviction_cursor;
            let mut evicted = false;
            for offset in 0..self.writers.len() {
                let candidate_id = (start + offset) % self.writers.len();
                if candidate_id == bucket_id {
                    continue;
                }
                let Ok(mut candidate) = self.writers[candidate_id].try_lock() else {
                    continue;
                };
                if let Some(candidate) = candidate.as_mut()
                    && candidate.is_open()
                {
                    candidate.flush_and_close()?;
                    cache.open -= 1;
                    cache.eviction_cursor = (candidate_id + 1) % self.writers.len();
                    evicted = true;
                    break;
                }
            }
            drop(cache);
            if !evicted {
                std::thread::yield_now();
            }
        }
    }

    fn retain_batch(
        &self,
        bucket_id: usize,
        batch: &mut PendingMaterializedBucket,
    ) -> Result<(), SerialCollationError> {
        if batch.records.is_empty() {
            return Ok(());
        }
        self.retained[bucket_id]
            .lock()
            .map_err(|_| SerialCollationError::WorkerPanic)?
            .push(std::mem::take(batch));
        Ok(())
    }

    fn write_batch(
        &self,
        bucket_id: usize,
        batch: &mut PendingMaterializedBucket,
    ) -> Result<(), SerialCollationError> {
        if batch.records.is_empty() {
            return Ok(());
        }
        let mut writer = self.writers[bucket_id]
            .lock()
            .map_err(|_| SerialCollationError::WorkerPanic)?;
        self.ensure_writer_open(bucket_id, &mut writer)?;
        let writer = writer.as_mut().expect("global writer was just created");
        writer.write_pending_batch(batch)?;
        if let Some(writeback) = &self.writeback {
            writer.take_written_ranges(MATERIALIZED_WRITEBACK_RANGE, |range| {
                writeback.queue(range);
            });
        }
        Ok(())
    }

    fn finish(self) -> Result<MaterializedStitchedCoordBuckets, SerialCollationError> {
        self.finish_reporting().map(|(buckets, _)| buckets)
    }

    /// [`Self::finish`], also returning what early writeback did, if it ran.
    fn finish_reporting(
        self,
    ) -> Result<(MaterializedStitchedCoordBuckets, Option<WritebackStats>), SerialCollationError>
    {
        let Self {
            writeback,
            writers,
            retained,
            finish_workers,
            ..
        } = self;
        // The closes below end the descriptors that queued ranges name.
        let writeback = writeback.map(Writeback::finish);
        let writers = writers
            .into_iter()
            .map(|writer| {
                writer
                    .into_inner()
                    .map_err(|_| SerialCollationError::WorkerPanic)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let buckets = writers.iter().flatten().count();
        let workers = finish_workers.min(buckets).max(1);
        let finish_started = Instant::now();
        let manifest = finish_materialized_shard_writers(writers, workers)?;
        eprintln!(
            "cuttlefish: path-info map wrote out and closed its {buckets} coordinate bucket(s) on {workers} thread(s) in {:.3}s",
            finish_started.elapsed().as_secs_f64()
        );
        if let Some(stats) = writeback {
            eprintln!(
                "cuttlefish: coordinate-bucket writeback started for {} range(s), {:.1} MB, while mapping; waited {:.3}s to keep within the window; {} range(s), {:.1} MB, left to the closes; {} call(s) refused",
                stats.started,
                stats.started_bytes as f64 / 1e6,
                stats.waited.as_secs_f64(),
                stats.left,
                stats.left_bytes as f64 / 1e6,
                stats.errors
            );
        }
        let retained = retained
            .into_iter()
            .map(|bucket| {
                bucket
                    .into_inner()
                    .map_err(|_| SerialCollationError::WorkerPanic)
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok((
            MaterializedStitchedCoordBuckets { manifest, retained },
            writeback,
        ))
    }
}

struct MaterializedStitchedCoordBuckets {
    manifest: Vec<MaterializedStitchedCoordBucketEntry>,
    retained: Vec<Vec<PendingMaterializedBucket>>,
}

/// Starts early writeback for the map's coordinate buckets where it is
/// chosen, and says so. Not when some writers must be evicted: see
/// [`SharedMaterializedWriters::new`].
fn coordinate_bucket_writeback(
    coord_dir: &Path,
    buckets: usize,
    open_writers: usize,
) -> Option<Writeback> {
    let reason = writeback::coordinate_choice_for(coord_dir)?;
    if open_writers < buckets {
        eprintln!(
            "cuttlefish: path-info map leaves its coordinate buckets to their closes: only {open_writers} of their {buckets} writers can stay open ({reason})"
        );
        return None;
    }
    let started = Writeback::start(MATERIALIZED_WRITEBACK_WINDOW)?;
    eprintln!(
        "cuttlefish: path-info map starts writing its coordinate buckets back as it writes them, at most {} MiB in flight: {reason}",
        MATERIALIZED_WRITEBACK_WINDOW >> 20
    );
    Some(started)
}

/// Finishes the writers on `workers` threads: on NFS each close waits for its
/// file's writes to reach the server. The manifest keeps the writers' order.
fn finish_materialized_shard_writers(
    writers: Vec<Option<MaterializedStitchedCoordShardWriter>>,
    workers: usize,
) -> Result<Vec<MaterializedStitchedCoordBucketEntry>, SerialCollationError> {
    let slots = writers.into_iter().map(Mutex::new).collect::<Vec<_>>();
    let next = AtomicUsize::new(0);
    let finished = std::thread::scope(|scope| {
        let handles = (0..workers.max(1))
            .map(|_| {
                scope.spawn(|| {
                    let mut finished = Vec::new();
                    loop {
                        let index = next.fetch_add(1, Ordering::Relaxed);
                        let Some(slot) = slots.get(index) else {
                            break;
                        };
                        let writer = slot
                            .lock()
                            .map_err(|_| SerialCollationError::WorkerPanic)?
                            .take();
                        if let Some(writer) = writer {
                            finished.push((index, writer.finish()?));
                        }
                    }
                    Ok::<_, SerialCollationError>(finished)
                })
            })
            .collect::<Vec<_>>();
        handles
            .into_iter()
            .map(|handle| {
                handle
                    .join()
                    .map_err(|_| SerialCollationError::WorkerPanic)
                    .and_then(|finished| finished)
            })
            .collect::<Result<Vec<_>, _>>()
    })?;
    let mut finished = finished.into_iter().flatten().collect::<Vec<_>>();
    finished.sort_unstable_by_key(|&(index, _)| index);
    Ok(finished.into_iter().map(|(_, entry)| entry).collect())
}

struct SharedMaterializedBatch<'a, 'b> {
    shared: &'a SharedMaterializedWriters<'b>,
    buckets: Vec<PendingMaterializedBucket>,
}

impl<'a, 'b> SharedMaterializedBatch<'a, 'b> {
    // Match C++ Unitig_Coord_Bucket_Concurrent: keep worker-local collation
    // tails small so the 1024-way map does not retain gigabytes before reduce.
    const FLUSH_BYTES: usize = 8 * 1024;

    fn new(shared: &'a SharedMaterializedWriters<'b>, bucket_count: usize) -> Self {
        Self {
            shared,
            buckets: (0..bucket_count)
                .map(|_| PendingMaterializedBucket::default())
                .collect(),
        }
    }

    fn finish(mut self) -> Result<(), SerialCollationError> {
        for bucket_id in 0..self.buckets.len() {
            self.shared
                .retain_batch(bucket_id, &mut self.buckets[bucket_id])?;
        }
        Ok(())
    }

    fn finish_bucket(&mut self, bucket_id: usize) -> Result<(), SerialCollationError> {
        self.shared
            .write_batch(bucket_id, &mut self.buckets[bucket_id])?;
        Ok(())
    }

    #[inline]
    fn uncolored_bucket_ready(bucket: &PendingMaterializedBucket) -> bool {
        // Labels are packed 4 bases per byte; the threshold keeps counting
        // bases so a flush carries as many records as it did in ASCII.
        bucket.records.len() >= Self::FLUSH_BYTES / STITCH_COORD_RECORD_LEN as usize
            && bucket.labels.len() * 4 >= Self::FLUSH_BYTES
    }

    /// A colored batch is written once any of its three streams fills.
    /// Waiting for all three let labels and coordinates grow far past
    /// `FLUSH_BYTES` while the sparse color stream caught up, across every
    /// worker's 1024 batches; the unflushed tails are then carried into the
    /// reduce as retained memory.
    #[inline]
    fn colored_bucket_ready(bucket: &PendingMaterializedBucket) -> bool {
        bucket.records.len() >= Self::FLUSH_BYTES / STITCH_COORD_RECORD_LEN as usize
            || bucket.labels.len() * 4 >= Self::FLUSH_BYTES
            || bucket.colors.len() * std::mem::size_of::<UnitigColor>() >= Self::FLUSH_BYTES
    }
}

impl MaterializedRecordSink for SharedMaterializedBatch<'_, '_> {
    fn write_materialized_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
    ) -> Result<(), SerialCollationError> {
        let bucket = &mut self.buckets[bucket_id];
        let label_offset = u32::try_from(bucket.labels.len()).map_err(|_| {
            SerialCollationError::MalformedCoordBucket(self.shared.coord_dir.to_path_buf())
        })?;
        let materialized = LoadedMaterializedStitchedCoordRecord::new(
            record.path_id,
            record.rank,
            label_offset,
            label.len() as u32,
            record.reverse,
            record.is_cycle,
            u32::MAX,
            0,
        )
        .ok_or_else(|| path_rank_error(self.shared.coord_dir, record.rank))?;
        crate::dna::pack_2bit_extend(&mut bucket.labels, label);
        bucket.records.push(materialized);
        if Self::uncolored_bucket_ready(bucket) {
            self.shared
                .write_batch(bucket_id, &mut self.buckets[bucket_id])?;
        }
        Ok(())
    }

    fn write_materialized_colored_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        let color_count = u32::try_from(colors.len()).map_err(|_| {
            SerialCollationError::MalformedCoordBucket(self.shared.coord_dir.to_path_buf())
        })?;
        let bucket = &mut self.buckets[bucket_id];
        let label_offset = u32::try_from(bucket.labels.len()).map_err(|_| {
            SerialCollationError::MalformedCoordBucket(self.shared.coord_dir.to_path_buf())
        })?;
        let color_start = bucket.colors.len() as u32;
        let materialized = LoadedMaterializedStitchedCoordRecord::new(
            record.path_id,
            record.rank,
            label_offset,
            label.len() as u32,
            record.reverse,
            record.is_cycle,
            color_start,
            color_count,
        )
        .ok_or_else(|| path_rank_error(self.shared.coord_dir, record.rank))?;
        crate::dna::pack_2bit_extend(&mut bucket.labels, label);
        bucket.colors.extend_from_slice(colors);
        bucket.records.push(materialized);
        if Self::colored_bucket_ready(bucket) {
            self.finish_bucket(bucket_id)?;
        }
        Ok(())
    }
}

impl<'a> MaterializedStitchedCoordShardWriters<'a> {
    fn new(coord_dir: &'a Path, worker_id: usize, bucket_count: usize, narrow: bool) -> Self {
        let mut writers = Vec::with_capacity(bucket_count);
        writers.resize_with(bucket_count, || None);
        Self {
            coord_dir,
            worker_id,
            narrow,
            writers,
            open_writers: 0,
        }
    }

    fn ensure_writer(&mut self, bucket_id: usize) -> Result<(), SerialCollationError> {
        if self.writers[bucket_id].is_none() {
            self.evict_writer_if_needed(bucket_id)?;
            self.writers[bucket_id] =
                Some(MaterializedStitchedCoordShardWriter::create_with_layout(
                    self.coord_dir,
                    self.worker_id,
                    bucket_id,
                    self.narrow,
                )?);
            self.open_writers += 1;
        } else if self
            .writers
            .get(bucket_id)
            .and_then(Option::as_ref)
            .is_some_and(|writer| !writer.is_open())
        {
            self.evict_writer_if_needed(bucket_id)?;
            self.writers[bucket_id]
                .as_mut()
                .expect("checked that writer exists")
                .ensure_open()?;
            self.open_writers += 1;
        }
        Ok(())
    }

    fn evict_writer_if_needed(
        &mut self,
        requested_bucket_id: usize,
    ) -> Result<(), SerialCollationError> {
        if self.open_writers < MAX_OPEN_MATERIALIZED_STITCH_WRITERS_PER_SHARD {
            return Ok(());
        }
        let evict_bucket_id = self
            .writers
            .iter()
            .enumerate()
            .find_map(|(bucket_id, writer)| {
                (bucket_id != requested_bucket_id
                    && writer
                        .as_ref()
                        .is_some_and(MaterializedStitchedCoordShardWriter::is_open))
                .then_some(bucket_id)
            })
            .unwrap_or(requested_bucket_id);
        if let Some(writer) = self.writers[evict_bucket_id].as_mut()
            && writer.is_open()
        {
            writer.flush_and_close()?;
            self.open_writers -= 1;
        }
        Ok(())
    }

    fn write_materialized_record(
        &mut self,
        bucket_id: usize,
        record: &StitchedCoordRecord,
        label: &[u8],
    ) -> Result<(), SerialCollationError> {
        self.ensure_writer(bucket_id)?;
        self.writers[bucket_id]
            .as_mut()
            .expect("bucket writer was just created")
            .write_record(record, label)
    }

    fn finish(self) -> Result<Vec<MaterializedStitchedCoordBucketEntry>, SerialCollationError> {
        let mut manifest = Vec::new();
        for writer in self.writers.into_iter().flatten() {
            manifest.push(writer.finish()?);
        }
        Ok(manifest)
    }
}

struct MaterializedStitchedCoordShardWriter {
    bucket_id: usize,
    coord_path: PathBuf,
    label_path: PathBuf,
    color_path: PathBuf,
    /// Records after the raw 32-byte header, lz4-blocked.
    coord_out: Option<Lz4BlockWriter<CountedFile>>,
    label_out: Option<BufWriter<CountedFile>>,
    /// Color runs, lz4-blocked.
    color_out: Option<Lz4BlockWriter<CountedFile>>,
    record_buffer: Vec<u8>,
    records: u64,
    /// Bytes of packed labels written so far (`pack_2bit_extend`); record
    /// offsets are byte offsets into the `.mlabel` stream.
    label_bytes: u64,
    color_runs: u64,
    packed: Vec<u8>,
    /// Drop the unused color fields from each record on disk.
    narrow: bool,
    narrow_buffer: Vec<u8>,
}

/// A file that a materialized shard writer fills front to back. It counts the
/// bytes handed to it, so the writer can name each stretch it has written for
/// early writeback.
struct CountedFile {
    file: File,
    /// Offset just past the last byte written.
    written: u64,
    /// Offset up to which stretches were handed on.
    handed_on: u64,
}

impl CountedFile {
    /// A file whose next byte goes at `offset`.
    fn at(file: File, offset: u64) -> Self {
        Self {
            file,
            written: offset,
            handed_on: offset,
        }
    }

    /// The stretch written since the last one taken, once it is at least
    /// `min_len` bytes long.
    fn take_written(&mut self, min_len: u64) -> Option<WrittenRange> {
        let len = self.written - self.handed_on;
        if len == 0 || len < min_len {
            return None;
        }
        let range = WrittenRange {
            fd: self.file.as_raw_fd(),
            offset: self.handed_on,
            len,
        };
        self.handed_on = self.written;
        Some(range)
    }
}

impl Write for CountedFile {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        let written = self.file.write(bytes)?;
        self.written += written as u64;
        Ok(written)
    }

    fn write_vectored(&mut self, bytes: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let written = self.file.write_vectored(bytes)?;
        self.written += written as u64;
        Ok(written)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.file.flush()
    }
}

/// Opens a shard stream to write after what it holds, creating it if asked.
/// Not to append: `finish` writes the coordinate header's counts in place,
/// and Linux ignores a positioned write's offset in a file opened to append.
fn open_shard_stream_at_end(
    path: &Path,
    create: bool,
) -> Result<CountedFile, SerialCollationError> {
    let mut file = OpenOptions::new()
        .write(true)
        .create(create)
        .truncate(false)
        .open(path)
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    let end = file
        .seek(SeekFrom::End(0))
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    Ok(CountedFile::at(file, end))
}

#[inline]
fn unitig_colors_as_bytes(colors: &[UnitigColor]) -> &[u8] {
    // UnitigColor is repr(transparent) over u64; materialized buckets use the
    // same native little-endian private layout as their coordinate records.
    unsafe {
        std::slice::from_raw_parts(colors.as_ptr().cast::<u8>(), std::mem::size_of_val(colors))
    }
}

impl MaterializedStitchedCoordShardWriter {
    #[cfg(test)]
    fn create(
        coord_dir: &Path,
        worker_id: usize,
        bucket_id: usize,
    ) -> Result<Self, SerialCollationError> {
        Self::create_with_layout(coord_dir, worker_id, bucket_id, false)
    }

    fn create_with_layout(
        coord_dir: &Path,
        worker_id: usize,
        bucket_id: usize,
        narrow: bool,
    ) -> Result<Self, SerialCollationError> {
        let coord_path = coord_dir.join(format!("{bucket_id:05}.{worker_id:03}.mcoord"));
        let label_path = coord_dir.join(format!("{bucket_id:05}.{worker_id:03}.mlabel"));
        let color_path = coord_dir.join(format!("{bucket_id:05}.{worker_id:03}.mcolor"));
        let coord_file = File::create(&coord_path).map_err(|source| SerialCollationError::Io {
            path: coord_path.clone(),
            source,
        })?;
        let label_file = File::create(&label_path).map_err(|source| SerialCollationError::Io {
            path: label_path.clone(),
            source,
        })?;
        // The header stays raw, so `finish` can fill in its counts in place;
        // the records after it are lz4-blocked.
        let mut header = [0u8; STITCH_COORD_HEADER_LEN as usize];
        header[..8].copy_from_slice(if narrow {
            MATERIALIZED_STITCH_COORD_NARROW_MAGIC
        } else {
            MATERIALIZED_STITCH_COORD_MAGIC
        });
        header[8..16].copy_from_slice(&(bucket_id as u64).to_le_bytes());
        let mut coord_file = coord_file;
        coord_file
            .write_all(&header)
            .map_err(|source| SerialCollationError::Io {
                path: coord_path.clone(),
                source,
            })?;
        let coord_out = Lz4BlockWriter::with_block_bytes(
            CountedFile::at(coord_file, STITCH_COORD_HEADER_LEN),
            materialized_shard_block_bytes(),
        );
        Ok(Self {
            bucket_id,
            coord_path,
            label_path,
            color_path,
            coord_out: Some(coord_out),
            label_out: Some(BufWriter::with_capacity(
                materialized_shard_stream_buffer(),
                CountedFile::at(label_file, 0),
            )),
            color_out: None,
            record_buffer: Vec::with_capacity(materialized_shard_stream_buffer()),
            packed: Vec::new(),
            records: 0,
            label_bytes: 0,
            color_runs: 0,
            narrow,
            narrow_buffer: Vec::new(),
        })
    }

    fn is_open(&self) -> bool {
        self.coord_out.is_some() || self.label_out.is_some() || self.color_out.is_some()
    }

    fn ensure_open(&mut self) -> Result<(), SerialCollationError> {
        if self.coord_out.is_none() {
            self.coord_out = Some(Lz4BlockWriter::with_block_bytes(
                open_shard_stream_at_end(&self.coord_path, false)?,
                materialized_shard_block_bytes(),
            ));
        }
        if self.label_out.is_none() {
            self.label_out = Some(BufWriter::with_capacity(
                materialized_shard_stream_buffer(),
                open_shard_stream_at_end(&self.label_path, false)?,
            ));
        }
        if self.color_runs != 0 && self.color_out.is_none() {
            self.open_color_stream(false)?;
        }
        Ok(())
    }

    fn open_color_stream(&mut self, create: bool) -> Result<(), SerialCollationError> {
        self.color_out = Some(Lz4BlockWriter::with_block_bytes(
            open_shard_stream_at_end(&self.color_path, create)?,
            materialized_shard_block_bytes(),
        ));
        Ok(())
    }

    /// Hands `queue` each open stream's stretch written since the last call,
    /// once it is at least `min_len` bytes long.
    fn take_written_ranges(&mut self, min_len: u64, mut queue: impl FnMut(WrittenRange)) {
        let coord = self
            .coord_out
            .as_mut()
            .and_then(|out| out.get_mut().take_written(min_len));
        let label = self
            .label_out
            .as_mut()
            .and_then(|out| out.get_mut().take_written(min_len));
        let color = self
            .color_out
            .as_mut()
            .and_then(|out| out.get_mut().take_written(min_len));
        for range in [coord, label, color].into_iter().flatten() {
            queue(range);
        }
    }

    fn write_record(
        &mut self,
        record: &StitchedCoordRecord,
        label: &[u8],
    ) -> Result<(), SerialCollationError> {
        self.write_record_with_color_index(record, label, u32::MAX, 0)
    }

    fn write_record_with_color_index(
        &mut self,
        record: &StitchedCoordRecord,
        label: &[u8],
        color_index: u32,
        color_count: u32,
    ) -> Result<(), SerialCollationError> {
        let label_len = u32::try_from(label.len())
            .map_err(|_| SerialCollationError::MalformedCoordBucket(self.coord_path.clone()))?;
        self.packed.clear();
        crate::dna::pack_2bit_extend(&mut self.packed, label);
        let label_bytes = checked_materialized_label_bytes(
            self.label_bytes,
            self.packed.len() as u64,
            &self.label_path,
        )?;
        self.record_buffer
            .extend_from_slice(&encoded_materialized_stitched_coord_record(
                MaterializedStitchedCoordRecord {
                    path_id: record.path_id,
                    rank: record.rank,
                    label_offset: self.label_bytes,
                    label_len,
                    reverse: record.reverse,
                    is_cycle: record.is_cycle,
                    color_index,
                    color_count,
                },
                &self.label_path,
            )?);
        if self.record_buffer.len() >= materialized_shard_stream_buffer() {
            self.flush_record_buffer()?;
        }
        self.label_out
            .as_mut()
            .expect("label writer is open")
            .write_all(&self.packed)
            .map_err(|source| SerialCollationError::Io {
                path: self.label_path.clone(),
                source,
            })?;
        self.records += 1;
        self.label_bytes = label_bytes;
        Ok(())
    }

    fn write_colored_record(
        &mut self,
        record: &StitchedCoordRecord,
        label: &[u8],
        colors: &[UnitigColor],
    ) -> Result<(), SerialCollationError> {
        let count = u32::try_from(colors.len())
            .map_err(|_| SerialCollationError::MalformedCoordBucket(self.color_path.clone()))?;
        if self.color_out.is_none() {
            self.open_color_stream(true)?;
        }
        let color_out = self
            .color_out
            .as_mut()
            .expect("color writer was just created");
        color_out
            .write_all(unitig_colors_as_bytes(colors))
            .map_err(|source| SerialCollationError::Io {
                path: self.color_path.clone(),
                source,
            })?;
        let color_index = u32::try_from(self.color_runs)
            .map_err(|_| SerialCollationError::MalformedCoordBucket(self.color_path.clone()))?;
        if color_index >= 0x3fff_ffff {
            return Err(SerialCollationError::MalformedCoordBucket(
                self.color_path.clone(),
            ));
        }
        self.color_runs += u64::from(count);
        self.write_record_with_color_index(record, label, color_index, count)
    }

    fn write_pending_batch(
        &mut self,
        batch: &mut PendingMaterializedBucket,
    ) -> Result<(), SerialCollationError> {
        let label_bytes = checked_materialized_label_bytes(
            self.label_bytes,
            batch.labels.len() as u64,
            &self.label_path,
        )?;
        let color_base = u32::try_from(self.color_runs)
            .map_err(|_| SerialCollationError::MalformedCoordBucket(self.color_path.clone()))?;
        for pending in &mut batch.records {
            let color_index = if pending.color_start == u32::MAX {
                u32::MAX
            } else {
                color_base.checked_add(pending.color_start).ok_or_else(|| {
                    SerialCollationError::MalformedCoordBucket(self.color_path.clone())
                })?
            };
            if color_index != u32::MAX && color_index >= 0x3fff_ffff {
                return Err(SerialCollationError::MalformedCoordBucket(
                    self.color_path.clone(),
                ));
            }
            pending.rebase_label_offset(self.label_bytes, &self.label_path)?;
            pending.color_start = color_index;
        }
        // Pending records already have the native private-format layout and
        // validated narrow rank/length/count fields. Rebase them in place and
        // copy once per batch instead of expanding and re-encoding each record.
        // SAFETY: repr(C), no padding (24 bytes), and all fields initialized.
        let coord_bytes = unsafe {
            std::slice::from_raw_parts(
                batch.records.as_ptr().cast::<u8>(),
                std::mem::size_of_val(batch.records.as_slice()),
            )
        };
        self.record_buffer.extend_from_slice(coord_bytes);

        self.label_out
            .as_mut()
            .expect("label writer is open")
            .write_all(&batch.labels)
            .map_err(|source| SerialCollationError::Io {
                path: self.label_path.clone(),
                source,
            })?;
        if !batch.colors.is_empty() {
            if self.color_out.is_none() {
                self.open_color_stream(true)?;
            }
            let color_out = self
                .color_out
                .as_mut()
                .expect("color writer was just created");
            color_out
                .write_all(unitig_colors_as_bytes(&batch.colors))
                .map_err(|source| SerialCollationError::Io {
                    path: self.color_path.clone(),
                    source,
                })?;
        }
        self.records += batch.records.len() as u64;
        self.label_bytes = label_bytes;
        self.color_runs += batch.colors.len() as u64;
        batch.records.clear();
        batch.labels.clear();
        batch.colors.clear();
        if self.record_buffer.len() >= materialized_shard_stream_buffer() {
            self.flush_record_buffer()?;
        }
        Ok(())
    }

    fn flush_record_buffer(&mut self) -> Result<(), SerialCollationError> {
        if self.record_buffer.is_empty() {
            return Ok(());
        }
        let bytes = if self.narrow {
            narrow_materialized_coord_records(&self.record_buffer, &mut self.narrow_buffer);
            &self.narrow_buffer
        } else {
            &self.record_buffer
        };
        self.coord_out
            .as_mut()
            .expect("coord writer is open")
            .write_blocks(bytes)
            .map_err(|source| SerialCollationError::Io {
                path: self.coord_path.clone(),
                source,
            })?;
        self.record_buffer.clear();
        Ok(())
    }

    fn flush_and_close(&mut self) -> Result<(), SerialCollationError> {
        self.flush_record_buffer()?;
        if let Some(mut coord_out) = self.coord_out.take() {
            coord_out
                .flush()
                .map_err(|source| SerialCollationError::Io {
                    path: self.coord_path.clone(),
                    source,
                })?;
        }
        if let Some(mut label_out) = self.label_out.take() {
            label_out
                .flush()
                .map_err(|source| SerialCollationError::Io {
                    path: self.label_path.clone(),
                    source,
                })?;
        }
        if let Some(mut color_out) = self.color_out.take() {
            color_out
                .flush()
                .map_err(|source| SerialCollationError::Io {
                    path: self.color_path.clone(),
                    source,
                })?;
        }
        Ok(())
    }

    fn finish(mut self) -> Result<MaterializedStitchedCoordBucketEntry, SerialCollationError> {
        self.flush_record_buffer()?;
        let mut counts = [0u8; 16];
        counts[..8].copy_from_slice(&self.records.to_le_bytes());
        counts[8..].copy_from_slice(&self.label_bytes.to_le_bytes());
        // The header's counts go in through the open handle, so the file is
        // closed once. A writer evicted earlier opens it again for them.
        let counted = match self.coord_out.take() {
            Some(mut coord_out) => coord_out
                .flush()
                .and_then(|()| coord_out.get_ref().file.write_all_at(&counts, 16)),
            None => OpenOptions::new()
                .write(true)
                .open(&self.coord_path)
                .and_then(|file| file.write_all_at(&counts, 16)),
        };
        counted.map_err(|source| SerialCollationError::Io {
            path: self.coord_path.clone(),
            source,
        })?;
        self.flush_and_close()?;
        Ok(MaterializedStitchedCoordBucketEntry {
            bucket_id: self.bucket_id,
            records: self.records,
            label_bytes: self.label_bytes,
            coord_path: self.coord_path,
            label_path: self.label_path,
            color_path: (self.color_runs != 0).then_some(self.color_path),
            color_runs: self.color_runs,
        })
    }
}

/// Returns the record capacity of one (worker, bucket) staging buffer.
///
/// Every worker can touch every bucket, so a fixed
/// [`EDGE_PATH_INFO_WORKER_BUFFER`] per pair scales as
/// `workers * buckets * 128 KiB` — several gigabytes at high worker counts and
/// wide fanout. The per-pair size is instead derived from a total staging
/// budget, and never exceeds the original fixed size.
/// `CF3_RS_STITCH_STAGING_BYTES` overrides the budget for measurement.
fn stitched_coord_worker_buffer_records(bucket_count: usize, workers: usize) -> usize {
    const DEFAULT_STAGING_BUDGET: usize = 2 * 1024 * 1024 * 1024;
    const MIN_BUFFER_BYTES: usize = 8 * 1024;
    let budget = std::env::var("CF3_RS_STITCH_STAGING_BYTES")
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|value| *value > 0)
        .unwrap_or(DEFAULT_STAGING_BUDGET);
    let pairs = bucket_count.max(1).saturating_mul(workers.max(1) + 1);
    let bytes = (budget / pairs).clamp(MIN_BUFFER_BYTES, EDGE_PATH_INFO_WORKER_BUFFER);
    bytes
        .div_ceil(std::mem::size_of::<StitchedCoordRecord>())
        .max(1)
}

struct StitchedCoordShardWriters<'a> {
    coord_dir: &'a Path,
    worker_id: usize,
    writers: Vec<Option<StitchedCoordShardWriter>>,
}

/// Debug-build occupancy token: claims an `AtomicBool`, asserting it was
/// free, and releases it on drop.
#[cfg(debug_assertions)]
struct SlotOccupancy<'a>(&'a std::sync::atomic::AtomicBool);

#[cfg(debug_assertions)]
impl<'a> SlotOccupancy<'a> {
    fn claim(flag: &'a std::sync::atomic::AtomicBool) -> Self {
        assert!(
            !flag.swap(true, Ordering::Acquire),
            "worker buffer slot claimed by two threads at once",
        );
        Self(flag)
    }
}

#[cfg(debug_assertions)]
impl Drop for SlotOccupancy<'_> {
    fn drop(&mut self) {
        self.0.store(false, Ordering::Release);
    }
}

struct ConcurrentStitchedCoordWriters<'a> {
    /// Starts the writeback of what the writers write, if asked to. Declared
    /// before `writers`, so a drop stops its thread before the files close.
    writeback: Option<Writeback>,
    coord_dir: &'a Path,
    writers: Vec<Mutex<Option<StitchedCoordShardWriter>>>,
    worker_buffers: Vec<UnsafeCell<Vec<Option<Vec<StitchedCoordRecord>>>>>,
    /// Records held per (worker, bucket) pair before flushing.
    worker_buffer_capacity: usize,
    /// Debug-only occupancy tokens proving the exclusivity the `Sync` impl
    /// asserts: a slot claimed twice concurrently -- two non-pool callers on
    /// the serial slot, or a foreign rayon pool aliasing the expansion pool's
    /// index space -- aborts a debug build at the aliasing site instead of
    /// corrupting a buffer.
    #[cfg(debug_assertions)]
    slot_busy: Vec<std::sync::atomic::AtomicBool>,
}

// A Rayon worker exclusively accesses the buffer at its worker index. The final
// slot is used by the serial expansion work, and finish runs after the pool joins.
unsafe impl Sync for ConcurrentStitchedCoordWriters<'_> {}

impl<'a> ConcurrentStitchedCoordWriters<'a> {
    fn new(
        coord_dir: &'a Path,
        bucket_count: usize,
        workers: usize,
        writeback: Option<Writeback>,
    ) -> Self {
        Self {
            writeback,
            coord_dir,
            writers: (0..bucket_count).map(|_| Mutex::new(None)).collect(),
            worker_buffers: (0..workers.max(1) + 1)
                .map(|_| {
                    let mut buckets = Vec::with_capacity(bucket_count);
                    buckets.resize_with(bucket_count, || None);
                    UnsafeCell::new(buckets)
                })
                .collect(),
            worker_buffer_capacity: stitched_coord_worker_buffer_records(bucket_count, workers),
            #[cfg(debug_assertions)]
            slot_busy: (0..workers.max(1) + 1)
                .map(|_| std::sync::atomic::AtomicBool::new(false))
                .collect(),
        }
    }

    fn flush_records(
        &self,
        bucket_id: usize,
        records: &[StitchedCoordRecord],
    ) -> Result<(), SerialCollationError> {
        let mut writer = self.writers[bucket_id]
            .lock()
            .map_err(|_| SerialCollationError::WorkerPanic)?;
        if writer.is_none() {
            *writer = Some(StitchedCoordShardWriter::create(
                self.coord_dir,
                0,
                bucket_id,
            )?);
        }
        let writer = writer.as_mut().expect("bucket writer was just created");
        let written_before = writer.written;
        for &record in records {
            writer.write_record(record)?;
        }
        // Only once a record buffer has gone to the file: the first range
        // then carries the header with it.
        if let Some(writeback) = &self.writeback
            && writer.written != written_before
            && let Some(range) = writer.take_written_range()?
        {
            writeback.queue(range);
        }
        Ok(())
    }

    fn write_path_records(
        &self,
        bucket_id: usize,
        records: &[StitchedCoordRecord],
    ) -> Result<(), SerialCollationError> {
        if records.is_empty() {
            return Ok(());
        }
        let serial_slot = self.worker_buffers.len() - 1;
        let worker_id = rayon::current_thread_index()
            .filter(|&worker_id| worker_id < serial_slot)
            .unwrap_or(serial_slot);
        // SAFETY: each Rayon worker has a unique index in the expansion pool,
        // and non-pool calls are serial and use the dedicated final slot. The
        // debug occupancy token turns a violation of either clause into an
        // assertion at the aliasing site.
        #[cfg(debug_assertions)]
        let _slot_token = SlotOccupancy::claim(&self.slot_busy[worker_id]);
        let buckets = unsafe { &mut *self.worker_buffers[worker_id].get() };
        let capacity = self.worker_buffer_capacity;
        let buffer = buckets[bucket_id].get_or_insert_with(|| Vec::with_capacity(capacity));
        let mut remaining = records;
        while !remaining.is_empty() {
            let take = (capacity - buffer.len()).min(remaining.len());
            buffer.extend_from_slice(&remaining[..take]);
            remaining = &remaining[take..];
            if buffer.len() == capacity {
                self.flush_records(bucket_id, buffer)?;
                buffer.clear();
            }
        }
        Ok(())
    }

    /// Writes what the workers still hold and closes every file. Stops the
    /// writeback thread first, since the closes end its descriptors, and
    /// returns what it did.
    fn finish(
        self,
        pool: &ThreadPool,
    ) -> Result<(Vec<StitchedCoordBucketEntry>, Option<WritebackStats>), SerialCollationError> {
        let writeback = self.writeback.map(Writeback::finish);
        let bucket_count = self.writers.len();
        let mut pending_by_bucket = (0..bucket_count)
            .map(|_| Vec::<Vec<StitchedCoordRecord>>::new())
            .collect::<Vec<_>>();
        for worker in self.worker_buffers {
            for (bucket_id, records) in worker.into_inner().into_iter().enumerate() {
                if let Some(records) = records
                    && !records.is_empty()
                {
                    pending_by_bucket[bucket_id].push(records);
                }
            }
        }
        let writers = self
            .writers
            .into_iter()
            .map(|writer| {
                writer
                    .into_inner()
                    .map_err(|_| SerialCollationError::WorkerPanic)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let coord_dir = self.coord_dir;
        let entries = pool.install(|| {
            writers
                .into_par_iter()
                .zip(pending_by_bucket.into_par_iter())
                .enumerate()
                .map(|(bucket_id, (writer, pending))| {
                    if writer.is_none() && pending.is_empty() {
                        return Ok(None);
                    }
                    let mut writer = match writer {
                        Some(writer) => writer,
                        None => StitchedCoordShardWriter::create(coord_dir, 0, bucket_id)?,
                    };
                    for records in pending {
                        for record in records {
                            writer.write_record(record)?;
                        }
                    }
                    writer.finish().map(Some)
                })
                .collect::<Result<Vec<_>, SerialCollationError>>()
        })?;
        Ok((entries.into_iter().flatten().collect(), writeback))
    }
}

impl<'a> StitchedCoordShardWriters<'a> {
    fn new(coord_dir: &'a Path, worker_id: usize, bucket_count: usize) -> Self {
        let mut writers = Vec::with_capacity(bucket_count);
        writers.resize_with(bucket_count, || None);
        Self {
            coord_dir,
            worker_id,
            writers,
        }
    }

    fn write_path_records(
        &mut self,
        bucket_id: usize,
        records: &[StitchedCoordRecord],
    ) -> Result<(), SerialCollationError> {
        if records.is_empty() {
            return Ok(());
        }
        if self.writers[bucket_id].is_none() {
            self.writers[bucket_id] = Some(StitchedCoordShardWriter::create(
                self.coord_dir,
                self.worker_id,
                bucket_id,
            )?);
        }
        let writer = self.writers[bucket_id]
            .as_mut()
            .expect("bucket writer was just created");
        for &record in records {
            writer.write_record(record)?;
        }
        Ok(())
    }

    fn finish(self) -> Result<Vec<StitchedCoordBucketEntry>, SerialCollationError> {
        let mut manifest = Vec::new();
        for writer in self.writers.into_iter().flatten() {
            manifest.push(writer.finish()?);
        }
        Ok(manifest)
    }
}

struct StitchedCoordShardWriter {
    bucket_id: usize,
    path: PathBuf,
    out: BufWriter<File>,
    record_buffer: Vec<u8>,
    records: u64,
    /// Bytes handed to `out`: the header, then each flushed record buffer.
    written: u64,
    /// Bytes [`Self::take_written_range`] has already handed on.
    handed_on: u64,
}

impl StitchedCoordShardWriter {
    fn create(
        coord_dir: &Path,
        worker_id: usize,
        bucket_id: usize,
    ) -> Result<Self, SerialCollationError> {
        let path = coord_dir.join(format!("{bucket_id:05}.{worker_id:03}.scb"));
        let file = File::create(&path).map_err(|source| SerialCollationError::Io {
            path: path.clone(),
            source,
        })?;
        let mut out = BufWriter::with_capacity(STITCH_COORD_SHARD_WRITE_BUFFER, file);
        out.write_all(STITCH_COORD_MAGIC)
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        out.write_all(&(bucket_id as u64).to_le_bytes())
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        out.write_all(&0u64.to_le_bytes())
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        out.write_all(&[0u8; 8])
            .map_err(|source| SerialCollationError::Io {
                path: path.clone(),
                source,
            })?;
        Ok(Self {
            bucket_id,
            path,
            out,
            record_buffer: Vec::with_capacity(STITCH_COORD_RECORD_WRITE_BUFFER),
            records: 0,
            written: STITCH_COORD_HEADER_LEN,
            handed_on: 0,
        })
    }

    /// The bytes written since the last call, once they have reached the
    /// file, for [`Writeback`]; `None` if there are none.
    fn take_written_range(&mut self) -> Result<Option<WrittenRange>, SerialCollationError> {
        if self.written == self.handed_on {
            return Ok(None);
        }
        // A full record buffer passes straight through `out`, but the header
        // can still be waiting in its buffer.
        self.out
            .flush()
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        let range = WrittenRange {
            fd: self.out.get_ref().as_raw_fd(),
            offset: self.handed_on,
            len: self.written - self.handed_on,
        };
        self.handed_on = self.written;
        Ok(Some(range))
    }

    fn write_record(&mut self, record: StitchedCoordRecord) -> Result<(), SerialCollationError> {
        // Expansion is the first place a path's ranks are known, so a path too
        // long to order downstream fails here rather than after mapping.
        let encoded = encoded_stitched_coord_record(record)
            .ok_or_else(|| path_rank_error(&self.path, record.rank))?;
        self.record_buffer.extend_from_slice(&encoded);
        self.records += 1;
        if self.record_buffer.len() >= STITCH_COORD_RECORD_WRITE_BUFFER {
            self.flush_record_buffer()?;
        }
        Ok(())
    }

    fn flush_record_buffer(&mut self) -> Result<(), SerialCollationError> {
        if self.record_buffer.is_empty() {
            return Ok(());
        }
        self.out
            .write_all(&self.record_buffer)
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        self.written += self.record_buffer.len() as u64;
        self.record_buffer.clear();
        Ok(())
    }

    fn finish(mut self) -> Result<StitchedCoordBucketEntry, SerialCollationError> {
        self.flush_record_buffer()?;
        self.out
            .flush()
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        self.out
            .seek(SeekFrom::Start(16))
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        self.out
            .write_all(&self.records.to_le_bytes())
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        self.out
            .flush()
            .map_err(|source| SerialCollationError::Io {
                path: self.path.clone(),
                source,
            })?;
        Ok(StitchedCoordBucketEntry {
            bucket_id: self.bucket_id,
            records: self.records,
            path: self.path,
        })
    }
}

fn stitched_coord_bucket_count(threads: usize) -> usize {
    (threads.max(1) * 1024)
        .next_power_of_two()
        .clamp(1024, 16_384)
}

fn stitch_endpoint_bucket_count(threads: usize) -> usize {
    let _ = threads;
    MAX_OPEN_STITCH_ENDPOINT_WRITERS
}

fn stitched_coord_bucket(path_id: u64, bucket_mask: usize) -> usize {
    (xxh3_64(&path_id.to_ne_bytes()) as usize) & bucket_mask
}

/// `None` when the rank is past [`MAX_PATH_RANK`].
fn encoded_stitched_coord_record(
    record: StitchedCoordRecord,
) -> Option<[u8; STITCH_PATH_INFO_RECORD_LEN as usize]> {
    if record.rank > MAX_PATH_RANK {
        return None;
    }
    let mut bytes = [0u8; STITCH_PATH_INFO_RECORD_LEN as usize];
    bytes[..8].copy_from_slice(&record.path_id.to_le_bytes());
    bytes[8..12].copy_from_slice(&record.unitig_index.to_le_bytes());
    let mut rank_and_flags = (record.rank as u32) << 2;
    if record.reverse {
        rank_and_flags |= u32::from(STITCH_COORD_REVERSE_FLAG);
    }
    if record.is_cycle {
        rank_and_flags |= u32::from(STITCH_COORD_CYCLE_FLAG);
    }
    bytes[12..16].copy_from_slice(&rank_and_flags.to_le_bytes());
    Some(bytes)
}

/// Splits an edge path-info record's last field into its rank and flags, or
/// `None` for a rank no writer produces.
#[inline(always)]
fn decoded_stitched_rank_and_flags(field: [u8; 4]) -> Option<(u64, u8)> {
    let rank_and_flags = u32::from_le_bytes(field);
    let rank = u64::from(rank_and_flags >> 2);
    (rank <= MAX_PATH_RANK).then_some((rank, (rank_and_flags & 3) as u8))
}

#[inline]
fn encoded_materialized_stitched_coord_record(
    record: MaterializedStitchedCoordRecord,
    path: &Path,
) -> Result<[u8; STITCH_COORD_RECORD_LEN as usize], SerialCollationError> {
    let mut bytes = [0u8; STITCH_COORD_RECORD_LEN as usize];
    bytes[..8].copy_from_slice(&record.path_id.to_le_bytes());
    if record.label_offset > LoadedMaterializedStitchedCoordRecord::MAX_LABEL_OFFSET {
        return Err(materialized_label_offset_error(path, record.label_offset));
    }
    if record.rank > MAX_PATH_RANK {
        return Err(path_rank_error(path, record.rank));
    }
    bytes[8..12].copy_from_slice(&(record.label_offset as u32).to_le_bytes());
    bytes[12..16].copy_from_slice(&record.color_index.to_le_bytes());
    bytes[16..18].copy_from_slice(&(record.rank as u16).to_le_bytes());
    bytes[18..20].copy_from_slice(
        &u16::try_from(record.label_len)
            .expect("materialized label length fits C++ uni_len_t")
            .to_le_bytes(),
    );
    bytes[20..22].copy_from_slice(
        &u16::try_from(record.color_count)
            .expect("materialized color count fits C++ uni_len_t")
            .to_le_bytes(),
    );
    let mut flags =
        LoadedMaterializedStitchedCoordRecord::high_bits(record.label_offset, record.rank);
    if record.reverse {
        flags |= LoadedMaterializedStitchedCoordRecord::REVERSE_FLAG;
    }
    if record.is_cycle {
        flags |= LoadedMaterializedStitchedCoordRecord::CYCLE_FLAG;
    }
    bytes[22..24].copy_from_slice(&flags.to_le_bytes());
    Ok(bytes)
}

fn reduce_materialized_stitched_coord_bucket_files_to_final<const K: usize>(
    manifest: &[MaterializedStitchedCoordBucketEntry],
    retained: &[Vec<PendingMaterializedBucket>],
    threads: usize,
    final_buckets: &mut FinalUnitigBucketWriters,
) -> Result<u64, SerialCollationError> {
    if manifest.is_empty() && retained.iter().all(Vec::is_empty) {
        return Ok(0);
    }

    let bucket_count = manifest
        .iter()
        .map(|entry| entry.bucket_id + 1)
        .max()
        .unwrap_or(0)
        .max(retained.len());
    let mut files_by_bucket = vec![Vec::new(); bucket_count];
    for entry in manifest {
        files_by_bucket[entry.bucket_id].push(entry.clone());
    }
    let groups = files_by_bucket
        .into_iter()
        .enumerate()
        .filter(|(bucket_id, files)| {
            !files.is_empty()
                || retained
                    .get(*bucket_id)
                    .is_some_and(|tails| !tails.is_empty())
        })
        .collect::<Vec<_>>();

    let workers = threads.max(1).min(groups.len());
    if final_buckets.direct_output.is_some() && workers > 1 {
        return reduce_materialized_groups_to_direct_fasta::<K>(
            &groups,
            retained,
            workers,
            final_buckets,
        );
    }
    let mut emitted = 0u64;
    if workers == 1 {
        for (bucket_id, files) in &groups {
            let unitigs = reduce_materialized_stitched_coord_bucket_file_group_with_tails::<K>(
                files,
                retained.get(*bucket_id).map_or(&[], Vec::as_slice),
            )?;
            for unitig in unitigs {
                if unitig.colors.is_empty() {
                    final_buckets.write_label(&unitig.label)?;
                } else {
                    final_buckets.write_colored_label(&unitig.label, &unitig.colors)?;
                }
                emitted += 1;
            }
        }
        return Ok(emitted);
    }

    let next_group = AtomicUsize::new(0);
    let (tx, rx) =
        mpsc::sync_channel::<Result<Vec<FinalUnitigRecord>, SerialCollationError>>(workers * 2);
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..workers {
            let tx = tx.clone();
            let next_group = &next_group;
            let groups = &groups;
            handles.push(
                scope.spawn(move || {
                    loop {
                        let group_idx = next_group.fetch_add(1, Ordering::Relaxed);
                        let Some(group) = groups.get(group_idx) else {
                            break;
                        };
                        let result =
                            reduce_materialized_stitched_coord_bucket_file_group_with_tails::<K>(
                                &group.1,
                                retained.get(group.0).map_or(&[], Vec::as_slice),
                            );
                        let should_stop = result.is_err();
                        if tx.send(result).is_err() || should_stop {
                            break;
                        }
                    }
                }),
            );
        }
        drop(tx);

        let mut first_error = None;
        for result in rx {
            match result {
                Ok(unitigs) if first_error.is_none() => {
                    for unitig in unitigs {
                        let result = if unitig.colors.is_empty() {
                            final_buckets.write_label(&unitig.label)
                        } else {
                            final_buckets.write_colored_label(&unitig.label, &unitig.colors)
                        };
                        if let Err(err) = result {
                            first_error = Some(err);
                            break;
                        }
                        emitted += 1;
                    }
                }
                Ok(_) => {}
                Err(err) if first_error.is_none() => first_error = Some(err),
                Err(_) => {}
            }
        }

        for handle in handles {
            handle
                .join()
                .map_err(|_| SerialCollationError::WorkerPanic)?;
        }

        if let Some(err) = first_error {
            Err(err)
        } else {
            Ok(())
        }
    })?;

    Ok(emitted)
}

struct EncodedFinalBatch {
    bytes: Vec<u8>,
    records: u64,
    bases: u64,
}

struct DirectFinalBatchBuilder {
    bytes: Vec<u8>,
    records: u64,
    bases: u64,
}

impl DirectFinalBatchBuilder {
    fn new(_first_record: u64) -> Self {
        Self {
            bytes: Vec::with_capacity(512 * 1024),
            records: 0,
            bases: 0,
        }
    }

    fn push(&mut self, label: &[u8], colors: &[UnitigColor]) {
        self.bytes.extend_from_slice(b">0");
        for color in colors {
            self.bytes.push(b' ');
            append_decimal_u64(&mut self.bytes, color.raw());
        }
        self.bytes.push(b'\n');
        self.bytes.extend_from_slice(label);
        self.bytes.push(b'\n');
        self.records += 1;
        self.bases += label.len() as u64;
    }

    fn finish(self) -> EncodedFinalBatch {
        EncodedFinalBatch {
            bytes: self.bytes,
            records: self.records,
            bases: self.bases,
        }
    }
}

fn reduce_materialized_groups_to_direct_fasta<const K: usize>(
    groups: &[(usize, Vec<MaterializedStitchedCoordBucketEntry>)],
    retained: &[Vec<PendingMaterializedBucket>],
    workers: usize,
    final_buckets: &mut FinalUnitigBucketWriters,
) -> Result<u64, SerialCollationError> {
    const DIRECT_FINAL_BATCH_RECORDS: usize = 16 * 1024;
    let next_group = AtomicUsize::new(0);
    let next_record = AtomicU64::new(final_buckets.direct_record_id_highwater + 1);
    let (output, output_path, initial_offset) = final_buckets.prepare_parallel_direct_output()?;
    let next_offset = AtomicU64::new(initial_offset);
    let emitted = AtomicU64::new(0);
    let emitted_bases = AtomicU64::new(0);
    let load_ns = AtomicU64::new(0);
    let sort_ns = AtomicU64::new(0);
    let assemble_ns = AtomicU64::new(0);
    let send_ns = AtomicU64::new(0);
    let write_started = Instant::now();
    let worker_timings = std::thread::scope(|scope| {
        let mut handles = Vec::with_capacity(workers);
        for _ in 0..workers {
            let next_group = &next_group;
            let next_record = &next_record;
            let next_offset = &next_offset;
            let emitted = &emitted;
            let emitted_bases = &emitted_bases;
            let output = &output;
            let output_path = &output_path;
            let load_ns = &load_ns;
            let sort_ns = &sort_ns;
            let assemble_ns = &assemble_ns;
            let send_ns = &send_ns;
            handles.push(scope.spawn(move || {
                let worker_started = Instant::now();
                let mut groups_processed = 0u64;
                let mut max_group_ns = 0u64;
                let mut max_load_ns = 0u64;
                let mut max_sort_ns = 0u64;
                let mut max_assemble_ns = 0u64;
                let mut max_send_ns = 0u64;
                let mut shard = MaterializedStitchedCoordBucket::default();
                loop {
                    let group_idx = next_group.fetch_add(1, Ordering::Relaxed);
                    let Some(group) = groups.get(group_idx) else {
                        break;
                    };
                    let group_started = Instant::now();
                    let started = Instant::now();
                    load_materialized_stitched_coord_bucket_file_group_with_tails_into(
                        &group.1,
                        retained.get(group.0).map_or(&[], Vec::as_slice),
                        &mut shard,
                    )?;
                    let elapsed_ns = started.elapsed().as_nanos() as u64;
                    load_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                    max_load_ns = max_load_ns.max(elapsed_ns);
                    let started = Instant::now();
                    shard
                        .records
                        .sort_unstable_by_key(|record| (record.path_id, record.rank()));
                    let elapsed_ns = started.elapsed().as_nanos() as u64;
                    sort_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                    max_sort_ns = max_sort_ns.max(elapsed_ns);
                    let mut batch = None::<DirectFinalBatchBuilder>;
                    let mut write_error = None;
                    let started = Instant::now();
                    reduce_sorted_materialized_stitched_coord_bucket_with::<K, _>(
                        &mut shard.records,
                        &shard.labels,
                        &shard.colors,
                        |label, colors| {
                            if write_error.is_some() {
                                return;
                            }
                            let builder = batch.get_or_insert_with(|| {
                                let first_record = next_record.fetch_add(
                                    DIRECT_FINAL_BATCH_RECORDS as u64,
                                    Ordering::Relaxed,
                                );
                                DirectFinalBatchBuilder::new(first_record)
                            });
                            builder.push(label, colors);
                            if builder.records as usize >= DIRECT_FINAL_BATCH_RECORDS {
                                let write_started = Instant::now();
                                let encoded = batch.take().expect("batch exists").finish();
                                let result = write_encoded_final_batch_at(
                                    output,
                                    output_path,
                                    next_offset,
                                    emitted,
                                    emitted_bases,
                                    encoded,
                                );
                                let elapsed_ns = write_started.elapsed().as_nanos() as u64;
                                send_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                                max_send_ns = max_send_ns.max(elapsed_ns);
                                if let Err(error) = result {
                                    write_error = Some(error);
                                }
                            }
                        },
                    );
                    let elapsed_ns = started.elapsed().as_nanos() as u64;
                    assemble_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                    max_assemble_ns = max_assemble_ns.max(elapsed_ns);
                    if let Some(error) = write_error {
                        return Err(error);
                    }
                    if let Some(batch) = batch {
                        let started = Instant::now();
                        write_encoded_final_batch_at(
                            output,
                            output_path,
                            next_offset,
                            emitted,
                            emitted_bases,
                            batch.finish(),
                        )?;
                        let elapsed_ns = started.elapsed().as_nanos() as u64;
                        send_ns.fetch_add(elapsed_ns, Ordering::Relaxed);
                        max_send_ns = max_send_ns.max(elapsed_ns);
                    }
                    groups_processed += 1;
                    max_group_ns = max_group_ns.max(group_started.elapsed().as_nanos() as u64);
                }
                Ok::<_, SerialCollationError>(ReducerWorkerTiming {
                    elapsed_ns: worker_started.elapsed().as_nanos() as u64,
                    groups: groups_processed,
                    max_group_ns,
                    max_load_ns,
                    max_sort_ns,
                    max_assemble_ns,
                    max_send_ns,
                })
            }));
        }
        let mut first_error = None;
        let mut timings = Vec::with_capacity(handles.len());
        for handle in handles {
            let result = handle
                .join()
                .map_err(|_| SerialCollationError::WorkerPanic)?;
            match result {
                Ok(timing) => timings.push(timing),
                Err(err) if first_error.is_none() => first_error = Some(err),
                Err(_) => {}
            }
        }
        if let Some(err) = first_error {
            Err(err)
        } else {
            Ok(timings)
        }
    })?;
    final_buckets.direct_record_id_highwater =
        next_record.load(Ordering::Relaxed).saturating_sub(1);
    let emitted = emitted.load(Ordering::Relaxed);
    final_buckets.direct_records += emitted;
    final_buckets.direct_bases += emitted_bases.load(Ordering::Relaxed);
    eprintln!(
        "cuttlefish: path-info reduce worker detail: load {:.3}s, sort {:.3}s, assemble/encode {:.3}s, blocked send {:.3}s; reducer wall/write-drain {:.3}s",
        load_ns.load(Ordering::Relaxed) as f64 / 1e9,
        sort_ns.load(Ordering::Relaxed) as f64 / 1e9,
        assemble_ns.load(Ordering::Relaxed) as f64 / 1e9,
        send_ns.load(Ordering::Relaxed) as f64 / 1e9,
        write_started.elapsed().as_secs_f64(),
    );
    if let Some(slowest) = worker_timings.iter().max_by_key(|timing| timing.elapsed_ns) {
        eprintln!(
            "cuttlefish: path-info reduce critical worker: elapsed {:.3}s, groups {}; largest group {:.3}s (load {:.3}s, sort {:.3}s, assemble/write {:.3}s, write {:.3}s)",
            slowest.elapsed_ns as f64 / 1e9,
            slowest.groups,
            slowest.max_group_ns as f64 / 1e9,
            slowest.max_load_ns as f64 / 1e9,
            slowest.max_sort_ns as f64 / 1e9,
            slowest.max_assemble_ns as f64 / 1e9,
            slowest.max_send_ns as f64 / 1e9,
        );
    }
    Ok(emitted)
}

struct ReducerWorkerTiming {
    elapsed_ns: u64,
    groups: u64,
    max_group_ns: u64,
    max_load_ns: u64,
    max_sort_ns: u64,
    max_assemble_ns: u64,
    max_send_ns: u64,
}

fn write_encoded_final_batch_at(
    output: &File,
    output_path: &Path,
    next_offset: &AtomicU64,
    emitted: &AtomicU64,
    emitted_bases: &AtomicU64,
    batch: EncodedFinalBatch,
) -> Result<(), SerialCollationError> {
    let offset = next_offset.fetch_add(batch.bytes.len() as u64, Ordering::Relaxed);
    output
        .write_all_at(&batch.bytes, offset)
        .map_err(|source| SerialCollationError::Io {
            path: output_path.to_path_buf(),
            source,
        })?;
    emitted.fetch_add(batch.records, Ordering::Relaxed);
    emitted_bases.fetch_add(batch.bases, Ordering::Relaxed);
    Ok(())
}

fn encode_final_unitig_batch(
    unitigs: Vec<FinalUnitigRecord>,
    _first_record: u64,
) -> EncodedFinalBatch {
    let records = unitigs.len() as u64;
    let bases = unitigs.iter().map(|unitig| unitig.label.len() as u64).sum();
    let mut bytes = Vec::with_capacity(bases as usize + unitigs.len() * 32);
    for unitig in unitigs {
        bytes.extend_from_slice(b">0");
        for color in unitig.colors {
            bytes.push(b' ');
            append_decimal_u64(&mut bytes, color.raw());
        }
        bytes.push(b'\n');
        bytes.extend_from_slice(&unitig.label);
        bytes.push(b'\n');
    }
    EncodedFinalBatch {
        bytes,
        records,
        bases,
    }
}

fn reduce_materialized_stitched_coord_bucket_file_group_with_tails<const K: usize>(
    group: &[MaterializedStitchedCoordBucketEntry],
    tails: &[PendingMaterializedBucket],
) -> Result<Vec<FinalUnitigRecord>, SerialCollationError> {
    let mut shard = load_materialized_stitched_coord_bucket_file_group_with_tails(group, tails)?;
    Ok(reduce_materialized_stitched_coord_bucket::<K>(
        &mut shard.records,
        &shard.labels,
        &shard.colors,
    ))
}

fn load_materialized_stitched_coord_bucket_file_group_with_tails(
    group: &[MaterializedStitchedCoordBucketEntry],
    tails: &[PendingMaterializedBucket],
) -> Result<MaterializedStitchedCoordBucket, SerialCollationError> {
    let mut shard = MaterializedStitchedCoordBucket::default();
    load_materialized_stitched_coord_bucket_file_group_with_tails_into(group, tails, &mut shard)?;
    Ok(shard)
}

fn load_materialized_stitched_coord_bucket_file_group_with_tails_into(
    group: &[MaterializedStitchedCoordBucketEntry],
    tails: &[PendingMaterializedBucket],
    shard: &mut MaterializedStitchedCoordBucket,
) -> Result<(), SerialCollationError> {
    shard.records.clear();
    shard.labels.clear();
    shard.colors.clear();
    let total_records = group.iter().map(|entry| entry.records).sum::<u64>()
        + tails
            .iter()
            .map(|tail| tail.records.len() as u64)
            .sum::<u64>();
    let path = group
        .first()
        .map_or(Path::new("retained-materialized-bucket"), |entry| {
            entry.label_path.as_path()
        });
    let total_label_bytes = group
        .iter()
        .map(|entry| entry.label_bytes)
        .chain(tails.iter().map(|tail| tail.labels.len() as u64))
        .try_fold(0, |base, added| {
            checked_materialized_label_bytes(base, added, path)
        })?;
    let total_colors = group.iter().map(|entry| entry.color_runs).sum::<u64>()
        + tails
            .iter()
            .map(|tail| tail.colors.len() as u64)
            .sum::<u64>();
    shard.records.reserve(total_records as usize);
    shard.labels.reserve(total_label_bytes as usize);
    shard.colors.reserve(total_colors as usize);
    for entry in group {
        append_materialized_stitched_coord_bucket_file(entry, shard)?;
    }
    for tail in tails {
        append_pending_materialized_bucket(shard, tail, path)?;
    }
    // Keep every input until all shards and retained tails have been loaded
    // and their offsets validated. This is not a durable resume checkpoint.
    for entry in group {
        remove_serial_file(&entry.coord_path)?;
        remove_serial_file(&entry.label_path)?;
        if let Some(path) = entry.color_path.as_ref() {
            remove_serial_file(path)?;
        }
    }
    Ok(())
}

fn append_pending_materialized_bucket(
    shard: &mut MaterializedStitchedCoordBucket,
    tail: &PendingMaterializedBucket,
    path: &Path,
) -> Result<(), SerialCollationError> {
    let label_base = shard.labels.len() as u64;
    checked_materialized_label_bytes(label_base, tail.labels.len() as u64, path)?;
    let color_base = u32::try_from(shard.colors.len())
        .map_err(|_| SerialCollationError::MalformedCoordBucket(path.to_path_buf()))?;
    shard.records.reserve(tail.records.len());
    for pending in &tail.records {
        if pending.label_offset()
            + crate::dna::packed_2bit_len(usize::from(pending.label_len)) as u64
            > tail.labels.len() as u64
        {
            return Err(SerialCollationError::MalformedCoordBucket(
                path.to_path_buf(),
            ));
        }
        let mut record = *pending;
        record.rebase_label_offset(label_base, path)?;
        if record.color_start != u32::MAX {
            record.color_start = color_base
                .checked_add(record.color_start)
                .filter(|&start| start != u32::MAX)
                .ok_or_else(|| SerialCollationError::MalformedCoordBucket(path.to_path_buf()))?;
        }
        shard.records.push(record);
    }
    shard.labels.extend_from_slice(&tail.labels);
    shard.colors.extend_from_slice(&tail.colors);
    Ok(())
}

#[derive(Default)]
struct MaterializedStitchedCoordBucket {
    records: Vec<LoadedMaterializedStitchedCoordRecord>,
    labels: Vec<u8>,
    colors: Vec<UnitigColor>,
}

struct FinalUnitigRecord {
    label: Vec<u8>,
    colors: Vec<UnitigColor>,
}

#[cfg(test)]
fn read_materialized_stitched_coord_bucket_file(
    entry: &MaterializedStitchedCoordBucketEntry,
) -> Result<MaterializedStitchedCoordBucket, SerialCollationError> {
    let mut bucket = MaterializedStitchedCoordBucket::default();
    append_materialized_stitched_coord_bucket_file(entry, &mut bucket)?;
    Ok(bucket)
}

/// Whether a block stream has nothing left to read.
fn block_stream_ended<R: Read>(
    input: &mut Lz4BlockReader<R>,
    path: &Path,
) -> Result<bool, SerialCollationError> {
    let mut extra = [0u8; 1];
    let read = input
        .read(&mut extra)
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })?;
    Ok(read == 0)
}

/// Copies 24-byte native records into the narrow uncolored disk layout,
/// dropping the color index (bytes 12..16) and count (bytes 20..22).
fn narrow_materialized_coord_records(wide: &[u8], out: &mut Vec<u8>) {
    let (records, rest) = wide.as_chunks::<{ STITCH_COORD_RECORD_LEN as usize }>();
    debug_assert!(rest.is_empty());
    out.clear();
    out.reserve(records.len() * MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN);
    for record in records {
        debug_assert!(record[12..16] == [0xff; 4] && record[20..22] == [0; 2]);
        let mut narrow = [0u8; MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN];
        narrow[..12].copy_from_slice(&record[..12]);
        narrow[12..16].copy_from_slice(&record[16..20]);
        narrow[16..18].copy_from_slice(&record[22..24]);
        out.extend_from_slice(&narrow);
    }
}

#[inline]
fn widened_materialized_coord_record(
    narrow: &[u8; MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN],
) -> LoadedMaterializedStitchedCoordRecord {
    let u16_at = |at: usize| u16::from_le_bytes([narrow[at], narrow[at + 1]]);
    LoadedMaterializedStitchedCoordRecord {
        path_id: u64::from_le_bytes(narrow[..8].try_into().expect("u64 path field")),
        label_offset_low: u32::from_le_bytes(narrow[8..12].try_into().expect("u32 offset field")),
        color_start: u32::MAX,
        rank_low: u16_at(12),
        label_len: u16_at(14),
        color_count: 0,
        flags: u16_at(16),
    }
}

fn append_materialized_stitched_coord_bucket_file(
    entry: &MaterializedStitchedCoordBucketEntry,
    bucket: &mut MaterializedStitchedCoordBucket,
) -> Result<(), SerialCollationError> {
    let mut file = File::open(&entry.coord_path).map_err(|source| SerialCollationError::Io {
        path: entry.coord_path.clone(),
        source,
    })?;
    let mut header = [0u8; STITCH_COORD_HEADER_LEN as usize];
    file.read_exact(&mut header)
        .map_err(|source| SerialCollationError::Io {
            path: entry.coord_path.clone(),
            source,
        })?;
    let narrow = if &header[..8] == MATERIALIZED_STITCH_COORD_NARROW_MAGIC {
        true
    } else if &header[..8] == MATERIALIZED_STITCH_COORD_MAGIC {
        false
    } else {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.coord_path.clone(),
        ));
    };
    let disk_record_len = if narrow {
        MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN as u64
    } else {
        STITCH_COORD_RECORD_LEN
    };
    let bucket_id = u64::from_le_bytes(header[8..16].try_into().expect("bucket ID")) as usize;
    let records = u64::from_le_bytes(header[16..24].try_into().expect("record count"));
    let label_bytes = u64::from_le_bytes(header[24..32].try_into().expect("label bytes"));
    if bucket_id != entry.bucket_id || records != entry.records || label_bytes != entry.label_bytes
    {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.coord_path.clone(),
        ));
    }
    // The records are lz4-blocked, so the file size says nothing about their
    // count: the header's claim must not overflow, and the stream must end
    // exactly after the last record.
    records
        .checked_mul(disk_record_len)
        .filter(|&bytes| bytes <= usize::MAX as u64)
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.coord_path.clone()))?;
    let mut records_input = Lz4BlockReader::new(&mut file);
    let record_base = bucket.records.len();
    let label_base = bucket.labels.len() as u64;
    checked_materialized_label_bytes(label_base, entry.label_bytes, &entry.label_path)?;
    bucket.records.reserve(records as usize);
    if narrow {
        let mut chunk = vec![0u8; MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN * 64 * 1024];
        let mut remaining = records as usize * MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN;
        while remaining > 0 {
            let len = remaining.min(chunk.len());
            records_input
                .read_exact(&mut chunk[..len])
                .map_err(|source| SerialCollationError::Io {
                    path: entry.coord_path.clone(),
                    source,
                })?;
            let (narrow_records, _) =
                chunk[..len].as_chunks::<MATERIALIZED_STITCH_COORD_NARROW_RECORD_LEN>();
            bucket
                .records
                .extend(narrow_records.iter().map(widened_materialized_coord_record));
            remaining -= len;
        }
    } else {
        // The wide private format is the native little-endian in-memory layout.
        let coord_bytes = unsafe {
            std::slice::from_raw_parts_mut(
                bucket
                    .records
                    .spare_capacity_mut()
                    .as_mut_ptr()
                    .cast::<u8>(),
                records as usize * std::mem::size_of::<LoadedMaterializedStitchedCoordRecord>(),
            )
        };
        records_input
            .read_exact(coord_bytes)
            .map_err(|source| SerialCollationError::Io {
                path: entry.coord_path.clone(),
                source,
            })?;
        // SAFETY: read_exact initialized every byte of each native POD record.
        unsafe { bucket.records.set_len(record_base + records as usize) };
    }
    if !block_stream_ended(&mut records_input, &entry.coord_path)? {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.coord_path.clone(),
        ));
    }

    let mut label_file =
        File::open(&entry.label_path).map_err(|source| SerialCollationError::Io {
            path: entry.label_path.clone(),
            source,
        })?;
    let actual_label_len = label_file
        .metadata()
        .map_err(|source| SerialCollationError::Io {
            path: entry.label_path.clone(),
            source,
        })?
        .len();
    if actual_label_len != entry.label_bytes {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.label_path.clone(),
        ));
    }
    let label_record_base = bucket.labels.len();
    bucket.labels.reserve(entry.label_bytes as usize);
    let uninitialized_labels = unsafe {
        std::slice::from_raw_parts_mut(
            bucket.labels.spare_capacity_mut().as_mut_ptr().cast::<u8>(),
            entry.label_bytes as usize,
        )
    };
    label_file
        .read_exact(uninitialized_labels)
        .map_err(|source| SerialCollationError::Io {
            path: entry.label_path.clone(),
            source,
        })?;
    // SAFETY: read_exact initialized the entire requested label buffer.
    unsafe {
        bucket
            .labels
            .set_len(label_record_base + entry.label_bytes as usize)
    };

    let color_base = u32::try_from(bucket.colors.len())
        .map_err(|_| SerialCollationError::MalformedCoordBucket(entry.coord_path.clone()))?;
    bucket.colors.reserve(entry.color_runs as usize);
    if let Some(color_path) = &entry.color_path {
        let color_file = File::open(color_path).map_err(|source| SerialCollationError::Io {
            path: color_path.clone(),
            source,
        })?;
        let mut color_file = Lz4BlockReader::new(color_file);
        let expected_color_bytes = entry.color_runs * std::mem::size_of::<UnitigColor>() as u64;
        let color_record_base = bucket.colors.len();
        let uninitialized_colors = unsafe {
            std::slice::from_raw_parts_mut(
                bucket.colors.spare_capacity_mut().as_mut_ptr().cast::<u8>(),
                expected_color_bytes as usize,
            )
        };
        color_file
            .read_exact(uninitialized_colors)
            .map_err(|source| SerialCollationError::Io {
                path: color_path.clone(),
                source,
            })?;
        // SAFETY: UnitigColor is transparent over u64 and read_exact
        // initialized every byte of each native private-format record.
        unsafe {
            bucket
                .colors
                .set_len(color_record_base + entry.color_runs as usize)
        };
        if !block_stream_ended(&mut color_file, color_path)? {
            return Err(SerialCollationError::MalformedCoordBucket(
                color_path.clone(),
            ));
        }
    }

    for record in &mut bucket.records[record_base..] {
        if record.label_offset() + crate::dna::packed_2bit_len(usize::from(record.label_len)) as u64
            > entry.label_bytes
        {
            return Err(SerialCollationError::MalformedCoordBucket(
                entry.label_path.clone(),
            ));
        }
        record.rebase_label_offset(label_base, &entry.label_path)?;
        if record.color_start != u32::MAX {
            let color_end = u64::from(record.color_start) + u64::from(record.color_count());
            if color_end > entry.color_runs {
                return Err(SerialCollationError::MalformedCoordBucket(
                    entry.coord_path.clone(),
                ));
            }
            record.color_start = color_base
                .checked_add(record.color_start)
                .filter(|&start| start != u32::MAX)
                .ok_or_else(|| {
                    SerialCollationError::MalformedCoordBucket(entry.coord_path.clone())
                })?;
        }
    }

    Ok(())
}

fn reduce_materialized_stitched_coord_bucket<const K: usize>(
    records: &mut [LoadedMaterializedStitchedCoordRecord],
    labels: &[u8],
    color_runs: &[UnitigColor],
) -> Vec<FinalUnitigRecord> {
    let mut unitigs = Vec::new();
    reduce_materialized_stitched_coord_bucket_with::<K, _>(
        records,
        labels,
        color_runs,
        |label, colors| {
            unitigs.push(FinalUnitigRecord {
                label: label.to_vec(),
                colors: colors.to_vec(),
            });
        },
    );
    unitigs
}

fn reduce_materialized_stitched_coord_bucket_with<const K: usize, F>(
    records: &mut [LoadedMaterializedStitchedCoordRecord],
    labels: &[u8],
    color_runs: &[UnitigColor],
    emit: F,
) where
    F: FnMut(&[u8], &[UnitigColor]),
{
    if records.is_empty() {
        return;
    }

    if !materialized_stitched_coord_records_are_ordered(records) {
        records.sort_by_key(|record| (record.path_id, record.rank()));
    }
    reduce_sorted_materialized_stitched_coord_bucket_with::<K, _>(
        records, labels, color_runs, emit,
    );
}

fn reduce_sorted_materialized_stitched_coord_bucket_with<const K: usize, F>(
    records: &mut [LoadedMaterializedStitchedCoordRecord],
    labels: &[u8],
    color_runs: &[UnitigColor],
    mut emit: F,
) where
    F: FnMut(&[u8], &[UnitigColor]),
{
    if records.is_empty() {
        return;
    }
    let mut label = Vec::new();
    // One unpacked path member at a time; members are stored packed.
    let mut member = Vec::new();
    let mut colors = Vec::new();
    let mut start = 0;
    while start < records.len() {
        let path_id = records[start].path_id;
        let is_cycle = records[start].is_cycle();
        let mut end = start + 1;
        while end < records.len() && records[end].path_id == path_id {
            end += 1;
        }

        label.clear();
        colors.clear();
        if end - start == 2
            && !is_cycle
            && records[start].rank() == 0
            && records[start + 1].rank() == 0
        {
            for (idx, record) in records[start..end].iter().enumerate() {
                let label_start = record.label_offset() as usize;
                let label_end =
                    label_start + crate::dna::packed_2bit_len(record.label_len as usize);
                member.clear();
                crate::dna::unpack_2bit_extend(
                    &mut member,
                    &labels[label_start..label_end],
                    record.label_len as usize,
                );
                let unitig_label = member.as_slice();
                let reverse = if idx == 0 {
                    record.reverse()
                } else {
                    !record.reverse()
                };
                append_materialized_colors::<K>(
                    &mut colors,
                    label.len(),
                    record,
                    color_runs,
                    reverse,
                );
                append_or_init_oriented_fast::<K>(&mut label, unitig_label, reverse);
            }
        } else {
            for record in &records[start..end] {
                let label_start = record.label_offset() as usize;
                let label_end =
                    label_start + crate::dna::packed_2bit_len(record.label_len as usize);
                member.clear();
                crate::dna::unpack_2bit_extend(
                    &mut member,
                    &labels[label_start..label_end],
                    record.label_len as usize,
                );
                let unitig_label = member.as_slice();
                append_materialized_colors::<K>(
                    &mut colors,
                    label.len(),
                    record,
                    color_runs,
                    record.reverse(),
                );
                append_or_init_oriented_fast::<K>(&mut label, unitig_label, record.reverse());
            }
        }

        if label.len() >= K {
            let colored = !colors.is_empty();
            if is_cycle && colored {
                label.pop();
                let vertex_count = label.len().saturating_sub(K - 1) as u32;
                while colors
                    .last()
                    .is_some_and(|run| run.offset() >= vertex_count)
                {
                    colors.pop();
                }
            } else if is_cycle {
                label = normalize_stitched_cycle::<K>(&label);
            } else {
                let reverse = reverse_complement_is_less(&label);
                if reverse && colored {
                    reverse_color_runs_in_place(&mut colors, (label.len() - K + 1) as u32);
                }
                if reverse {
                    reverse_complement_label_in_place(&mut label);
                }
            }
            emit(&label, &colors);
        }
        start = end;
    }
}

fn append_materialized_colors<const K: usize>(
    output: &mut Vec<UnitigColor>,
    output_label_len: usize,
    record: &LoadedMaterializedStitchedCoordRecord,
    color_runs: &[UnitigColor],
    reverse: bool,
) {
    if record.color_start == u32::MAX {
        return;
    }
    let start = record.color_start as usize;
    let Some(runs) = color_runs.get(start..start + record.color_count() as usize) else {
        return;
    };
    let unitig_vertex_count = record.label_len as usize - K + 1;
    if output.is_empty() {
        output.reserve(runs.len());
        if reverse {
            for index in (0..runs.len()).rev() {
                let end = runs
                    .get(index + 1)
                    .map_or(unitig_vertex_count as u32, |next| next.offset());
                output.push(UnitigColor::new(
                    unitig_vertex_count as u32 - end,
                    crate::state::ColorCoordinate::from_u40(runs[index].coordinate()),
                ));
            }
        } else {
            output.extend_from_slice(runs);
        }
    } else {
        let output_vertex_count = output_label_len - K + 1;
        append_color_runs(
            output,
            output_vertex_count as u32,
            runs,
            unitig_vertex_count as u32,
            reverse,
        );
    }
}

fn materialized_stitched_coord_records_are_ordered(
    records: &[LoadedMaterializedStitchedCoordRecord],
) -> bool {
    records
        .windows(2)
        .all(|pair| (pair[0].path_id, pair[0].rank()) <= (pair[1].path_id, pair[1].rank()))
}

fn reduce_stitched_coord_bucket_files<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    manifest: &[StitchedCoordBucketEntry],
    threads: usize,
) -> Result<Vec<Vec<u8>>, SerialCollationError> {
    if manifest.is_empty() {
        return Ok(Vec::new());
    }

    let mut groups: Vec<Vec<StitchedCoordBucketEntry>> = Vec::new();
    for entry in manifest {
        if groups
            .last()
            .and_then(|group| group.first())
            .is_some_and(|first| first.bucket_id == entry.bucket_id)
        {
            groups
                .last_mut()
                .expect("checked that a final group exists")
                .push(entry.clone());
        } else {
            groups.push(vec![entry.clone()]);
        }
    }

    let workers = threads.max(1).min(groups.len());
    let reduced_buckets = if workers == 1 {
        let mut reduced = Vec::with_capacity(groups.len());
        for group in &groups {
            reduced.push(reduce_stitched_coord_bucket_file_group::<K>(inputs, group)?);
        }
        reduced
    } else {
        let next_group = AtomicUsize::new(0);
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for _ in 0..workers {
                let next_group = &next_group;
                let groups = &groups;
                handles.push(scope.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let group_idx = next_group.fetch_add(1, Ordering::Relaxed);
                        let Some(group) = groups.get(group_idx) else {
                            break;
                        };
                        local.extend(reduce_stitched_coord_bucket_file_group::<K>(inputs, group)?);
                    }
                    Ok::<_, SerialCollationError>(local)
                }));
            }

            let mut reduced = Vec::new();
            for handle in handles {
                reduced.push(
                    handle
                        .join()
                        .map_err(|_| SerialCollationError::WorkerPanic)??,
                );
            }
            Ok::<_, SerialCollationError>(reduced)
        })?
    };

    let total = reduced_buckets.iter().map(Vec::len).sum();
    let mut unitigs = Vec::with_capacity(total);
    for mut bucket in reduced_buckets {
        unitigs.append(&mut bucket);
    }
    Ok(unitigs)
}

fn reduce_stitched_coord_bucket_file_group<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    group: &[StitchedCoordBucketEntry],
) -> Result<Vec<Vec<u8>>, SerialCollationError> {
    let total_records = group.iter().map(|entry| entry.records).sum::<u64>();
    let mut records = Vec::with_capacity(total_records as usize);
    for entry in group {
        records.extend(read_stitched_coord_bucket_file(entry)?);
    }
    Ok(reduce_stitched_coord_bucket::<K>(
        inputs,
        &mut records,
        true,
    ))
}

fn read_stitched_coord_bucket_file(
    entry: &StitchedCoordBucketEntry,
) -> Result<Vec<StitchedCoordRecord>, SerialCollationError> {
    let file = File::open(&entry.path).map_err(|source| SerialCollationError::Io {
        path: entry.path.clone(),
        source,
    })?;
    let mut input = BufReader::with_capacity(1024 * 1024, file);
    let mut magic = [0u8; 8];
    read_exact_coord(&mut input, &entry.path, &mut magic)?;
    if &magic != STITCH_COORD_MAGIC {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.path.clone(),
        ));
    }

    let bucket_id = read_u64_coord(&mut input, &entry.path)? as usize;
    let records = read_u64_coord(&mut input, &entry.path)?;
    let _reserved = read_u64_coord(&mut input, &entry.path)?;
    if bucket_id != entry.bucket_id || records != entry.records {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.path.clone(),
        ));
    }

    let expected_len = STITCH_COORD_HEADER_LEN
        .checked_add(
            records
                .checked_mul(STITCH_PATH_INFO_RECORD_LEN)
                .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?,
        )
        .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
    let actual_len = input
        .get_ref()
        .metadata()
        .map_err(|source| SerialCollationError::Io {
            path: entry.path.clone(),
            source,
        })?
        .len();
    if actual_len != expected_len {
        return Err(SerialCollationError::MalformedCoordBucket(
            entry.path.clone(),
        ));
    }

    let mut coord_bytes = vec![0u8; (records * STITCH_PATH_INFO_RECORD_LEN) as usize];
    input
        .read_exact(&mut coord_bytes)
        .map_err(|source| SerialCollationError::Io {
            path: entry.path.clone(),
            source,
        })?;
    let mut out = Vec::with_capacity(records as usize);
    for chunk in coord_bytes
        .as_chunks::<{ STITCH_PATH_INFO_RECORD_LEN as usize }>()
        .0
    {
        out.push(decoded_stitched_coord_record(chunk, &entry.path)?);
    }
    Ok(out)
}

fn read_stitched_coord_bucket_group(
    group: &[StitchedCoordBucketEntry],
) -> Result<Vec<StitchedCoordRecord>, SerialCollationError> {
    if let [entry] = group {
        return read_stitched_coord_bucket_file(entry);
    }
    let total_records = group.iter().map(|entry| entry.records).sum::<u64>();
    let mut records = Vec::with_capacity(total_records as usize);
    for entry in group {
        records.extend(read_stitched_coord_bucket_file(entry)?);
    }
    Ok(records)
}

fn read_stitched_coord_bucket_group_dense(
    group: &[StitchedCoordBucketEntry],
    unitigs: usize,
    unitig_path: &Path,
    dense: &mut Vec<DenseLocalPathInfo>,
) -> Result<(), SerialCollationError> {
    dense.clear();
    dense.resize(unitigs, DenseLocalPathInfo::EMPTY);
    for entry in group {
        let file = File::open(&entry.path).map_err(|source| SerialCollationError::Io {
            path: entry.path.clone(),
            source,
        })?;
        let mut input = BufReader::with_capacity(1024 * 1024, file);
        let mut magic = [0u8; 8];
        read_exact_coord(&mut input, &entry.path, &mut magic)?;
        let bucket_id = read_u64_coord(&mut input, &entry.path)? as usize;
        let records = read_u64_coord(&mut input, &entry.path)?;
        let _reserved = read_u64_coord(&mut input, &entry.path)?;
        let expected_len = STITCH_COORD_HEADER_LEN
            .checked_add(
                records
                    .checked_mul(STITCH_PATH_INFO_RECORD_LEN)
                    .ok_or_else(|| {
                        SerialCollationError::MalformedCoordBucket(entry.path.clone())
                    })?,
            )
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(entry.path.clone()))?;
        let actual_len = input
            .get_ref()
            .metadata()
            .map_err(|source| SerialCollationError::Io {
                path: entry.path.clone(),
                source,
            })?
            .len();
        if &magic != STITCH_COORD_MAGIC
            || bucket_id != entry.bucket_id
            || records != entry.records
            || actual_len != expected_len
        {
            return Err(SerialCollationError::MalformedCoordBucket(
                entry.path.clone(),
            ));
        }

        let mut bytes = vec![0u8; (records * STITCH_PATH_INFO_RECORD_LEN) as usize];
        read_exact_coord(&mut input, &entry.path, &mut bytes)?;
        for record in bytes
            .as_chunks::<{ STITCH_PATH_INFO_RECORD_LEN as usize }>()
            .0
        {
            let path_id = u64::from_le_bytes(record[..8].try_into().expect("path ID"));
            let unitig_index =
                u32::from_le_bytes(record[8..12].try_into().expect("local unitig index")) as usize;
            let decoded = decoded_stitched_rank_and_flags(
                record[12..16].try_into().expect("path rank and flags"),
            );
            let Some(slot) = dense.get_mut(unitig_index) else {
                return Err(SerialCollationError::MalformedCoordBucket(
                    unitig_path.to_path_buf(),
                ));
            };
            let Some((rank, flags)) = decoded.filter(|_| slot.rank_and_flags == u64::MAX) else {
                return Err(SerialCollationError::MalformedCoordBucket(
                    entry.path.clone(),
                ));
            };
            *slot = DenseLocalPathInfo {
                path_id,
                rank_and_flags: (rank << 2)
                    | u64::from((flags & STITCH_COORD_REVERSE_FLAG) != 0)
                    | (u64::from((flags & STITCH_COORD_CYCLE_FLAG) != 0) << 1),
            };
        }
    }
    Ok(())
}

fn decoded_stitched_coord_record(
    bytes: &[u8],
    path: &Path,
) -> Result<StitchedCoordRecord, SerialCollationError> {
    if bytes.len() != STITCH_PATH_INFO_RECORD_LEN as usize {
        return Err(SerialCollationError::MalformedCoordBucket(
            path.to_path_buf(),
        ));
    }
    let path_id = u64::from_le_bytes(bytes[..8].try_into().expect("u64 path_id field"));
    let unitig_index = u32::from_le_bytes(bytes[8..12].try_into().expect("u32 unitig field"));
    let (rank, flags) =
        decoded_stitched_rank_and_flags(bytes[12..16].try_into().expect("u32 rank field"))
            .ok_or_else(|| SerialCollationError::MalformedCoordBucket(path.to_path_buf()))?;
    Ok(StitchedCoordRecord {
        path_id,
        rank,
        unitig_index,
        reverse: (flags & STITCH_COORD_REVERSE_FLAG) != 0,
        is_cycle: (flags & STITCH_COORD_CYCLE_FLAG) != 0,
    })
}

fn read_u64_coord(input: &mut BufReader<File>, path: &Path) -> Result<u64, SerialCollationError> {
    let mut bytes = [0u8; 8];
    read_exact_coord(input, path, &mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn read_exact_coord(
    input: &mut BufReader<File>,
    path: &Path,
    bytes: &mut [u8],
) -> Result<(), SerialCollationError> {
    input
        .read_exact(bytes)
        .map_err(|source| SerialCollationError::Io {
            path: path.to_path_buf(),
            source,
        })
}

fn reduce_stitched_coord_bucket<const K: usize>(
    inputs: &DiscontinuityInputs<K>,
    records: &mut [StitchedCoordRecord],
    sort_records: bool,
) -> Vec<Vec<u8>> {
    if records.is_empty() {
        return Vec::new();
    }

    if sort_records {
        records.sort_unstable_by_key(|record| (record.path_id, record.rank));
    }
    debug_assert!(
        records
            .windows(2)
            .all(|pair| (pair[0].path_id, pair[0].rank) <= (pair[1].path_id, pair[1].rank))
    );

    let mut unitigs = Vec::new();
    let mut start = 0;
    while start < records.len() {
        let path_id = records[start].path_id;
        let is_cycle = records[start].is_cycle;
        let mut end = start + 1;
        while end < records.len() && records[end].path_id == path_id {
            end += 1;
        }

        let mut label = Vec::new();
        for record in &records[start..end] {
            let unitig = &inputs.unitigs[record.unitig_index as usize];
            let unitig_label = unitig.label(inputs);
            let mut reverse = record.reverse;
            if !label.is_empty()
                && !labels_overlap_oriented_fast::<K>(&label, unitig_label, reverse)
            {
                let alternate = oriented_label(unitig_label, !reverse);
                if labels_overlap::<K>(&label, &alternate) {
                    reverse = !reverse;
                }
            }
            append_or_init_oriented_fast::<K>(&mut label, unitig_label, reverse);
        }

        if label.len() >= K {
            let label = if is_cycle {
                normalize_stitched_cycle::<K>(&label)
            } else {
                canonical_label(label)
            };
            unitigs.push(label);
        }

        start = end;
    }

    unitigs
}

fn endpoints_by_label_end<const K: usize>(
    unitig: &DiscontinuityUnitig<K>,
) -> (
    Option<DiscontinuityEndpoint<K>>,
    Option<DiscontinuityEndpoint<K>>,
) {
    (unitig.left_exit(), unitig.right_exit())
}

fn walk_simple_stitched_component_coords(
    half_ends: &[HalfEnd],
    join_neighbor: &[u32],
    start: usize,
    path_id: u64,
    records: &mut Vec<StitchedCoordRecord>,
) {
    let record_start = records.len();
    let mut current = start;
    let mut rank = 0u64;
    let mut is_cycle = false;

    loop {
        let unitig_index = half_ends[current].unitig_index;
        let reverse = reverse_for_stitch_node(current);
        records.push(StitchedCoordRecord {
            path_id,
            rank,
            unitig_index,
            reverse,
            is_cycle: false,
        });
        rank += 1;

        let other = current ^ 1;
        let next = join_neighbor[other];
        if next == STITCH_NO_NODE {
            break;
        }
        if stitch_node_index(next) == start {
            is_cycle = true;
            break;
        }
        current = stitch_node_index(next);
    }

    if rank == 0 {
        records.truncate(record_start);
        return;
    }

    if is_cycle {
        for record in &mut records[record_start..] {
            record.is_cycle = true;
        }
    }
}

fn labels_overlap<const K: usize>(left: &[u8], right: &[u8]) -> bool {
    left.len() >= K && right.len() >= K && left[left.len() - K..] == right[..K]
}

fn labels_overlap_oriented_fast<const K: usize>(left: &[u8], right: &[u8], reverse: bool) -> bool {
    if left.len() < K || right.len() < K {
        return false;
    }

    let suffix = &left[left.len() - K..];
    if reverse {
        suffix
            .iter()
            .enumerate()
            .all(|(i, &base)| base == complement_ascii(right[right.len() - 1 - i]))
    } else {
        suffix == &right[..K]
    }
}

fn append_or_init_oriented_fast<const K: usize>(label: &mut Vec<u8>, next: &[u8], reverse: bool) {
    let start = if label.is_empty() { 0 } else { K };
    if !reverse {
        label.extend_from_slice(&next[start..]);
        return;
    }

    label.reserve(next.len().saturating_sub(start));
    for &base in next[..next.len() - start].iter().rev() {
        label.push(complement_ascii(base));
    }
}

#[inline]
fn reverse_complement_label_in_place(label: &mut [u8]) {
    let mut left = 0;
    let mut right = label.len();
    while left < right {
        right -= 1;
        if left == right {
            label[left] = complement_ascii(label[left]);
            break;
        }
        let left_base = label[left];
        label[left] = complement_ascii(label[right]);
        label[right] = complement_ascii(left_base);
        left += 1;
    }
}

fn normalize_stitched_cycle<const K: usize>(label: &[u8]) -> Vec<u8> {
    let mut graph = StitchCycleGraph::<K>::new();
    if graph.add_label(label).is_err() {
        return canonical_cycle_label(label.to_vec());
    }

    let mut labels = graph.contract();
    labels.sort_by_key(|candidate| std::cmp::Reverse(candidate.len()));
    labels
        .into_iter()
        .next()
        .map(canonical_label)
        .unwrap_or_else(|| canonical_cycle_label(label.to_vec()))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct StitchCycleEdge<const K: usize> {
    from: Kmer<K>,
    to: Kmer<K>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct StitchCycleKmer<const K: usize> {
    observed: Kmer<K>,
}

impl<const K: usize> StitchCycleKmer<K> {
    fn new(observed: Kmer<K>) -> Self {
        Self { observed }
    }

    fn canonical(self) -> Kmer<K> {
        self.observed.canonical()
    }

    fn in_canonical_form(self) -> bool {
        self.observed.is_canonical()
    }

    fn entrance_side(self) -> Side {
        if self.in_canonical_form() {
            Side::Front
        } else {
            Side::Back
        }
    }

    fn roll_forward(self, base: Base) -> Self {
        Self::new(self.observed.roll_forward(base))
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct StitchCycleWalk<const K: usize> {
    label: Vec<u8>,
    anchor: Kmer<K>,
}

impl<const K: usize> StitchCycleWalk<K> {
    fn init(v: StitchCycleKmer<K>) -> Self {
        Self {
            label: v.observed.to_ascii_string().into_bytes(),
            anchor: v.canonical(),
        }
    }

    fn extend(&mut self, v: StitchCycleKmer<K>, base: Base) -> bool {
        if v.canonical() == self.anchor {
            return false;
        }

        self.label.push(base.to_ascii());
        true
    }
}

struct StitchCycleGraph<const K: usize> {
    vertices: FastHashMap<Kmer<K>, VertexState>,
    unique_edges: BTreeSet<StitchCycleEdge<K>>,
}

impl<const K: usize> StitchCycleGraph<K> {
    fn new() -> Self {
        Self {
            vertices: FastHashMap::default(),
            unique_edges: BTreeSet::new(),
        }
    }

    fn add_label(&mut self, label: &[u8]) -> Result<(), ()> {
        if label.len() < K {
            return Ok(());
        }

        let last_vertex_offset = label.len() - K;
        let mut prev = None;
        for offset in 0..=last_vertex_offset {
            let directed = StitchCycleKmer::new(
                Kmer::<K>::from_ascii(&label[offset..offset + K]).map_err(|_| ())?,
            );
            let canonical = directed.canonical();
            let pred_base = if offset == 0 {
                Base::E
            } else {
                Base::from_ascii(label[offset - 1])
            };
            let succ_base = if offset == last_vertex_offset {
                Base::E
            } else {
                Base::from_ascii(label[offset + K])
            };
            let mut front = if directed.in_canonical_form() {
                pred_base
            } else {
                succ_base.complement()
            };
            let mut back = if directed.in_canonical_form() {
                succ_base
            } else {
                pred_base.complement()
            };

            if offset > 0 && Some(canonical) == prev {
                if directed.in_canonical_form() {
                    front = Base::E;
                } else {
                    back = Base::E;
                }
            }

            self.vertices
                .entry(canonical)
                .or_default()
                .update_edges(front, back);

            if let Some(from) = prev {
                self.unique_edges.insert(StitchCycleEdge {
                    from,
                    to: canonical,
                });
            }
            prev = Some(canonical);
        }

        Ok(())
    }

    fn contract(&mut self) -> Vec<Vec<u8>> {
        let mut unitigs = Vec::new();
        let mut vertices = self.vertices.keys().copied().collect::<Vec<_>>();
        vertices.sort_unstable();

        for v_hat in vertices {
            let Some(state) = self.vertices.get(&v_hat).copied() else {
                continue;
            };
            if state.is_visited() || state.is_isolated(1) {
                continue;
            }

            unitigs.push(self.extract_unitig(v_hat));
        }

        unitigs
    }

    fn extract_unitig(&mut self, v_hat: Kmer<K>) -> Vec<u8> {
        let (back_walk, back_is_cycle) = self.walk_unitig(v_hat, Side::Back);
        if back_is_cycle {
            return back_walk.label;
        }

        let (front_walk, _) = self.walk_unitig(v_hat, Side::Front);
        let mut label = reverse_complement_label(&front_walk.label);
        label.extend_from_slice(&back_walk.label[K..]);
        label
    }

    fn walk_unitig(&mut self, v_hat: Kmer<K>, start_side: Side) -> (StitchCycleWalk<K>, bool) {
        let icc_return_side = start_side.inverse();
        let mut v = if start_side == Side::Back {
            StitchCycleKmer::new(v_hat)
        } else {
            StitchCycleKmer::new(v_hat.reverse_complement())
        };
        let mut side = start_side;
        let mut walk = StitchCycleWalk::init(v);

        loop {
            let canonical = v.canonical();
            let Some(state) = self.vertices.get(&canonical).copied() else {
                return (walk, false);
            };
            let Some(vertex_state) = self.vertices.get_mut(&canonical) else {
                return (walk, false);
            };
            vertex_state.mark_visited();

            let mut edge = state.edge_at(side, 1);
            if edge == Base::N || edge == Base::E {
                return (walk, false);
            }

            if side == Side::Front {
                edge = edge.complement();
            }
            v = v.roll_forward(edge);

            let Some(next_state) = self.vertices.get(&v.canonical()).copied() else {
                return (walk, false);
            };
            side = v.entrance_side();
            if next_state.is_branching_side(side, 1) {
                return (walk, false);
            }
            if next_state.is_visited() {
                return (walk, v.canonical() == v_hat && side == icc_return_side);
            }

            if !walk.extend(v, edge) {
                return (walk, false);
            }
            side = side.inverse();
        }
    }
}

fn canonical_cycle_label(label: Vec<u8>) -> Vec<u8> {
    if label.is_empty() {
        return label;
    }
    let forward = minimal_rotation(&label);
    let reverse = minimal_rotation(&reverse_complement_label(&label));
    if reverse < forward { reverse } else { forward }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct DiagonalOtherEnd<const K: usize> {
    vertex: Kmer<K>,
    side_at_vertex: Side,
    side_at_current: Side,
    weight: u64,
    unitig_index: usize,
    unitig_exit_side: Side,
    is_phi: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct PartitionOtherEnd<const K: usize> {
    endpoint: MatrixEndpoint<K>,
    side_at_current: Side,
    weight: u64,
    in_same_part: bool,
    processed: bool,
}

struct PathInfoSlot<const K: usize> {
    tag: AtomicU64,
    key: UnsafeCell<MaybeUninit<Kmer<K>>>,
    value: UnsafeCell<MaybeUninit<PathInfo<K>>>,
}

// The `tag` atomic is the publication protocol: a writer claims a slot by
// CAS on the tag, fully initializes `key` and `value`, then releases the
// final tag; readers acquire the tag before touching either cell and never
// read a slot whose tag still marks it in-progress. A tag from an earlier
// generation marks the slot free, so `MaybeUninit` is never observed
// uninitialized outside that window.
unsafe impl<const K: usize> Sync for PathInfoSlot<K> {}

/// The K > 31 expansion table.
///
/// A tag's top 16 bits are the generation it was written in, and only tags
/// of the current generation are live: clearing the table between
/// partitions bumps the generation instead of storing to every slot, as
/// the compact table's epochs do. The table is sized for the largest
/// partition, at half load at most.
struct ConcurrentPathInfoTable<const K: usize> {
    slots: Vec<PathInfoSlot<K>>,
    mask: usize,
    /// The live generation, in `1..=MAX_GENERATION`.
    generation: AtomicU64,
}

struct CompactPathInfoSlot {
    key: AtomicU64,
    path_id: AtomicU64,
    rank_and_flags: AtomicU64,
    epoch: AtomicU8,
}

const _: () = assert!(std::mem::size_of::<CompactPathInfoSlot>() == 32);

#[derive(Clone, Copy)]
struct CompactExpansionPathInfo {
    path_id: u64,
    rank_and_flags: u64,
}

impl CompactExpansionPathInfo {
    #[inline(always)]
    fn new(path_id: u64, rank: u64, exit_side: Side, is_cycle: bool) -> Self {
        let flags = u64::from(exit_side == Side::Back) | (u64::from(is_cycle) << 1);
        Self {
            path_id,
            rank_and_flags: (rank << 2) | flags,
        }
    }

    #[inline(always)]
    fn rank(self) -> u64 {
        self.rank_and_flags >> 2
    }

    #[inline(always)]
    fn exit_side(self) -> Side {
        if self.rank_and_flags & 1 == 0 {
            Side::Front
        } else {
            Side::Back
        }
    }

    #[inline(always)]
    fn is_cycle(self) -> bool {
        self.rank_and_flags & 2 != 0
    }
}

struct CompactPathInfoTable {
    slots: Vec<CompactPathInfoSlot>,
    mask: usize,
    key_mask: u64,
    generation: AtomicU8,
}

impl CompactPathInfoTable {
    fn with_max_entries(max_entries: usize, k: usize) -> Self {
        debug_assert!(k <= 31);
        let capacity = max_entries
            // Match C++'s expansion map sizing. Expansion performs several
            // lookups per edge, so its 50% maximum load is materially faster
            // than the denser contraction-table sizing at scale.
            .saturating_mul(2)
            .next_power_of_two()
            .max(8);
        let key_mask = (1u64 << (2 * k)) - 1;
        Self {
            slots: (0..capacity)
                .map(|_| CompactPathInfoSlot {
                    key: AtomicU64::new(0),
                    path_id: AtomicU64::new(0),
                    rank_and_flags: AtomicU64::new(0),
                    epoch: AtomicU8::new(0),
                })
                .collect(),
            mask: capacity - 1,
            key_mask,
            generation: AtomicU8::new(0),
        }
    }

    fn clear(&self) {
        let current = self.generation.load(Ordering::Relaxed);
        let mut next = current.wrapping_add(1);
        if next == 0 || next == u8::MAX {
            self.slots
                .par_iter()
                .for_each(|slot| slot.epoch.store(0, Ordering::Relaxed));
            next = 1;
        }
        self.generation.store(next, Ordering::Relaxed);
    }

    fn insert<const K: usize>(&self, vertex: Kmer<K>, value: PathInfo<K>) -> bool {
        let flags = u8::from(value.exit_side == Side::Back) | (u8::from(value.is_cycle) << 1);
        self.insert_raw(
            vertex.as_u128() as u64,
            value.path_id.as_u128() as u64,
            value.rank,
            flags,
        )
    }

    #[inline(always)]
    fn insert_compact<const K: usize>(
        &self,
        vertex: Kmer<K>,
        value: CompactExpansionPathInfo,
    ) -> bool {
        self.insert_raw(
            vertex.as_u128() as u64,
            value.path_id,
            value.rank(),
            value.rank_and_flags as u8 & 3,
        )
    }

    #[inline(always)]
    fn insert_raw(&self, key: u64, path_id: u64, rank: u64, flags: u8) -> bool {
        debug_assert!(rank <= (u64::MAX >> 2));
        debug_assert!(flags < 4);
        self.insert_packed(key, path_id, (rank << 2) | u64::from(flags))
    }

    #[inline(always)]
    fn insert_packed(&self, key: u64, path_id: u64, rank_and_flags: u64) -> bool {
        const BUSY: u8 = u8::MAX;
        debug_assert_eq!(key & !self.key_mask, 0);
        let generation = self.generation.load(Ordering::Relaxed);
        let mut idx = wyhash_u64(key, 0) as usize & self.mask;
        loop {
            let slot = &self.slots[idx];
            let observed_epoch = slot.epoch.load(Ordering::Acquire);
            if observed_epoch == generation {
                if slot.key.load(Ordering::Relaxed) == key {
                    return false;
                }
                idx = (idx + 1) & self.mask;
                continue;
            }
            if observed_epoch == BUSY {
                std::hint::spin_loop();
                continue;
            }
            if slot
                .epoch
                .compare_exchange(observed_epoch, BUSY, Ordering::AcqRel, Ordering::Acquire)
                .is_ok()
            {
                // Parallel loading only inserts values; lookups begin after the
                // worker pool joins. Later diagonal inserts are single-threaded.
                slot.key.store(key, Ordering::Relaxed);
                slot.path_id.store(path_id, Ordering::Relaxed);
                slot.rank_and_flags.store(rank_and_flags, Ordering::Relaxed);
                slot.epoch.store(generation, Ordering::Release);
                return true;
            }
        }
    }

    #[inline(always)]
    fn get<const K: usize>(&self, vertex: Kmer<K>) -> Option<PathInfo<K>> {
        let value = self.get_compact(vertex)?;
        Some(PathInfo {
            path_id: Kmer::from_bits(value.path_id as u128),
            rank: value.rank(),
            exit_side: value.exit_side(),
            is_cycle: value.is_cycle(),
        })
    }

    #[inline(always)]
    fn get_compact<const K: usize>(&self, vertex: Kmer<K>) -> Option<CompactExpansionPathInfo> {
        self.get_compact_raw(vertex.as_u128() as u64)
    }

    #[inline(always)]
    fn get_compact_raw(&self, key: u64) -> Option<CompactExpansionPathInfo> {
        let generation = self.generation.load(Ordering::Relaxed);
        let mut idx = wyhash_u64(key, 0) as usize & self.mask;
        loop {
            let slot = &self.slots[idx];
            if slot.epoch.load(Ordering::Acquire) != generation {
                return None;
            }
            if slot.key.load(Ordering::Relaxed) == key {
                let path_id = slot.path_id.load(Ordering::Relaxed);
                let rank_and_flags = slot.rank_and_flags.load(Ordering::Relaxed);
                return Some(CompactExpansionPathInfo {
                    path_id,
                    rank_and_flags,
                });
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

enum ExpansionPathInfoTable<const K: usize> {
    Compact(CompactPathInfoTable),
    Wide(ConcurrentPathInfoTable<K>),
}

impl<const K: usize> ExpansionPathInfoTable<K> {
    fn with_max_entries(max_entries: usize) -> Self {
        if K <= 31 {
            Self::Compact(CompactPathInfoTable::with_max_entries(max_entries, K))
        } else {
            Self::Wide(ConcurrentPathInfoTable::with_max_entries(max_entries))
        }
    }

    fn clear(&self) {
        match self {
            Self::Compact(table) => table.clear(),
            Self::Wide(table) => table.clear(),
        }
    }

    #[inline(always)]
    fn insert(&self, vertex: Kmer<K>, value: PathInfo<K>) -> bool {
        match self {
            Self::Compact(table) => table.insert(vertex, value),
            Self::Wide(table) => table.insert(vertex, value),
        }
    }

    #[inline(always)]
    fn get(&self, vertex: Kmer<K>) -> Option<PathInfo<K>> {
        match self {
            Self::Compact(table) => table.get(vertex),
            Self::Wide(table) => table.get(vertex),
        }
    }

    /// The packed form of [`get`](Self::get), for both widths.
    ///
    /// A wide path id is a dense integer assigned per meta-vertex, not a
    /// k-mer, so it fits the compact form's `u64` even when the *vertex* it is
    /// keyed by does not. That is what lets one streaming expansion loop serve
    /// both widths.
    #[inline(always)]
    fn get_compact(&self, vertex: Kmer<K>) -> Option<CompactExpansionPathInfo> {
        match self {
            Self::Compact(table) => table.get_compact(vertex),
            Self::Wide(table) => table.get(vertex).map(|info| {
                CompactExpansionPathInfo::new(
                    info.path_id.as_u128() as u64,
                    info.rank,
                    info.exit_side,
                    info.is_cycle,
                )
            }),
        }
    }

    #[inline(always)]
    fn insert_compact(&self, vertex: Kmer<K>, value: CompactExpansionPathInfo) -> bool {
        match self {
            Self::Compact(table) => table.insert_compact(vertex, value),
            Self::Wide(_) => unreachable!("compact path info is only used for k <= 31"),
        }
    }

    #[inline(always)]
    fn insert_compact_record(&self, record: CompactVertexPathInfoRecord) -> bool {
        match self {
            Self::Compact(table) => table.insert_packed(
                record.vertex,
                record.path_id,
                u64::from(record.rank_and_flags),
            ),
            Self::Wide(_) => unreachable!("compact path info is only used for k <= 31"),
        }
    }

    fn capacity(&self) -> usize {
        match self {
            Self::Compact(table) => table.slots.len(),
            Self::Wide(table) => table.slots.len(),
        }
    }

    fn slot_size(&self) -> usize {
        match self {
            Self::Compact(_) => std::mem::size_of::<CompactPathInfoSlot>(),
            Self::Wide(_) => std::mem::size_of::<PathInfoSlot<K>>(),
        }
    }

    #[inline(always)]
    fn insert_encoded(&self, bytes: &[u8]) -> bool {
        match self {
            Self::Compact(table) => {
                if discontinuity_edge_kmer_bytes::<K>() != 8 {
                    let record = decoded_vertex_path_info_record::<K>(bytes);
                    return table.insert(record.vertex, record.info);
                }
                let mut key = [0u8; 8];
                key.copy_from_slice(&bytes[..8]);
                let mut path_id = [0u8; 8];
                path_id.copy_from_slice(&bytes[8..16]);
                let mut rank = [0u8; 4];
                rank.copy_from_slice(&bytes[16..20]);
                table.insert_packed(
                    u64::from_le_bytes(key),
                    u64::from_le_bytes(path_id),
                    u64::from(u32::from_le_bytes(rank)),
                )
            }
            Self::Wide(table) => {
                let record = decoded_vertex_path_info_record::<K>(bytes);
                table.insert(record.vertex, record.info)
            }
        }
    }
}

impl<const K: usize> ConcurrentPathInfoTable<K> {
    /// A tag's low bits: 1 while the slot is being written, otherwise the
    /// key's fingerprint, at least 2. A never-written slot's tag is 0, of
    /// generation 0, which is never live.
    const STATE_BITS: u32 = 48;
    const BUSY: u64 = 1;
    const MAX_GENERATION: u64 = (1 << (64 - Self::STATE_BITS)) - 1;

    fn with_max_entries(max_entries: usize) -> Self {
        let capacity = max_entries.saturating_mul(2).next_power_of_two().max(8);
        Self {
            slots: (0..capacity)
                .map(|_| PathInfoSlot {
                    tag: AtomicU64::new(0),
                    key: UnsafeCell::new(MaybeUninit::uninit()),
                    value: UnsafeCell::new(MaybeUninit::uninit()),
                })
                .collect(),
            mask: capacity - 1,
            generation: AtomicU64::new(1),
        }
    }

    /// The published tag of `vertex` in `generation`. The fingerprint takes
    /// the hash's high bits; its low bits pick the slot.
    #[inline]
    fn tag(generation: u64, vertex: Kmer<K>) -> u64 {
        (generation << Self::STATE_BITS) | (vertex.hash64(0) >> (64 - Self::STATE_BITS)).max(2)
    }

    #[inline]
    fn busy(generation: u64) -> u64 {
        (generation << Self::STATE_BITS) | Self::BUSY
    }

    /// Whether `tag` holds a live entry, or a write of one, in `generation`.
    #[inline]
    fn is_live(tag: u64, generation: u64) -> bool {
        tag >> Self::STATE_BITS == generation
    }

    /// Empties the table by starting a new generation; every slot is
    /// rewritten only once the generations run out.
    fn clear(&self) {
        let mut next = self.generation.load(Ordering::Relaxed) + 1;
        if next > Self::MAX_GENERATION {
            self.slots
                .par_iter()
                .for_each(|slot| slot.tag.store(0, Ordering::Relaxed));
            next = 1;
        }
        self.generation.store(next, Ordering::Relaxed);
    }

    fn insert(&self, vertex: Kmer<K>, value: PathInfo<K>) -> bool {
        let generation = self.generation.load(Ordering::Relaxed);
        let tag = Self::tag(generation, vertex);
        let busy = Self::busy(generation);
        let mut idx = vertex.hash64(0) as usize & self.mask;
        loop {
            let slot = &self.slots[idx];
            let observed = slot.tag.load(Ordering::Acquire);
            if !Self::is_live(observed, generation) {
                if slot
                    .tag
                    .compare_exchange(observed, busy, Ordering::Acquire, Ordering::Relaxed)
                    .is_ok()
                {
                    unsafe {
                        (*slot.key.get()).write(vertex);
                        (*slot.value.get()).write(value);
                    }
                    slot.tag.store(tag, Ordering::Release);
                    return true;
                }
                // Someone else claimed this slot between the load and the
                // exchange. Re-read it rather than probing on: the winner may
                // be inserting this very key, and skipping past would store a
                // second entry for it. The compact table gets this right by
                // re-examining the slot on a failed exchange.
                continue;
            }
            if observed == busy {
                std::hint::spin_loop();
                continue;
            }
            if observed == tag && unsafe { (*slot.key.get()).assume_init() == vertex } {
                return false;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn get(&self, vertex: Kmer<K>) -> Option<PathInfo<K>> {
        let generation = self.generation.load(Ordering::Relaxed);
        let tag = Self::tag(generation, vertex);
        let busy = Self::busy(generation);
        let mut idx = vertex.hash64(0) as usize & self.mask;
        loop {
            let slot = &self.slots[idx];
            let observed = slot.tag.load(Ordering::Acquire);
            if !Self::is_live(observed, generation) {
                return None;
            }
            if observed == busy {
                std::hint::spin_loop();
                continue;
            }
            if observed == tag && unsafe { (*slot.key.get()).assume_init() == vertex } {
                return Some(unsafe { (*slot.value.get()).assume_init() });
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

#[derive(Clone, Copy)]
struct CompactPartitionOtherEnd {
    endpoint: u64,
    weight: u16,
    flags: u8,
}

impl CompactPartitionOtherEnd {
    const PHI: u8 = 1 << 4;

    fn pack<const K: usize>(end: PartitionOtherEnd<K>) -> Self {
        let (endpoint, endpoint_side, phi) = match end.endpoint {
            MatrixEndpoint::Phi => (0, Side::Front, true),
            MatrixEndpoint::Vertex(endpoint) => {
                (endpoint.vertex.as_u128() as u64, endpoint.side, false)
            }
        };
        let mut flags = u8::from(endpoint_side == Side::Back)
            | (u8::from(end.side_at_current == Side::Back) << 1)
            | (u8::from(end.in_same_part) << 2)
            | (u8::from(end.processed) << 3);
        if phi {
            flags |= Self::PHI;
        }
        Self {
            endpoint,
            weight: u16::try_from(end.weight).expect("partition edge weight fits u16"),
            flags,
        }
    }

    fn unpack<const K: usize>(self) -> PartitionOtherEnd<K> {
        let side = |bit| {
            if self.flags & bit == 0 {
                Side::Front
            } else {
                Side::Back
            }
        };
        PartitionOtherEnd {
            endpoint: if self.flags & Self::PHI != 0 {
                MatrixEndpoint::Phi
            } else {
                MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                    vertex: Kmer::from_bits(self.endpoint as u128),
                    side: side(1),
                })
            },
            side_at_current: side(1 << 1),
            weight: u64::from(self.weight),
            in_same_part: self.flags & (1 << 2) != 0,
            processed: self.flags & (1 << 3) != 0,
        }
    }
}

struct AtomicPartitionSlot {
    key: AtomicU64,
    value: UnsafeCell<MaybeUninit<CompactPartitionOtherEnd>>,
}

unsafe impl Sync for AtomicPartitionSlot {}

struct AtomicPartitionTable<const K: usize> {
    slots: Vec<AtomicPartitionSlot>,
    mask: usize,
}

impl<const K: usize> AtomicPartitionTable<K> {
    const EMPTY: u64 = u64::MAX;
    const LOCKED: u64 = 1 << 63;
    const HASH_SEED: u64 = 0xAAAA_AAAA_5555_5555;

    #[inline(always)]
    fn index(&self, vertex: Kmer<K>) -> usize {
        vertex.hash64(Self::HASH_SEED) as usize & self.mask
    }

    /// Sizes the atomic table for a partition; the production path sizes it once for the whole run.
    fn with_max_entries(max_entries: usize) -> Self {
        let capacity = max_entries
            .saturating_mul(4)
            .div_ceil(3)
            .next_power_of_two()
            .max(8);
        Self {
            slots: (0..capacity)
                .map(|_| AtomicPartitionSlot {
                    key: AtomicU64::new(Self::EMPTY),
                    value: UnsafeCell::new(MaybeUninit::uninit()),
                })
                .collect(),
            mask: capacity - 1,
        }
    }

    /// Reads the entry in slot `idx`, which this column claimed, and empties
    /// the slot.
    fn take_slot(&self, idx: usize) -> (Kmer<K>, PartitionOtherEnd<K>) {
        let slot = &self.slots[idx];
        let key = slot.key.load(Ordering::Relaxed);
        debug_assert!(
            key & Self::LOCKED == 0,
            "claimed slot {idx} is not published"
        );
        let value = unsafe { (*slot.value.get()).assume_init() }.unpack::<K>();
        slot.key.store(Self::EMPTY, Ordering::Relaxed);
        (Kmer::from_bits(key as u128), value)
    }

    #[cfg(test)]
    fn live_slots(&self) -> usize {
        self.slots
            .iter()
            .filter(|slot| slot.key.load(Ordering::Relaxed) != Self::EMPTY)
            .count()
    }

    fn absorb_prepared(
        &self,
        vertex: Kmer<K>,
        incoming: PartitionOtherEnd<K>,
        partition: usize,
        vertex_partitions: usize,
        out: &mut PartitionAbsorbOutput<K>,
    ) {
        let key = vertex.as_u128() as u64;
        debug_assert!(K <= 31 && key != Self::EMPTY);
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.key.load(Ordering::Acquire);
            if observed == key {
                if slot
                    .key
                    .compare_exchange_weak(
                        key,
                        key | Self::LOCKED,
                        Ordering::Acquire,
                        Ordering::Relaxed,
                    )
                    .is_err()
                {
                    std::hint::spin_loop();
                    continue;
                }
                let existing = unsafe { (*slot.value.get()).assume_init() }.unpack::<K>();
                if existing.endpoint.is_phi() && incoming.endpoint.is_phi() {
                    out.meta_vertices.push(two_weight_meta_vertex(
                        vertex,
                        partition,
                        incoming.side_at_current,
                        incoming.weight,
                        existing.weight,
                        false,
                    ));
                } else if !existing.in_same_part {
                    out.edges.push(prepare_existing_blocked_edge(
                        join_other_ends(
                            incoming.endpoint,
                            existing.endpoint,
                            incoming.weight + existing.weight,
                        ),
                        vertex_partitions,
                    ));
                }
                let mut updated = existing;
                if updated.in_same_part {
                    updated = incoming;
                }
                updated.processed = true;
                unsafe { (*slot.value.get()).write(CompactPartitionOtherEnd::pack(updated)) };
                slot.key.store(key, Ordering::Release);
                return;
            }
            if observed == Self::EMPTY {
                if slot
                    .key
                    .compare_exchange_weak(
                        Self::EMPTY,
                        Self::LOCKED,
                        Ordering::Acquire,
                        Ordering::Relaxed,
                    )
                    .is_err()
                {
                    std::hint::spin_loop();
                    continue;
                }
                unsafe { (*slot.value.get()).write(CompactPartitionOtherEnd::pack(incoming)) };
                slot.key.store(key, Ordering::Release);
                out.claimed.push(idx);
                return;
            }
            if observed & Self::LOCKED != 0 {
                std::hint::spin_loop();
                continue;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn get(&self, vertex: Kmer<K>) -> Option<PartitionOtherEnd<K>> {
        let key = vertex.as_u128() as u64;
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.key.load(Ordering::Acquire);
            if observed == key {
                return Some(unsafe { (*slot.value.get()).assume_init() }.unpack::<K>());
            }
            if observed == Self::EMPTY {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn mark_processed(&self, vertex: Kmer<K>) {
        let key = vertex.as_u128() as u64;
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.key.load(Ordering::Relaxed);
            if observed == key {
                let mut value = unsafe { (*slot.value.get()).assume_init() }.unpack::<K>();
                value.processed = true;
                unsafe { (*slot.value.get()).write(CompactPartitionOtherEnd::pack(value)) };
                return;
            }
            assert_ne!(observed, Self::EMPTY, "partition endpoint disappeared");
            idx = (idx + 1) & self.mask;
        }
    }
}

/// The K > 31 twin of [`AtomicPartitionSlot`].
///
/// The compact slot packs the vertex into its `key` word and uses that word as
/// both the identity and the lock, which two-word k-mers cannot do. Here a
/// separate tag word carries the state -- empty, locked, or a published hash
/// tag -- and the key lives beside the value. Nothing else about the protocol
/// differs, so both tables absorb, join, and sweep identically.
struct WidePartitionSlot<const K: usize> {
    tag: AtomicU64,
    key: UnsafeCell<MaybeUninit<Kmer<K>>>,
    value: UnsafeCell<MaybeUninit<PartitionOtherEnd<K>>>,
}

unsafe impl<const K: usize> Sync for WidePartitionSlot<K> {}

struct WidePartitionTable<const K: usize> {
    slots: Vec<WidePartitionSlot<K>>,
    mask: usize,
}

impl<const K: usize> WidePartitionTable<K> {
    const EMPTY: u64 = 0;
    const LOCKED: u64 = 1;
    const HASH_SEED: u64 = 0xAAAA_AAAA_5555_5555;

    /// Published tags avoid both sentinels, so a tag never reads as a state.
    #[inline(always)]
    fn tag(vertex: Kmer<K>) -> u64 {
        vertex.hash64(Self::HASH_SEED) | (1 << 63)
    }

    #[inline(always)]
    fn index(&self, vertex: Kmer<K>) -> usize {
        vertex.hash64(Self::HASH_SEED) as usize & self.mask
    }

    fn with_max_entries(max_entries: usize) -> Self {
        let capacity = max_entries
            .saturating_mul(4)
            .div_ceil(3)
            .next_power_of_two()
            .max(8);
        Self {
            slots: (0..capacity)
                .map(|_| WidePartitionSlot {
                    tag: AtomicU64::new(Self::EMPTY),
                    key: UnsafeCell::new(MaybeUninit::uninit()),
                    value: UnsafeCell::new(MaybeUninit::uninit()),
                })
                .collect(),
            mask: capacity - 1,
        }
    }

    /// Reads the entry in slot `idx`, which this column claimed, and empties
    /// the slot.
    fn take_slot(&self, idx: usize) -> (Kmer<K>, PartitionOtherEnd<K>) {
        let slot = &self.slots[idx];
        debug_assert!(
            slot.tag.load(Ordering::Relaxed) > Self::LOCKED,
            "claimed slot {idx} is not published"
        );
        let entry = unsafe {
            (
                (*slot.key.get()).assume_init(),
                (*slot.value.get()).assume_init(),
            )
        };
        slot.tag.store(Self::EMPTY, Ordering::Relaxed);
        entry
    }

    #[cfg(test)]
    fn live_slots(&self) -> usize {
        self.slots
            .iter()
            .filter(|slot| slot.tag.load(Ordering::Relaxed) != Self::EMPTY)
            .count()
    }

    fn absorb_prepared(
        &self,
        vertex: Kmer<K>,
        incoming: PartitionOtherEnd<K>,
        partition: usize,
        vertex_partitions: usize,
        out: &mut PartitionAbsorbOutput<K>,
    ) {
        let tag = Self::tag(vertex);
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.tag.load(Ordering::Acquire);
            if observed == Self::LOCKED {
                std::hint::spin_loop();
                continue;
            }
            if observed == Self::EMPTY {
                if slot
                    .tag
                    .compare_exchange_weak(
                        Self::EMPTY,
                        Self::LOCKED,
                        Ordering::Acquire,
                        Ordering::Relaxed,
                    )
                    .is_err()
                {
                    std::hint::spin_loop();
                    continue;
                }
                unsafe {
                    (*slot.key.get()).write(vertex);
                    (*slot.value.get()).write(incoming);
                }
                slot.tag.store(tag, Ordering::Release);
                out.claimed.push(idx);
                return;
            }
            if observed != tag || unsafe { (*slot.key.get()).assume_init() } != vertex {
                idx = (idx + 1) & self.mask;
                continue;
            }
            if slot
                .tag
                .compare_exchange_weak(tag, Self::LOCKED, Ordering::Acquire, Ordering::Relaxed)
                .is_err()
            {
                std::hint::spin_loop();
                continue;
            }
            let existing = unsafe { (*slot.value.get()).assume_init() };
            if existing.endpoint.is_phi() && incoming.endpoint.is_phi() {
                out.meta_vertices.push(two_weight_meta_vertex(
                    vertex,
                    partition,
                    incoming.side_at_current,
                    incoming.weight,
                    existing.weight,
                    false,
                ));
            } else if !existing.in_same_part {
                out.edges.push(prepare_existing_blocked_edge(
                    join_other_ends(
                        incoming.endpoint,
                        existing.endpoint,
                        incoming.weight + existing.weight,
                    ),
                    vertex_partitions,
                ));
            }
            let mut updated = existing;
            if updated.in_same_part {
                updated = incoming;
            }
            updated.processed = true;
            unsafe { (*slot.value.get()).write(updated) };
            slot.tag.store(tag, Ordering::Release);
            return;
        }
    }

    fn get(&self, vertex: Kmer<K>) -> Option<PartitionOtherEnd<K>> {
        let tag = Self::tag(vertex);
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.tag.load(Ordering::Acquire);
            if observed == Self::EMPTY {
                return None;
            }
            if observed == tag && unsafe { (*slot.key.get()).assume_init() } == vertex {
                return Some(unsafe { (*slot.value.get()).assume_init() });
            }
            idx = (idx + 1) & self.mask;
        }
    }

    fn mark_processed(&self, vertex: Kmer<K>) {
        let tag = Self::tag(vertex);
        let mut idx = self.index(vertex);
        loop {
            let slot = &self.slots[idx];
            let observed = slot.tag.load(Ordering::Relaxed);
            assert_ne!(observed, Self::EMPTY, "partition endpoint disappeared");
            if observed == tag && unsafe { (*slot.key.get()).assume_init() } == vertex {
                let mut value = unsafe { (*slot.value.get()).assume_init() };
                value.processed = true;
                unsafe { (*slot.value.get()).write(value) };
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// The parallel partition table, in whichever width this K needs.
///
/// Both arms run the same blocked contraction; only the slot layout differs.
/// Before this existed, K > 31 fell back to a single-threaded `HashMap` scan
/// per partition, which cost 15.0 s of a 30.6 s k = 55 build against 2.2 s for
/// the same graph at k = 31.
enum PartitionTable<const K: usize> {
    Compact(AtomicPartitionTable<K>),
    Wide(WidePartitionTable<K>),
}

impl<const K: usize> PartitionTable<K> {
    fn with_max_entries(max_entries: usize) -> Self {
        if K <= 31 {
            Self::Compact(AtomicPartitionTable::with_max_entries(max_entries))
        } else {
            Self::Wide(WidePartitionTable::with_max_entries(max_entries))
        }
    }

    fn slot_count(&self) -> usize {
        match self {
            Self::Compact(table) => table.slots.len(),
            Self::Wide(table) => table.slots.len(),
        }
    }

    fn slot_bytes(&self) -> usize {
        match self {
            Self::Compact(_) => std::mem::size_of::<AtomicPartitionSlot>(),
            Self::Wide(_) => std::mem::size_of::<WidePartitionSlot<K>>(),
        }
    }

    /// Slots holding an entry; zero between columns.
    #[cfg(test)]
    fn live_slots(&self) -> usize {
        match self {
            Self::Compact(table) => table.live_slots(),
            Self::Wide(table) => table.live_slots(),
        }
    }

    #[inline(always)]
    fn absorb_prepared(
        &self,
        vertex: Kmer<K>,
        incoming: PartitionOtherEnd<K>,
        partition: usize,
        vertex_partitions: usize,
        out: &mut PartitionAbsorbOutput<K>,
    ) {
        match self {
            Self::Compact(table) => {
                table.absorb_prepared(vertex, incoming, partition, vertex_partitions, out)
            }
            Self::Wide(table) => {
                table.absorb_prepared(vertex, incoming, partition, vertex_partitions, out)
            }
        }
    }

    #[inline(always)]
    fn get(&self, vertex: Kmer<K>) -> Option<PartitionOtherEnd<K>> {
        match self {
            Self::Compact(table) => table.get(vertex),
            Self::Wide(table) => table.get(vertex),
        }
    }

    #[inline(always)]
    fn mark_processed(&self, vertex: Kmer<K>) {
        match self {
            Self::Compact(table) => table.mark_processed(vertex),
            Self::Wide(table) => table.mark_processed(vertex),
        }
    }

    /// Runs `f` over every live entry and leaves the table empty.
    ///
    /// The scan's claimed slots are exactly the live ones, and each was
    /// claimed once this column, so the lists are disjoint and a slot can be
    /// emptied as soon as it is read. That replaces a sweep of the whole slot
    /// array and a full clear before the next column, both sized by the
    /// largest column rather than this one.
    ///
    /// The unprocessed-entry sweep is the one place that reads the table as
    /// storage rather than by key, so it is expressed here once instead of
    /// being written against either slot layout.
    fn drain_claimed<T, F>(&self, claimed: &[Vec<usize>], pool: &ThreadPool, f: F) -> Vec<T>
    where
        F: Fn(&mut dyn Iterator<Item = (Kmer<K>, PartitionOtherEnd<K>)>) -> T + Sync + Send,
        T: Send,
    {
        pool.install(|| match self {
            Self::Compact(table) => claimed
                .par_iter()
                .map(|slots| f(&mut slots.iter().map(|&idx| table.take_slot(idx))))
                .collect::<Vec<_>>(),
            Self::Wide(table) => claimed
                .par_iter()
                .map(|slots| f(&mut slots.iter().map(|&idx| table.take_slot(idx))))
                .collect::<Vec<_>>(),
        })
    }
}

fn absorb_partition_other_end<const K: usize>(
    vertex: Kmer<K>,
    incoming: PartitionOtherEnd<K>,
    partition: usize,
    table: &mut FastHashMap<Kmer<K>, PartitionOtherEnd<K>>,
    edges: &mut Vec<DiscontinuityEdge<K>>,
    meta_vertices: &mut Vec<SerialMetaVertex<K>>,
) {
    match table.get_mut(&vertex) {
        None => {
            table.insert(vertex, incoming);
        }
        Some(existing) => {
            if existing.endpoint.is_phi() && incoming.endpoint.is_phi() {
                meta_vertices.push(two_weight_meta_vertex(
                    vertex,
                    partition,
                    incoming.side_at_current,
                    incoming.weight,
                    existing.weight,
                    false,
                ));
            } else if existing.in_same_part {
                *existing = incoming;
            } else {
                edges.push(join_other_ends(
                    incoming.endpoint,
                    existing.endpoint,
                    incoming.weight + existing.weight,
                ));
            }
            existing.processed = true;
        }
    }
}

fn endpoint_in_partition<const K: usize>(
    matrix: &SerialEdgeMatrix<K>,
    edge: &DiscontinuityEdge<K>,
    partition: usize,
) -> Option<(MatrixEndpoint<K>, DiscontinuityEndpoint<K>)> {
    match (edge.first, edge.second) {
        (lower, MatrixEndpoint::Vertex(current))
            if matrix.partition(MatrixEndpoint::Vertex(current)) == partition =>
        {
            Some((lower, current))
        }
        (MatrixEndpoint::Vertex(current), lower)
            if matrix.partition(MatrixEndpoint::Vertex(current)) == partition =>
        {
            Some((lower, current))
        }
        _ => None,
    }
}

fn join_other_ends<const K: usize>(
    first: MatrixEndpoint<K>,
    second: MatrixEndpoint<K>,
    weight: u64,
) -> DiscontinuityEdge<K> {
    join_other_ends_with_phantom(first, second, weight, None)
}

fn join_other_ends_with_phantom<const K: usize>(
    first: MatrixEndpoint<K>,
    second: MatrixEndpoint<K>,
    weight: u64,
    phantom_unitig: Option<DiscontinuityEndpoint<K>>,
) -> DiscontinuityEdge<K> {
    DiscontinuityEdge {
        first,
        second,
        weight,
        unitig_bucket: 0,
        unitig_index: 0,
        unitig_exit_side: Side::Back,
        phantom_unitig,
        swapped: false,
    }
}

fn two_weight_meta_vertex<const K: usize>(
    vertex: Kmer<K>,
    partition: usize,
    side: Side,
    front_weight: u64,
    back_weight: u64,
    is_cycle: bool,
) -> SerialMetaVertex<K> {
    SerialMetaVertex {
        vertex,
        partition,
        entry_side: Side::Back,
        weight: if side == Side::Front {
            front_weight
        } else {
            back_weight
        },
        is_cycle,
    }
}

fn max_endpoint_partition<const K: usize>(
    matrix: &SerialEdgeMatrix<K>,
    first: MatrixEndpoint<K>,
    second: MatrixEndpoint<K>,
) -> usize {
    matrix.partition(first).max(matrix.partition(second))
}

fn edge_matrix_partition<const K: usize>(
    vertex_partitions: usize,
    endpoint: MatrixEndpoint<K>,
) -> usize {
    match endpoint {
        MatrixEndpoint::Phi => 0,
        MatrixEndpoint::Vertex(endpoint) => {
            ((endpoint.vertex.hash64(0) as usize) & (vertex_partitions - 1)) + 1
        }
    }
}

fn endpoint_sort_key<const K: usize>(endpoint: MatrixEndpoint<K>) -> (u8, u128, u8) {
    match endpoint {
        MatrixEndpoint::Phi => (0, 0, 0),
        MatrixEndpoint::Vertex(endpoint) => (1, endpoint.vertex.as_u128(), endpoint.side as u8),
    }
}

fn endpoint_id<const K: usize>(
    ids: &mut FastHashMap<EndpointKey<K>, usize>,
    adjacency: &mut Vec<Vec<(usize, u64, bool)>>,
    endpoint: MatrixEndpoint<K>,
) -> usize {
    let next = ids.len();
    *ids.entry(EndpointKey(endpoint)).or_insert_with(|| {
        adjacency.push(Vec::new());
        next
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SerialEdgeMatrixError {
    InvalidPartitionCount(usize),
}

impl std::fmt::Display for SerialEdgeMatrixError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::InvalidPartitionCount(count) => write!(
                f,
                "vertex partition count must be a non-zero power of two, got {count}"
            ),
        }
    }
}

impl std::error::Error for SerialEdgeMatrixError {}

pub fn emit_uncolored_discontinuity_inputs<const K: usize>(
    bucket_dir: impl AsRef<Path>,
    cutoff: u32,
) -> Result<DiscontinuityInputs<K>, DiscontinuityInputError> {
    emit_uncolored_discontinuity_inputs_with_threads::<K>(bucket_dir, cutoff, 1)
}

pub fn emit_uncolored_discontinuity_inputs_with_threads<const K: usize>(
    bucket_dir: impl AsRef<Path>,
    cutoff: u32,
    threads: usize,
) -> Result<DiscontinuityInputs<K>, DiscontinuityInputError> {
    if cutoff == 0 {
        return Err(DiscontinuityInputError::InvalidCutoff);
    }
    if threads == 0 {
        return Err(DiscontinuityInputError::InvalidThreadCount);
    }

    let (store, entries) = BucketStore::open_dir(bucket_dir.as_ref())?;
    let outputs = contract_local_subgraphs::<K>(&store, &entries, cutoff, threads)?;
    let mut inputs = DiscontinuityInputs::empty(DiscontinuityInputStats {
        input_buckets: entries.len(),
        ..DiscontinuityInputStats::default()
    });

    for output in outputs {
        inputs.stats.weak_superkmers += output.weak_superkmers;
        let label_offset = inputs.labels.len() as u64;
        inputs.labels.extend_from_slice(&output.labels);
        for mut unitig in output.unitigs {
            inputs.stats.local_unitigs += 1;
            inputs.stats.discontinuity_exits +=
                u64::from(unitig.left_exit().is_some()) + u64::from(unitig.right_exit().is_some());
            inputs.stats.unitig_bases += unitig.label_len as u64;
            unitig.label_start += label_offset;
            inputs.unitigs.push(unitig);
        }
    }

    Ok(inputs)
}

/// Contracts uncolored local bucket graphs directly into external streams.
///
/// This is the production local-contraction entry point. `threads` must be
/// nonzero, and `label_path` identifies the external label stream.
///
/// When `direct_output_path` names the final FASTA, trivial (exit-free) local
/// unitigs are written into it directly, since they need no further processing.
pub fn emit_uncolored_external_discontinuity_inputs_with_threads_in_dir<const K: usize>(
    bucket_dir: impl AsRef<Path>,
    cutoff: u32,
    threads: usize,
    label_path: impl AsRef<Path>,
    direct_output_path: Option<&Path>,
) -> Result<ExternalDiscontinuityInputs<K>, DiscontinuityInputError> {
    if cutoff == 0 {
        return Err(DiscontinuityInputError::InvalidCutoff);
    }
    if threads == 0 {
        return Err(DiscontinuityInputError::InvalidThreadCount);
    }
    let (store, entries) = BucketStore::open_dir(bucket_dir.as_ref())?;
    // At cutoff 1 an edge only needs to be present, which frees the edge
    // counts from the vertex state.
    if cutoff == 1 {
        contract_local_subgraphs_into_external_inputs::<K, Presence>(
            &store,
            &entries,
            cutoff,
            threads,
            label_path.as_ref(),
            None,
            direct_output_path,
            None,
            0,
        )
    } else {
        contract_local_subgraphs_into_external_inputs::<K, Counted>(
            &store,
            &entries,
            cutoff,
            threads,
            label_path.as_ref(),
            None,
            direct_output_path,
            None,
            0,
        )
    }
}

/// Contracts colored local bucket graphs directly into external streams.
///
/// Color runs are coalesced with local-unitig metadata and source sets are
/// deduplicated into the concurrent color repository.
pub fn emit_colored_external_discontinuity_inputs_with_threads_in_dir<const K: usize>(
    bucket_dir: impl AsRef<Path>,
    cutoff: u32,
    threads: usize,
    label_path: impl AsRef<Path>,
    color_path: impl AsRef<Path>,
    color_repository_dir: impl AsRef<Path>,
    num_colors: u32,
) -> Result<ExternalDiscontinuityInputs<K>, DiscontinuityInputError> {
    if cutoff == 0 {
        return Err(DiscontinuityInputError::InvalidCutoff);
    }
    if threads == 0 {
        return Err(DiscontinuityInputError::InvalidThreadCount);
    }
    let (store, entries) = BucketStore::open_dir(bucket_dir.as_ref())?;
    // Colored builds emit no trivial FASTA; every unitig carries colors. At
    // cutoff 1 edges are presence bits, freeing the counts from the state.
    if cutoff == 1 {
        contract_local_subgraphs_into_external_inputs::<K, ColoredPresence>(
            &store,
            &entries,
            cutoff,
            threads,
            label_path.as_ref(),
            Some(color_path.as_ref()),
            None,
            Some(color_repository_dir.as_ref()),
            num_colors,
        )
    } else {
        contract_local_subgraphs_into_external_inputs::<K, ColoredCounted>(
            &store,
            &entries,
            cutoff,
            threads,
            label_path.as_ref(),
            Some(color_path.as_ref()),
            None,
            Some(color_repository_dir.as_ref()),
            num_colors,
        )
    }
}

#[allow(clippy::too_many_arguments)]
fn contract_local_subgraphs_into_external_inputs<const K: usize, C: ColorSlot>(
    store: &BucketStore,
    entries: &[BucketManifestEntry],
    cutoff: u32,
    threads: usize,
    label_path: &Path,
    color_path: Option<&Path>,
    direct_output_path: Option<&Path>,
    color_repository_dir: Option<&Path>,
    num_colors: u32,
) -> Result<ExternalDiscontinuityInputs<K>, DiscontinuityInputError> {
    // C++ hands both colored and uncolored local contractions to expansion in
    // max-unitig coordinate buckets. The representation does not depend on
    // colors; keeping uncolored on the legacy global unitig/range stream adds
    // a full random-access materialization at scale.
    let mut inputs = DiscontinuityInputs::empty(DiscontinuityInputStats {
        input_buckets: entries.len(),
        ..DiscontinuityInputStats::default()
    });

    if let Some(parent) = label_path.parent() {
        fs::create_dir_all(parent).map_err(|source| DiscontinuityInputError::Io {
            path: parent.to_path_buf(),
            source,
        })?;
    }
    let file = File::create(label_path).map_err(|source| DiscontinuityInputError::Io {
        path: label_path.to_path_buf(),
        source,
    })?;
    let mut labels = BufWriter::with_capacity(8 * 1024 * 1024, file);
    let unitig_path = unitig_table_path_for_labels(label_path);
    let unitig_file = File::create(&unitig_path).map_err(|source| DiscontinuityInputError::Io {
        path: unitig_path.clone(),
        source,
    })?;
    let mut unitigs = BufWriter::with_capacity(8 * 1024 * 1024, unitig_file);
    // Trivial unitigs are already complete FASTA records, so when the caller
    // names the final output we write them straight into it. Collation then
    // appends past them instead of copying gigabytes through a single thread.
    let trivial_path = direct_output_path
        .map(Path::to_path_buf)
        .unwrap_or_else(|| label_path.with_extension("trivial.fa"));
    let trivial_file =
        File::create(&trivial_path).map_err(|source| DiscontinuityInputError::Io {
            path: trivial_path.clone(),
            source,
        })?;
    let mut trivial_output = BufWriter::with_capacity(8 * 1024 * 1024, trivial_file);
    let mut trivial_unitigs = 0u64;
    let mut trivial_bases = 0u64;
    let matrix_dir = unitig_path.with_file_name(format!(
        "{}.edge-matrix",
        unitig_path
            .file_name()
            .and_then(|name| name.to_str())
            .unwrap_or("unitigs")
    ));
    let mut edge_matrix = BlockedEdgeMatrix::create(&matrix_dir, DEFAULT_VERTEX_PARTITIONS)
        .map_err(serial_collation_to_input_error)?;
    let mut label_offset = 0u64;
    let mut ranges = Vec::new();
    // Distinct color sets are estimated from the weak-super-k-mer volume. The
    // ceiling bounds the primary table, and anything above it is diverted to the
    // overflow map: on 149,998 Salmonella assemblies the previous 48Mi ceiling
    // left 36,810,127 colors in overflow. `CF3_RS_EXPECTED_COLORS` overrides
    // the ceiling for measurement.
    let expected_color_ceiling = std::env::var("CF3_RS_EXPECTED_COLORS")
        .ok()
        .and_then(|value| value.parse::<u64>().ok())
        .filter(|value| *value > 0)
        .unwrap_or(DEFAULT_EXPECTED_COLOR_CEILING);
    let expected_colors = entries
        .iter()
        .map(|entry| entry.records)
        .sum::<u64>()
        .div_ceil(16)
        .min(expected_color_ceiling) as usize;
    let color_repository = color_path
        .map(|path| {
            // The repository is a deliverable, not scratch, so it defaults
            // beside the FASTA rather than inside the work directory.
            let dir = color_repository_dir
                .map(Path::to_path_buf)
                .unwrap_or_else(|| path.with_extension("color-repository"));
            ConcurrentColorRepository::create(
                dir,
                // The cap is load-bearing, not a tuning choice: a color
                // coordinate packs its worker index into 8 bits
                // (`ColorCoordinate`, state.rs), so more than 256 repository
                // workers would alias coordinates.
                threads.min(256),
                expected_colors.max(entries.len() * 8),
                num_colors,
            )
        })
        .transpose()?;
    let mut groups = local_bucket_groups(entries)?;
    groups.sort_by_key(|group| std::cmp::Reverse((group.stored_bytes, group.graph_id)));
    let workers = threads.min(groups.len().max(1));
    // Each bucket is owned by one contraction worker and becomes one independent
    // mapping task. More buckets than workers add open files and buffers without
    // exposing any additional parallelism in either phase.
    let local_unitig_bucket_count = if workers > 1 {
        local_unitig_bucket_plan(open_file_limit(), current_open_file_count(), workers)
    } else {
        0
    };
    let local_unitig_bucket_dir = unitig_path.with_extension("local-unitig-buckets");
    let mut local_unitig_writers = if local_unitig_bucket_count == 0 {
        None
    } else {
        if local_unitig_bucket_dir.exists() {
            fs::remove_dir_all(&local_unitig_bucket_dir).map_err(|source| {
                DiscontinuityInputError::Io {
                    path: local_unitig_bucket_dir.clone(),
                    source,
                }
            })?;
        }
        fs::create_dir_all(&local_unitig_bucket_dir).map_err(|source| {
            DiscontinuityInputError::Io {
                path: local_unitig_bucket_dir.clone(),
                source,
            }
        })?;
        Some(
            (1..=local_unitig_bucket_count)
                .map(|bucket_id| {
                    LocalUnitigBucketWriter::create(
                        &local_unitig_bucket_dir,
                        bucket_id as u16,
                        color_path.is_some(),
                    )
                    .map(Mutex::new)
                })
                .collect::<Result<Vec<_>, _>>()?,
        )
    };
    let mut color_run_writer = if workers == 1 {
        color_path.map(ColorRunSidecarWriter::create).transpose()?
    } else {
        None
    };
    let concurrent_color_runs = if workers > 1 && local_unitig_bucket_count == 0 {
        color_path
            .map(ConcurrentColorRunSidecarWriter::create)
            .transpose()?
    } else {
        None
    };
    let started = Instant::now();
    if groups.len() >= 1024 {
        eprintln!(
            "cuttlefish: contracting {} local subgraph(s) from {} bucket file(s) with {} worker(s)",
            groups.len(),
            entries.len(),
            workers
        );
    }

    let mut build_elapsed = Duration::default();
    let mut contract_elapsed = Duration::default();
    let mut sink_io_elapsed = Duration::default();
    let mut sink_bucket_elapsed = Duration::default();
    let mut sink_color_elapsed = Duration::default();
    let mut sink_edge_elapsed = Duration::default();
    let edge_writer_threads = if workers > 1 {
        local_edge_writer_count(workers)
    } else {
        0
    };

    if workers == 1 {
        let mut reusable_vertices = None;
        for (offset, group) in groups.iter().enumerate() {
            let output = contract_local_subgraph::<K, C>(
                store,
                group,
                cutoff,
                color_repository.as_ref(),
                &mut reusable_vertices,
                color_repository.is_none(),
                &mut LocalBuffers::default(),
            )?;
            SerialLocalOutput {
                trivial_output: &mut trivial_output,
                trivial_path: &trivial_path,
                labels: &mut labels,
                label_path,
                unitigs: &mut unitigs,
                unitig_path: &unitig_path,
                inputs: &mut inputs,
                edge_matrix: &mut edge_matrix,
                ranges: &mut ranges,
                color_run_writer: color_run_writer.as_mut(),
                trivial_unitigs: &mut trivial_unitigs,
                trivial_bases: &mut trivial_bases,
                label_offset: &mut label_offset,
                build_elapsed: &mut build_elapsed,
                contract_elapsed: &mut contract_elapsed,
            }
            .append(output)?;
            report_local_contraction_progress(offset + 1, groups.len(), started);
        }
    } else {
        let total_groups = groups.len();
        let next_group = AtomicUsize::new(0);
        let completed = Arc::new(AtomicUsize::new(0));
        let sink = ConcurrentLocalOutputSink::<K> {
            labels: labels
                .get_ref()
                .try_clone()
                .map_err(|source| DiscontinuityInputError::Io {
                    path: label_path.to_path_buf(),
                    source,
                })?,
            label_path,
            unitigs: unitigs.get_ref().try_clone().map_err(|source| {
                DiscontinuityInputError::Io {
                    path: unitig_path.clone(),
                    source,
                }
            })?,
            unitig_path: &unitig_path,
            next_label: AtomicU64::new(0),
            next_unitig: AtomicUsize::new(0),
            weak_superkmers: AtomicU64::new(0),
            discontinuity_exits: AtomicU64::new(0),
            unitig_bases: AtomicU64::new(0),
            build_nanos: AtomicU64::new(0),
            contract_nanos: AtomicU64::new(0),
            sink_io_nanos: AtomicU64::new(0),
            sink_bucket_nanos: AtomicU64::new(0),
            sink_color_nanos: AtomicU64::new(0),
            sink_edge_nanos: AtomicU64::new(0),
            ranges: Mutex::new(Vec::with_capacity(groups.len())),
            edge_writers: ConcurrentBlockedEdgeWriters::new(&edge_matrix)
                .with_spill_writers(workers, edge_writer_threads),
            color_repository: color_repository.as_ref(),
            color_runs: concurrent_color_runs.as_ref(),
            local_unitig_writers: local_unitig_writers.as_deref(),
            trivial_output: trivial_output.get_ref().try_clone().map_err(|source| {
                DiscontinuityInputError::Io {
                    path: trivial_path.clone(),
                    source,
                }
            })?,
            trivial_path: &trivial_path,
            next_trivial_byte: AtomicU64::new(0),
            trivial_unitigs: AtomicU64::new(0),
            trivial_bases: AtomicU64::new(0),
            marker: PhantomData,
        };
        let worker_result = std::thread::scope(|scope| {
            let sink = &sink;
            let close_spills = CloseEdgeSpills(sink.edge_writers.spills.as_ref());
            let writer_handles = (0..edge_writer_threads)
                .map(|_| scope.spawn(|| sink.edge_writers.run_spill_writer()))
                .collect::<Vec<_>>();
            let mut handles = Vec::new();
            for worker_id in 0..workers {
                let completed = Arc::clone(&completed);
                let next_group = &next_group;
                let groups = &groups;
                handles.push(scope.spawn(move || {
                    let mut reusable_vertices = None;
                    let mut buffers = LocalBuffers::default();
                    let mut edge_scratch = EdgeAppendScratch::default();
                    // Each worker rotates through its own contiguous span of
                    // buckets, so no two workers ever share one.
                    let buckets_per_worker = (local_unitig_bucket_count / workers.max(1)).max(1);
                    let mut bucket_rotation = 0usize;
                    loop {
                        let bucket_id = if local_unitig_bucket_count == 0 {
                            0
                        } else {
                            let owned = worker_id * buckets_per_worker
                                + bucket_rotation % buckets_per_worker;
                            bucket_rotation += 1;
                            (owned % local_unitig_bucket_count + 1) as u16
                        };
                        let group_idx = next_group.fetch_add(1, Ordering::Relaxed);
                        let Some(group) = groups.get(group_idx) else {
                            break;
                        };
                        let output = contract_local_subgraph::<K, C>(
                            store,
                            group,
                            cutoff,
                            sink.color_repository,
                            &mut reusable_vertices,
                            sink.color_repository.is_none(),
                            &mut buffers,
                        )
                        .and_then(|mut output| {
                            sink.write(&mut output, bucket_id, &mut edge_scratch)?;
                            buffers.recycle(output);
                            Ok(())
                        });
                        let done = completed.fetch_add(1, Ordering::Relaxed) + 1;
                        report_local_contraction_progress(done, total_groups, started);
                        let should_stop = output.is_err();
                        if should_stop {
                            return output;
                        }
                    }
                    Ok(())
                }));
            }
            let mut first_error = None;
            for handle in handles {
                let result = handle
                    .join()
                    .map_err(|_| DiscontinuityInputError::WorkerPanic)?;
                if let Err(err) = result
                    && first_error.is_none()
                {
                    first_error = Some(err);
                }
            }
            let workers_done = Instant::now();
            // The writer threads write the partly filled buffers too, in
            // parallel, and stop once the queue is closed and empty.
            if first_error.is_none() {
                sink.edge_writers.queue_partial_buffers();
            }
            drop(close_spills);
            for handle in writer_handles {
                handle
                    .join()
                    .map_err(|_| DiscontinuityInputError::WorkerPanic)?;
            }

            if let Some(err) = first_error {
                Err(err)
            } else {
                Ok(workers_done)
            }
        });
        if let Some(err) = sink.edge_writers.take_spill_error() {
            return Err(serial_collation_to_input_error(err));
        }
        let workers_done = worker_result?;
        sink.edge_writers
            .finish_into(&mut edge_matrix)
            .map_err(serial_collation_to_input_error)?;
        let edge_finish_elapsed = workers_done.elapsed();
        inputs.stats.weak_superkmers = sink.weak_superkmers.load(Ordering::Relaxed);
        inputs.stats.local_unitigs = sink.next_unitig.load(Ordering::Relaxed) as u64;
        trivial_unitigs = sink.trivial_unitigs.load(Ordering::Relaxed);
        trivial_bases = sink.trivial_bases.load(Ordering::Relaxed);
        inputs.stats.local_unitigs += trivial_unitigs;
        inputs.stats.discontinuity_exits = sink.discontinuity_exits.load(Ordering::Relaxed);
        inputs.stats.unitig_bases = sink.unitig_bases.load(Ordering::Relaxed);
        inputs.stats.unitig_bases += trivial_bases;
        build_elapsed = Duration::from_nanos(sink.build_nanos.load(Ordering::Relaxed));
        contract_elapsed = Duration::from_nanos(sink.contract_nanos.load(Ordering::Relaxed));
        sink_io_elapsed = Duration::from_nanos(sink.sink_io_nanos.load(Ordering::Relaxed));
        sink_bucket_elapsed = Duration::from_nanos(sink.sink_bucket_nanos.load(Ordering::Relaxed));
        sink_color_elapsed = Duration::from_nanos(sink.sink_color_nanos.load(Ordering::Relaxed));
        sink_edge_elapsed = Duration::from_nanos(sink.sink_edge_nanos.load(Ordering::Relaxed));
        ranges = sink
            .ranges
            .into_inner()
            .map_err(|_| DiscontinuityInputError::WorkerPanic)?;
        ranges.sort_by_key(|range| range.start_unitig);
        eprintln!(
            "cuttlefish: local edge-writer finalization {:.3}s",
            edge_finish_elapsed.as_secs_f64()
        );
        if let Some(spills) = &sink.edge_writers.spills {
            eprintln!("{}", spills.report(edge_writer_threads));
        }
        EDGE_BUFFER_LOCK_PROFILE.report("edge block buffers");
    }

    eprintln!(
        "cuttlefish: local worker time: bucket read/build {:.3}s, unitig walk {:.3}s",
        build_elapsed.as_secs_f64(),
        contract_elapsed.as_secs_f64()
    );
    let (replayed, reread) = (
        crate::subgraph::COLOR_PASS_REPLAYED.load(Ordering::Relaxed),
        crate::subgraph::COLOR_PASS_REREAD.load(Ordering::Relaxed),
    );
    if replayed + reread != 0 {
        eprintln!(
            "cuttlefish: color pass: {replayed} subgraph(s) replayed from the build pass, {reread} read their bucket again"
        );
    }
    if workers > 1 {
        eprintln!(
            "{}",
            local_sink_time_line(
                local_unitig_bucket_count != 0,
                concurrent_color_runs.is_some(),
                sink_io_elapsed,
                sink_bucket_elapsed,
                sink_color_elapsed,
                sink_edge_elapsed,
            )
        );
    }

    let stream_finish_started = Instant::now();
    labels
        .flush()
        .map_err(|source| DiscontinuityInputError::Io {
            path: label_path.to_path_buf(),
            source,
        })?;
    unitigs
        .flush()
        .map_err(|source| DiscontinuityInputError::Io {
            path: unitig_path.clone(),
            source,
        })?;
    trivial_output
        .flush()
        .map_err(|source| DiscontinuityInputError::Io {
            path: trivial_path.clone(),
            source,
        })?;
    drop(labels);
    drop(unitigs);
    edge_matrix
        .flush_all_with_threads(threads)
        .map_err(serial_collation_to_input_error)?;
    let stream_finish_elapsed = stream_finish_started.elapsed();
    let color_runs_started = Instant::now();
    let color_runs = match (color_run_writer, concurrent_color_runs) {
        (Some(writer), None) => Some(writer.finish()?),
        (None, Some(writer)) => Some(writer.finish()?),
        (None, None) => None,
        (Some(_), Some(_)) => unreachable!("color writers are mutually exclusive"),
    };
    let color_runs_elapsed = color_runs_started.elapsed();
    let unitig_buckets_started = Instant::now();
    let local_unitig_buckets = local_unitig_writers
        .take()
        .map(|writers| finish_local_unitig_writers(writers, workers))
        .transpose()?;
    let unitig_buckets_elapsed = unitig_buckets_started.elapsed();
    let color_repository_started = Instant::now();
    let color_repository = color_repository
        .map(|repository| repository.finish())
        .transpose()?;
    let color_repository_elapsed = color_repository_started.elapsed();
    if workers > 1 {
        eprintln!(
            "cuttlefish: local finalization detail: streams/matrix {:.3}s, color runs {:.3}s, unitig buckets {:.3}s, color repository {:.3}s",
            stream_finish_elapsed.as_secs_f64(),
            color_runs_elapsed.as_secs_f64(),
            unitig_buckets_elapsed.as_secs_f64(),
            color_repository_elapsed.as_secs_f64(),
        );
    }
    let trivial_is_output = direct_output_path.is_some();
    let trivial_fasta = if trivial_unitigs == 0 {
        // The final output is the caller's to keep even when it is still empty.
        if !trivial_is_output {
            let _ = fs::remove_file(&trivial_path);
        }
        None
    } else {
        Some((trivial_path, trivial_unitigs, trivial_bases))
    };
    Ok(ExternalDiscontinuityInputs {
        unitig_path,
        label_path: label_path.to_path_buf(),
        // Trivial uncolored unitigs are already in the direct FASTA artifact.
        unitigs: inputs.stats.local_unitigs.saturating_sub(trivial_unitigs) as usize,
        ranges,
        edge_matrix: Some(edge_matrix),
        color_runs,
        local_unitig_buckets,
        local_unitig_bucket_dir: (local_unitig_bucket_count != 0)
            .then(|| local_unitig_bucket_dir.clone()),
        trivial_fasta,
        trivial_is_output,
        color_repository,
        stats: inputs.stats,
    })
}

fn unitig_table_path_for_labels(label_path: &Path) -> PathBuf {
    let Some(file_name) = label_path.file_name().and_then(|name| name.to_str()) else {
        return label_path.with_extension("unitigs");
    };
    let unitig_name = if let Some(prefix) = file_name.strip_suffix("labels") {
        format!("{prefix}unitigs")
    } else {
        format!("{file_name}.unitigs")
    };
    label_path.with_file_name(unitig_name)
}

#[allow(clippy::too_many_arguments)]
/// Where the one-worker local-contraction path sends its results.
///
/// The counterpart to `ConcurrentLocalOutputSink`, and it exists for the same
/// reason that one does: the phase writes three streams, carries a running
/// offset into two of them, and accumulates into a further four structures.
/// Passed individually that was nineteen parameters, two of which had already
/// stopped being read.
struct SerialLocalOutput<'a, const K: usize> {
    trivial_output: &'a mut BufWriter<File>,
    trivial_path: &'a Path,
    labels: &'a mut BufWriter<File>,
    label_path: &'a Path,
    unitigs: &'a mut BufWriter<File>,
    unitig_path: &'a Path,
    inputs: &'a mut DiscontinuityInputs<K>,
    edge_matrix: &'a mut BlockedEdgeMatrix<K>,
    ranges: &'a mut Vec<ExternalLocalUnitigRange>,
    color_run_writer: Option<&'a mut ColorRunSidecarWriter>,
    /// Running totals the caller reads back once the groups are exhausted.
    trivial_unitigs: &'a mut u64,
    trivial_bases: &'a mut u64,
    label_offset: &'a mut u64,
    build_elapsed: &'a mut Duration,
    contract_elapsed: &'a mut Duration,
}

impl<const K: usize> SerialLocalOutput<'_, K> {
    fn append(&mut self, output: LocalContractionOutput<K>) -> Result<(), DiscontinuityInputError> {
        self.trivial_output
            .write_all(&output.trivial_fasta)
            .map_err(|source| DiscontinuityInputError::Io {
                path: self.trivial_path.to_path_buf(),
                source,
            })?;
        *self.trivial_unitigs += output.trivial_unitigs;
        *self.trivial_bases += output.trivial_bases;
        self.inputs.stats.local_unitigs += output.trivial_unitigs;
        self.inputs.stats.unitig_bases += output.trivial_bases;
        self.inputs.stats.weak_superkmers += output.weak_superkmers;
        // Index into the unitig file, which is not the reported unitig total.
        // Trivial self.unitigs -- those with no discontinuity exits -- go straight to
        // the output FASTA and are never written to `self.unitig_path`, so counting
        // them here would seek past the records that are, and would hand
        // `add_prepared_edges` a base that names the wrong unitig. The concurrent
        // sink keeps these separate by construction, tracking `next_unitig` for
        // the file and adding the trivial count only to the reported total.
        let start_unitig = usize::try_from(self.inputs.stats.local_unitigs - *self.trivial_unitigs)
            .unwrap_or(usize::MAX);
        let output_unitigs = output.unitigs.len();
        let output_label_len = output.labels.len() as u64;
        let color_start = self
            .color_run_writer
            .as_deref()
            .map(ColorRunSidecarWriter::position)
            .unwrap_or(0);
        if output_unitigs != 0 {
            self.ranges.push(ExternalLocalUnitigRange {
                start_unitig,
                unitigs: output_unitigs,
                label_start: *self.label_offset,
                label_len: output_label_len,
                color_start,
            });
        }
        self.labels
            .write_all(&output.labels)
            .map_err(|source| DiscontinuityInputError::Io {
                path: self.label_path.to_path_buf(),
                source,
            })?;
        self.edge_matrix
            .add_prepared_edges(&output.matrix_edges, start_unitig)
            .map_err(serial_collation_to_input_error)?;
        let output_colors = output.color_runs;
        // The color-run count must match the unitig count exactly: colored
        // sinks require one run slice per unitig, and colors without a
        // writer (or extras beyond the unitigs) are malformed input.
        let expected_colors = if self.color_run_writer.is_some() {
            output.unitigs.len()
        } else {
            0
        };
        if output_colors
            .as_ref()
            .map_or(expected_colors != 0, |colors| {
                colors.unitig_count() != expected_colors
            })
        {
            return Err(DiscontinuityInputError::MissingColorRuns);
        }
        for (index, mut unitig) in output.unitigs.into_iter().enumerate() {
            self.inputs.stats.local_unitigs += 1;
            self.inputs.stats.discontinuity_exits +=
                u64::from(unitig.left_exit().is_some()) + u64::from(unitig.right_exit().is_some());
            self.inputs.stats.unitig_bases += unitig.label_len as u64;
            unitig.label_start += *self.label_offset;
            write_discontinuity_unitig_record(self.unitigs, self.unitig_path, &unitig)?;
            if let Some(writer) = self.color_run_writer.as_deref_mut() {
                let runs = output_colors
                    .as_ref()
                    .map(|colors| colors.unitig(index))
                    .ok_or(DiscontinuityInputError::MissingColorRuns)?;
                writer.write_unitig(runs)?;
            }
        }
        *self.label_offset += output.labels.len() as u64;
        *self.build_elapsed += output.build_elapsed;
        *self.contract_elapsed += output.contract_elapsed;
        Ok(())
    }
}

fn write_discontinuity_unitig_record<const K: usize>(
    out: &mut impl Write,
    path: &Path,
    unitig: &DiscontinuityUnitig<K>,
) -> Result<(), DiscontinuityInputError> {
    let mut bytes = [0u8; 8];
    bytes[..4].copy_from_slice(&unitig.label_len.to_le_bytes());
    bytes[4] = unitig.flags;
    out.write_all(&bytes)
        .map_err(|source| DiscontinuityInputError::Io {
            path: path.to_path_buf(),
            source,
        })
}

/// Output vectors a contraction worker recycles from one subgraph to the next.
///
/// Every subgraph used to start these empty and grow them by doubling, then
/// drop them once written: 16,384 rounds of fresh allocation per build. Freed
/// pages go back to the kernel under jemalloc's decay, so the next subgraph
/// faults them in again. On 149,998 colored assemblies that churn cost about
/// 7 million extra page faults and ~1.5% of the unitig walk, and only stayed
/// hidden while a large partition phase had left freed memory to reuse.
#[derive(Default)]
struct LocalBuffers<const K: usize> {
    unitigs: Vec<DiscontinuityUnitig<K>>,
    labels: Vec<u8>,
    matrix_edges: Vec<PreparedBlockedEdge>,
    trivial_fasta: Vec<u8>,
}

impl<const K: usize> LocalBuffers<K> {
    /// Takes back a written output's vectors, emptied, for the next subgraph.
    fn recycle(&mut self, output: LocalContractionOutput<K>) {
        let LocalContractionOutput {
            mut unitigs,
            mut labels,
            mut matrix_edges,
            mut trivial_fasta,
            ..
        } = output;
        unitigs.clear();
        labels.clear();
        matrix_edges.clear();
        trivial_fasta.clear();
        self.unitigs = unitigs;
        self.labels = labels;
        self.matrix_edges = matrix_edges;
        self.trivial_fasta = trivial_fasta;
    }
}

struct LocalContractionOutput<const K: usize> {
    index: usize,
    weak_superkmers: u64,
    build_elapsed: Duration,
    contract_elapsed: Duration,
    unitigs: Vec<DiscontinuityUnitig<K>>,
    labels: Vec<u8>,
    matrix_edges: Vec<PreparedBlockedEdge>,
    color_runs: Option<UnitigColorRuns>,
    trivial_fasta: Vec<u8>,
    trivial_unitigs: u64,
    trivial_bases: u64,
}

struct ConcurrentLocalOutputSink<'a, const K: usize> {
    labels: File,
    label_path: &'a Path,
    unitigs: File,
    unitig_path: &'a Path,
    next_label: AtomicU64,
    next_unitig: AtomicUsize,
    weak_superkmers: AtomicU64,
    discontinuity_exits: AtomicU64,
    unitig_bases: AtomicU64,
    build_nanos: AtomicU64,
    contract_nanos: AtomicU64,
    sink_io_nanos: AtomicU64,
    /// Time in the local-unitig bucket writers, which take each subgraph's
    /// labels, unitig records and, in colored builds, color runs.
    sink_bucket_nanos: AtomicU64,
    /// Time writing color runs to their sidecar, which only colored builds
    /// without local-unitig buckets use.
    sink_color_nanos: AtomicU64,
    sink_edge_nanos: AtomicU64,
    ranges: Mutex<Vec<ExternalLocalUnitigRange>>,
    edge_writers: ConcurrentBlockedEdgeWriters,
    color_repository: Option<&'a ConcurrentColorRepository>,
    color_runs: Option<&'a ConcurrentColorRunSidecarWriter>,
    local_unitig_writers: Option<&'a [Mutex<LocalUnitigBucketWriter>]>,
    trivial_output: File,
    trivial_path: &'a Path,
    next_trivial_byte: AtomicU64,
    trivial_unitigs: AtomicU64,
    trivial_bases: AtomicU64,
    marker: PhantomData<[(); K]>,
}

impl<'a, const K: usize> ConcurrentLocalOutputSink<'a, K> {
    fn write(
        &self,
        output: &mut LocalContractionOutput<K>,
        unitig_bucket: u16,
        edge_scratch: &mut EdgeAppendScratch,
    ) -> Result<(), DiscontinuityInputError> {
        let io_started = Instant::now();
        if !output.trivial_fasta.is_empty() {
            let offset = self
                .next_trivial_byte
                .fetch_add(output.trivial_fasta.len() as u64, Ordering::Relaxed);
            self.trivial_output
                .write_all_at(&output.trivial_fasta, offset)
                .map_err(|source| DiscontinuityInputError::Io {
                    path: self.trivial_path.to_path_buf(),
                    source,
                })?;
            self.trivial_unitigs
                .fetch_add(output.trivial_unitigs, Ordering::Relaxed);
            self.trivial_bases
                .fetch_add(output.trivial_bases, Ordering::Relaxed);
        }
        let output_unitigs = output.unitigs.len();
        let unitig_base = self
            .next_unitig
            .fetch_add(output_unitigs, Ordering::Relaxed);
        let label_base = self
            .next_label
            .fetch_add(output.labels.len() as u64, Ordering::Relaxed);

        let bucket_local = unitig_bucket != 0;
        if !bucket_local {
            self.labels
                .write_all_at(&output.labels, label_base)
                .map_err(|source| DiscontinuityInputError::Io {
                    path: self.label_path.to_path_buf(),
                    source,
                })?;
        }

        let mut encoded_unitigs = Vec::with_capacity(output_unitigs * EXTERNAL_UNITIG_RECORD_LEN);
        let mut exits = 0u64;
        let mut bases = 0u64;
        for unitig in &mut output.unitigs {
            exits +=
                u64::from(unitig.left_exit().is_some()) + u64::from(unitig.right_exit().is_some());
            bases += u64::from(unitig.label_len);
            if !bucket_local {
                unitig.label_start += label_base;
                append_encoded_discontinuity_unitig_record(&mut encoded_unitigs, unitig);
            }
        }
        let unitig_offset = unitig_base
            .checked_mul(EXTERNAL_UNITIG_RECORD_LEN)
            .ok_or_else(|| DiscontinuityInputError::Io {
                path: self.unitig_path.to_path_buf(),
                source: std::io::Error::from(std::io::ErrorKind::FileTooLarge),
            })? as u64;
        if !bucket_local {
            self.unitigs
                .write_all_at(&encoded_unitigs, unitig_offset)
                .map_err(|source| DiscontinuityInputError::Io {
                    path: self.unitig_path.to_path_buf(),
                    source,
                })?;
        }
        self.sink_io_nanos.fetch_add(
            io_started.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );

        let color_started = Instant::now();
        let resolved_colors = if self.color_repository.is_some() {
            let runs = output
                .color_runs
                .take()
                .ok_or(DiscontinuityInputError::MissingColorRuns)?;
            if runs.unitig_count() != output_unitigs {
                return Err(DiscontinuityInputError::MissingColorRuns);
            }
            Some(runs)
        } else {
            None
        };
        let color_start = if let Some(writer) = self.color_runs {
            writer.write_unitigs(
                resolved_colors
                    .as_ref()
                    .ok_or(DiscontinuityInputError::MissingColorRuns)?,
            )?
        } else {
            0
        };
        let bucket_started = Instant::now();
        self.sink_color_nanos.fetch_add(
            bucket_started
                .duration_since(color_started)
                .as_nanos()
                .min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );
        let local_unitig_base = if unitig_bucket != 0 {
            let writers = self
                .local_unitig_writers
                .ok_or(DiscontinuityInputError::WorkerPanic)?;
            let writer = writers
                .get(unitig_bucket as usize - 1)
                .ok_or(DiscontinuityInputError::WorkerPanic)?;
            writer
                .lock()
                .map_err(|_| DiscontinuityInputError::WorkerPanic)?
                .write::<K>(&output.labels, &output.unitigs, resolved_colors.as_ref())?
        } else {
            unitig_base
        };
        self.sink_bucket_nanos.fetch_add(
            bucket_started
                .elapsed()
                .as_nanos()
                .min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );

        let edge_started = Instant::now();
        self.edge_writers
            .add_prepared_edges::<K>(
                &output.matrix_edges,
                local_unitig_base,
                unitig_bucket,
                edge_scratch,
            )
            .map_err(serial_collation_to_input_error)?;
        if output_unitigs != 0 && !bucket_local {
            self.ranges
                .lock()
                .map_err(|_| DiscontinuityInputError::WorkerPanic)?
                .push(ExternalLocalUnitigRange {
                    start_unitig: unitig_base,
                    unitigs: output_unitigs,
                    label_start: label_base,
                    label_len: output.labels.len() as u64,
                    color_start,
                });
        }
        self.sink_edge_nanos.fetch_add(
            edge_started.elapsed().as_nanos().min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );
        self.weak_superkmers
            .fetch_add(output.weak_superkmers, Ordering::Relaxed);
        self.discontinuity_exits.fetch_add(exits, Ordering::Relaxed);
        self.unitig_bases.fetch_add(bases, Ordering::Relaxed);
        self.build_nanos.fetch_add(
            output.build_elapsed.as_nanos().min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );
        self.contract_nanos.fetch_add(
            output.contract_elapsed.as_nanos().min(u128::from(u64::MAX)) as u64,
            Ordering::Relaxed,
        );
        Ok(())
    }
}

fn append_encoded_discontinuity_unitig_record<const K: usize>(
    output: &mut Vec<u8>,
    unitig: &DiscontinuityUnitig<K>,
) {
    output.extend_from_slice(&unitig.label_len.to_le_bytes());
    output.push(unitig.flags);
    output.extend_from_slice(&[0; 3]);
}

#[derive(Debug, Clone)]
struct LocalBucketGroup {
    index: usize,
    graph_id: usize,
    stored_bytes: u64,
    entries: Vec<BucketManifestEntry>,
}

/// How many times the recent mean vertex count a carried-over map may span
/// before allocating a fresh one is cheaper than clearing it.
const VERTEX_MAP_REUSE_SLACK: usize = 8;

/// Reciprocal weight of the newest subgraph in the running mean.
const VERTEX_MAP_MEAN_DECAY: usize = 8;

/// Capacity below which a map is always carried over, since clearing a small
/// table costs less than the branch deciding not to.
const VERTEX_MAP_ALWAYS_REUSE_CAPACITY: usize = 4096;

/// A vertex map carried to the next subgraph, with a running mean of the vertex
/// counts this worker has recently seen.
///
/// Clearing a map walks its capacity rather than its length, so one still sized
/// for an outlier bucket taxes every later subgraph. Comparing the capacity
/// against what this worker actually uses calibrates to the corpus without a
/// tuned constant per workload: uniform reference buckets keep their map, and
/// the heavy skew of read data drops it after an outlier.
struct ReusableVertexMap<const K: usize, C: ColorSlot> {
    map: LocalVertexMap<K, C>,
    mean_vertices: usize,
}

impl<const K: usize, C: ColorSlot> ReusableVertexMap<K, C> {
    /// Whether this map is small enough, relative to recent subgraphs, to clear
    /// rather than discard.
    fn worth_carrying(&self) -> bool {
        self.map.capacity()
            <= self
                .mean_vertices
                .saturating_mul(vertex_map_reuse_slack())
                .max(VERTEX_MAP_ALWAYS_REUSE_CAPACITY)
    }

    /// Folds `vertices` into the running mean.
    fn observe(mean: usize, vertices: usize) -> usize {
        if mean == 0 {
            return vertices;
        }
        (mean.saturating_mul(VERTEX_MAP_MEAN_DECAY - 1) + vertices) / VERTEX_MAP_MEAN_DECAY
    }
}

fn vertex_map_reuse_slack() -> usize {
    static SLACK: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *SLACK.get_or_init(|| {
        std::env::var("CF3_RS_VERTEX_REUSE_SLACK")
            .ok()
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(VERTEX_MAP_REUSE_SLACK)
    })
}

/// The in-memory contraction behind the reference and compatibility paths.
///
/// It keeps counting vertex states at every cutoff on purpose: it serves
/// small inputs where the state's size does not matter, and staying on the
/// general layout makes it an independent check on the presence-bit states
/// the production path uses at cutoff 1.
fn contract_local_subgraphs<const K: usize>(
    store: &BucketStore,
    entries: &[BucketManifestEntry],
    cutoff: u32,
    threads: usize,
) -> Result<Vec<LocalContractionOutput<K>>, DiscontinuityInputError> {
    let mut groups = local_bucket_groups(entries)?;
    groups.sort_by_key(|group| std::cmp::Reverse((group.stored_bytes, group.graph_id)));
    let workers = threads.min(groups.len().max(1));
    let started = Instant::now();
    if groups.len() >= 1024 {
        eprintln!(
            "cuttlefish: contracting {} local subgraph(s) from {} bucket file(s) with {} worker(s)",
            groups.len(),
            entries.len(),
            workers
        );
    }
    if workers == 1 {
        let mut outputs = Vec::with_capacity(groups.len());
        let mut reusable_vertices = None;
        for (offset, group) in groups.iter().enumerate() {
            outputs.push(contract_local_subgraph::<K, Counted>(
                store,
                group,
                cutoff,
                None,
                &mut reusable_vertices,
                false,
                &mut LocalBuffers::default(),
            )?);
            report_local_contraction_progress(offset + 1, groups.len(), started);
        }
        return Ok(outputs);
    }

    let total_groups = groups.len();
    let next_group = AtomicUsize::new(0);
    let completed = Arc::new(AtomicUsize::new(0));
    let mut outputs = std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _ in 0..workers {
            let completed = Arc::clone(&completed);
            let next_group = &next_group;
            let groups = &groups;
            handles.push(scope.spawn(move || {
                let mut chunk_outputs = Vec::new();
                let mut reusable_vertices = None;
                loop {
                    let group_idx = next_group.fetch_add(1, Ordering::Relaxed);
                    let Some(group) = groups.get(group_idx) else {
                        break;
                    };
                    chunk_outputs.push(contract_local_subgraph::<K, Counted>(
                        store,
                        group,
                        cutoff,
                        None,
                        &mut reusable_vertices,
                        false,
                        &mut LocalBuffers::default(),
                    )?);
                    let done = completed.fetch_add(1, Ordering::Relaxed) + 1;
                    report_local_contraction_progress(done, total_groups, started);
                }
                Ok::<_, DiscontinuityInputError>(chunk_outputs)
            }));
        }

        let mut outputs = Vec::with_capacity(entries.len());
        for handle in handles {
            outputs.extend(
                handle
                    .join()
                    .map_err(|_| DiscontinuityInputError::WorkerPanic)??,
            );
        }
        Ok::<_, DiscontinuityInputError>(outputs)
    })?;

    outputs.sort_by_key(|output| output.index);
    let build_elapsed = outputs
        .iter()
        .map(|output| output.build_elapsed)
        .sum::<Duration>();
    let contract_elapsed = outputs
        .iter()
        .map(|output| output.contract_elapsed)
        .sum::<Duration>();
    eprintln!(
        "cuttlefish: local worker time: bucket read/build {:.3}s, unitig walk {:.3}s",
        build_elapsed.as_secs_f64(),
        contract_elapsed.as_secs_f64()
    );
    Ok(outputs)
}

fn local_bucket_groups(
    entries: &[BucketManifestEntry],
) -> Result<Vec<LocalBucketGroup>, DiscontinuityInputError> {
    let mut by_graph = BTreeMap::<usize, Vec<BucketManifestEntry>>::new();
    for entry in entries {
        by_graph
            .entry(entry.graph_id)
            .or_default()
            .push(entry.clone());
    }

    by_graph
        .into_iter()
        .enumerate()
        .map(|(index, (graph_id, entries))| {
            // Containers answer this from the manifest. Whole-file buckets
            // still cost one stat each, which is 16,384 of them before the
            // longest-bucket-first sort can run at all.
            let stored_bytes = entries.iter().try_fold(0u64, |bytes, entry| {
                entry
                    .stored_bytes()
                    .map(|len| bytes.saturating_add(len))
                    .map_err(DiscontinuityInputError::from)
            })?;
            Ok(LocalBucketGroup {
                index,
                graph_id,
                stored_bytes,
                entries,
            })
        })
        .collect()
}

/// The concurrent local sink's timing line, which names each timer by what it
/// measured. With local-unitig buckets, the bucket writers take the labels,
/// unitig records and any color runs, so the direct writes carry only the
/// trivial unitigs. Without buckets, the direct writes carry the labels and
/// unitig records, and color runs go to their sidecar.
fn local_sink_time_line(
    bucketed: bool,
    color_sidecar: bool,
    direct: Duration,
    bucket: Duration,
    color_runs: Duration,
    edges: Duration,
) -> String {
    let direct_label = if bucketed {
        "trivial-unitig I/O"
    } else {
        "label/unitig I/O"
    };
    let mut parts = vec![format!("{direct_label} {:.3}s", direct.as_secs_f64())];
    if bucketed {
        parts.push(format!(
            "local-unitig bucket write {:.3}s",
            bucket.as_secs_f64()
        ));
    }
    if color_sidecar {
        parts.push(format!("color-run write {:.3}s", color_runs.as_secs_f64()));
    }
    parts.push(format!("edge/range emission {:.3}s", edges.as_secs_f64()));
    format!("cuttlefish: local sink worker time: {}", parts.join(", "))
}

fn report_local_contraction_progress(done: usize, total: usize, started: Instant) {
    if total < 1024 {
        return;
    }
    if done == total || done.is_multiple_of(1024) {
        eprintln!(
            "cuttlefish: contracted {done}/{total} local subgraph bucket(s) in {:.1}s",
            started.elapsed().as_secs_f64()
        );
        report_process_memory(&format!("local contraction progress {done}/{total}"));
    }
}

fn report_discontinuity_contraction_progress(done: usize, total: usize, started: Instant) {
    if total < 16 {
        return;
    }
    if done == total || done.is_multiple_of(16) {
        eprintln!(
            "cuttlefish: contracted {done}/{total} discontinuity partition(s) in {:.1}s",
            started.elapsed().as_secs_f64()
        );
    }
}

fn contract_local_subgraph<const K: usize, C: ColorSlot>(
    store: &BucketStore,
    group: &LocalBucketGroup,
    cutoff: u32,
    color_repository: Option<&ConcurrentColorRepository>,
    reusable_vertices: &mut Option<ReusableVertexMap<K, C>>,
    emit_trivial_fasta: bool,
    buffers: &mut LocalBuffers<K>,
) -> Result<LocalContractionOutput<K>, DiscontinuityInputError> {
    let build_start = Instant::now();
    let carried = reusable_vertices.take();
    // The mean outlives the map: dropping an oversized table must not also
    // discard what this worker has learned about its subgraph sizes.
    let mean_vertices = carried.as_ref().map_or(0, |held| held.mean_vertices);
    let mut subgraph = LocalSubgraph::<K, C>::from_manifest_entries_reusing(
        store,
        &group.entries,
        cutoff,
        carried
            .filter(ReusableVertexMap::worth_carrying)
            .map(|held| held.map),
    )?;
    let build_elapsed = build_start.elapsed();
    let weak_superkmers = subgraph.stats.weak_superkmers;
    let graph_id = subgraph.graph_id;
    debug_assert_eq!(graph_id, group.graph_id);
    let mut inputs = DiscontinuityInputs::empty(DiscontinuityInputStats::default());
    inputs.unitigs = std::mem::take(&mut buffers.unitigs);
    inputs.labels = std::mem::take(&mut buffers.labels);

    let contract_start = Instant::now();
    let mut color_runs = None;
    let mut trivial_fasta = std::mem::take(&mut buffers.trivial_fasta);
    let mut trivial_unitigs = 0u64;
    let mut trivial_bases = 0u64;
    let mut matrix_edges = std::mem::take(&mut buffers.matrix_edges);
    let mut emit_unitig = |unitig: LocalUnitigRef<'_, K>| {
        let left_exit = unitig
            .left_exit
            .map(|(vertex, side)| DiscontinuityEndpoint { vertex, side });
        let right_exit = unitig
            .right_exit
            .map(|(vertex, side)| DiscontinuityEndpoint { vertex, side });

        if emit_trivial_fasta && left_exit.is_none() && right_exit.is_none() {
            // Canonicalize straight into the FASTA buffer; no temporary.
            trivial_fasta.extend_from_slice(b">0\n");
            if reverse_complement_is_less(unitig.label) {
                trivial_fasta.extend(
                    unitig
                        .label
                        .iter()
                        .rev()
                        .map(|&base| complement_ascii(base)),
                );
            } else {
                trivial_fasta.extend_from_slice(unitig.label);
            }
            trivial_fasta.push(b'\n');
            trivial_unitigs += 1;
            trivial_bases += unitig.label.len() as u64;
            return;
        }

        let unitig_index = inputs.unitigs.len();
        inputs.push_unitig_parts(unitig.label, left_exit, right_exit, unitig.is_cycle);
        if let Some(edge) = prepare_unitig_blocked_edge(
            &inputs.unitigs[unitig_index],
            unitig_index,
            DEFAULT_VERTEX_PARTITIONS,
        ) {
            matrix_edges.push(edge);
        }
    };
    if subgraph.colored {
        let repository = color_repository.ok_or(DiscontinuityInputError::MissingColorRuns)?;
        let runs = subgraph.contract_colored_resolved_with(
            store,
            &group.entries,
            repository,
            group.index % repository.worker_count(),
            &mut emit_unitig,
        )?;
        color_runs = Some(runs);
    } else {
        subgraph.contract_compact_with(emit_unitig)?;
    }
    let contract_elapsed = contract_start.elapsed();

    let output = LocalContractionOutput {
        index: group.index,
        weak_superkmers,
        build_elapsed,
        contract_elapsed,
        unitigs: inputs.unitigs,
        labels: inputs.labels,
        matrix_edges,
        color_runs,
        trivial_fasta,
        trivial_unitigs,
        trivial_bases,
    };
    let map = subgraph.into_vertex_map();
    *reusable_vertices = Some(ReusableVertexMap {
        mean_vertices: ReusableVertexMap::<K, C>::observe(mean_vertices, map.len()),
        map,
    });
    if !keep_intermediates() {
        // Whole-file buckets are unlinked as they are consumed, which is what
        // bounds peak disk for that layout. Containers cannot unlink a bucket
        // on its own; see the reclaim note in `buckets.rs` for why deferring
        // that is expected to cost nothing at the peak.
        for entry in &group.entries {
            let BucketLocation::File(path) = &entry.location else {
                // A container's bucket cannot be unlinked on its own, so its
                // segments are punched out instead. Same effect on peak disk,
                // which measurement showed is not something this phase can
                // defer: without it the work-directory peak moves into local
                // contraction and rises 24.5 GB.
                if let BucketLocation::Container {
                    container,
                    segments,
                    ..
                } = &entry.location
                    && let Some(containers) = store.containers()
                {
                    containers.release_segments(*container, segments);
                }
                continue;
            };
            match fs::remove_file(path) {
                Ok(()) => {}
                Err(source) if source.kind() == std::io::ErrorKind::NotFound => {}
                Err(source) => {
                    return Err(DiscontinuityInputError::Io {
                        path: path.to_path_buf(),
                        source,
                    });
                }
            }
        }
    }
    Ok(output)
}

#[derive(Debug)]
pub enum DiscontinuityInputError {
    Bucket(BucketError),
    LocalSubgraph(LocalSubgraphError),
    Color(ColorError),
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    InvalidCutoff,
    InvalidThreadCount,
    WorkerPanic,
    MissingColorRuns,
}

impl From<BucketError> for DiscontinuityInputError {
    fn from(value: BucketError) -> Self {
        Self::Bucket(value)
    }
}

impl From<LocalSubgraphError> for DiscontinuityInputError {
    fn from(value: LocalSubgraphError) -> Self {
        Self::LocalSubgraph(value)
    }
}

impl From<ColorError> for DiscontinuityInputError {
    fn from(value: ColorError) -> Self {
        Self::Color(value)
    }
}

impl std::fmt::Display for DiscontinuityInputError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Bucket(err) => write!(f, "{err}"),
            Self::LocalSubgraph(err) => write!(f, "{err}"),
            Self::Color(err) => write!(f, "{err}"),
            Self::Io { path, source } => write!(f, "{}: {source}", path.display()),
            Self::InvalidCutoff => write!(f, "discontinuity input cutoff must be at least 1"),
            Self::InvalidThreadCount => {
                write!(f, "discontinuity input thread count must be at least 1")
            }
            Self::WorkerPanic => write!(f, "local subgraph worker thread panicked"),
            Self::MissingColorRuns => write!(f, "colored local unitig is missing color runs"),
        }
    }
}

impl std::error::Error for DiscontinuityInputError {}

#[cfg(test)]
fn external_range_id_for_unitig(
    ranges: &[ExternalLocalUnitigRange],
    unitig_index: usize,
) -> Option<usize> {
    let range_id = ranges.partition_point(|range| range.start_unitig <= unitig_index);
    let range_id = range_id.checked_sub(1)?;
    let range = ranges.get(range_id)?;
    (unitig_index < range.start_unitig + range.unitigs).then_some(range_id)
}

/// Decodes a single materialized coordinate record; the hot paths decode in bulk instead.
#[cfg(test)]
fn decoded_materialized_stitched_coord_record(
    bytes: &[u8],
    path: &Path,
) -> Result<MaterializedStitchedCoordRecord, SerialCollationError> {
    if bytes.len() != STITCH_COORD_RECORD_LEN as usize {
        return Err(SerialCollationError::MalformedCoordBucket(
            path.to_path_buf(),
        ));
    }
    let path_id = u64::from_le_bytes(bytes[..8].try_into().expect("u64 path_id field"));
    let label_offset = u32::from_le_bytes(bytes[8..12].try_into().expect("u32 label offset field"));
    let color_index = u32::from_le_bytes(bytes[12..16].try_into().expect("u32 color index field"));
    let rank_low = u16::from_le_bytes(bytes[16..18].try_into().expect("u16 rank field"));
    let label_len = u16::from_le_bytes(bytes[18..20].try_into().expect("u16 label length field"));
    let color_count = u16::from_le_bytes(bytes[20..22].try_into().expect("u16 color count field"));
    let flags = u16::from_le_bytes(bytes[22..24].try_into().expect("u16 flags field"));
    // Flag bits 2-7 are label offset bits 32-37, and bits 8-15 rank bits 16-23.
    Ok(MaterializedStitchedCoordRecord {
        path_id,
        rank: u64::from(rank_low) | (u64::from(flags >> 8) << 16),
        label_offset: u64::from(label_offset) | (u64::from((flags >> 2) & 0x3f) << 32),
        label_len: u32::from(label_len),
        reverse: flags & LoadedMaterializedStitchedCoordRecord::REVERSE_FLAG != 0,
        is_cycle: flags & LoadedMaterializedStitchedCoordRecord::CYCLE_FLAG != 0,
        color_index,
        color_count: u32::from(color_count),
    })
}

#[cfg(test)]
mod materialized_record_tests {
    use super::*;

    #[test]
    fn compact_vertex_path_info_writers_agree() {
        let vertex = Kmer::<31>::from_bits(0x1234_5678_9abc);
        let info = CompactExpansionPathInfo::new(0xfeed_beef, 12_345, Side::Back, true);
        let mut appended = Vec::new();
        append_encoded_compact_vertex_path_info::<31>(&mut appended, vertex, info);
        let record = VertexPathInfo {
            vertex,
            info: PathInfo {
                path_id: Kmer::from_bits(0xfeed_beef),
                rank: 12_345,
                exit_side: Side::Back,
                is_cycle: true,
            },
        };
        let encoded = encoded_vertex_path_info_record(&record);
        assert_eq!(appended.len(), vertex_path_info_record_len::<31>());
        assert_eq!(appended, encoded[..appended.len()]);
        let decoded = decoded_vertex_path_info_record::<31>(&appended);
        assert_eq!(decoded.vertex, vertex);
        assert_eq!(decoded.info.rank, 12_345);
        assert!(decoded.info.exit_side == Side::Back && decoded.info.is_cycle);
    }

    #[test]
    fn compact_discontinuity_edge_round_trips_in_24_bytes() {
        let edge = DiscontinuityEdge::<31> {
            first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(0x1234),
                side: Side::Back,
            }),
            second: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(0x5678),
                side: Side::Front,
            }),
            weight: 65_534,
            unitig_bucket: 1_023,
            unitig_index: u32::MAX as usize - 1,
            unitig_exit_side: Side::Back,
            phantom_unitig: None,
            swapped: true,
        };

        assert_eq!(discontinuity_edge_record_len::<31>(), 24);
        assert_eq!(blocked_edge_unitig_offset::<31>(), 18);
        let mut encoded = encode_discontinuity_edge(&edge);
        assert_eq!(decode_discontinuity_edge::<31>(&encoded[..24]), edge);

        set_encoded_edge_unitig_bucket::<31>(&mut encoded, 511);
        let rebucketed = decode_discontinuity_edge::<31>(&encoded[..24]);
        assert_eq!(rebucketed.unitig_bucket, 511);
        assert_eq!(
            rebucketed,
            DiscontinuityEdge {
                unitig_bucket: 511,
                ..edge
            }
        );

        // The all-ones 31-mer on its back side must not read back as phi, and
        // a phantom edge keeps its phi partner and every flag.
        let all_ones = DiscontinuityEndpoint::<31> {
            vertex: Kmer::from_bits((1u128 << 62) - 1),
            side: Side::Back,
        };
        let phantom = DiscontinuityEdge::<31> {
            first: MatrixEndpoint::Vertex(all_ones),
            second: MatrixEndpoint::Phi,
            weight: 1,
            unitig_bucket: 0,
            unitig_index: usize::MAX,
            unitig_exit_side: Side::Front,
            phantom_unitig: Some(all_ones),
            swapped: false,
        };
        let encoded = encode_discontinuity_edge(&phantom);
        assert_eq!(decode_discontinuity_edge::<31>(&encoded[..24]), phantom);
        let incoming = DiscontinuityEdge::<31> {
            first: MatrixEndpoint::Phi,
            second: MatrixEndpoint::Vertex(all_ones),
            phantom_unitig: None,
            ..phantom
        };
        let (vertex, other) =
            decode_partition_incoming::<31>(&encode_discontinuity_edge(&incoming)[..24]).unwrap();
        assert_eq!(vertex, all_ones.vertex);
        assert!(other.side_at_current == Side::Back);
        assert!(matches!(other.endpoint, MatrixEndpoint::Phi));
    }

    /// The wide (K > 31) edge record must round-trip a phantom endpoint.
    ///
    /// The record length used to be two bytes short for K > 31, so the
    /// trailing unitig-bucket write landed on the phantom endpoint's last
    /// k-mer byte and its side byte, corrupting exactly the edges that carry
    /// phantoms. K = 63 is also the widest record: it must fit the buffer.
    #[test]
    fn wide_discontinuity_edge_roundtrips_phantom_and_bucket() {
        fn roundtrip<const K: usize>() {
            let phantom = DiscontinuityEndpoint::<K> {
                vertex: Kmer::from_bits((1u128 << (2 * K - 1)) | 0xABCD),
                side: Side::Back,
            };
            let edge = DiscontinuityEdge::<K> {
                first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                    vertex: Kmer::from_bits((1u128 << (2 * K - 2)) | 0x1234),
                    side: Side::Back,
                }),
                second: MatrixEndpoint::Phi,
                weight: 1 << 40,
                unitig_bucket: 1_023,
                unitig_index: (1usize << 33) + 7,
                unitig_exit_side: Side::Back,
                phantom_unitig: Some(phantom),
                swapped: true,
            };

            let record_len = discontinuity_edge_record_len::<K>();
            let mut encoded = encode_discontinuity_edge(&edge);
            assert!(record_len <= encoded.len());
            assert_eq!(decode_discontinuity_edge::<K>(&encoded[..record_len]), edge);

            set_encoded_edge_unitig_bucket::<K>(&mut encoded, 511);
            let reread = decode_discontinuity_edge::<K>(&encoded[..record_len]);
            assert_eq!(reread.unitig_bucket, 511);
            assert_eq!(reread.phantom_unitig, Some(phantom));
        }
        roundtrip::<33>();
        roundtrip::<63>();
    }

    /// Both writers on one block, reconciled the way contraction does.
    ///
    /// The container holds a block's bytes but only the matrix's extent list
    /// can find them again, so a reconciliation that moves the edge count
    /// without the extents silently loses every edge the appender wrote. The
    /// per-block files this replaced hid that: the appender wrote to the very
    /// path the matrix already knew, so the count was genuinely the only thing
    /// that had to move.
    #[test]
    fn merging_concurrent_appends_transfers_extents_and_counts() {
        let directory = std::env::temp_dir().join(format!(
            "cf3-edge-container-merge-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&directory);

        const VERTEX_PARTITIONS: usize = 4;
        let record_len = discontinuity_edge_record_len::<31>();
        let mut matrix = BlockedEdgeMatrix::<31>::create(&directory, VERTEX_PARTITIONS).unwrap();
        let (row, col) = (1usize, 2usize);
        let block = matrix.block_index(row, col);

        // `unitig_index` is the identity here; the encoded weight is only 16
        // bits, so it cannot carry a counter this long.
        let edge = |id: usize| DiscontinuityEdge::<31> {
            first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(id as u128 * 7 + 1),
                side: Side::Back,
            }),
            second: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(id as u128 * 11 + 2),
                side: Side::Front,
            }),
            weight: 1,
            unitig_bucket: 3,
            unitig_index: id,
            unitig_exit_side: Side::Front,
            phantom_unitig: None,
            swapped: false,
        };
        let prepared = |id: usize| PreparedBlockedEdge {
            block,
            bytes: encode_discontinuity_edge(&edge(id)),
            phi: false,
            diagonal: false,
        };

        // Enough to spill the 256 KiB write buffer several times over, so the
        // two writers really do interleave extents in the container rather than
        // each landing in one run.
        let per_writer = (BLOCKED_EDGE_WRITE_BUFFER_BYTES / record_len) * 3;
        let mut expected = Vec::new();

        // Round-trip both writers repeatedly against the same block.
        for round in 0..3usize {
            let appenders = ConcurrentBlockedEdgeWriters::new(&matrix);
            let base = round * per_writer * 2;

            let direct = (0..per_writer)
                .map(|i| prepared(base + i))
                .collect::<Vec<_>>();
            matrix.add_prepared_edges_absolute(&direct).unwrap();
            expected.extend((0..per_writer).map(|i| edge(base + i)));

            for i in 0..per_writer {
                appenders.add(&prepared(base + per_writer + i)).unwrap();
                expected.push(edge(base + per_writer + i));
            }

            // Exactly what `contract_blocked_partition_atomic` does: the
            // matrix's own buffer first so the merged list follows write order,
            // then the appender's extents and count together.
            matrix.flush_block(row, col).unwrap();
            let added = appenders.merge_block_into(&mut matrix, row, col).unwrap();
            assert_eq!(added, per_writer);
        }

        let flushed = matrix.blocks[block]
            .extents
            .iter()
            .map(|extent| extent.len as usize)
            .sum::<usize>();
        assert_eq!(matrix.blocks[block].edges, expected.len());
        assert_eq!(
            flushed + matrix.blocks[block].buffer.len(),
            matrix.blocks[block].edges * record_len,
            "extent bytes and edge count must agree",
        );

        let mut read_back = matrix.read_flushed_block(row, col).unwrap();
        assert_eq!(read_back.len(), expected.len());
        read_back.sort_unstable_by_key(|edge| edge.unitig_index);
        expected.sort_unstable_by_key(|edge| edge.unitig_index);
        assert_eq!(read_back, expected);

        // Every other block stayed empty, so the container holds only this one.
        assert!(
            matrix
                .blocks
                .iter()
                .enumerate()
                .all(|(index, block_state)| index == block || block_state.edges == 0)
        );

        std::fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn shared_materialized_batch_flush_thresholds() {
        let full_records = SharedMaterializedBatch::FLUSH_BYTES / STITCH_COORD_RECORD_LEN as usize;
        let record = || {
            LoadedMaterializedStitchedCoordRecord::new(0, 0, 0, 31, false, false, u32::MAX, 0)
                .unwrap()
        };
        let color = UnitigColor::new(0, crate::state::ColorCoordinate::from_u40(0));
        let full_colors = SharedMaterializedBatch::FLUSH_BYTES / std::mem::size_of::<UnitigColor>();

        // Uncolored waits for both coordinates and labels, as C++ does.
        let mut bucket = PendingMaterializedBucket::default();
        bucket.records.resize_with(full_records, record);
        assert!(!SharedMaterializedBatch::uncolored_bucket_ready(&bucket));
        bucket
            .labels
            .resize(SharedMaterializedBatch::FLUSH_BYTES, 0);
        assert!(SharedMaterializedBatch::uncolored_bucket_ready(&bucket));

        // Colored is ready as soon as any one stream is full.
        let empty = PendingMaterializedBucket::default();
        assert!(!SharedMaterializedBatch::colored_bucket_ready(&empty));
        let mut records = PendingMaterializedBucket::default();
        records.records.resize_with(full_records, record);
        assert!(SharedMaterializedBatch::colored_bucket_ready(&records));
        let mut labels = PendingMaterializedBucket::default();
        labels
            .labels
            .resize(SharedMaterializedBatch::FLUSH_BYTES, 0);
        assert!(SharedMaterializedBatch::colored_bucket_ready(&labels));
        let mut colors = PendingMaterializedBucket::default();
        colors.colors.resize(full_colors, color);
        assert!(SharedMaterializedBatch::colored_bucket_ready(&colors));
        colors.colors.pop();
        assert!(!SharedMaterializedBatch::colored_bucket_ready(&colors));
    }

    #[test]
    fn materialized_coordinate_plan_respects_descriptor_budget() {
        // The 1024-bucket fanout is preserved at every descriptor limit; only the
        // number of simultaneously open shard writers adapts.
        const SMALL_GRAPH: u64 = 4_000_000_000;
        for &(limit, open, threads, colored) in &[
            (1024usize, 64usize, 128usize, false),
            (1024, 64, 128, true),
            (1024, 64, 256, false),
            (1024, 64, 256, true),
            (65_536, 64, 256, true),
        ] {
            let (buckets, workers, open_writers) =
                materialized_coordinate_plan(limit, open, threads, colored, SMALL_GRAPH);
            let writer_files = if colored { 3 } else { 2 };
            assert!(buckets >= 1 && buckets.is_power_of_two());
            assert_eq!(open_writers, buckets);
            assert!(workers >= 1 && workers <= threads);
            // The plan must fit inside the process limit it was given.
            assert!(
                open + open_writers * writer_files + workers * 2 <= limit,
                "plan exceeds descriptor limit {limit}: {open_writers} writers, {workers} workers"
            );
        }

        // Low thread counts always keep the full fanout.
        assert_eq!(
            materialized_coordinate_plan(1_048_576, 64, 64, true, SMALL_GRAPH),
            (
                DEFAULT_MAX_UNITIG_COORD_BUCKETS,
                64,
                DEFAULT_MAX_UNITIG_COORD_BUCKETS
            )
        );
        // High thread counts narrow the fanout only while buckets stay small.
        assert_eq!(
            materialized_coordinate_plan(1_048_576, 64, 256, true, SMALL_GRAPH),
            (
                HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS,
                256,
                HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS
            )
        );
        // A large graph widens it back, so reduce workspaces stay bounded.
        let large_graph =
            MAX_NARROW_COORD_BUCKET_BASES * HIGH_THREAD_MAX_UNITIG_COORD_BUCKETS as u64 * 2;
        assert_eq!(
            materialized_coordinate_plan(1_048_576, 64, 256, true, large_graph),
            (
                DEFAULT_MAX_UNITIG_COORD_BUCKETS,
                256,
                DEFAULT_MAX_UNITIG_COORD_BUCKETS
            )
        );

        // A tight limit reduces the fanout rather than failing, and never
        // reports more open writers than buckets.
        let (buckets, workers, open_writers) =
            materialized_coordinate_plan(96, 64, 32, true, SMALL_GRAPH);
        assert!(buckets >= 1 && buckets.is_power_of_two());
        assert_eq!(open_writers, buckets);
        assert!(workers >= 1);
    }

    #[test]
    fn local_sink_time_line_names_the_writers_each_mode_uses() {
        let secs = Duration::from_secs_f64;
        assert_eq!(
            local_sink_time_line(
                true,
                false,
                secs(1.5),
                secs(137.25),
                Duration::ZERO,
                secs(43.0)
            ),
            "cuttlefish: local sink worker time: trivial-unitig I/O 1.500s, \
             local-unitig bucket write 137.250s, edge/range emission 43.000s"
        );
        assert_eq!(
            local_sink_time_line(false, true, secs(2.0), Duration::ZERO, secs(0.5), secs(3.0)),
            "cuttlefish: local sink worker time: label/unitig I/O 2.000s, \
             color-run write 0.500s, edge/range emission 3.000s"
        );
        assert_eq!(
            local_sink_time_line(
                false,
                false,
                secs(2.0),
                Duration::ZERO,
                Duration::ZERO,
                secs(3.0)
            ),
            "cuttlefish: local sink worker time: label/unitig I/O 2.000s, \
             edge/range emission 3.000s"
        );
    }

    #[test]
    fn local_unitig_bucket_plan_accounts_for_concurrent_files() {
        // Too few descriptors for one bucket per worker: fall back to the
        // previous behaviour of sharing buckets, still inside the budget.
        assert_eq!(local_unitig_bucket_plan(1024, 264, 256), 124);

        // An ample budget gives every worker its full private span.
        assert_eq!(
            local_unitig_bucket_plan(1_048_576, 264, 256),
            MAX_LOCAL_UNITIG_BUCKETS
        );
        assert_eq!(
            local_unitig_bucket_plan(65_536, 264, 256),
            MAX_LOCAL_UNITIG_BUCKETS
        );
        // Below the ceiling every worker gets its full private span.
        assert_eq!(
            local_unitig_bucket_plan(1_048_576, 264, 64),
            64 * LOCAL_UNITIG_BUCKETS_PER_WORKER
        );

        for &(limit, open, workers) in &[
            (1024usize, 16usize, 128usize),
            (4096, 64, 64),
            (262_144, 64, 256),
        ] {
            let buckets = local_unitig_bucket_plan(limit, open, workers);
            // Whenever every worker can have at least one bucket, the count is a
            // whole multiple of the worker count so ownership stays exclusive.
            if buckets >= workers {
                assert_eq!(
                    buckets % workers,
                    0,
                    "{buckets} not a multiple of {workers}"
                );
            }
            // The plan never exceeds what the descriptor budget affords.
            assert!(buckets * 2 + workers * 2 + open <= limit);
        }
    }

    #[test]
    fn stitched_path_info_record_uses_compact_external_layout() {
        let record = StitchedCoordRecord {
            path_id: 17,
            rank: 23,
            unitig_index: u32::MAX - 1,
            reverse: true,
            is_cycle: true,
        };
        let encoded = encoded_stitched_coord_record(record).unwrap();
        assert_eq!(encoded.len(), 16);
        assert_eq!(
            decoded_stitched_coord_record(&encoded, Path::new("test.scb")).unwrap(),
            record
        );
        // Ranks past C++'s 16-bit weight_t, up to what materialized records
        // hold, with every flag combination.
        for rank in [u64::from(u16::MAX) + 1, 69_930, MAX_PATH_RANK] {
            for (reverse, is_cycle) in [(false, false), (true, false), (false, true), (true, true)]
            {
                let record = StitchedCoordRecord {
                    rank,
                    reverse,
                    is_cycle,
                    ..record
                };
                let encoded = encoded_stitched_coord_record(record).unwrap();
                assert_eq!(
                    decoded_stitched_coord_record(&encoded, Path::new("test.scb")).unwrap(),
                    record
                );
            }
        }
        for rank in [MAX_PATH_RANK + 1, u64::MAX] {
            assert!(
                encoded_stitched_coord_record(StitchedCoordRecord { rank, ..record }).is_none()
            );
        }
        // A rank field no writer produces marks the bucket malformed.
        let mut corrupt = encoded;
        corrupt[12..16].copy_from_slice(&(((MAX_PATH_RANK as u32) + 1) << 2).to_le_bytes());
        assert!(decoded_stitched_coord_record(&corrupt, Path::new("test.scb")).is_err());
    }

    #[test]
    fn stitched_path_info_writer_names_a_too_long_unitig() {
        let directory = std::env::temp_dir().join(format!(
            "cf3-rank-limit-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        fs::create_dir_all(&directory).unwrap();
        let mut writer = StitchedCoordShardWriter::create(&directory, 0, 3).unwrap();
        let record = |rank| StitchedCoordRecord {
            path_id: 17,
            rank,
            unitig_index: 5,
            reverse: false,
            is_cycle: false,
        };
        writer.write_record(record(MAX_PATH_RANK)).unwrap();
        let error = writer
            .write_record(record(MAX_PATH_RANK + 1))
            .unwrap_err()
            .to_string();
        assert!(error.contains("00003.000.scb"), "{error}");
        assert!(error.contains("maximal unitig is too long"), "{error}");
        assert!(error.contains(&(MAX_PATH_RANK + 1).to_string()), "{error}");
        fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn in_place_reverse_complement_matches_allocating_version() {
        for label in [b"".as_slice(), b"A", b"AC", b"ACG", b"AACGTT"] {
            let mut in_place = label.to_vec();
            reverse_complement_label_in_place(&mut in_place);
            assert_eq!(in_place, reverse_complement_label(label));
        }
    }

    #[test]
    fn compact_path_info_table_survives_collisions_and_generation_wraps() {
        let table = CompactPathInfoTable::with_max_entries(6, 31);
        assert_eq!(std::mem::size_of::<CompactPathInfoSlot>(), 32);
        assert_eq!(table.slots.len(), 16);

        let mut first_by_bucket = vec![None; table.slots.len()];
        let (first, second) = (0u64..)
            .find_map(|key| {
                let bucket = wyhash_u64(key, 0) as usize & table.mask;
                if let Some(first) = first_by_bucket[bucket] {
                    Some((first, key))
                } else {
                    first_by_bucket[bucket] = Some(key);
                    None
                }
            })
            .unwrap();

        for generation in 0..300u64 {
            table.clear();
            assert!(table.get::<31>(Kmer::from_bits(first as u128)).is_none());
            let first_info = PathInfo {
                path_id: Kmer::from_bits((100 + generation) as u128),
                rank: 10 + generation,
                exit_side: Side::Front,
                is_cycle: false,
            };
            let second_info = PathInfo {
                path_id: Kmer::from_bits((200 + generation) as u128),
                rank: 20 + generation,
                exit_side: Side::Back,
                is_cycle: true,
            };
            assert!(table.insert::<31>(Kmer::from_bits(first as u128), first_info));
            assert!(table.insert::<31>(Kmer::from_bits(second as u128), second_info));
            assert!(!table.insert::<31>(Kmer::from_bits(first as u128), first_info));
            assert_eq!(
                table.get::<31>(Kmer::from_bits(first as u128)),
                Some(first_info)
            );
            assert_eq!(
                table.get::<31>(Kmer::from_bits(second as u128)),
                Some(second_info)
            );
        }
    }

    #[test]
    fn materialized_color_index_uses_thirty_bits() {
        for color_index in [0, 0xff_ffff, 0x100_0000, 0x3fff_fffe, u32::MAX] {
            let record = MaterializedStitchedCoordRecord {
                path_id: 17,
                rank: 23,
                label_offset: 41,
                label_len: 59,
                reverse: true,
                is_cycle: true,
                color_index,
                color_count: 61,
            };
            let encoded = encoded_materialized_stitched_coord_record(
                record,
                Path::new("materialized-record-test"),
            )
            .unwrap();
            assert_eq!(encoded.len(), 24);
            let decoded = decoded_materialized_stitched_coord_record(
                &encoded,
                Path::new("materialized-record-test"),
            )
            .unwrap();
            assert_eq!(decoded, record);
        }
    }

    #[test]
    fn appending_materialized_shards_rebases_labels_and_colors() {
        let directory = std::env::temp_dir().join(format!(
            "cf3-materialized-append-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::create_dir_all(&directory).unwrap();

        let make_entry = |worker_id, path_id, label: &[u8], color_offset| {
            let mut writer =
                MaterializedStitchedCoordShardWriter::create(&directory, worker_id, 7).unwrap();
            writer
                .write_colored_record(
                    &StitchedCoordRecord {
                        path_id,
                        rank: worker_id as u64,
                        unitig_index: 0,
                        reverse: false,
                        is_cycle: false,
                    },
                    label,
                    &[UnitigColor::new(
                        color_offset,
                        crate::state::ColorCoordinate::from_u40(path_id),
                    )],
                )
                .unwrap();
            writer.finish().unwrap()
        };

        let first = make_entry(0, 11, b"ACGT", 3);
        let second = make_entry(1, 29, b"TTAA", 5);
        for entry in [&first, &second] {
            let mut colors = Vec::new();
            crate::block_io::Lz4BlockReader::new(
                std::fs::File::open(entry.color_path.as_ref().unwrap()).unwrap(),
            )
            .read_to_end(&mut colors)
            .unwrap();
            assert_eq!(colors.len(), std::mem::size_of::<UnitigColor>());
        }
        let mut bucket = MaterializedStitchedCoordBucket::default();
        append_materialized_stitched_coord_bucket_file(&first, &mut bucket).unwrap();
        append_materialized_stitched_coord_bucket_file(&second, &mut bucket).unwrap();

        assert_eq!(bucket.records.len(), 2);
        // Labels are stored packed, 4 bases per byte.
        let mut expected_labels = Vec::new();
        crate::dna::pack_2bit_extend(&mut expected_labels, b"ACGT");
        crate::dna::pack_2bit_extend(&mut expected_labels, b"TTAA");
        assert_eq!(bucket.labels, expected_labels);
        assert_eq!(bucket.records[0].label_offset(), 0);
        assert_eq!(bucket.records[1].label_offset(), 1);
        assert_eq!(bucket.records[0].color_start, 0);
        assert_eq!(bucket.records[1].color_start, 1);
        assert_eq!(bucket.records[0].color_count(), 1);
        assert_eq!(bucket.records[1].color_count(), 1);
        assert_eq!(
            bucket.colors[0].raw(),
            UnitigColor::new(3, crate::state::ColorCoordinate::from_u40(11),).raw()
        );
        assert_eq!(
            bucket.colors[1].raw(),
            UnitigColor::new(5, crate::state::ColorCoordinate::from_u40(29),).raw()
        );

        std::fs::remove_dir_all(directory).unwrap();
    }

    /// A record's label: `len` bases drawn from its path id.
    fn coordinate_bucket_label(path_id: u64, len: usize) -> Vec<u8> {
        (0..len)
            .map(|base| b"ACGT"[((path_id >> (base % 61)) as usize + base) % 4])
            .collect()
    }

    /// Writes `records_per_task` records into every one of `buckets`
    /// coordinate buckets from each of four tasks, finishes the writers and
    /// checks that every bucket loads exactly its records and labels, from
    /// its files and retained tails. Returns the writeback's counts and the
    /// bytes in the buckets' files.
    fn check_shared_coordinate_buckets(
        name: &str,
        buckets: usize,
        open_limit: usize,
        finish_workers: usize,
        records_per_task: u64,
        label_len: usize,
        writeback: Option<Writeback>,
    ) -> (Option<WritebackStats>, u64) {
        const TASKS: u64 = 4;
        let directory = std::env::temp_dir().join(format!(
            "cf3-coordinate-buckets-{name}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::create_dir_all(&directory).unwrap();
        let shared = SharedMaterializedWriters::new(
            &directory,
            buckets,
            open_limit,
            true,
            writeback,
            finish_workers,
        );
        let path_id = |task: u64, index: u64, bucket: usize| {
            ((task * records_per_task + index) * buckets as u64 + bucket as u64) * 2 + 1
        };
        std::thread::scope(|scope| {
            for task in 0..TASKS {
                let shared = &shared;
                scope.spawn(move || {
                    let mut batch = SharedMaterializedBatch::new(shared, buckets);
                    for index in 0..records_per_task {
                        for bucket in 0..buckets {
                            let path_id = path_id(task, index, bucket);
                            let record = StitchedCoordRecord {
                                path_id,
                                rank: index,
                                unitig_index: 0,
                                reverse: index % 3 == 0,
                                is_cycle: false,
                            };
                            let label =
                                coordinate_bucket_label(path_id, label_len + index as usize % 7);
                            batch
                                .write_materialized_record(bucket, &record, &label)
                                .unwrap();
                        }
                    }
                    batch.finish().unwrap();
                });
            }
        });
        let (materialized, stats) = shared.finish_reporting().unwrap();
        // Before loading, which removes the files it has read.
        let file_bytes = std::fs::read_dir(&directory)
            .unwrap()
            .map(|entry| entry.unwrap().metadata().unwrap().len())
            .sum();

        assert!(
            materialized
                .manifest
                .windows(2)
                .all(|pair| pair[0].bucket_id < pair[1].bucket_id),
            "the manifest keeps the buckets' order"
        );
        for bucket in 0..buckets {
            let group = materialized
                .manifest
                .iter()
                .filter(|entry| entry.bucket_id == bucket)
                .cloned()
                .collect::<Vec<_>>();
            let loaded = load_materialized_stitched_coord_bucket_file_group_with_tails(
                &group,
                &materialized.retained[bucket],
            )
            .unwrap();
            let mut found = loaded
                .records
                .iter()
                .map(|record| {
                    let mut label = Vec::new();
                    crate::dna::unpack_2bit_extend(
                        &mut label,
                        &loaded.labels[record.label_offset() as usize..],
                        record.label_len as usize,
                    );
                    (record.path_id, record.rank(), record.reverse(), label)
                })
                .collect::<Vec<_>>();
            found.sort_unstable();
            let mut expected = (0..TASKS)
                .flat_map(|task| (0..records_per_task).map(move |index| (task, index)))
                .map(|(task, index)| {
                    let path_id = path_id(task, index, bucket);
                    let label = coordinate_bucket_label(path_id, label_len + index as usize % 7);
                    (path_id, index as u32, index % 3 == 0, label)
                })
                .collect::<Vec<_>>();
            expected.sort_unstable();
            assert_eq!(found.len(), expected.len(), "bucket {bucket}");
            assert!(found == expected, "bucket {bucket} loads what was written");
        }
        std::fs::remove_dir_all(directory).unwrap();
        (stats, file_bytes)
    }

    #[test]
    fn counted_file_hands_on_contiguous_stretches() {
        let path = std::env::temp_dir().join(format!(
            "cf3-counted-file-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let mut counted = CountedFile::at(File::create(&path).unwrap(), STITCH_COORD_HEADER_LEN);
        assert_eq!(counted.take_written(0), None);
        counted.write_all(&[1; 100]).unwrap();
        assert_eq!(counted.take_written(101), None, "short of the minimum");
        let first = counted.take_written(100).unwrap();
        assert_eq!((first.offset, first.len), (STITCH_COORD_HEADER_LEN, 100));
        assert_eq!(first.fd, counted.file.as_raw_fd());
        let pair = [
            std::io::IoSlice::new(&[2; 10]),
            std::io::IoSlice::new(&[3; 20]),
        ];
        assert_eq!(counted.write_vectored(&pair).unwrap(), 30);
        let second = counted.take_written(1).unwrap();
        assert_eq!(
            (second.offset, second.len),
            (STITCH_COORD_HEADER_LEN + 100, 30)
        );
        assert_eq!(counted.take_written(0), None, "nothing new");
        drop(counted);
        std::fs::remove_file(path).unwrap();
    }

    #[test]
    fn shared_coordinate_buckets_finish_in_parallel() {
        // Every writer open, finished on four threads and on one; and three
        // writers open for sixteen buckets, so writers are evicted and
        // reopened, and some finish without an open coordinate file.
        for (name, open_limit, finish_workers) in
            [("open", 16, 4), ("serial", 16, 1), ("evicting", 3, 4)]
        {
            let (stats, _) = check_shared_coordinate_buckets(
                name,
                16,
                open_limit,
                finish_workers,
                400,
                40,
                None,
            );
            assert_eq!(stats, None);
        }
    }

    #[test]
    fn coordinate_buckets_survive_early_writeback() {
        // Labels of about 1,000 bases fill about 5 MB per bucket, so each
        // bucket's label stream hands on several whole ranges.
        let (stats, file_bytes) = check_shared_coordinate_buckets(
            "writeback",
            2,
            2,
            2,
            5_000,
            1_000,
            Writeback::start(1 << 20),
        );
        let stats = stats.expect("the writeback ran");
        assert_eq!(stats.errors, 0);
        assert!(stats.started + stats.left >= 2 * 4, "{stats:?}");
        // Each of the four streams, two per bucket, keeps back at most a
        // range short of a mebibyte and its stream buffer, and the
        // coordinate file its header.
        let handed_on = stats.started_bytes + stats.left_bytes;
        let kept_back = 4
            * (MATERIALIZED_WRITEBACK_RANGE + MATERIALIZED_SHARD_STREAM_BUFFER as u64)
            + 2 * STITCH_COORD_HEADER_LEN;
        assert!(handed_on <= file_bytes, "{stats:?}, {file_bytes} bytes");
        assert!(
            handed_on + kept_back >= file_bytes,
            "{stats:?}, {file_bytes} bytes"
        );

        // With writers evicted, the writeback is dropped rather than queued.
        let (stats, _) = check_shared_coordinate_buckets(
            "writeback-evicting",
            4,
            2,
            2,
            50,
            40,
            Writeback::start(1 << 20),
        );
        assert_eq!(stats, None);
    }

    #[test]
    fn paged_external_range_index_matches_binary_search() {
        let mut ranges = Vec::new();
        let mut start = 0;
        for (index, unitigs) in [1, 17, 65_535, 2, 131_073, 4096, 70_000]
            .into_iter()
            .enumerate()
        {
            ranges.push(ExternalLocalUnitigRange {
                start_unitig: start,
                unitigs,
                label_start: index as u64,
                label_len: 0,
                color_start: 0,
            });
            start += unitigs;
        }
        let index = ExternalRangeIndex::new(&ranges);
        for unitig in 0..start {
            assert_eq!(
                index.find(&ranges, unitig),
                external_range_id_for_unitig(&ranges, unitig)
            );
        }
        assert_eq!(index.find(&ranges, start), None);
    }
}

#[cfg(test)]
#[path = "discontinuity/materialized_offset_tests.rs"]
mod materialized_offset_tests;

#[cfg(test)]
mod presence_slot_tests {
    use super::*;
    use crate::GraphInput;
    use crate::params::BuildParams;
    use crate::partition::emit_weak_superkmer_buckets;

    /// A local unitig as contraction hands it on: label, end vertices,
    /// exits, and its color runs.
    type Unitig<const K: usize> = (Vec<u8>, Kmer<K>, Kmer<K>, u8, Vec<u64>);

    /// Contracts every bucket group in turn on one vertex map, as a worker
    /// does, and returns the local unitigs and the trivial FASTA.
    fn contract_all<const K: usize, C: ColorSlot>(
        store: &BucketStore,
        entries: &[BucketManifestEntry],
        repository: Option<&ConcurrentColorRepository>,
    ) -> (Vec<Unitig<K>>, Vec<u8>) {
        let mut reusable = None;
        let mut buffers = LocalBuffers::<K>::default();
        let (mut unitigs, mut trivial) = (Vec::new(), Vec::new());
        for group in local_bucket_groups(entries).unwrap() {
            let output = contract_local_subgraph::<K, C>(
                store,
                &group,
                1,
                repository,
                &mut reusable,
                repository.is_none(),
                &mut buffers,
            )
            .unwrap();
            let inputs = DiscontinuityInputs {
                unitigs: output.unitigs.clone(),
                labels: output.labels.clone(),
                stats: DiscontinuityInputStats::default(),
            };
            for (index, unitig) in inputs.unitigs.iter().enumerate() {
                let runs = output.color_runs.as_ref().map_or(Vec::new(), |runs| {
                    runs.unitig(index).iter().map(|run| run.raw()).collect()
                });
                unitigs.push((
                    unitig.label(&inputs).to_vec(),
                    unitig.left_vertex,
                    unitig.right_vertex,
                    unitig.flags,
                    runs,
                ));
            }
            trivial.extend_from_slice(&output.trivial_fasta);
            buffers.recycle(output);
        }
        (unitigs, trivial)
    }

    /// At cutoff 1 the production pipeline keeps edges as presence bits in
    /// the vertex flags. Contraction must hand on exactly what the counting
    /// states would, colored and uncolored, in the narrow (K <= 31) and wide
    /// vertex maps.
    #[test]
    fn presence_and_counting_states_contract_alike_at_cutoff_one() {
        contract_alike::<11>(5);
        contract_alike::<35>(9);
    }

    fn contract_alike<const K: usize>(minimizer_len: u16) {
        let root = std::env::temp_dir().join(format!(
            "cf3-presence-slots-k{K}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();

        // A random genome and mutated copies of pieces of it, spread over a
        // few sources, so the graph has branches, tips, repeats, N-split
        // fragments, isolated k-mers and vertices with several colors.
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        let genome: Vec<u8> = (0..20_000).map(|_| b"ACGT"[next(4) as usize]).collect();
        let mut sources = vec![b">genome\n".to_vec()];
        sources[0].extend_from_slice(&genome);
        sources[0].push(b'\n');
        for record in 0..40 {
            let start = next(19_000) as usize;
            let mut copy = genome[start..start + 1 + next(1000) as usize].to_vec();
            for _ in 0..next(4) {
                let at = next(copy.len() as u64) as usize;
                copy[at] = b"ACGTN"[next(5) as usize];
            }
            if record % 4 == 0 {
                sources.push(Vec::new());
            }
            let fasta = sources.last_mut().unwrap();
            fasta.extend_from_slice(format!(">copy{record}\n").as_bytes());
            fasta.extend_from_slice(&copy);
            fasta.push(b'\n');
        }

        for colored in [false, true] {
            let dir = root.join(if colored { "colored" } else { "uncolored" });
            fs::create_dir_all(&dir).unwrap();
            let mut params = BuildParams::new(
                GraphInput::References,
                dir.join("out").display().to_string(),
            );
            params.k = K as u16;
            params.minimizer_len = minimizer_len;
            params.color = colored;
            params.work_dir = dir.display().to_string();
            for (index, fasta) in sources.iter().enumerate() {
                let path = dir.join(format!("source{index}.fa"));
                fs::write(&path, fasta).unwrap();
                params.seqs.push(path.display().to_string());
            }
            assert_eq!(params.cutoff(), 1);
            let emitted = emit_weak_superkmer_buckets::<K>(&params, 64).unwrap();
            // Contraction punches out the buckets it consumes, so each pass
            // reads its own copy.
            let copy = dir.join("buckets-copy");
            fs::create_dir_all(&copy).unwrap();
            for file in fs::read_dir(&emitted.buckets.bucket_dir).unwrap() {
                let file = file.unwrap().path();
                fs::copy(&file, copy.join(file.file_name().unwrap())).unwrap();
            }
            let (store, entries) = BucketStore::open_dir(&emitted.buckets.bucket_dir).unwrap();
            let (copy_store, copy_entries) = BucketStore::open_dir(&copy).unwrap();

            let (presence, counted) = if colored {
                let colors = |tag: &str| {
                    ConcurrentColorRepository::create(dir.join(tag), 1, 0, 1 + sources.len() as u32)
                        .unwrap()
                };
                let (a, b) = (colors("colors-presence"), colors("colors-counted"));
                (
                    contract_all::<K, ColoredPresence>(&store, &entries, Some(&a)),
                    contract_all::<K, ColoredCounted>(&copy_store, &copy_entries, Some(&b)),
                )
            } else {
                (
                    contract_all::<K, Presence>(&store, &entries, None),
                    contract_all::<K, Counted>(&copy_store, &copy_entries, None),
                )
            };
            assert!(presence.0.len() > 40, "{} local unitigs", presence.0.len());
            assert_eq!(
                colored,
                presence.0.iter().any(|unitig| !unitig.4.is_empty())
            );
            assert_eq!(presence, counted, "colored: {colored}");

            // A presence state cannot count to 2, and says so.
            assert!(matches!(
                LocalSubgraph::<K, Presence>::from_manifest_entries(&store, &entries[..1], 2),
                Err(LocalSubgraphError::PresenceSlotCutoff(2))
            ));
        }
        fs::remove_dir_all(&root).unwrap();
    }
}

#[cfg(test)]
mod local_edge_writer_tests {
    use super::*;

    const VERTEX_PARTITIONS: usize = 3;
    const WORKERS: usize = 4;
    const BATCHES: usize = 24;

    fn scratch_dir(tag: &str) -> PathBuf {
        let directory = std::env::temp_dir().join(format!(
            "cf3-local-edge-writers-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&directory);
        directory
    }

    /// An edge whose local unitig index is `local`, before rebasing.
    fn edge(local: usize, salt: u128) -> DiscontinuityEdge<31> {
        DiscontinuityEdge {
            first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(salt * 7 + local as u128 + 1),
                side: Side::Back,
            }),
            second: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                vertex: Kmer::from_bits(salt * 11 + local as u128 + 2),
                side: Side::Front,
            }),
            weight: 1,
            unitig_bucket: 0,
            unitig_index: local,
            unitig_exit_side: Side::Front,
            phantom_unitig: None,
            swapped: false,
        }
    }

    /// One worker's subgraph: most edges in the φ row, as in real data, and
    /// one block that gets far more than a buffer, so a single call has to
    /// hand off several full buffers for it.
    fn batch(worker: usize, round: usize, partition_count: usize) -> Vec<PreparedBlockedEdge> {
        let salt = (worker * BATCHES + round) as u128 * 1_000_003;
        let mut blocks = Vec::new();
        for local in 0..97usize {
            let block = match local % 5 {
                0..=2 => 1 + local % (partition_count - 1),
                3 => partition_count + 1 + local % 3,
                _ => (1 + local % (partition_count - 1)) * (partition_count + 1),
            };
            blocks.push(block);
        }
        blocks.extend(std::iter::repeat_n(2 * partition_count + 3, 40));
        blocks
            .into_iter()
            .enumerate()
            .map(|(local, block)| PreparedBlockedEdge {
                block,
                bytes: encode_discontinuity_edge(&edge(local, salt)),
                phi: block < partition_count,
                diagonal: block / partition_count == block % partition_count,
            })
            .collect()
    }

    /// Every edge of every batch, rebased the way the writers rebase them.
    fn expected(partition_count: usize) -> Vec<(usize, DiscontinuityEdge<31>)> {
        let mut expected = Vec::new();
        for worker in 0..WORKERS {
            for round in 0..BATCHES {
                let salt = (worker * BATCHES + round) as u128 * 1_000_003;
                let base = (worker * BATCHES + round) * 1000;
                for prepared in batch(worker, round, partition_count) {
                    let local = decode_discontinuity_edge::<31>(&prepared.bytes[..24]).unitig_index;
                    expected.push((
                        prepared.block,
                        DiscontinuityEdge {
                            unitig_index: base + local,
                            unitig_bucket: 1 + worker as u16,
                            ..edge(local, salt)
                        },
                    ));
                }
            }
        }
        expected.sort_unstable_by_key(|(block, edge)| (*block, edge.unitig_index));
        expected
    }

    /// A matrix of `VERTEX_PARTITIONS` partitions in row files, with the φ
    /// row split into `phi_files` column groups.
    fn matrix_with_phi_files(directory: &Path, phi_files: usize) -> BlockedEdgeMatrix<31> {
        BlockedEdgeMatrix::<31>::create_with_containers(
            directory,
            VERTEX_PARTITIONS,
            |dir, partition_count| {
                let plan = EdgeContainerPlan::new(
                    partition_count,
                    EdgeContainerAxis::Row,
                    1 << 20,
                    phi_files,
                );
                EdgeContainers::create_with(dir, partition_count, EdgeContainerAxis::Row, plan)
            },
        )
        .unwrap()
    }

    /// Runs `WORKERS` threads appending through `writers` writer threads, with
    /// buffers of `buffer_records` records and the φ row in `phi_files`
    /// files, then reads every block back. With `late_writers`, the writer
    /// threads start only once a worker is waiting on a full queue. Returns
    /// how many buffers the writer threads wrote and how long, in
    /// nanoseconds, the workers waited for an empty one.
    fn append_and_read(
        writers: usize,
        buffer_records: usize,
        late_writers: bool,
        phi_files: usize,
    ) -> (u64, u64) {
        let directory = scratch_dir(&format!(
            "w{writers}-r{buffer_records}-l{late_writers}-p{phi_files}"
        ));
        let mut matrix = matrix_with_phi_files(&directory, phi_files);
        let partition_count = matrix.partition_count();
        assert_eq!(matrix.containers.phi_groups, phi_files);
        assert_eq!(
            fs::read_dir(&directory).unwrap().count(),
            partition_count + phi_files - 1
        );
        let record_len = discontinuity_edge_record_len::<31>();
        let mut appenders = ConcurrentBlockedEdgeWriters::new(&matrix);
        appenders.buffer_bytes = buffer_records * record_len;
        let appenders = appenders.with_spill_writers(WORKERS, writers);
        assert_eq!(appenders.spills.is_some(), writers > 0);

        std::thread::scope(|scope| {
            let appenders = &appenders;
            let close = CloseEdgeSpills(appenders.spills.as_ref());
            let spawn_writers = || {
                (0..writers)
                    .map(|_| scope.spawn(|| appenders.run_spill_writer()))
                    .collect::<Vec<_>>()
            };
            let mut writer_handles = if late_writers {
                Vec::new()
            } else {
                spawn_writers()
            };
            let workers = (0..WORKERS)
                .map(|worker| {
                    scope.spawn(move || {
                        let mut scratch = EdgeAppendScratch::default();
                        for round in 0..BATCHES {
                            let edges = batch(worker, round, partition_count);
                            let base = (worker * BATCHES + round) * 1000;
                            appenders
                                .add_prepared_edges::<31>(
                                    &edges,
                                    base,
                                    1 + worker as u16,
                                    &mut scratch,
                                )
                                .unwrap();
                        }
                    })
                })
                .collect::<Vec<_>>();
            if late_writers {
                // A worker has queued a buffer beyond the queue's capacity
                // only once every buffer is queued and it is waiting for one.
                let spills = appenders.spills.as_ref().unwrap();
                let deadline = Instant::now() + Duration::from_secs(60);
                while spills.lock().full.len() <= spills.capacity {
                    assert!(Instant::now() < deadline, "the queue never filled");
                    std::thread::sleep(Duration::from_millis(1));
                }
                writer_handles = spawn_writers();
            }
            for worker in workers {
                worker.join().unwrap();
            }
            appenders.queue_partial_buffers();
            drop(close);
            for writer in writer_handles {
                writer.join().unwrap();
            }
        });
        assert!(appenders.take_spill_error().is_none());
        let mut written = (0, 0);
        if let Some(spills) = &appenders.spills {
            written = (
                spills.written_buffers.load(Ordering::Relaxed),
                spills.wait_nanos.load(Ordering::Relaxed),
            );
            assert!(written.0 > 0);
            let state = spills.lock();
            assert!(state.full.is_empty());
            assert!(state.allocated <= spills.capacity);
            assert!(state.free.len() <= spills.capacity);
        }
        appenders.finish_into(&mut matrix).unwrap();

        let expected = expected(partition_count);
        let mut read_back = Vec::new();
        for row in 0..partition_count {
            for col in row..partition_count {
                let block = matrix.block_index(row, col);
                assert!(matrix.blocks[block].buffer.is_empty() || writers == 0);
                let extent_bytes = matrix.blocks[block]
                    .extents
                    .iter()
                    .map(|extent| extent.len as usize)
                    .sum::<usize>();
                assert_eq!(
                    extent_bytes + matrix.blocks[block].buffer.len(),
                    matrix.blocks[block].edges * record_len,
                    "block {block}: extent bytes and edge count must agree",
                );
                read_back.extend(
                    matrix
                        .read_flushed_block(row, col)
                        .unwrap()
                        .into_iter()
                        .map(|edge| (block, edge)),
                );
            }
        }
        read_back.sort_unstable_by_key(|(block, edge)| (*block, edge.unitig_index));
        assert_eq!(read_back.len(), expected.len());
        assert!(read_back == expected, "edges differ after the round trip");

        // Each of the φ row's files took its own column group's edges, and
        // read tasks planned over the whole row, sorted by where their bytes
        // lie, read them all back, unflushed buffers included.
        let mut phi_files_used = (1..partition_count)
            .filter(|&col| !matrix.blocks[col].extents.is_empty())
            .map(|col| matrix.containers.container_index(col))
            .collect::<Vec<_>>();
        phi_files_used.sort_unstable();
        phi_files_used.dedup();
        assert_eq!(phi_files_used.len(), phi_files);
        let mut tasks = Vec::new();
        for col in 1..partition_count {
            matrix.push_block_read_tasks(col, col, &mut tasks).unwrap();
        }
        tasks.sort_unstable_by_key(|task| task.key);
        let mut scratch = vec![0u8; BLOCK_READ_TASK_BYTES];
        let mut phi_read = Vec::new();
        let mut previous_end = None;
        for task in &tasks {
            if let BlockedReadTask::File { offset, len, .. } = task.source {
                assert!(len <= BLOCK_READ_TASK_BYTES && len.is_multiple_of(record_len));
                // Sorted tasks of one file never overlap: extents are disjoint
                // reservations, and a task never crosses its extent.
                if let Some((container, end)) = previous_end
                    && container == task.key.0
                {
                    assert!(offset >= end, "read tasks overlap in file {container}");
                }
                previous_end = Some((task.key.0, offset + len as u64));
            }
            let bytes = task.source.bytes(&mut scratch).unwrap();
            phi_read.extend(
                bytes
                    .chunks_exact(task.record_len)
                    .map(|encoded| (task.tag, decode_discontinuity_edge::<31>(encoded))),
            );
        }
        phi_read.sort_unstable_by_key(|(block, edge)| (*block, edge.unitig_index));
        assert!(
            phi_read
                == expected
                    .iter()
                    .filter(|(block, _)| *block < partition_count)
                    .cloned()
                    .collect::<Vec<_>>(),
            "the φ row differs when read by tasks"
        );
        assert_eq!(matrix.stats.edges, expected.len() as u64);
        assert_eq!(
            matrix.stats.phi_edges,
            expected
                .iter()
                .filter(|(block, _)| *block < partition_count)
                .count() as u64
        );
        assert_eq!(
            matrix.stats.diagonal_edges,
            expected
                .iter()
                .filter(|(block, _)| block / partition_count == block % partition_count)
                .count() as u64
        );
        fs::remove_dir_all(&directory).unwrap();
        written
    }

    /// The φ row in one file, in two column groups, and with each of its
    /// three blocks in a file of its own.
    const PHI_FILES: [usize; 3] = [1, 2, 3];

    #[test]
    fn writer_threads_write_every_edge_once() {
        for phi_files in PHI_FILES {
            // Small buffers, so every worker swaps and hands off many times,
            // and the block given 40 edges per call overflows its buffer
            // twice within one hold.
            append_and_read(2, 16, false, phi_files);
            append_and_read(1, 7, false, phi_files);
            // The production buffer size: only the final partial buffers
            // spill.
            append_and_read(2, BLOCKED_EDGE_WRITE_BUFFER_BYTES / 24, false, phi_files);
        }
    }

    #[test]
    fn workers_wait_for_the_writers_when_the_queue_is_full() {
        for phi_files in PHI_FILES {
            // With the writers held back until the queue is full, the
            // workers wait for them, and every edge still arrives once.
            let (written, waited) = append_and_read(2, 16, true, phi_files);
            assert!(
                written > 0 && waited > 0,
                "writers wrote {written} buffer(s), workers waited {waited} ns"
            );
        }
    }

    #[test]
    fn workers_write_their_own_buffers_without_writer_threads() {
        for phi_files in PHI_FILES {
            append_and_read(0, 16, false, phi_files);
            append_and_read(0, BLOCKED_EDGE_WRITE_BUFFER_BYTES / 24, false, phi_files);
        }
    }

    #[test]
    fn the_phi_row_splits_by_column_group_within_the_descriptor_budget() {
        let plan = |partitions, axis, budget, phi_files| {
            let plan = EdgeContainerPlan::new(partitions, axis, budget, phi_files);
            (plan.axis_files, plan.phi_groups, plan.files())
        };
        let row = EdgeContainerAxis::Row;
        // The build's 128 vertex partitions and φ.
        let partitions = DEFAULT_VERTEX_PARTITIONS + 1;
        assert_eq!(plan(partitions, row, 1 << 20, 8), (129, 8, 136));
        assert_eq!(plan(partitions, row, usize::MAX, 8), (129, 8, 136));
        assert_eq!(plan(partitions, row, 136, 8), (129, 8, 136));
        // Every row gets a file of its own first; the φ row then takes what
        // is left, and is not split when rows have to share.
        assert_eq!(plan(partitions, row, 132, 8), (129, 4, 132));
        assert_eq!(plan(partitions, row, 129, 8), (129, 1, 129));
        assert_eq!(plan(partitions, row, 64, 8), (64, 1, 64));
        assert_eq!(plan(partitions, row, 0, 8), (1, 1, 1));
        // Never more groups than the φ row has blocks; one keeps one file.
        assert_eq!(plan(4, row, 1 << 20, 8), (4, 3, 6));
        assert_eq!(plan(partitions, row, 1 << 20, 1), (129, 1, 129));
        assert_eq!(plan(1, row, 1 << 20, 8), (1, 1, 1));
        // Under the column axis the φ row already lies in every column's file.
        assert_eq!(
            plan(partitions, EdgeContainerAxis::Column, 1 << 20, 8),
            (129, 1, 129)
        );

        // At the build's shape, each group is 16 adjacent columns in a file
        // of its own, the first in the φ row's own file, and every other row
        // keeps its file.
        let directory = scratch_dir("phi-groups");
        fs::create_dir_all(&directory).unwrap();
        let containers = EdgeContainers::create_with(
            &directory,
            partitions,
            row,
            EdgeContainerPlan::new(partitions, row, 1 << 20, 8),
        )
        .unwrap();
        let mut names = fs::read_dir(&directory)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .collect::<Vec<_>>();
        names.sort_unstable();
        assert_eq!(names.len(), 136);
        assert_eq!(
            &names[..8],
            [
                "00000-01.edge",
                "00000-02.edge",
                "00000-03.edge",
                "00000-04.edge",
                "00000-05.edge",
                "00000-06.edge",
                "00000-07.edge",
                "00000.edge"
            ]
        );
        assert_eq!(names[135], "00128.edge");
        for col in 1..partitions {
            let group = (col - 1) / 16;
            let file = if group == 0 {
                0
            } else {
                partitions + group - 1
            };
            assert_eq!(containers.container_index(col), file, "φ column {col}");
            assert_eq!(containers.path_for(col), containers.files[file].path);
        }
        for row in 1..partitions {
            for col in row..partitions {
                assert_eq!(containers.container_index(row * partitions + col), row);
            }
        }
        drop(containers);
        fs::remove_dir_all(&directory).unwrap();
    }

    #[test]
    fn grouping_by_block_keeps_every_edge_and_resets_its_counts() {
        let mut scratch = EdgeAppendScratch::default();
        for round in 0..3usize {
            let blocks = (0..500usize)
                .map(|index| (index * 7919 + round * 31) % 37 % (5 + round * 9))
                .collect::<Vec<_>>();
            let edges = blocks
                .iter()
                .map(|&block| PreparedBlockedEdge {
                    block,
                    bytes: [0; 74],
                    phi: false,
                    diagonal: false,
                })
                .collect::<Vec<_>>();
            scratch.group(&edges, 64);
            assert!(scratch.counts.iter().all(|&count| count == 0));
            let mut start = 0;
            let mut seen = vec![false; edges.len()];
            let mut first_seen = Vec::new();
            for &(block, end) in &scratch.runs {
                assert!(end > start);
                for &index in &scratch.order[start..end] {
                    assert_eq!(blocks[index], block);
                    assert!(!std::mem::replace(&mut seen[index], true));
                }
                // Within a group, edges keep their order.
                assert!(scratch.order[start..end].windows(2).all(|w| w[0] < w[1]));
                first_seen.push(block);
                start = end;
            }
            assert_eq!(start, edges.len());
            assert!(seen.into_iter().all(|placed| placed));
            let mut expected_order = Vec::new();
            for &block in &blocks {
                if !expected_order.contains(&block) {
                    expected_order.push(block);
                }
            }
            assert_eq!(first_seen, expected_order, "groups follow first appearance");
        }
    }
}

#[cfg(test)]
mod parallel_discontinuity_tests {
    use super::*;

    fn scratch_dir(tag: &str) -> PathBuf {
        let directory = std::env::temp_dir().join(format!(
            "cf3-parallel-discontinuity-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&directory);
        directory
    }

    fn pool(threads: usize) -> ThreadPool {
        ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap()
    }

    /// Absorbs three kinds of vertex from parallel tasks, column after column
    /// in one table: seen twice through φ (a meta-vertex), twice through
    /// vertices (a joined edge), or once (an unprocessed entry). Each drain
    /// must yield every entry exactly once and leave no slot behind.
    fn check_claimed_drain<const K: usize>() {
        const VERTICES: u128 = 3_000;
        const TASKS: u128 = 8;
        let pool = pool(4);
        let table = PartitionTable::<K>::with_max_entries(VERTICES as usize);
        for column in 0..3u128 {
            let vertex = |i: u128| Kmer::<K>::from_bits(column * 1_000_000 + 2 * i + 1);
            let other_end = |i: u128, weight| PartitionOtherEnd {
                endpoint: if i.is_multiple_of(3) {
                    MatrixEndpoint::Phi
                } else {
                    MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                        vertex: Kmer::from_bits(column * 1_000_000 + 2 * i + 2),
                        side: Side::Front,
                    })
                },
                side_at_current: Side::Back,
                weight,
                in_same_part: false,
                processed: false,
            };
            let outputs = pool.install(|| {
                (0..TASKS)
                    .into_par_iter()
                    .map(|task| {
                        let mut out = PartitionAbsorbOutput {
                            edges: Vec::new(),
                            meta_vertices: Vec::new(),
                            claimed: Vec::new(),
                        };
                        for i in (task..VERTICES).step_by(TASKS as usize) {
                            table.absorb_prepared(vertex(i), other_end(i, 1), 1, 4, &mut out);
                        }
                        // The second edges arrive from another task.
                        for i in ((task + 1) % TASKS..VERTICES).step_by(TASKS as usize) {
                            if i % 3 != 2 {
                                table.absorb_prepared(vertex(i), other_end(i, 2), 1, 4, &mut out);
                            }
                        }
                        out
                    })
                    .collect::<Vec<_>>()
            });
            let meta = outputs
                .iter()
                .map(|out| out.meta_vertices.len())
                .sum::<usize>();
            let joined = outputs.iter().map(|out| out.edges.len()).sum::<usize>();
            assert_eq!(meta as u128, VERTICES / 3);
            assert_eq!(joined as u128, VERTICES / 3);
            let claimed = outputs
                .into_iter()
                .map(|out| out.claimed)
                .collect::<Vec<_>>();
            let mut all_claimed = claimed.iter().flatten().copied().collect::<Vec<_>>();
            all_claimed.sort_unstable();
            all_claimed.dedup();
            assert_eq!(all_claimed.len() as u128, VERTICES, "a slot claimed twice");
            assert_eq!(table.live_slots() as u128, VERTICES);

            let drained = table.drain_claimed(&claimed, &pool, |entries| {
                entries
                    .map(|(vertex, end)| (vertex.as_u128(), end.processed))
                    .collect::<Vec<_>>()
            });
            let mut drained = drained.into_iter().flatten().collect::<Vec<_>>();
            drained.sort_unstable();
            let expected = (0..VERTICES)
                .map(|i| (vertex(i).as_u128(), i % 3 != 2))
                .collect::<Vec<_>>();
            assert_eq!(drained, expected);
            assert_eq!(table.live_slots(), 0, "column {column} left slots behind");
        }
    }

    #[test]
    fn partition_table_drain_reads_and_empties_only_claimed_slots() {
        check_claimed_drain::<31>();
        check_claimed_drain::<63>();
    }

    #[test]
    fn wide_path_info_table_survives_collisions_and_generation_wraps() {
        type Table = ConcurrentPathInfoTable<63>;
        let table = Table::with_max_entries(6);
        assert_eq!(table.slots.len(), 16);
        // Two keys that hash to the same slot, so one probes past the other.
        let mut first_by_slot = vec![None; table.slots.len()];
        let (first, second) = (1u128..)
            .find_map(|bits| {
                let slot = Kmer::<63>::from_bits(bits).hash64(0) as usize & table.mask;
                match first_by_slot[slot] {
                    Some(first) => Some((Kmer::<63>::from_bits(first), Kmer::from_bits(bits))),
                    None => {
                        first_by_slot[slot] = Some(bits);
                        None
                    }
                }
            })
            .unwrap();
        let info = |generation: u64, offset| PathInfo::<63> {
            path_id: Kmer::from_bits(u128::from(generation) * 1_000 + offset),
            rank: generation + 1,
            exit_side: Side::Back,
            is_cycle: offset == 2,
        };
        // Start a few generations short of the wrap, so the loop crosses it
        // and every slot is rewritten once.
        table
            .generation
            .store(Table::MAX_GENERATION - 3, Ordering::Relaxed);
        for round in 0..8u64 {
            table.clear();
            assert!(table.get(first).is_none() && table.get(second).is_none());
            let generation = table.generation.load(Ordering::Relaxed);
            assert!((1..=Table::MAX_GENERATION).contains(&generation));
            assert!(table.insert(first, info(round, 1)));
            assert!(table.insert(second, info(round, 2)));
            assert!(!table.insert(first, info(round, 3)));
            assert_eq!(table.get(first), Some(info(round, 1)));
            assert_eq!(table.get(second), Some(info(round, 2)));
        }
    }

    /// Loads a bucket that spans several read chunks into a table on four
    /// threads, at both record widths.
    fn check_chunked_path_info_load<const K: usize>() {
        let dir = scratch_dir(&format!("path-info-k{K}"));
        fs::create_dir_all(&dir).unwrap();
        let record_len = vertex_path_info_record_len::<K>();
        let count = 3 * (1024 * 1024 / record_len) + 17;
        let record = |i: usize| VertexPathInfo::<K> {
            vertex: Kmer::from_bits(2 * i as u128 + 1),
            info: PathInfo {
                path_id: Kmer::from_bits(i as u128 + 5),
                rank: (i % 1_000) as u64 + 1,
                exit_side: if i.is_multiple_of(2) {
                    Side::Front
                } else {
                    Side::Back
                },
                is_cycle: i.is_multiple_of(7),
            },
        };
        let mut bytes = Vec::with_capacity(count * record_len);
        for i in 0..count {
            bytes.extend_from_slice(&encoded_vertex_path_info_record(&record(i))[..record_len]);
        }
        fs::write(vertex_path_info_bucket_path(&dir, 3), &bytes).unwrap();
        let table = ExpansionPathInfoTable::<K>::with_max_entries(count);
        table.clear();
        let pool = pool(4);
        let mut read = Duration::ZERO;
        let mut insert = Duration::ZERO;
        read_vertex_path_info_bucket_into::<K>(
            &dir,
            3,
            &dir,
            &table,
            &pool,
            &mut read,
            &mut insert,
        )
        .unwrap();
        for i in 0..count {
            assert_eq!(
                table.get(record(i).vertex),
                Some(record(i).info),
                "record {i}"
            );
        }
        // A bucket no partition wrote loads nothing.
        read_vertex_path_info_bucket_into::<K>(
            &dir,
            4,
            &dir,
            &table,
            &pool,
            &mut read,
            &mut insert,
        )
        .unwrap();
        // A torn bucket is refused.
        fs::write(
            vertex_path_info_bucket_path(&dir, 5),
            &bytes[..record_len + 1],
        )
        .unwrap();
        assert!(matches!(
            read_vertex_path_info_bucket_into::<K>(
                &dir,
                5,
                &dir,
                &table,
                &pool,
                &mut read,
                &mut insert
            ),
            Err(SerialCollationError::MalformedCoordBucket(_))
        ));
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn path_info_buckets_load_in_parallel_chunks() {
        check_chunked_path_info_load::<31>();
        check_chunked_path_info_load::<63>();
    }

    #[test]
    fn path_info_descriptor_budget_counts_files_writers_and_margin() {
        assert_eq!(
            path_info_descriptors_needed(128, 512),
            128 + 512 + PATH_INFO_SPARE_DESCRIPTORS
        );
        assert_eq!(path_info_descriptors_needed(usize::MAX, 1), usize::MAX);
    }

    /// Appends to the partitions' path-info files from many tasks at once,
    /// on top of contraction's meta-vertices, and loads each partition in
    /// turn, as expansion does.
    fn check_path_info_files<const K: usize>(keep_open: bool) {
        let dir = scratch_dir(&format!("path-info-files-k{K}-{keep_open}"));
        fs::create_dir_all(&dir).unwrap();
        let record_len = vertex_path_info_record_len::<K>();
        // φ and four partitions. Partition 1 gets nothing.
        let partition_count = 5;
        let record = |i: usize| VertexPathInfo::<K> {
            vertex: Kmer::from_bits(2 * i as u128 + 1),
            info: PathInfo {
                path_id: Kmer::from_bits(i as u128 + 5),
                rank: (i % 1_000) as u64 + 1,
                exit_side: if i.is_multiple_of(2) {
                    Side::Front
                } else {
                    Side::Back
                },
                is_cycle: i.is_multiple_of(7),
            },
        };
        let encoded = |first: usize, count: usize| {
            let mut bytes = Vec::with_capacity(count * record_len);
            for i in first..first + count {
                bytes.extend_from_slice(&encoded_vertex_path_info_record(&record(i))[..record_len]);
            }
            bytes
        };
        let mut expected = vec![Vec::new(); partition_count];
        for (partition, first, count) in [(2, 0, 1_000), (4, 1_000, 500)] {
            fs::write(
                vertex_path_info_bucket_path(&dir, partition),
                encoded(first, count),
            )
            .unwrap();
            expected[partition].extend(first..first + count);
        }
        // Many small appends, encoded beforehand, so that they overlap.
        let tasks = (0..2_000)
            .map(|task| (2 + task % 3, 10_000 + task * 100, 1 + task * 37 % 90))
            .collect::<Vec<_>>();
        let payloads = tasks
            .iter()
            .map(|&(partition, first, count)| (partition, encoded(first, count)))
            .collect::<Vec<_>>();
        let pool = pool(8);
        let mut files = VertexPathInfoFiles::open(&dir, partition_count, keep_open, &pool).unwrap();
        let io = ExpansionIoTimes::default();
        pool.install(|| {
            payloads
                .par_iter()
                .with_max_len(1)
                .try_for_each(|(partition, bytes)| files.append(*partition, bytes, &io))
        })
        .unwrap();
        for &(partition, first, count) in &tasks {
            expected[partition].extend(first..first + count);
        }
        assert_eq!(io.appends.load(Ordering::Relaxed), tasks.len() as u64);
        assert_eq!(
            io.appended_bytes.load(Ordering::Relaxed),
            tasks
                .iter()
                .map(|&(_, _, count)| (count * record_len) as u64)
                .sum::<u64>()
        );
        if keep_open {
            assert_eq!(io.append_opens.load(Ordering::Relaxed), 0);
            assert_eq!(io.append_closes.load(Ordering::Relaxed), 0);
        }
        let mut closer = BackgroundFileCloser::default();
        let mut read = Duration::ZERO;
        let mut insert = Duration::ZERO;
        for partition in 1..partition_count {
            let table =
                ExpansionPathInfoTable::<K>::with_max_entries(expected[partition].len() + 1);
            table.clear();
            files
                .load_into::<K>(
                    partition,
                    &dir,
                    &table,
                    &pool,
                    &mut closer,
                    &mut read,
                    &mut insert,
                )
                .unwrap();
            for &i in &expected[partition] {
                assert_eq!(
                    table.get(record(i).vertex),
                    Some(record(i).info),
                    "partition {partition}, record {i}"
                );
            }
            for (other, records) in expected.iter().enumerate() {
                if other != partition
                    && let Some(&i) = records.first()
                {
                    assert_eq!(table.get(record(i).vertex), None, "partition {partition}");
                }
            }
        }
        assert!(files.open.iter().all(Option::is_none));
        let (closed, _) = closer.finish();
        assert_eq!(closed, if keep_open { partition_count - 1 } else { 0 });
        // Every append landed whole, where no other did.
        for (partition, records) in expected.iter().enumerate().skip(1) {
            let len = fs::metadata(vertex_path_info_bucket_path(&dir, partition))
                .map_or(0, |metadata| metadata.len());
            assert_eq!(
                len,
                (records.len() * record_len) as u64,
                "partition {partition}"
            );
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn path_info_files_take_concurrent_appends_kept_open_or_not() {
        for keep_open in [true, false] {
            check_path_info_files::<31>(keep_open);
            check_path_info_files::<63>(keep_open);
        }
    }

    /// Writes path records into a few buckets from parallel tasks, enough to
    /// fill several record buffers in each, with or without early writeback.
    /// Every record must come back from its own bucket's file. With
    /// writeback, every range written before the finish (the header and whole
    /// record buffers) must have been started or left to the closes.
    fn check_path_record_writeback(early: bool) {
        const BUCKETS: u64 = 4;
        const RECORDS_PER_BUCKET: u64 = 300_000;
        const TASKS_PER_BUCKET: u64 = 100;
        let dir = scratch_dir(&format!("path-record-writeback-{early}"));
        fs::create_dir_all(&dir).unwrap();
        let record = |bucket: u64, i: u64| StitchedCoordRecord {
            path_id: (bucket << 32) | i,
            rank: i % 1000,
            unitig_index: i as u32,
            reverse: i.is_multiple_of(2),
            is_cycle: i.is_multiple_of(7),
        };
        let pool = pool(8);
        // A window of one record buffer makes the thread wait on almost
        // every range.
        let writeback = early.then(|| Writeback::start(1 << 20).unwrap());
        let writers = ConcurrentStitchedCoordWriters::new(&dir, BUCKETS as usize, 8, writeback);
        pool.install(|| {
            (0..(BUCKETS * TASKS_PER_BUCKET) as usize)
                .into_par_iter()
                .with_max_len(1)
                .try_for_each(|task| {
                    let task = task as u64;
                    let bucket = task % BUCKETS;
                    let records = (task / BUCKETS..RECORDS_PER_BUCKET)
                        .step_by(TASKS_PER_BUCKET as usize)
                        .map(|i| record(bucket, i))
                        .collect::<Vec<_>>();
                    writers.write_path_records(bucket as usize, &records)
                })
        })
        .unwrap();
        let (manifest, stats) = writers.finish(&pool).unwrap();

        assert_eq!(manifest.len(), BUCKETS as usize);
        for entry in &manifest {
            assert_eq!(entry.records, RECORDS_PER_BUCKET);
            let mut records = read_stitched_coord_bucket_file(entry).unwrap();
            records.sort_by_key(|record| record.path_id);
            let expected = (0..RECORDS_PER_BUCKET)
                .map(|i| record(entry.bucket_id as u64, i))
                .collect::<Vec<_>>();
            assert!(records == expected, "bucket {}", entry.bucket_id);
        }
        match stats {
            None => assert!(!early),
            Some(stats) => {
                assert!(early);
                assert_eq!(stats.errors, 0);
                // Staging holds at most a few thousand records per worker, so
                // most of each bucket's 4.8 MB reaches its file before the
                // finish, in whole 1 MiB record buffers.
                let ranges = stats.started + stats.left;
                assert!(ranges >= 3 * BUCKETS, "{stats:?}");
                assert_eq!(
                    stats.started_bytes + stats.left_bytes,
                    ranges * (1 << 20) + BUCKETS * STITCH_COORD_HEADER_LEN,
                    "{stats:?}"
                );
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn path_records_survive_early_writeback_or_none() {
        check_path_record_writeback(true);
        check_path_record_writeback(false);
    }

    /// Writes three buckets through the background writer, one of them empty,
    /// and checks each record's dense path id against its position in the
    /// concatenated segments.
    fn check_meta_vertex_writer<const K: usize>() {
        let dir = scratch_dir(&format!("meta-writer-k{K}"));
        fs::create_dir_all(&dir).unwrap();
        let meta = |i: u64| SerialMetaVertex::<K> {
            vertex: Kmer::from_bits(u128::from(i) * 3 + 1),
            partition: 0,
            entry_side: if i.is_multiple_of(2) {
                Side::Back
            } else {
                Side::Front
            },
            weight: i % 50 + 1,
            is_cycle: i.is_multiple_of(11),
        };
        let jobs = vec![
            (
                2,
                vec![
                    (0..40_000).map(meta).collect::<Vec<_>>(),
                    Vec::new(),
                    (40_000..40_005).map(meta).collect(),
                ],
            ),
            (3, vec![Vec::new()]),
            (1, vec![(50_000..50_100).map(meta).collect()]),
        ];
        let mut writer = MetaVertexBucketWriter::<K>::spawn(&dir).unwrap();
        let mut path_id_base = 7u64;
        let mut expected = Vec::new();
        for (bucket_id, segments) in jobs {
            let flat = segments.iter().flatten().cloned().collect::<Vec<_>>();
            expected.push((bucket_id, path_id_base, flat.clone()));
            writer
                .submit(MetaVertexBucketJob {
                    bucket_id,
                    path_id_base,
                    segments,
                })
                .unwrap();
            path_id_base += flat.len() as u64;
        }
        writer.finish().unwrap();
        let record_len = vertex_path_info_record_len::<K>();
        for (bucket_id, path_id_base, flat) in expected {
            let path = vertex_path_info_bucket_path(&dir, bucket_id);
            if flat.is_empty() {
                assert!(!path.exists(), "an empty bucket got a file");
                continue;
            }
            let bytes = fs::read(&path).unwrap();
            assert_eq!(bytes.len(), flat.len() * record_len);
            for (index, (encoded, meta)) in bytes.chunks_exact(record_len).zip(&flat).enumerate() {
                let record = decoded_vertex_path_info_record::<K>(encoded);
                let path_id = if K <= 31 {
                    meta.vertex
                } else {
                    Kmer::from_bits(u128::from(path_id_base) + index as u128)
                };
                assert_eq!(record.vertex, meta.vertex);
                assert_eq!(
                    record.info,
                    PathInfo {
                        path_id,
                        rank: meta.weight,
                        exit_side: meta.entry_side,
                        is_cycle: meta.is_cycle,
                    }
                );
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn meta_vertex_writer_numbers_segments_like_one_vector() {
        check_meta_vertex_writer::<31>();
        check_meta_vertex_writer::<63>();
    }

    #[test]
    fn meta_vertex_writer_reports_a_failed_write() {
        // Never created, so the writer's first file fails.
        let dir = scratch_dir("meta-writer-missing");
        let mut writer = MetaVertexBucketWriter::<31>::spawn(&dir).unwrap();
        let segments = vec![vec![SerialMetaVertex {
            vertex: Kmer::from_bits(5),
            partition: 1,
            entry_side: Side::Back,
            weight: 1,
            is_cycle: false,
        }]];
        let submitted = writer.submit(MetaVertexBucketJob {
            bucket_id: 1,
            path_id_base: 0,
            segments,
        });
        let finished = writer.finish().map(|_| ());
        assert!(matches!(
            submitted.and(finished),
            Err(SerialCollationError::Io { .. })
        ));
    }

    /// Fills every block with edges, some left in the matrix's own buffers
    /// and more through appenders that write some out and keep the rest, then
    /// flushes one column: its blocks must hold exactly their edges with
    /// nothing buffered, and every other block must be as it was.
    #[test]
    fn flushing_a_column_hands_every_block_over() {
        let dir = scratch_dir("column-flush");
        let mut matrix = BlockedEdgeMatrix::<31>::create(&dir, 4).unwrap();
        let partition_count = matrix.partition_count();
        let record_len = discontinuity_edge_record_len::<31>();
        let mut appenders = ConcurrentBlockedEdgeWriters::new(&matrix);
        appenders.buffer_bytes = 5 * record_len;
        let mut expected = vec![Vec::new(); partition_count * partition_count];
        let mut unitig_index = 0usize;
        let mut prepared = |block: usize, count: usize| {
            (0..count)
                .map(|_| {
                    unitig_index += 1;
                    let edge = DiscontinuityEdge::<31> {
                        first: MatrixEndpoint::Vertex(DiscontinuityEndpoint {
                            vertex: Kmer::from_bits(unitig_index as u128 * 2 + 1),
                            side: Side::Back,
                        }),
                        second: MatrixEndpoint::Phi,
                        weight: 1,
                        unitig_bucket: 0,
                        unitig_index,
                        unitig_exit_side: Side::Front,
                        phantom_unitig: None,
                        swapped: false,
                    };
                    expected[block].push(edge.unitig_index);
                    PreparedBlockedEdge {
                        block,
                        bytes: encode_discontinuity_edge(&edge),
                        phi: block < partition_count,
                        diagonal: block / partition_count == block % partition_count,
                    }
                })
                .collect::<Vec<_>>()
        };
        for row in 0..partition_count {
            for col in row..partition_count {
                let block = matrix.block_index(row, col);
                let own = prepared(block, 3);
                matrix.add_prepared_edges_absolute(&own).unwrap();
                let appended = prepared(block, 4 + row + col);
                appenders.add_batch(&appended).unwrap();
            }
        }
        let column = 3;
        SerialDiscontinuityContractor::flush_blocked_column(
            &mut matrix,
            &appenders,
            column,
            &pool(4),
        )
        .unwrap();
        for row in 0..partition_count {
            for col in row..partition_count {
                let block = matrix.block_index(row, col);
                let appender = &appenders.blocks[block];
                let pending = appender.buffer.lock().unwrap().len();
                if col == column {
                    assert!(matrix.blocks[block].buffer.is_empty());
                    assert_eq!(pending, 0);
                    let mut read = matrix
                        .read_flushed_block(row, col)
                        .unwrap()
                        .into_iter()
                        .map(|edge| edge.unitig_index)
                        .collect::<Vec<_>>();
                    read.sort_unstable();
                    assert_eq!(read, expected[block], "block ({row}, {col})");
                } else {
                    // Untouched: its own three edges still buffered, and the
                    // appender still holds what it took.
                    assert_eq!(matrix.blocks[block].edges, 3);
                    assert_eq!(matrix.blocks[block].buffer.len(), 3 * record_len);
                    assert_eq!(
                        appender.edges.load(Ordering::Relaxed),
                        expected[block].len() - 3
                    );
                }
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }
}
