//! FASTA/FASTQ input discovery and zero-copy fragment parsing.
//!
//! Parsers split records at non-ACGT symbols. Borrowed callbacks are preferred
//! by the production partitioner so sequence data does not need to be copied.
//! Compression, gzip or zstd, is told by each file's first bytes, not its name.

use crate::dna::is_dna_ascii;
use crate::params::BuildParams;
use flate2::read::MultiGzDecoder;
use std::fs;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SequenceFragment {
    pub source_id: u32,
    pub record_id: u64,
    pub offset: usize,
    pub seq: Vec<u8>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct BorrowedSequenceFragment<'a> {
    pub source_id: u32,
    pub record_id: u64,
    pub offset: usize,
    pub seq: &'a [u8],
}

pub fn expand_input_paths(params: &BuildParams) -> Result<Vec<PathBuf>, InputError> {
    let mut paths = Vec::new();

    for path in &params.seqs {
        paths.push(PathBuf::from(path));
    }

    for list in &params.lists {
        let file = fs::File::open(list).map_err(|source| InputError::Io {
            path: PathBuf::from(list),
            source,
        })?;
        for line in BufReader::new(file).lines() {
            let line = line.map_err(|source| InputError::Io {
                path: PathBuf::from(list),
                source,
            })?;
            let trimmed = line.trim();
            if !trimmed.is_empty() {
                paths.push(PathBuf::from(trimmed));
            }
        }
    }

    for dir in &params.dirs {
        let mut entries = fs::read_dir(dir)
            .map_err(|source| InputError::Io {
                path: PathBuf::from(dir),
                source,
            })?
            .collect::<Result<Vec<_>, _>>()
            .map_err(|source| InputError::Io {
                path: PathBuf::from(dir),
                source,
            })?;
        entries.sort_by_key(|entry| entry.path());
        for entry in entries {
            let path = entry.path();
            if path.is_file() {
                paths.push(path);
            }
        }
    }

    if paths.is_empty() {
        return Err(InputError::NoInput);
    }

    Ok(paths)
}

pub fn parse_fragments<P, F>(
    path: P,
    source_id: u32,
    min_len: usize,
    mut on_fragment: F,
) -> Result<u64, InputError>
where
    P: AsRef<Path>,
    F: FnMut(SequenceFragment) -> Result<(), InputError>,
{
    parse_fragments_borrowed(path, source_id, min_len, |fragment| {
        on_fragment(SequenceFragment {
            source_id: fragment.source_id,
            record_id: fragment.record_id,
            offset: fragment.offset,
            seq: normalized_fragment_seq(fragment.seq),
        })
    })
}

pub fn parse_fragments_borrowed<P, F>(
    path: P,
    source_id: u32,
    min_len: usize,
    on_fragment: F,
) -> Result<u64, InputError>
where
    P: AsRef<Path>,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    parse_fragments_borrowed_with(path, source_id, min_len, 1, on_fragment)
}

/// As [`parse_fragments_borrowed`], but permitted to use `inflate_workers`
/// threads to decompress gzip or zstd input.
///
/// The decompressed byte stream is identical either way; only the work of
/// producing it is shared out. BGZF blocks inflate on the dedicated
/// block-parallel reader; plain gzip members inflate through rapidgzip's
/// speculative parallel decoder, which finds block boundaries mid-stream.
/// A zstd frame decodes serially, so a budget above one buys a zstd file one
/// decode thread of its own, overlapped with parsing. zstd files open at once
/// share the budget, and any beyond it decode inline.
pub fn parse_fragments_borrowed_with<P, F>(
    path: P,
    source_id: u32,
    min_len: usize,
    inflate_workers: usize,
    on_fragment: F,
) -> Result<u64, InputError>
where
    P: AsRef<Path>,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    parse_fragments_borrowed_with_registry(
        path,
        source_id,
        min_len,
        inflate_workers,
        None,
        None,
        None,
        on_fragment,
    )
}

/// Input read so far, in file bytes and records, shared by every reader of a
/// partition run so that one thread can report on them all.
#[derive(Debug, Default)]
pub(crate) struct ReadProgress {
    bytes: std::sync::atomic::AtomicU64,
    records: std::sync::atomic::AtomicU64,
}

impl ReadProgress {
    /// Bytes of the input files read, as stored: compressed bytes for a
    /// compressed file.
    pub(crate) fn bytes(&self) -> u64 {
        self.bytes.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Records read. A file's count arrives in steps of
    /// [`RECORDS_PER_REPORT`] and is made exact when the file ends.
    pub(crate) fn records(&self) -> u64 {
        self.records.load(std::sync::atomic::Ordering::Relaxed)
    }

    pub(crate) fn add_bytes(&self, bytes: u64) {
        self.bytes
            .fetch_add(bytes, std::sync::atomic::Ordering::Relaxed);
    }

    fn add_records(&self, records: u64) {
        if records > 0 {
            self.records
                .fetch_add(records, std::sync::atomic::Ordering::Relaxed);
        }
    }
}

/// Records a reader parses between additions to [`ReadProgress`], which keeps
/// the readers of short-read input off the shared counter.
const RECORDS_PER_REPORT: u64 = 4096;

/// An input file that adds what is read from it to a [`ReadProgress`].
///
/// The count is the furthest offset any read has reached, so bytes read
/// twice count once: the magic number, which a parallel gzip decoder reads
/// again, and whatever that decoder's speculative workers read out of order.
/// A file read to its end counts as its length.
struct CountedFile {
    file: fs::File,
    progress: Option<std::sync::Arc<ReadProgress>>,
    /// Where the next sequential read starts.
    cursor: u64,
    furthest: std::sync::atomic::AtomicU64,
}

impl CountedFile {
    fn new(file: fs::File, progress: Option<std::sync::Arc<ReadProgress>>) -> Self {
        Self {
            file,
            progress,
            cursor: 0,
            furthest: std::sync::atomic::AtomicU64::new(0),
        }
    }

    fn metadata(&self) -> std::io::Result<fs::Metadata> {
        self.file.metadata()
    }

    /// Notes that a read has reached offset `end`.
    fn reached(&self, end: u64) {
        if let Some(progress) = &self.progress {
            let before = self
                .furthest
                .fetch_max(end, std::sync::atomic::Ordering::Relaxed);
            if end > before {
                progress.add_bytes(end - before);
            }
        }
    }
}

impl Read for CountedFile {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let read = self.file.read(buf)?;
        self.cursor += read as u64;
        self.reached(self.cursor);
        Ok(read)
    }
}

impl rapidgzip_core::ReadAt for CountedFile {
    fn len(&self) -> std::io::Result<u64> {
        rapidgzip_core::ReadAt::len(&self.file)
    }

    fn read_at(&self, offset: u64, buffer: &mut [u8]) -> std::io::Result<usize> {
        let read = rapidgzip_core::ReadAt::read_at(&self.file, offset, buffer)?;
        self.reached(offset + read as u64);
        Ok(read)
    }
}

/// Files whose compressed size falls below this go through the serial
/// decoder even when a parallel budget exists: rapidgzip's speculative
/// startup only pays for itself on streams with room to split, and the
/// many-tiny-files regime (a pangenome of per-genome gzips) would otherwise
/// spend more on per-file decoder setup than on inflation. A zstd decode
/// thread, with its chunk buffers, is held to the same floor.
const PARALLEL_INFLATE_MIN_COMPRESSED_BYTES: u64 = 4 * 1024 * 1024;

/// As [`parse_fragments_borrowed_with`], with an optional shared
/// [`rapidgzip_core::DecoderPool`] bounding aggregate decode slots across
/// every open file, an optional [`InflateRegistry`] that gains control of
/// every rapidgzip decoder opened for this file, and an optional
/// [`ReadProgress`] that the file's bytes and records are added to as they
/// are read.
#[allow(clippy::too_many_arguments)]
pub(crate) fn parse_fragments_borrowed_with_registry<P, F>(
    path: P,
    source_id: u32,
    min_len: usize,
    inflate_workers: usize,
    pool: Option<&rapidgzip_core::DecoderPool>,
    registry: Option<&std::sync::Arc<InflateRegistry>>,
    progress: Option<&std::sync::Arc<ReadProgress>>,
    mut on_fragment: F,
) -> Result<u64, InputError>
where
    P: AsRef<Path>,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    // Records are counted from the ids their fragments carry, since a record
    // is emitted only once it has been read whole. A record that yields no
    // fragment is counted with the next one that does, and the parser's own
    // count makes the total exact when the file ends.
    let mut counted = 0u64;
    let records = parse_input_file(
        path.as_ref(),
        source_id,
        min_len,
        inflate_workers,
        pool,
        registry,
        progress,
        &mut |fragment: BorrowedSequenceFragment<'_>| {
            if let Some(progress) = progress {
                let read = fragment.record_id.saturating_sub(counted);
                if read >= RECORDS_PER_REPORT {
                    progress.add_records(read);
                    counted = fragment.record_id;
                }
            }
            on_fragment(fragment)
        },
    )?;
    if let Some(progress) = progress {
        progress.add_records(records.saturating_sub(counted));
    }
    Ok(records)
}

/// Opens the file at `path`, tells how it is compressed, and parses it.
#[allow(clippy::too_many_arguments)]
fn parse_input_file<F>(
    path: &Path,
    source_id: u32,
    min_len: usize,
    inflate_workers: usize,
    pool: Option<&rapidgzip_core::DecoderPool>,
    registry: Option<&std::sync::Arc<InflateRegistry>>,
    progress: Option<&std::sync::Arc<ReadProgress>>,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let io_error = |source| InputError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = fs::File::open(path).map_err(io_error)?;
    let mut file = CountedFile::new(file, progress.cloned());
    // Compression is told by the first bytes rather than the name, so a
    // misnamed file still reads and a compressed one never reaches the format
    // sniffer as binary.
    let mut magic = [0u8; MAGIC_BYTES];
    let magic_len = fill_from(&mut file, &mut magic).map_err(io_error)?;
    let magic = &magic[..magic_len];
    let input: Box<dyn Read> = match detect_compression(magic) {
        InputCompression::None => Box::new(rewound(magic, file)),
        InputCompression::Gzip => {
            // rapidgzip covers the whole gzip family: BGZF's independent
            // members decode block-parallel, and plain single-member gzip
            // decodes through speculative mid-stream splits. Measured at
            // parity with the retired dedicated BGZF reader over three
            // interleaved pairs.
            let large_enough = file
                .metadata()
                .map(|meta| meta.len() >= PARALLEL_INFLATE_MIN_COMPRESSED_BYTES)
                .unwrap_or(false);
            if inflate_workers > 1 && large_enough && !sequential_inflate_diagnostic() {
                open_parallel_gzip_reader(path, file, magic, inflate_workers, pool, registry)?
            } else {
                Box::new(MultiGzDecoder::new(rewound(magic, file)))
            }
        }
        InputCompression::Zstd => {
            // A pipe counts as large: its size is unknown, and a stream handed
            // over that way is usually a big one.
            let large = file.metadata().is_ok_and(|meta| {
                !meta.is_file() || meta.len() >= PARALLEL_INFLATE_MIN_COMPRESSED_BYTES
            });
            let claim = if inflate_workers > 1 && large {
                DecodeThreadClaim::try_claim(&ZSTD_DECODE_THREADS, inflate_workers)
            } else {
                None
            };
            match claim {
                Some(claim) => {
                    // The parser reads the decode thread's chunks in place, so
                    // this path skips the buffering copy below.
                    let reader =
                        ThreadedZstdReader::spawn(rewound(magic, file), ZSTD_CHUNK_BYTES, claim)
                            .map_err(io_error)?;
                    return parse_input_reader(path, reader, source_id, min_len, on_fragment);
                }
                None => Box::new(zstd_decoder(rewound(magic, file)).map_err(io_error)?),
            }
        }
        InputCompression::Unsupported(format) => {
            return Err(InputError::UnsupportedCompression {
                path: path.to_path_buf(),
                format,
            });
        }
    };
    let reader = BufReader::with_capacity(1024 * 1024, input);
    parse_input_reader(path, reader, source_id, min_len, on_fragment)
}

/// How an input file is compressed, as its first bytes tell.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum InputCompression {
    None,
    Gzip,
    Zstd,
    /// A format recognized only so that the error can name it.
    Unsupported(&'static str),
}

/// Bytes read to tell the formats apart; xz's magic number is the longest.
const MAGIC_BYTES: usize = 6;

fn detect_compression(magic: &[u8]) -> InputCompression {
    match magic {
        // BGZF is gzip with an extra header field, so it lands here too.
        [0x1f, 0x8b, ..] => InputCompression::Gzip,
        [0x28, 0xb5, 0x2f, 0xfd, ..] => InputCompression::Zstd,
        // A skippable frame (magic 0x184D2A50 to 0x184D2A5F, little-endian),
        // which pzstd writes ahead of each frame. libzstd steps over it.
        [0x50..=0x5f, 0x2a, 0x4d, 0x18, ..] => InputCompression::Zstd,
        [0xfd, b'7', b'z', b'X', b'Z', 0x00, ..] => InputCompression::Unsupported("xz"),
        [b'B', b'Z', b'h', b'1'..=b'9', ..] => InputCompression::Unsupported("bzip2"),
        [0x04, 0x22, 0x4d, 0x18, ..] => InputCompression::Unsupported("lz4"),
        _ => InputCompression::None,
    }
}

/// Fills `buf` from `reader`, stopping short only at the end of input.
fn fill_from(reader: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => {}
            Err(error) => return Err(error),
        }
    }
    Ok(filled)
}

/// The bytes read to identify a file, put back in front of the rest of it.
/// A pipe cannot seek, and process substitution hands over a pipe.
fn rewound<R: Read + Send + 'static>(magic: &[u8], file: R) -> impl Read + Send + 'static {
    std::io::Cursor::new(magic.to_vec()).chain(file)
}

/// The largest window a zstd frame may ask for. libzstd refuses frames above
/// 128 MiB unless told otherwise, and `zstd --long=31` writes 2 GiB ones.
const ZSTD_WINDOW_LOG_MAX: u32 = if cfg!(target_pointer_width = "64") {
    31
} else {
    30
};

/// A streaming zstd decoder over every frame in `source`, in order.
fn zstd_decoder<R: Read>(
    source: R,
) -> std::io::Result<zstd::stream::read::Decoder<'static, BufReader<R>>> {
    let mut decoder =
        zstd::stream::read::Decoder::with_buffer(BufReader::with_capacity(1024 * 1024, source))?;
    decoder.window_log_max(ZSTD_WINDOW_LOG_MAX)?;
    Ok(decoder)
}

/// Decompressed bytes in each chunk a zstd decode thread hands over. Smaller
/// chunks decode no faster, and with the partition's workers running they
/// made a 15 GB partition about 4 s slower in most runs (128 KiB to 1 MiB,
/// with the same bytes queued), presumably from the extra handoffs.
const ZSTD_CHUNK_BYTES: usize = 4 * 1024 * 1024;

/// Chunks a zstd decode thread may have waiting for the parser.
const ZSTD_CHUNKS_AHEAD: usize = 2;

/// zstd decode threads running now, across every open input.
static ZSTD_DECODE_THREADS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// One of the decode budget's threads, held by a zstd decode thread and given
/// back when it ends.
///
/// The partitioner grants every open file the whole decode budget, which
/// gzip's shared decoder pool keeps as one ceiling over them all. A zstd file
/// takes a single thread, so here the ceiling is a count: when many large zstd
/// files are open at once, those that find the budget spent decode inline
/// rather than run more threads than `--threads` allows.
struct DecodeThreadClaim(&'static std::sync::atomic::AtomicUsize);

impl DecodeThreadClaim {
    fn try_claim(running: &'static std::sync::atomic::AtomicUsize, budget: usize) -> Option<Self> {
        use std::sync::atomic::Ordering;
        let mut count = running.load(Ordering::Acquire);
        while count < budget {
            match running.compare_exchange_weak(
                count,
                count + 1,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => return Some(Self(running)),
                Err(now) => count = now,
            }
        }
        None
    }
}

impl Drop for DecodeThreadClaim {
    fn drop(&mut self) {
        self.0.fetch_sub(1, std::sync::atomic::Ordering::AcqRel);
    }
}

/// A zstd stream decoded on a thread of its own and parsed in place.
///
/// libzstd decodes one frame at about 700 MB/s on a core, and the record
/// parser consumes plain FASTA at about 1.1 GB/s, so on one thread the two
/// would add up to about 430 MB/s; on two, decoding sets the pace. The decode
/// thread fills whole chunks and sends them through a bounded
/// channel, which keeps it at most [`ZSTD_CHUNKS_AHEAD`] chunks ahead. The
/// parser reads each chunk where it lies and sends it back for reuse.
struct ThreadedZstdReader {
    /// Taken on drop: hanging up stops a decoder that is blocked on a send.
    chunks: Option<std::sync::mpsc::Receiver<std::io::Result<Vec<u8>>>>,
    spent: std::sync::mpsc::Sender<Vec<u8>>,
    current: Vec<u8>,
    position: usize,
    finished: bool,
    decoder: Option<std::thread::JoinHandle<()>>,
}

impl ThreadedZstdReader {
    fn spawn<R: Read + Send + 'static>(
        source: R,
        chunk_bytes: usize,
        claim: DecodeThreadClaim,
    ) -> std::io::Result<Self> {
        let (chunk_sender, chunks) = std::sync::mpsc::sync_channel(ZSTD_CHUNKS_AHEAD);
        let (spent, spent_chunks) = std::sync::mpsc::channel();
        let decoder = std::thread::Builder::new()
            .name("cf3rs-zstd".to_owned())
            .spawn(move || {
                // The thread goes back to the budget as soon as decoding ends,
                // while the parser may still be reading the last chunks.
                let _claim = claim;
                decode_zstd_chunks(source, chunk_bytes, &chunk_sender, &spent_chunks);
            })?;
        Ok(Self {
            chunks: Some(chunks),
            spent,
            current: Vec::new(),
            position: 0,
            finished: false,
            decoder: Some(decoder),
        })
    }
}

/// The decode thread: full chunks, then an empty one to mark the end. An
/// error goes in place of the chunk it spoiled and ends the stream.
fn decode_zstd_chunks<R: Read>(
    source: R,
    chunk_bytes: usize,
    chunks: &std::sync::mpsc::SyncSender<std::io::Result<Vec<u8>>>,
    spent: &std::sync::mpsc::Receiver<Vec<u8>>,
) {
    let mut decoder = match zstd_decoder(source) {
        Ok(decoder) => decoder,
        Err(error) => {
            let _ = chunks.send(Err(error));
            return;
        }
    };
    loop {
        let mut chunk = spent.try_recv().unwrap_or_default();
        chunk.resize(chunk_bytes, 0);
        let filled = match fill_from(&mut decoder, &mut chunk) {
            Ok(filled) => filled,
            Err(error) => {
                let _ = chunks.send(Err(error));
                return;
            }
        };
        chunk.truncate(filled);
        // A failed send means the reader is gone, and so is the need to decode.
        if filled > 0 && chunks.send(Ok(chunk)).is_err() {
            return;
        }
        if filled < chunk_bytes {
            let _ = chunks.send(Ok(Vec::new()));
            return;
        }
    }
}

impl BufRead for ThreadedZstdReader {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        while self.position == self.current.len() && !self.finished {
            let spent = std::mem::take(&mut self.current);
            self.position = 0;
            if spent.capacity() > 0 {
                // A decoder that has finished no longer takes chunks back.
                let _ = self.spent.send(spent);
            }
            match self.chunks.as_ref().map(std::sync::mpsc::Receiver::recv) {
                Some(Ok(Ok(chunk))) if chunk.is_empty() => self.finished = true,
                Some(Ok(Ok(chunk))) => self.current = chunk,
                Some(Ok(Err(error))) => {
                    self.finished = true;
                    return Err(error);
                }
                // Hanging up without the end marker means the thread died;
                // reporting the end of input would silently truncate it.
                Some(Err(_)) | None => {
                    self.finished = true;
                    return Err(std::io::Error::other(
                        "zstd decode thread stopped before the end of its input",
                    ));
                }
            }
        }
        Ok(&self.current[self.position..])
    }

    fn consume(&mut self, amount: usize) {
        self.position = (self.position + amount).min(self.current.len());
    }
}

impl Read for ThreadedZstdReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let available = self.fill_buf()?;
        let n = available.len().min(buf.len());
        buf[..n].copy_from_slice(&available[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl Drop for ThreadedZstdReader {
    fn drop(&mut self) {
        drop(self.chunks.take());
        if let Some(decoder) = self.decoder.take() {
            let _ = decoder.join();
        }
    }
}

/// Parses a FASTA, FASTQ or plain-sequence stream, chosen by its first line.
fn parse_input_reader<R, F>(
    path: &Path,
    mut reader: R,
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    R: BufRead,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let first_line = next_non_empty_line(&mut reader, path)?;
    match first_line.first().copied() {
        Some(b'>') => parse_fasta_reader(first_line, reader, source_id, min_len, on_fragment),
        Some(b'@') => parse_fastq_reader(first_line, reader, source_id, min_len, on_fragment),
        Some(_) if first_line.iter().copied().all(is_dna_ascii) => {
            parse_plain_sequence_reader(first_line, reader, source_id, min_len, on_fragment)
        }
        Some(_) => Err(InputError::UnknownFormat(path.to_path_buf())),
        None => Err(InputError::EmptyFile(path.to_path_buf())),
    }
}

/// Whether every byte is an upper-case `A`, `C`, `G` or `T`: the common
/// sequence line, which needs neither whitespace removal nor a fragment break.
/// Checked 16 bytes at a time with SSE2 on x86-64 and NEON on aarch64, both
/// part of their architecture's baseline.
#[inline]
fn is_upper_acgt(bytes: &[u8]) -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        let (chunks, tail) = bytes.as_chunks::<16>();
        // SAFETY: SSE2 is part of the x86-64 baseline, and each load reads
        // one whole 16-byte chunk of `bytes`.
        let chunks_ok = unsafe {
            let (a, c, g, t) = (
                _mm_set1_epi8(b'A' as i8),
                _mm_set1_epi8(b'C' as i8),
                _mm_set1_epi8(b'G' as i8),
                _mm_set1_epi8(b'T' as i8),
            );
            chunks.iter().all(|chunk| {
                let v = _mm_loadu_si128(chunk.as_ptr().cast());
                let valid = _mm_or_si128(
                    _mm_or_si128(_mm_cmpeq_epi8(v, a), _mm_cmpeq_epi8(v, c)),
                    _mm_or_si128(_mm_cmpeq_epi8(v, g), _mm_cmpeq_epi8(v, t)),
                );
                _mm_movemask_epi8(valid) == 0xffff
            })
        };
        chunks_ok && tail.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    }
    #[cfg(target_arch = "aarch64")]
    {
        use std::arch::aarch64::*;
        let (chunks, tail) = bytes.as_chunks::<16>();
        // SAFETY: NEON is part of the aarch64 baseline, and each load reads
        // one whole 16-byte chunk of `bytes`.
        let chunks_ok = unsafe {
            let (a, c, g, t) = (
                vdupq_n_u8(b'A'),
                vdupq_n_u8(b'C'),
                vdupq_n_u8(b'G'),
                vdupq_n_u8(b'T'),
            );
            chunks.iter().all(|chunk| {
                let v = vld1q_u8(chunk.as_ptr());
                let valid = vorrq_u8(
                    vorrq_u8(vceqq_u8(v, a), vceqq_u8(v, c)),
                    vorrq_u8(vceqq_u8(v, g), vceqq_u8(v, t)),
                );
                // Every lane matched when the smallest is all ones.
                vminvq_u8(valid) == 0xff
            })
        };
        chunks_ok && tail.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    {
        bytes
            .iter()
            .all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'))
    }
}

/// Assembles FASTA records from trimmed lines (after the first header) and
/// emits each record's ACGT fragments.
struct FastaRecords {
    source_id: u32,
    min_len: usize,
    records: u64,
    record_id: u64,
    seq: Vec<u8>,
    /// Every line so far was upper-case ACGT, so the record is one fragment.
    clean: bool,
}

impl FastaRecords {
    fn new(source_id: u32, min_len: usize) -> Self {
        Self {
            source_id,
            min_len,
            records: 0,
            record_id: 1,
            seq: Vec::new(),
            clean: true,
        }
    }

    #[inline]
    fn line<F>(&mut self, line: &[u8], on_fragment: &mut F) -> Result<(), InputError>
    where
        F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
    {
        if line.starts_with(b">") {
            self.records += 1;
            self.emit(on_fragment)?;
            self.seq.clear();
            self.clean = true;
            self.record_id += 1;
        } else if !line.is_empty() {
            if is_upper_acgt(line) {
                self.seq.extend_from_slice(line);
            } else {
                self.clean = false;
                append_sequence_line(&mut self.seq, line);
            }
        }
        Ok(())
    }

    fn emit<F>(&self, on_fragment: &mut F) -> Result<(), InputError>
    where
        F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
    {
        if self.clean && !self.seq.is_empty() {
            // What `emit_actg_fragments` would find, without looking. An empty
            // record still goes the long way, which emits nothing even when
            // `min_len` is 0.
            emit_fragment(
                self.source_id,
                self.record_id,
                0,
                &self.seq,
                self.min_len,
                on_fragment,
            )
        } else {
            emit_actg_fragments(
                self.source_id,
                self.record_id,
                &self.seq,
                self.min_len,
                on_fragment,
            )
        }
    }

    fn finish<F>(mut self, on_fragment: &mut F) -> Result<u64, InputError>
    where
        F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
    {
        self.records += 1;
        self.emit(on_fragment)?;
        Ok(self.records)
    }
}

/// Whether to force single-threaded gzip inflation (measurement diagnostic).
fn sequential_inflate_diagnostic() -> bool {
    static SEQUENTIAL: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *SEQUENTIAL.get_or_init(|| std::env::var_os("CF3_RS_SEQUENTIAL_INFLATE").is_some())
}

/// Live rapidgzip decoders across every open input, as one controllable pool.
///
/// This is the seam a closed-loop thread broker drives: it aggregates busy
/// time and consumed bytes across decoders (including ones that have already
/// closed), and fans an aggregate worker limit out as an even per-decoder
/// share. Registration happens inside `parse_fragments_borrowed_with_registry`
/// when a rapidgzip reader is opened; a guard carried by the reader retires
/// the handle and banks its final counters on drop.
pub struct InflateRegistry {
    handles: std::sync::Mutex<Vec<Option<rapidgzip_core::DecoderHandle>>>,
    aggregate_limit: std::sync::atomic::AtomicUsize,
    finished_busy_nanos: std::sync::atomic::AtomicU64,
    finished_bytes: std::sync::atomic::AtomicU64,
}

impl InflateRegistry {
    pub fn new(aggregate_limit: usize) -> Self {
        Self {
            handles: std::sync::Mutex::new(Vec::new()),
            aggregate_limit: std::sync::atomic::AtomicUsize::new(aggregate_limit.max(1)),
            finished_busy_nanos: std::sync::atomic::AtomicU64::new(0),
            finished_bytes: std::sync::atomic::AtomicU64::new(0),
        }
    }

    /// Sets the aggregate decoder-worker ceiling and redistributes it.
    pub fn set_aggregate_limit(&self, limit: usize) {
        self.aggregate_limit
            .store(limit.max(1), std::sync::atomic::Ordering::Relaxed);
        self.redistribute(&self.handles.lock().unwrap_or_else(|p| p.into_inner()));
    }

    pub fn aggregate_limit(&self) -> usize {
        self.aggregate_limit
            .load(std::sync::atomic::Ordering::Relaxed)
    }

    /// Sums a stat over the live decoders.
    pub fn sum_stats<T: Default + std::ops::Add<Output = T>>(
        &self,
        mut field: impl FnMut(&rapidgzip_core::DecoderStats) -> T,
    ) -> T {
        let handles = self.handles.lock().unwrap_or_else(|p| p.into_inner());
        handles
            .iter()
            .flatten()
            .map(|handle| field(&handle.stats()))
            .fold(T::default(), |acc, v| acc + v)
    }

    /// Cumulative decoder busy nanoseconds and consumed bytes, closed
    /// decoders included.
    pub fn cumulative_work(&self) -> (u64, u64) {
        let handles = self.handles.lock().unwrap_or_else(|p| p.into_inner());
        let (mut nanos, mut bytes) = (
            self.finished_busy_nanos
                .load(std::sync::atomic::Ordering::Relaxed),
            self.finished_bytes
                .load(std::sync::atomic::Ordering::Relaxed),
        );
        for handle in handles.iter().flatten() {
            let stats = handle.stats();
            nanos += stats
                .accounted_busy_time
                .map_or(0, |t| u64::try_from(t.as_nanos()).unwrap_or(u64::MAX));
            bytes += stats.consumed_bytes;
        }
        (nanos, bytes)
    }

    /// Snapshot of every live decoder's pressure classification.
    pub fn pressures(&self) -> Vec<rapidgzip_core::DecoderPressure> {
        let handles = self.handles.lock().unwrap_or_else(|p| p.into_inner());
        handles
            .iter()
            .flatten()
            .map(|handle| handle.stats().pressure)
            .collect()
    }

    fn register(&self, handle: rapidgzip_core::DecoderHandle) -> usize {
        let mut handles = self.handles.lock().unwrap_or_else(|p| p.into_inner());
        let slot = handles.iter().position(Option::is_none).unwrap_or_else(|| {
            handles.push(None);
            handles.len() - 1
        });
        handles[slot] = Some(handle);
        self.redistribute(&handles);
        slot
    }

    fn unregister(&self, slot: usize) {
        let mut handles = self.handles.lock().unwrap_or_else(|p| p.into_inner());
        if let Some(handle) = handles[slot].take() {
            let stats = handle.stats();
            self.finished_busy_nanos.fetch_add(
                stats
                    .accounted_busy_time
                    .map_or(0, |t| u64::try_from(t.as_nanos()).unwrap_or(u64::MAX)),
                std::sync::atomic::Ordering::Relaxed,
            );
            self.finished_bytes
                .fetch_add(stats.consumed_bytes, std::sync::atomic::Ordering::Relaxed);
        }
        self.redistribute(&handles);
    }

    /// Fans the aggregate limit out as an even share per live decoder.
    fn redistribute(&self, handles: &[Option<rapidgzip_core::DecoderHandle>]) {
        let live = handles.iter().flatten().count();
        if live == 0 {
            return;
        }
        let share = (self.aggregate_limit() / live).max(1);
        for handle in handles.iter().flatten() {
            // A failed resize leaves the previous per-decoder limit standing,
            // which is safe; the broker re-issues limits every window.
            let _ = handle.set_worker_limit(share);
        }
    }
}

/// A rapidgzip reader that stays registered for as long as it is open.
struct RegisteredReader {
    inner: rapidgzip_core::DecoderReader,
    registry: std::sync::Arc<InflateRegistry>,
    slot: usize,
}

impl Read for RegisteredReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.inner.read(buf)
    }
}

impl Drop for RegisteredReader {
    fn drop(&mut self) {
        self.registry.unregister(self.slot);
    }
}

/// Opens a plain (non-BGZF) gzip file through rapidgzip's parallel decoder.
///
/// rapidgzip decodes ahead speculatively from mid-stream bit positions and
/// reconciles at member boundaries, so a single large gzip member -- which the
/// serial decoder is bound to walk alone at roughly 150 MB/s of compressed
/// input -- scales with the worker budget. The returned reader yields exactly
/// the bytes `MultiGzDecoder` would.
///
/// `magic` holds the bytes already read from `file`, needed again only when
/// the file is not a regular one and so decodes as a stream.
fn open_parallel_gzip_reader(
    path: &Path,
    file: CountedFile,
    magic: &[u8],
    inflate_workers: usize,
    pool: Option<&rapidgzip_core::DecoderPool>,
    registry: Option<&std::sync::Arc<InflateRegistry>>,
) -> Result<Box<dyn Read>, InputError> {
    let build_error = |message: String| InputError::Io {
        path: path.to_path_buf(),
        source: std::io::Error::other(message),
    };
    // Under a registry the per-decoder ceiling is owned by the broker, so the
    // builder gets the whole aggregate as immutable headroom and the live
    // limit is applied through the handle at registration. Under a shared
    // pool the pool arbitrates aggregate slots, so per-decoder headroom is
    // likewise the full budget.
    let headroom = registry.map_or(inflate_workers, |r| r.aggregate_limit());
    let mut builder =
        rapidgzip_core::Decoder::builder().decoder_threads(headroom.max(inflate_workers));
    if let Some(pool) = pool {
        builder = builder.decoder_pool(pool.clone());
    }
    let decoder = builder
        .build()
        .map_err(|error| build_error(format!("rapidgzip configuration: {error}")))?;
    // As `Decoder::open` does, but on the file already open, whose reads are
    // counted: a regular file decodes positionally, anything else as a stream.
    let positional = file.metadata().is_ok_and(|meta| meta.file_type().is_file());
    let reader = if positional {
        decoder.reader(file)
    } else {
        decoder.stream_reader(rewound(magic, file))
    }
    .map_err(|error| build_error(format!("rapidgzip open: {error}")))?;
    Ok(match registry {
        None => Box::new(reader),
        Some(registry) => {
            let registry = std::sync::Arc::clone(registry);
            let slot = registry.register(reader.handle());
            Box::new(RegisteredReader {
                inner: reader,
                registry,
                slot,
            })
        }
    })
}

/// Appends a payload line, dropping embedded whitespace.
///
/// The filtering form is a per-byte predicate and push, which cannot vectorize.
/// Sequence lines essentially never contain interior whitespace, so probe first
/// with a scan the compiler can vectorize and fall back only when needed. The
/// slow path is kept so that interior whitespace still joins a record rather
/// than splitting it into fragments.
#[inline]
fn append_sequence_line(seq: &mut Vec<u8>, line: &[u8]) {
    if line.iter().any(u8::is_ascii_whitespace) {
        seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
    } else {
        seq.extend_from_slice(line);
    }
}

fn parse_plain_sequence_reader<R, F>(
    first_line: Vec<u8>,
    mut reader: R,
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    R: BufRead,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let mut seq = first_line;
    let mut line = Vec::new();
    loop {
        line.clear();
        if reader
            .read_until(b'\n', &mut line)
            .map_err(|source| InputError::Read { source })?
            == 0
        {
            break;
        }
        trim_ascii_line_in_place(&mut line);
        append_sequence_line(&mut seq, &line);
    }
    emit_actg_fragments(source_id, 1, &seq, min_len, on_fragment)?;
    Ok(1)
}

fn next_non_empty_line<R: BufRead>(reader: &mut R, path: &Path) -> Result<Vec<u8>, InputError> {
    let mut line = Vec::new();
    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|source| InputError::Io {
                path: path.to_path_buf(),
                source,
            })?;
        if n == 0 {
            return Err(InputError::EmptyFile(path.to_path_buf()));
        }
        trim_ascii_line_in_place(&mut line);
        if !line.is_empty() {
            return Ok(line);
        }
    }
}

fn parse_fasta_reader<R, F>(
    first_header: Vec<u8>,
    mut reader: R,
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    R: BufRead,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    debug_assert!(first_header.starts_with(b">"));
    let mut records = FastaRecords::new(source_id, min_len);
    let mut line = Vec::new();

    loop {
        line.clear();
        let n = reader
            .read_until(b'\n', &mut line)
            .map_err(|source| InputError::Read { source })?;
        if n == 0 {
            break;
        }
        trim_ascii_line_in_place(&mut line);
        records.line(&line, on_fragment)?;
    }

    records.finish(on_fragment)
}

fn parse_fastq_reader<R, F>(
    first_header: Vec<u8>,
    mut reader: R,
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    R: BufRead,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    debug_assert!(first_header.starts_with(b"@"));
    let mut record_id = 0u64;
    let mut header = first_header;
    let mut seq = Vec::new();
    let mut line = Vec::new();

    loop {
        record_id += 1;
        if !header.starts_with(b"@") {
            return Err(InputError::MalformedFastq(record_id));
        }

        seq.clear();
        loop {
            line.clear();
            if reader
                .read_until(b'\n', &mut line)
                .map_err(|source| InputError::Read { source })?
                == 0
            {
                return Err(InputError::MalformedFastq(record_id));
            }
            trim_ascii_line_in_place(&mut line);
            if line.starts_with(b"+") {
                break;
            }
            append_sequence_line(&mut seq, &line);
        }

        let mut qual_len = 0usize;
        while qual_len < seq.len() {
            line.clear();
            if reader
                .read_until(b'\n', &mut line)
                .map_err(|source| InputError::Read { source })?
                == 0
            {
                return Err(InputError::MalformedFastq(record_id));
            }
            trim_ascii_line_in_place(&mut line);
            qual_len += line.len();
        }

        emit_actg_fragments(source_id, record_id, &seq, min_len, on_fragment)?;

        header.clear();
        let bytes = reader
            .read_until(b'\n', &mut header)
            .map_err(|source| InputError::Read { source })?;
        if bytes == 0 {
            break;
        }
        trim_ascii_line_in_place(&mut header);
        if header.is_empty() {
            return Err(InputError::MalformedFastq(record_id + 1));
        }
    }

    Ok(record_id)
}

/// The record formats whose files can be split at record boundaries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum RecordFormat {
    Fasta,
    Fastq,
}

/// How the uncolored partitioner can read one input file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum InputLayout {
    /// Uncompressed FASTA or FASTQ whose first record starts at
    /// `first_record`. It can be split at record boundaries and parsed in
    /// pieces.
    Records {
        format: RecordFormat,
        first_record: u64,
        len: u64,
    },
    /// A regular file read whole on one thread: a headerless sequence, which
    /// is one record, compressed input too small to be decoded in parallel,
    /// or a file that will fail to parse and is left to say why.
    Whole { len: u64 },
    /// A pipe or other file that is not a regular one, or compressed input
    /// large enough to need the streamed reader's decode threads.
    Streamed,
}

/// Tells how the partitioner can read the file at `path`, from its type, its
/// first bytes and its first line that is not blank.
pub(crate) fn input_layout(path: &Path) -> InputLayout {
    let Ok(meta) = fs::metadata(path) else {
        // Opening it will fail too, with the message the user should see.
        return InputLayout::Whole { len: 0 };
    };
    if !meta.is_file() {
        return InputLayout::Streamed;
    }
    let len = meta.len();
    let whole = InputLayout::Whole { len };
    let Ok(mut file) = fs::File::open(path) else {
        return whole;
    };
    let mut magic = [0u8; MAGIC_BYTES];
    let Ok(magic_len) = fill_from(&mut file, &mut magic) else {
        return whole;
    };
    match detect_compression(&magic[..magic_len]) {
        InputCompression::None => {}
        // Below this size gzip and zstd decode on the parsing thread anyway.
        InputCompression::Gzip | InputCompression::Zstd
            if len < PARALLEL_INFLATE_MIN_COMPRESSED_BYTES =>
        {
            return whole;
        }
        InputCompression::Gzip | InputCompression::Zstd => return InputLayout::Streamed,
        InputCompression::Unsupported(_) => return whole,
    }
    if file.seek(SeekFrom::Start(0)).is_err() {
        return whole;
    }
    match first_line_start(&mut BufReader::with_capacity(64 * 1024, file)) {
        Ok(Some((first_record, b'>'))) => InputLayout::Records {
            format: RecordFormat::Fasta,
            first_record,
            len,
        },
        Ok(Some((first_record, b'@'))) => InputLayout::Records {
            format: RecordFormat::Fastq,
            first_record,
            len,
        },
        _ => whole,
    }
}

/// Where the first line that is not blank starts, and its first byte: the
/// line [`next_non_empty_line`] returns, found without holding it, since a
/// headerless sequence can be one line of gigabytes.
fn first_line_start<R: BufRead>(reader: &mut R) -> std::io::Result<Option<(u64, u8)>> {
    let mut position = 0u64;
    // The current line's offset and first byte, once it has a byte.
    let mut line = None;
    loop {
        let buf = match reader.fill_buf() {
            Ok(buf) => buf,
            Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        };
        if buf.is_empty() {
            return Ok(None);
        }
        for (at, &byte) in (position..).zip(buf) {
            let start = *line.get_or_insert((at, byte));
            if byte == b'\n' {
                line = None;
            } else if !byte.is_ascii_whitespace() {
                return Ok(Some(start));
            }
        }
        let read = buf.len();
        position += read as u64;
        reader.consume(read);
    }
}

/// One piece of an [`InputLayout::Records`] file: the records whose first
/// line starts in `start..end`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct RecordChunk {
    pub(crate) format: RecordFormat,
    pub(crate) start: u64,
    pub(crate) end: u64,
    /// Where the file's first record starts, given to the chunk that holds
    /// it. It is the first line that is not blank, as the serial parser finds
    /// it, so it needs no record test.
    pub(crate) first_record: Option<u64>,
}

/// Splits an [`InputLayout::Records`] file into pieces of at least
/// `chunk_bytes`, or returns `None` when it is too small for two.
///
/// The first piece also takes any blank lines before the first record, so
/// the pieces cover the whole file.
pub(crate) fn split_records(
    format: RecordFormat,
    first_record: u64,
    len: u64,
    chunk_bytes: u64,
) -> Option<Vec<RecordChunk>> {
    let span = len.checked_sub(first_record)?;
    let pieces = span / chunk_bytes.max(1);
    if pieces < 2 {
        return None;
    }
    let bound = |piece: u64| match piece {
        0 => 0,
        _ => first_record + (u128::from(span) * u128::from(piece) / u128::from(pieces)) as u64,
    };
    Some(
        (0..pieces)
            .map(|piece| RecordChunk {
                format,
                start: bound(piece),
                end: bound(piece + 1),
                first_record: (piece == 0).then_some(first_record),
            })
            .collect(),
    )
}

/// Bytes read at a time while parsing a chunk, as for a whole file, or the
/// chunk's length when that is shorter, but at least the smaller bound.
const CHUNK_READ_BYTES: usize = 1024 * 1024;
const MIN_CHUNK_READ_BYTES: usize = 64 * 1024;

/// How far past its end a FASTQ chunk looks for the record that ends it. A
/// record that long is no sequencing read; the file is then read whole.
const FASTQ_BOUNDARY_SEARCH_BYTES: u64 = 64 * 1024 * 1024;

/// One chunk's reads of an input file, added to a [`ReadProgress`].
///
/// A chunk reads a little beyond its range on either side: the byte before
/// it, to tell whether a line starts there, and the rest of its last record.
/// Only reads inside `start..end` count, and each byte once, so the chunks of
/// a file add up to its length.
struct ChunkCounter {
    file: fs::File,
    position: u64,
    start: u64,
    end: u64,
    counted: u64,
    progress: Option<std::sync::Arc<ReadProgress>>,
}

impl ChunkCounter {
    /// Notes that the chunk has read up to offset `offset`.
    fn reached(&mut self, offset: u64) {
        let covered = offset.clamp(self.start, self.end) - self.start;
        if covered > self.counted {
            if let Some(progress) = &self.progress {
                progress.add_bytes(covered - self.counted);
            }
            self.counted = covered;
        }
    }
}

impl Read for ChunkCounter {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let read = self.file.read(buf)?;
        self.position += read as u64;
        self.reached(self.position);
        Ok(read)
    }
}

impl Seek for ChunkCounter {
    fn seek(&mut self, to: SeekFrom) -> std::io::Result<u64> {
        self.position = self.file.seek(to)?;
        Ok(self.position)
    }
}

/// Parses the records of one chunk of the file at `path`, exactly as the
/// serial parser parses them within the whole file, and returns how many
/// there were.
///
/// A FASTA record starts at each line that starts with `>`, so the chunks
/// split the file's records exactly. A FASTQ quality line may start with `@`
/// as well, so a FASTQ chunk starts at the first line that begins a
/// four-line record (`@` header, sequence, `+` line, a quality line as long
/// as the sequence, then another header or the end of the file). It is
/// parsed up to the first such record past its end, and that parse ends
/// cleanly only where a record does. Since the first chunk starts at the
/// file's first record, a set of chunks that all parse cleanly parses exactly
/// the file's records, and multi-line FASTQ that misleads the test fails to
/// parse rather than parsing wrongly. The caller reads the file whole when
/// any of its chunks fails.
///
/// Records' ids count from 1 within the chunk.
pub(crate) fn parse_record_chunk<F>(
    path: &Path,
    chunk: RecordChunk,
    source_id: u32,
    min_len: usize,
    progress: Option<&std::sync::Arc<ReadProgress>>,
    mut on_fragment: F,
) -> Result<u64, InputError>
where
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let io_error = |source| InputError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = fs::File::open(path).map_err(io_error)?;
    let read_bytes = usize::try_from(chunk.end - chunk.start)
        .unwrap_or(usize::MAX)
        .clamp(MIN_CHUNK_READ_BYTES, CHUNK_READ_BYTES);
    let mut reader = BufReader::with_capacity(
        read_bytes,
        ChunkCounter {
            file,
            position: 0,
            start: chunk.start,
            end: chunk.end,
            counted: 0,
            progress: progress.cloned(),
        },
    );
    let first = match chunk.first_record {
        Some(at) => {
            reader.seek(SeekFrom::Start(at)).map_err(io_error)?;
            Some(at)
        }
        None => {
            let line = skip_to_line_start(&mut reader, chunk.start).map_err(io_error)?;
            match find_record(&mut reader, chunk.format, line, chunk.end).map_err(io_error)? {
                RecordSearch::Found(at) => Some(at),
                RecordSearch::EndOfFile(_) | RecordSearch::Limit => None,
            }
        }
    };
    let mut records = 0;
    if let Some(at) = first {
        // Records are counted from the ids their fragments carry, as they
        // are for a whole file.
        let mut counted = 0u64;
        let mut on_counted = |fragment: BorrowedSequenceFragment<'_>| {
            if let Some(progress) = progress {
                let read = fragment.record_id.saturating_sub(counted);
                if read >= RECORDS_PER_REPORT {
                    progress.add_records(read);
                    counted = fragment.record_id;
                }
            }
            on_fragment(fragment)
        };
        records = match chunk.format {
            RecordFormat::Fasta => parse_fasta_until(
                &mut reader,
                at,
                chunk.end,
                source_id,
                min_len,
                &mut on_counted,
            )?,
            RecordFormat::Fastq => {
                let stop = fastq_record_after(path, chunk.end)?;
                let mut range = (&mut reader).take(stop - at);
                let header = next_non_empty_line(&mut range, path)?;
                parse_fastq_reader(header, range, source_id, min_len, &mut on_counted)?
            }
        };
        if let Some(progress) = progress {
            progress.add_records(records.saturating_sub(counted));
        }
    }
    // A chunk reads all of its range, whether or not a record starts in it.
    reader.get_mut().reached(chunk.end);
    Ok(records)
}

/// What a search for a record start found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum RecordSearch {
    /// A record starts here, and the reader is there.
    Found(u64),
    /// No record starts before the end of the file, which is here.
    EndOfFile(u64),
    /// No record starts before the search limit.
    Limit,
}

/// Moves `reader` to the first line that starts at or after `start`, and
/// returns its offset: the end of the file when no line does.
fn skip_to_line_start<R: BufRead + Seek>(reader: &mut R, start: u64) -> std::io::Result<u64> {
    if start == 0 {
        reader.seek(SeekFrom::Start(0))?;
        return Ok(0);
    }
    // A line starts at `start` when the byte before it ends one.
    reader.seek(SeekFrom::Start(start - 1))?;
    Ok(start - 1 + reader.skip_until(b'\n')? as u64)
}

/// Finds the first record start in `line..limit` at the start of a line,
/// where `line` is the line start `reader` is at, and leaves `reader` there.
fn find_record<R: BufRead + Seek>(
    reader: &mut R,
    format: RecordFormat,
    mut line: u64,
    limit: u64,
) -> std::io::Result<RecordSearch> {
    match format {
        RecordFormat::Fasta => loop {
            if line >= limit {
                return Ok(RecordSearch::Limit);
            }
            let first = match reader.fill_buf() {
                Ok(buf) => buf.first().copied(),
                Err(error) if error.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(error) => return Err(error),
            };
            match first {
                None => return Ok(RecordSearch::EndOfFile(line)),
                Some(b'>') => return Ok(RecordSearch::Found(line)),
                Some(_) => line += reader.skip_until(b'\n')? as u64,
            }
        },
        RecordFormat::Fastq => find_fastq_record(reader, line, limit),
    }
}

/// [`find_record`] for FASTQ, which tests each line that starts with `@`
/// against the lines that follow it.
fn find_fastq_record<R: BufRead + Seek>(
    reader: &mut R,
    mut line: u64,
    limit: u64,
) -> std::io::Result<RecordSearch> {
    // The lines from `line` on that `reader` has read past, `ahead` bytes in
    // all, and emptied buffers to reuse.
    let mut window = std::collections::VecDeque::with_capacity(FASTQ_TEST_LINES);
    let mut ahead = 0u64;
    let mut spare: Vec<Vec<u8>> = Vec::new();
    let mut end_of_file = false;
    loop {
        if line >= limit {
            return Ok(RecordSearch::Limit);
        }
        while window.len() < FASTQ_TEST_LINES && !end_of_file {
            let mut next = spare.pop().unwrap_or_default();
            next.clear();
            match reader.read_until(b'\n', &mut next)? {
                0 => end_of_file = true,
                read => {
                    ahead += read as u64;
                    window.push_back(next);
                }
            }
        }
        if window.is_empty() {
            return Ok(RecordSearch::EndOfFile(line));
        }
        if is_fastq_record(window.make_contiguous(), end_of_file) {
            reader.seek_relative(-(ahead as i64))?;
            return Ok(RecordSearch::Found(line));
        }
        let passed: Vec<u8> = window.pop_front().unwrap_or_default();
        line += passed.len() as u64;
        ahead -= passed.len() as u64;
        spare.push(passed);
    }
}

/// Lines [`is_fastq_record`] looks at: a record and the line after it.
const FASTQ_TEST_LINES: usize = 5;

/// Whether `lines` begin with a whole four-line FASTQ record followed by
/// another header, or by the end of the file when `end_of_file` is set and
/// no line follows.
///
/// In four-line FASTQ only headers and quality lines can start with `@`, and
/// two lines after a quality line comes a sequence, not a `+` line, so this
/// finds every record start and nothing else. Multi-line FASTQ can mislead
/// it, which the parse that follows detects.
fn is_fastq_record(lines: &[Vec<u8>], end_of_file: bool) -> bool {
    let [header, seq, plus, qual, rest @ ..] = lines else {
        return false;
    };
    // The parser's own measures: a sequence line drops all its whitespace,
    // and a quality line only its trailing whitespace.
    let seq_len = seq.iter().filter(|b| !b.is_ascii_whitespace()).count();
    header.first() == Some(&b'@')
        && plus.first() == Some(&b'+')
        && seq_len > 0
        && qual.trim_ascii_end().len() == seq_len
        && match rest.first() {
            Some(next) => next.first() == Some(&b'@'),
            None => end_of_file,
        }
}

/// The first FASTQ record start at or after `end`, or the end of the file,
/// found on a reader of its own so that the chunk's reads stay in order.
fn fastq_record_after(path: &Path, end: u64) -> Result<u64, InputError> {
    let io_error = |source| InputError::Io {
        path: path.to_path_buf(),
        source,
    };
    let file = fs::File::open(path).map_err(io_error)?;
    let mut reader = BufReader::with_capacity(64 * 1024, file);
    let line = skip_to_line_start(&mut reader, end).map_err(io_error)?;
    match find_fastq_record(&mut reader, line, end + FASTQ_BOUNDARY_SEARCH_BYTES)
        .map_err(io_error)?
    {
        RecordSearch::Found(at) | RecordSearch::EndOfFile(at) => Ok(at),
        RecordSearch::Limit => Err(io_error(std::io::Error::other(format!(
            "no four-line FASTQ record starts within {FASTQ_BOUNDARY_SEARCH_BYTES} bytes of offset {end}"
        )))),
    }
}

/// Parses FASTA records from the header at `at`, where `reader` is, up to the
/// first header at or after `end`, or to the end of the file.
fn parse_fasta_until<R, F>(
    reader: &mut R,
    at: u64,
    end: u64,
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    R: BufRead,
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let mut line = Vec::new();
    let mut read_line = |line: &mut Vec<u8>| {
        reader
            .read_until(b'\n', line)
            .map_err(|source| InputError::Read { source })
    };
    // The header itself; its record's lines follow it.
    let mut position = at + read_line(&mut line)? as u64;
    let mut records = FastaRecords::new(source_id, min_len);
    loop {
        line.clear();
        let read = read_line(&mut line)?;
        if read == 0 || (position >= end && line.first() == Some(&b'>')) {
            break;
        }
        position += read as u64;
        trim_ascii_line_in_place(&mut line);
        records.line(&line, on_fragment)?;
    }
    records.finish(on_fragment)
}

#[cfg(test)]
fn parse_fasta_bytes<F>(
    bytes: &[u8],
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    F: FnMut(SequenceFragment) -> Result<(), InputError>,
{
    let mut reader = BufReader::new(bytes);
    let first = next_non_empty_line(&mut reader, Path::new("<memory>"))?;
    let mut on_borrowed = |fragment: BorrowedSequenceFragment<'_>| {
        on_fragment(SequenceFragment {
            source_id: fragment.source_id,
            record_id: fragment.record_id,
            offset: fragment.offset,
            seq: normalized_fragment_seq(fragment.seq),
        })
    };
    match first.first().copied() {
        Some(b'>') => parse_fasta_reader(first, reader, source_id, min_len, &mut on_borrowed),
        Some(_) => Err(InputError::UnknownFormat(PathBuf::from("<memory>"))),
        None => Err(InputError::EmptyFile(PathBuf::from("<memory>"))),
    }
}

#[cfg(test)]
fn parse_fastq_bytes<F>(
    bytes: &[u8],
    source_id: u32,
    min_len: usize,
    on_fragment: &mut F,
) -> Result<u64, InputError>
where
    F: FnMut(SequenceFragment) -> Result<(), InputError>,
{
    let mut reader = BufReader::new(bytes);
    let first = next_non_empty_line(&mut reader, Path::new("<memory>"))?;
    let mut on_borrowed = |fragment: BorrowedSequenceFragment<'_>| {
        on_fragment(SequenceFragment {
            source_id: fragment.source_id,
            record_id: fragment.record_id,
            offset: fragment.offset,
            seq: normalized_fragment_seq(fragment.seq),
        })
    };
    match first.first().copied() {
        Some(b'@') => parse_fastq_reader(first, reader, source_id, min_len, &mut on_borrowed),
        Some(_) => Err(InputError::UnknownFormat(PathBuf::from("<memory>"))),
        None => Err(InputError::EmptyFile(PathBuf::from("<memory>"))),
    }
}

fn emit_actg_fragments<F>(
    source_id: u32,
    record_id: u64,
    seq: &[u8],
    min_len: usize,
    on_fragment: &mut F,
) -> Result<(), InputError>
where
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    let mut start = None;
    for (idx, &base) in seq.iter().enumerate() {
        if is_dna_ascii(base) {
            start.get_or_insert(idx);
        } else if let Some(beg) = start.take() {
            emit_fragment(
                source_id,
                record_id,
                beg,
                &seq[beg..idx],
                min_len,
                on_fragment,
            )?;
        }
    }

    if let Some(beg) = start {
        emit_fragment(source_id, record_id, beg, &seq[beg..], min_len, on_fragment)?;
    }

    Ok(())
}

fn emit_fragment<F>(
    source_id: u32,
    record_id: u64,
    offset: usize,
    seq: &[u8],
    min_len: usize,
    on_fragment: &mut F,
) -> Result<(), InputError>
where
    F: for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
{
    if seq.len() >= min_len {
        on_fragment(BorrowedSequenceFragment {
            source_id,
            record_id,
            offset,
            seq,
        })?;
    }
    Ok(())
}

pub fn normalized_fragment_seq(seq: &[u8]) -> Vec<u8> {
    if seq.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        seq.to_vec()
    } else {
        seq.iter().map(|b| b.to_ascii_uppercase()).collect()
    }
}

#[inline]
fn trim_ascii_line_in_place(line: &mut Vec<u8>) {
    while line.last().is_some_and(|b| b.is_ascii_whitespace()) {
        line.pop();
    }
}

#[derive(Debug)]
pub enum InputError {
    NoInput,
    EmptyFile(PathBuf),
    UnknownFormat(PathBuf),
    /// Compressed in a recognized format that is not decoded: xz, bzip2, lz4.
    UnsupportedCompression {
        path: PathBuf,
        format: &'static str,
    },
    MalformedFastq(u64),
    Io {
        path: PathBuf,
        source: std::io::Error,
    },
    Read {
        source: std::io::Error,
    },
    Partition(crate::partition::PartitionError),
    Bucket(crate::buckets::BucketError),
}

impl std::fmt::Display for InputError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::NoInput => write!(f, "no input files resolved"),
            Self::EmptyFile(path) => write!(f, "input file is empty: {}", path.display()),
            Self::UnknownFormat(path) => {
                write!(f, "unknown FASTA/FASTQ format: {}", path.display())
            }
            // The format names are also the names of their command-line tools.
            Self::UnsupportedCompression { path, format } => write!(
                f,
                "{path}: {format}-compressed input is not supported; decompress it first, \
                 for example with --seq <({format} -dc {path})",
                path = path.display()
            ),
            Self::MalformedFastq(record) => write!(f, "malformed FASTQ record {record}"),
            Self::Io { path, source } => write!(f, "{}: {source}", path.display()),
            Self::Read { source } => write!(f, "{source}"),
            Self::Partition(err) => write!(f, "{err}"),
            Self::Bucket(err) => write!(f, "{err}"),
        }
    }
}

impl std::error::Error for InputError {}

impl From<crate::buckets::BucketError> for InputError {
    fn from(value: crate::buckets::BucketError) -> Self {
        Self::Bucket(value)
    }
}

#[cfg(test)]
/// Generated inputs for the parser and partitioner tests.
pub(crate) mod test_inputs {
    /// A small random-number source for generated inputs.
    pub(crate) fn rng(seed: u64) -> impl FnMut(u64) -> u64 {
        let mut state = seed | 1;
        move |n| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        }
    }

    /// Four-line FASTQ whose quality lines often start with `@` or `+`, with
    /// `N`s and lower case in the reads and the odd CRLF line end.
    pub(crate) fn four_line_fastq(seed: u64, records: usize) -> Vec<u8> {
        let mut next = rng(seed);
        let mut text = Vec::new();
        for _ in 0..next(3) {
            text.extend_from_slice(b"\n");
        }
        for record in 0..records {
            let eol: &[u8] = if next(8) == 0 { b"\r\n" } else { b"\n" };
            let len = 1 + next(60) as usize;
            text.extend_from_slice(format!("@read{record} lane:{}", next(9)).as_bytes());
            text.extend_from_slice(eol);
            for _ in 0..len {
                text.push(b"ACGTACGTNa"[next(10) as usize]);
            }
            text.extend_from_slice(eol);
            text.extend_from_slice(if next(2) == 0 { b"+" } else { b"+again" });
            text.extend_from_slice(eol);
            for at in 0..len {
                text.push(match (at, next(4)) {
                    (0, 0) => b'@',
                    (0, 1) => b'+',
                    _ => b'!' + next(60) as u8,
                });
            }
            text.extend_from_slice(eol);
        }
        if next(2) == 0 {
            // A last line with no end.
            while text.last().is_some_and(u8::is_ascii_whitespace) {
                text.pop();
            }
        }
        text
    }

    /// FASTQ with reads and qualities wrapped over several lines, whose
    /// quality lines often start with `@` or `+`: what the four-line record
    /// test can mistake for record starts.
    pub(crate) fn multi_line_fastq(seed: u64, records: usize) -> Vec<u8> {
        let mut next = rng(seed);
        let mut text = Vec::new();
        for record in 0..records {
            let len = 1 + next(40) as usize;
            let width = 1 + next(12) as usize;
            text.extend_from_slice(format!("@r{record}\n").as_bytes());
            for (at, _) in (0..len).enumerate() {
                text.push(b"ACGT"[next(4) as usize]);
                if (at + 1) % width == 0 || at + 1 == len {
                    text.push(b'\n');
                }
            }
            text.extend_from_slice(b"+\n");
            for at in 0..len {
                text.push(match (at % width, next(3)) {
                    (0, 0) => b'@',
                    (0, 1) => b'+',
                    _ => b'I',
                });
                if (at + 1) % width == 0 || at + 1 == len {
                    text.push(b'\n');
                }
            }
        }
        text
    }

    /// FASTA with a few long records among many short ones, so that some
    /// chunks hold no record start at all.
    pub(crate) fn long_record_fasta(seed: u64) -> Vec<u8> {
        let mut next = rng(seed);
        let mut text = Vec::new();
        for record in 0..40 {
            text.extend_from_slice(format!(">r{record}\n").as_bytes());
            let len = if next(8) == 0 {
                2000 + next(6000)
            } else {
                next(120)
            };
            for at in 0..len {
                text.push(b"ACGTACGTNa"[next(10) as usize]);
                if at % 60 == 59 {
                    text.push(b'\n');
                }
            }
            text.push(b'\n');
        }
        text
    }
}

#[cfg(test)]
mod tests {
    use super::test_inputs::{four_line_fastq, long_record_fasta, multi_line_fastq};
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;
    use std::io::Write;

    type Owned = (u32, u64, usize, Vec<u8>);

    fn collect(
        run: impl FnOnce(
            &mut dyn for<'a> FnMut(BorrowedSequenceFragment<'a>) -> Result<(), InputError>,
        ) -> Result<u64, InputError>,
    ) -> (u64, Vec<Owned>) {
        let mut out = Vec::new();
        let records = run(&mut |f: BorrowedSequenceFragment<'_>| {
            out.push((f.source_id, f.record_id, f.offset, f.seq.to_vec()));
            Ok(())
        })
        .unwrap();
        (records, out)
    }

    /// The FASTA parser before the upper-case fast path: every record is
    /// scanned for its ACGT fragments.
    fn reference_fasta(bytes: &[u8], min_len: usize) -> (u64, Vec<Owned>) {
        collect(|on_fragment| {
            let mut reader = bytes;
            let first = next_non_empty_line(&mut reader, Path::new("<memory>"))?;
            assert!(first.starts_with(b">"));
            let (mut records, mut record_id, mut seq) = (0u64, 1u64, Vec::new());
            let mut line = Vec::new();
            loop {
                line.clear();
                if reader.read_until(b'\n', &mut line).unwrap() == 0 {
                    break;
                }
                trim_ascii_line_in_place(&mut line);
                if line.starts_with(b">") {
                    records += 1;
                    emit_actg_fragments(7, record_id, &seq, min_len, &mut |x| on_fragment(x))?;
                    seq.clear();
                    record_id += 1;
                } else if !line.is_empty() {
                    append_sequence_line(&mut seq, &line);
                }
            }
            records += 1;
            emit_actg_fragments(7, record_id, &seq, min_len, &mut |x| on_fragment(x))?;
            Ok(records)
        })
    }

    fn messy_fasta(seed: u64) -> Vec<u8> {
        let mut state = seed | 1;
        let mut next = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        let mut text = Vec::new();
        for _ in 0..next(3) {
            text.extend_from_slice(b"\n");
        }
        for record in 0..1 + next(5) {
            text.extend_from_slice(format!(">r{record} desc\n").as_bytes());
            // `next(6)` is 0 about one time in six: a header-only record.
            for _ in 0..next(6) {
                let width = 1 + next(90) as usize;
                for _ in 0..width {
                    let roll = next(1000);
                    text.push(match roll {
                        0..=3 => b'N',
                        4..=6 => b'a',
                        7..=8 => b' ',
                        9 => b'\t',
                        10 => b'R',
                        11 => b'U',
                        _ => b"ACGT"[(roll % 4) as usize],
                    });
                }
                text.extend_from_slice(match next(10) {
                    0 => b"\r\n".as_slice(),
                    1 => b"  \n",
                    2 => b"\n\n",
                    _ => b"\n",
                });
            }
        }
        if next(2) == 0 {
            text.pop();
        }
        text
    }

    #[test]
    fn fasta_fast_paths_match_the_reference_parser() {
        for seed in 0..500 {
            let text = messy_fasta(seed);
            for min_len in [0, 1, 5, 32] {
                let expected = reference_fasta(&text, min_len);
                let streamed = collect(|f| {
                    parse_input_reader(Path::new("<memory>"), &text[..], 7, min_len, &mut |x| f(x))
                });
                assert_eq!(streamed, expected, "streaming parser, seed {seed}");
            }
        }
    }

    #[test]
    fn simd_byte_helpers_match_scalar() {
        let mut state = 99u64;
        for len in 0..200 {
            let bytes: Vec<u8> = (0..len)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    b"ACGTACGTACGTN\x1f"[(state % 14) as usize]
                })
                .collect();
            assert_eq!(
                is_upper_acgt(&bytes),
                bytes.iter().all(|b| b"ACGT".contains(b))
            );
            let clean: Vec<u8> = bytes
                .iter()
                .map(|&b| if b == b'N' || b == 0x1f { b'A' } else { b })
                .collect();
            assert!(is_upper_acgt(&clean));
        }
    }

    #[test]
    fn fasta_splits_on_non_actg() {
        let mut fragments = Vec::new();
        let records = parse_fasta_bytes(b">r1\nAACNNttg\n>r2\nCC\n", 1, 2, &mut |frag| {
            fragments.push(frag);
            Ok(())
        })
        .unwrap();

        assert_eq!(records, 2);
        assert_eq!(
            fragments
                .iter()
                .map(|f| f.seq.as_slice())
                .collect::<Vec<_>>(),
            vec![b"AAC".as_slice(), b"TTG".as_slice(), b"CC".as_slice()]
        );
        assert_eq!(fragments[1].offset, 5);
    }

    #[test]
    fn fastq_splits_and_counts_records() {
        let mut fragments = Vec::new();
        let records = parse_fastq_bytes(b"@r1\nACNTA\n+\nIIIII\n", 7, 2, &mut |frag| {
            fragments.push(frag);
            Ok(())
        })
        .unwrap();

        assert_eq!(records, 1);
        assert_eq!(fragments.len(), 2);
        assert_eq!(fragments[0].source_id, 7);
        assert_eq!(fragments[0].seq, b"AC");
        assert_eq!(fragments[1].seq, b"TA");
    }

    #[test]
    fn parses_gzipped_fastq() {
        let path =
            std::env::temp_dir().join(format!("cf3rs-input-{}.fastq.gz", std::process::id()));
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"@r1\nACGTNNTA\n+\nIIIIIIII\n").unwrap();
        fs::write(&path, encoder.finish().unwrap()).unwrap();

        let mut fragments = Vec::new();
        let records = parse_fragments(&path, 3, 2, |fragment| {
            fragments.push(fragment);
            Ok(())
        })
        .unwrap();

        assert_eq!(records, 1);
        assert_eq!(
            fragments
                .iter()
                .map(|fragment| fragment.seq.as_slice())
                .collect::<Vec<_>>(),
            vec![b"ACGT".as_slice(), b"TA".as_slice()]
        );

        let _ = fs::remove_file(path);
    }

    #[test]
    fn parallel_gzip_inflation_matches_serial() {
        // Large enough that rapidgzip's speculative workers actually engage,
        // and two members so the multi-member handling is covered too.
        let mut body = Vec::new();
        body.extend_from_slice(b">r1\n");
        for i in 0..200_000u32 {
            let base = match i % 4 {
                0 => b'A',
                1 => b'C',
                2 => b'G',
                _ => b'T',
            };
            body.push(base);
            if i % 70 == 69 {
                body.push(b'\n');
            }
        }
        body.extend_from_slice(b"\n>r2\nACGTNNACGT\n");

        let mut first = GzEncoder::new(Vec::new(), Compression::default());
        first.write_all(&body[..body.len() / 2]).unwrap();
        let mut bytes = first.finish().unwrap();
        let mut second = GzEncoder::new(Vec::new(), Compression::default());
        second.write_all(&body[body.len() / 2..]).unwrap();
        bytes.extend_from_slice(&second.finish().unwrap());

        let path =
            std::env::temp_dir().join(format!("cf3rs-input-{}-parallel.fa.gz", std::process::id()));
        fs::write(&path, bytes).unwrap();

        let collect = |workers: usize| {
            let mut fragments = Vec::<(u32, usize, Vec<u8>)>::new();
            let records = parse_fragments_borrowed_with(&path, 5, 2, workers, |fragment| {
                fragments.push((fragment.source_id, fragment.offset, fragment.seq.to_vec()));
                Ok(())
            })
            .unwrap();
            (records, fragments)
        };

        let serial = collect(1);
        let parallel = collect(4);
        assert_eq!(serial, parallel);
        assert_eq!(serial.0, 2);

        let _ = fs::remove_file(path);
    }

    #[test]
    fn parses_headerless_wrapped_sequence() {
        let path =
            std::env::temp_dir().join(format!("cf3rs-input-{}-plain.fna.gz", std::process::id()));
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(b"\nAACGT\nTNNACGT\n").unwrap();
        fs::write(&path, encoder.finish().unwrap()).unwrap();

        let mut fragments = Vec::new();
        let records = parse_fragments(&path, 9, 3, |fragment| {
            fragments.push(fragment);
            Ok(())
        })
        .unwrap();
        assert_eq!(records, 1);
        assert_eq!(fragments[0].seq, b"AACGTT");
        assert_eq!(fragments[1].seq, b"ACGT");
        assert_eq!(fragments[1].offset, 8);

        let _ = fs::remove_file(path);
    }

    /// Writes `bytes` to a temporary file whose name ends in `name`.
    fn temp_input(name: &str, bytes: &[u8]) -> PathBuf {
        let path = std::env::temp_dir().join(format!("cf3rs-input-{}-{name}", std::process::id()));
        fs::write(&path, bytes).unwrap();
        path
    }

    /// Every fragment of the file at `path`, read as the partitioner reads it.
    fn parse_path(path: &Path, inflate_workers: usize) -> Result<(u64, Vec<Owned>), InputError> {
        let mut out = Vec::new();
        let records = parse_fragments_borrowed_with(path, 7, 2, inflate_workers, |f| {
            out.push((f.source_id, f.record_id, f.offset, f.seq.to_vec()));
            Ok(())
        })?;
        Ok((records, out))
    }

    /// What `bytes` parse to, read straight from memory.
    fn parse_memory(bytes: &[u8]) -> (u64, Vec<Owned>) {
        collect(|f| parse_input_reader(Path::new("<memory>"), bytes, 7, 2, &mut |x| f(x)))
    }

    /// Many messy FASTA texts, one after another.
    fn sample_fasta() -> Vec<u8> {
        (0..64u64)
            .flat_map(|seed| {
                let mut text = messy_fasta(seed);
                text.push(b'\n');
                text
            })
            .collect()
    }

    #[test]
    fn compression_is_told_by_magic_bytes() {
        use InputCompression as C;
        let cases: [(&[u8], C); 11] = [
            (b"", C::None),
            (b">r1\nACGT", C::None),
            (b"@r1\nAC", C::None),
            (b"ACGTAC", C::None),
            (&[0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00], C::Gzip),
            (&[0x28, 0xb5, 0x2f, 0xfd, 0x24, 0x00], C::Zstd),
            (&[0x5e, 0x2a, 0x4d, 0x18, 0x04, 0x00], C::Zstd),
            (b"\xfd7zXZ\x00", C::Unsupported("xz")),
            (b"BZh91A", C::Unsupported("bzip2")),
            (&[0x04, 0x22, 0x4d, 0x18, 0x64, 0x40], C::Unsupported("lz4")),
            // A magic number cut short by the end of the file is none at all.
            (&[0x28, 0xb5, 0x2f], C::None),
        ];
        for (magic, expected) in cases {
            assert_eq!(detect_compression(magic), expected, "{magic:02x?}");
        }
    }

    #[test]
    fn zstd_input_parses_like_plain_input() {
        let plain = sample_fasta();
        let expected = parse_memory(&plain);
        // Two frames, as concatenated `.zst` files or a multi-frame writer
        // give, in a file whose name says nothing about compression.
        let middle = plain.len() / 2;
        let mut compressed = zstd::stream::encode_all(&plain[..middle], 1).unwrap();
        compressed.extend(zstd::stream::encode_all(&plain[middle..], 3).unwrap());
        let path = temp_input("zstd-two-frames.fa", &compressed);
        // A file this small decodes inline even with a budget; the decode
        // thread is covered by the chunk and pipe tests.
        for workers in [1, 4] {
            assert_eq!(
                parse_path(&path, workers).unwrap(),
                expected,
                "{workers} worker(s)"
            );
        }
        let _ = fs::remove_file(path);
    }

    #[test]
    fn zstd_decode_thread_reassembles_any_chunk_size() {
        let plain = sample_fasta();
        let compressed = zstd::stream::encode_all(&plain[..], 3).unwrap();
        let expected = parse_memory(&plain);
        static RUNNING: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        for chunk_bytes in [1, 7, 4096, plain.len(), plain.len() + 1] {
            // A budget of one: each reader's thread must have given its claim
            // back by the time the reader is dropped.
            let claim = DecodeThreadClaim::try_claim(&RUNNING, 1).unwrap();
            let source = std::io::Cursor::new(compressed.clone());
            let reader = ThreadedZstdReader::spawn(source, chunk_bytes, claim).unwrap();
            let parsed =
                collect(|f| parse_input_reader(Path::new("<memory>"), reader, 7, 2, &mut |x| f(x)));
            assert_eq!(parsed, expected, "chunks of {chunk_bytes} byte(s)");
        }
    }

    #[test]
    fn zstd_decode_threads_stay_within_the_budget() {
        static RUNNING: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let first = DecodeThreadClaim::try_claim(&RUNNING, 2).unwrap();
        let second = DecodeThreadClaim::try_claim(&RUNNING, 2).unwrap();
        assert!(DecodeThreadClaim::try_claim(&RUNNING, 2).is_none());
        // A larger budget, granted to a later file, still counts the threads
        // already running.
        let third = DecodeThreadClaim::try_claim(&RUNNING, 3).unwrap();
        drop(first);
        let fourth = DecodeThreadClaim::try_claim(&RUNNING, 3).unwrap();
        assert!(DecodeThreadClaim::try_claim(&RUNNING, 3).is_none());
        drop((second, third, fourth));
        assert_eq!(RUNNING.load(std::sync::atomic::Ordering::Acquire), 0);
    }

    #[test]
    fn truncated_zstd_input_is_an_error() {
        let compressed = zstd::stream::encode_all(&sample_fasta()[..], 3).unwrap();
        let path = temp_input("zstd-truncated.fa", &compressed[..compressed.len() - 9]);
        for workers in [1, 4] {
            assert!(parse_path(&path, workers).is_err(), "{workers} worker(s)");
        }
        let _ = fs::remove_file(path);
    }

    #[test]
    fn compression_is_read_from_content_not_names() {
        let fasta = b">r1\nACGTNNTA\n>r2\nGGNCC\n";
        let expected = parse_memory(fasta);
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(fasta).unwrap();
        let misnamed = [
            temp_input("gzip-misnamed.fa", &encoder.finish().unwrap()),
            temp_input(
                "zstd-misnamed.fa.gz",
                &zstd::stream::encode_all(&fasta[..], 3).unwrap(),
            ),
            temp_input("plain-misnamed.fa.zst", fasta),
        ];
        for path in misnamed {
            assert_eq!(
                parse_path(&path, 1).unwrap(),
                expected,
                "{}",
                path.display()
            );
            let _ = fs::remove_file(path);
        }
    }

    #[test]
    fn unsupported_compression_is_named() {
        for (format, magic) in [
            ("xz", b"\xfd7zXZ\x00\x00\x04\xe6\xd6".as_slice()),
            ("bzip2", b"BZh91AY&SY".as_slice()),
            ("lz4", b"\x04\x22\x4d\x18\x64\x40\xa7".as_slice()),
        ] {
            let path = temp_input(&format!("unsupported.fa.{format}"), magic);
            let error = parse_path(&path, 1).unwrap_err();
            assert!(
                matches!(&error, InputError::UnsupportedCompression { format: named, .. } if *named == format),
                "{format}: {error:?}"
            );
            let message = error.to_string();
            assert!(
                message.contains(&format!("{format}-compressed")),
                "{message}"
            );
            assert!(message.contains(&format!("<({format} -dc ")), "{message}");
            let _ = fs::remove_file(path);
        }
    }

    #[cfg(unix)]
    #[test]
    fn compressed_input_reads_from_a_pipe() {
        // Process substitution hands over a pipe, which cannot seek back over
        // the bytes read to identify it.
        use std::os::unix::ffi::OsStrExt;
        let plain = sample_fasta();
        let expected = parse_memory(&plain);
        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(&plain).unwrap();
        let streams = [
            ("zstd", zstd::stream::encode_all(&plain[..], 3).unwrap()),
            ("gzip", gzip.finish().unwrap()),
            ("plain", plain.clone()),
        ];
        for (name, bytes) in streams {
            for workers in [1, 4] {
                let fifo = std::env::temp_dir().join(format!(
                    "cf3rs-input-{}-fifo-{name}-{workers}",
                    std::process::id()
                ));
                let _ = fs::remove_file(&fifo);
                let c_path = std::ffi::CString::new(fifo.as_os_str().as_bytes()).unwrap();
                // SAFETY: `c_path` is a valid NUL-terminated path.
                assert_eq!(unsafe { libc::mkfifo(c_path.as_ptr(), 0o600) }, 0);
                let writer = {
                    let (fifo, bytes) = (fifo.clone(), bytes.clone());
                    std::thread::spawn(move || fs::write(fifo, bytes))
                };
                let parsed = parse_path(&fifo, workers).unwrap();
                writer.join().unwrap().unwrap();
                assert_eq!(
                    parsed, expected,
                    "{name} through a pipe, {workers} worker(s)"
                );
                let _ = fs::remove_file(&fifo);
            }
        }
    }

    /// About `bytes` of FASTA in one-line records of random symbols from a
    /// 64-letter alphabet, which no compressor shrinks below three quarters.
    fn incompressible_fasta(bytes: usize, seed: u64) -> Vec<u8> {
        const SYMBOLS: &[u8; 64] =
            b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
        let mut state = seed | 1;
        let mut text = Vec::with_capacity(bytes + 128);
        let mut record = 0u64;
        while text.len() < bytes {
            record += 1;
            text.extend_from_slice(format!(">r{record}\n").as_bytes());
            for _ in 0..100 {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                text.push(SYMBOLS[(state >> 58) as usize]);
            }
            text.push(b'\n');
        }
        text
    }

    #[test]
    fn progress_counts_each_byte_and_record_once() {
        let plain = incompressible_fasta(7 << 20, 11);
        let (expected_records, expected) = parse_memory(&plain);
        // Stored blocks keep the gzip file as large as the text.
        let mut gzip = GzEncoder::new(Vec::new(), Compression::none());
        gzip.write_all(&plain).unwrap();
        let gzip = gzip.finish().unwrap();
        let zstd = zstd::stream::encode_all(&plain[..], 1).unwrap();
        // Large enough for rapidgzip's positional reads and for a zstd decode
        // thread, so that every way of reading a file is counted.
        for compressed in [&gzip, &zstd] {
            assert!(compressed.len() as u64 >= PARALLEL_INFLATE_MIN_COMPRESSED_BYTES);
        }
        assert!(expected_records > 2 * RECORDS_PER_REPORT);
        for (name, bytes) in [("plain", &plain), ("gzip", &gzip), ("zstd", &zstd)] {
            let path = temp_input(&format!("progress-{name}"), bytes);
            for workers in [1, 4] {
                let progress = std::sync::Arc::new(ReadProgress::default());
                let mut out = Vec::new();
                let records = parse_fragments_borrowed_with_registry(
                    &path,
                    7,
                    2,
                    workers,
                    None,
                    None,
                    Some(&progress),
                    |f| {
                        out.push((f.source_id, f.record_id, f.offset, f.seq.to_vec()));
                        Ok(())
                    },
                )
                .unwrap();
                let case = format!("{name}, {workers} worker(s)");
                assert_eq!(records, expected_records, "{case}");
                assert!(out == expected, "{case}: fragments differ");
                assert_eq!(progress.bytes(), bytes.len() as u64, "{case}");
                assert_eq!(progress.records(), records, "{case}");
            }
            let _ = fs::remove_file(path);
        }
    }

    /// Fragments as source, offset in their record and bases: without record
    /// ids, which count from 1 in each chunk.
    type Fragments = Vec<(u32, usize, Vec<u8>)>;

    /// Every fragment of `chunks`, parsed one after another; their record
    /// total; and what the progress counters made of them.
    fn parse_chunks(
        path: &Path,
        chunks: &[RecordChunk],
    ) -> Result<(u64, Fragments, u64, u64), InputError> {
        let progress = std::sync::Arc::new(ReadProgress::default());
        let mut out = Vec::new();
        let mut records = 0;
        for &chunk in chunks {
            records += parse_record_chunk(path, chunk, 7, 2, Some(&progress), |f| {
                out.push((f.source_id, f.offset, f.seq.to_vec()));
                Ok(())
            })?;
        }
        Ok((records, out, progress.bytes(), progress.records()))
    }

    /// The fragments of the whole file at `path`.
    fn parse_serial(path: &Path) -> (u64, Fragments) {
        let (records, fragments) = parse_path(path, 1).unwrap();
        let fragments = fragments
            .into_iter()
            .map(|(source, _, offset, seq)| (source, offset, seq))
            .collect();
        (records, fragments)
    }

    /// Chunk sizes from one byte, where every byte boundary is a chunk
    /// boundary, up to the whole file.
    fn chunk_sizes(len: u64) -> Vec<u64> {
        let mut sizes = vec![1, 2, 3, 5, 8, 13, 31, 64, 100, 257, 1000, 4096];
        sizes.extend([len / 3, len / 2, len]);
        sizes.retain(|&size| size > 0);
        sizes
    }

    #[test]
    fn chunks_parse_exactly_the_records_of_the_whole_file() {
        let mut texts = Vec::new();
        for seed in 0..40 {
            let mut text = messy_fasta(seed);
            // Two FASTA texts glued together, the first with its last line
            // unended, give a record that runs on past a `>` mid-line.
            text.extend_from_slice(&messy_fasta(seed + 1000));
            texts.push(("fasta", text));
        }
        texts.push(("fasta", sample_fasta()));
        texts.push(("fasta", long_record_fasta(1)));
        texts.push(("fasta", b">only\nACGTACGTACGT".to_vec()));
        for seed in 0..40 {
            texts.push(("fastq", four_line_fastq(seed, 1 + seed as usize % 30)));
        }
        texts.push(("fastq", b"@only\nACGT\n+\nIIII".to_vec()));
        for (case, (name, text)) in texts.iter().enumerate() {
            let path = temp_input(&format!("chunks-{name}-{case}"), text);
            let expected = parse_serial(&path);
            let InputLayout::Records {
                format,
                first_record,
                len,
            } = input_layout(&path)
            else {
                panic!("case {case} is not {name}");
            };
            assert_eq!(len, text.len() as u64);
            for chunk_bytes in chunk_sizes(len) {
                let Some(chunks) = split_records(format, first_record, len, chunk_bytes) else {
                    continue;
                };
                let (records, fragments, bytes, progress_records) = parse_chunks(&path, &chunks)
                    .unwrap_or_else(|error| {
                        panic!("case {case} ({name}), chunks of {chunk_bytes}: {error}")
                    });
                let at = format!("case {case} ({name}), chunks of {chunk_bytes}");
                assert_eq!((records, &fragments), (expected.0, &expected.1), "{at}");
                assert_eq!(bytes, len, "{at}: bytes counted");
                assert_eq!(progress_records, records, "{at}: records counted");
            }
            let _ = fs::remove_file(path);
        }
    }

    #[test]
    fn multi_line_fastq_chunks_parse_exactly_or_fail() {
        let (mut failed, mut parsed) = (0, 0);
        for seed in 0..30 {
            let text = multi_line_fastq(seed, 25);
            let path = temp_input(&format!("chunks-multi-line-{seed}"), &text);
            let expected = parse_serial(&path);
            let InputLayout::Records {
                format,
                first_record,
                len,
            } = input_layout(&path)
            else {
                panic!("seed {seed} is not FASTQ");
            };
            for chunk_bytes in chunk_sizes(len) {
                let Some(chunks) = split_records(format, first_record, len, chunk_bytes) else {
                    continue;
                };
                match parse_chunks(&path, &chunks) {
                    Ok((records, fragments, _, _)) => {
                        parsed += 1;
                        assert_eq!(
                            (records, &fragments),
                            (expected.0, &expected.1),
                            "seed {seed}, chunks of {chunk_bytes}"
                        );
                    }
                    Err(_) => failed += 1,
                }
            }
            let _ = fs::remove_file(path);
        }
        // Both outcomes occur, so the test is not passing vacuously.
        assert!(failed > 0 && parsed > 0, "{failed} failed, {parsed} parsed");
    }

    #[test]
    fn fastq_record_test_tells_quality_lines_from_headers() {
        let lines = |text: &[u8]| {
            text.split_inclusive(|&b| b == b'\n')
                .map(<[u8]>::to_vec)
                .collect::<Vec<_>>()
        };
        let record = lines(b"@r1\nACGT\n+\n@III\n@r2\nTTTT\n+\n+III\n");
        assert!(is_fastq_record(&record, false));
        // A quality line that starts with `@` has a sequence two lines on.
        assert!(!is_fastq_record(&record[3..], false));
        assert!(is_fastq_record(&record[4..], true));
        // The last record needs the end of the file after it.
        assert!(!is_fastq_record(&record[4..], false));
        // The quality must be as long as the read, and the read not empty.
        assert!(!is_fastq_record(&lines(b"@r\nACGT\n+\nIII\n@s\n"), false));
        assert!(!is_fastq_record(&lines(b"@r\n\n+\n\n@s\n"), false));
        // Whitespace counts as the parser counts it.
        assert!(is_fastq_record(
            &lines(b"@r\nAC GT\r\n+\r\nIIII  \r\n@s\n"),
            false
        ));
    }

    #[test]
    fn input_layout_tells_what_can_be_split() {
        let fasta = temp_input("layout.fa", b"\n  \r\n>r1\nACGT\n");
        assert_eq!(
            input_layout(&fasta),
            InputLayout::Records {
                format: RecordFormat::Fasta,
                first_record: 5,
                len: 14
            }
        );
        let fastq = temp_input("layout.fq", b"@r\nAC\n+\nII\n");
        assert_eq!(
            input_layout(&fastq),
            InputLayout::Records {
                format: RecordFormat::Fastq,
                first_record: 0,
                len: 11
            }
        );
        let mut gzip = GzEncoder::new(Vec::new(), Compression::default());
        gzip.write_all(b">r1\nACGT\n").unwrap();
        let small_gzip = temp_input("layout-small.fa.gz", &gzip.finish().unwrap());
        let mut gzip = GzEncoder::new(Vec::new(), Compression::none());
        gzip.write_all(&incompressible_fasta(5 << 20, 3)).unwrap();
        let large_gzip = temp_input("layout-large.fa.gz", &gzip.finish().unwrap());
        let headerless = temp_input("layout-headerless.fa", b"\nACGT\nGG\n");
        let blank = temp_input("layout-blank.fa", b" \n\n");
        let unknown = temp_input("layout-unknown.fa", b" >r1\nACGT\n");
        for (path, layout) in [
            (&small_gzip, InputLayout::Whole { len: 0 }),
            (&large_gzip, InputLayout::Streamed),
            (&headerless, InputLayout::Whole { len: 9 }),
            (&blank, InputLayout::Whole { len: 3 }),
            (&unknown, InputLayout::Whole { len: 10 }),
        ] {
            let expected = match layout {
                InputLayout::Whole { len: 0 } => InputLayout::Whole {
                    len: fs::metadata(path).unwrap().len(),
                },
                layout => layout,
            };
            assert_eq!(input_layout(path), expected, "{}", path.display());
        }
        // A directory, like a pipe, is no regular file; a missing file is
        // left to fail when it is opened.
        assert_eq!(input_layout(&std::env::temp_dir()), InputLayout::Streamed);
        let missing = std::env::temp_dir().join("cf3rs-input-layout-missing.fa");
        assert_eq!(input_layout(&missing), InputLayout::Whole { len: 0 });
        for path in [
            fasta, fastq, small_gzip, large_gzip, headerless, blank, unknown,
        ] {
            let _ = fs::remove_file(path);
        }
    }

    #[test]
    fn records_split_into_pieces_that_cover_the_file() {
        assert_eq!(split_records(RecordFormat::Fasta, 3, 10, 4), None);
        let chunks = split_records(RecordFormat::Fastq, 3, 103, 30).unwrap();
        assert_eq!(chunks.len(), 3);
        assert_eq!((chunks[0].start, chunks[0].first_record), (0, Some(3)));
        assert!(chunks[1..].iter().all(|chunk| chunk.first_record.is_none()));
        assert!(chunks.windows(2).all(|pair| pair[0].end == pair[1].start));
        assert_eq!(chunks[2].end, 103);
        // One-byte pieces, past the blank lines the first one takes.
        let chunks = split_records(RecordFormat::Fasta, 2, 6, 1).unwrap();
        let bounds = chunks
            .iter()
            .map(|chunk| (chunk.start, chunk.end))
            .collect::<Vec<_>>();
        assert_eq!(bounds, [(0, 3), (3, 4), (4, 5), (5, 6)]);
    }

    #[test]
    fn overlapping_reads_count_once() {
        let bytes = (0..1_000_000u32).map(|i| i as u8).collect::<Vec<_>>();
        let path = temp_input("progress-overlapping", &bytes);
        let progress = std::sync::Arc::new(ReadProgress::default());
        let mut file = CountedFile::new(
            fs::File::open(&path).unwrap(),
            Some(std::sync::Arc::clone(&progress)),
        );
        // The magic number is read in sequence, and then again in place.
        fill_from(&mut file, &mut [0u8; MAGIC_BYTES]).unwrap();
        assert_eq!(progress.bytes(), MAGIC_BYTES as u64);
        let file = &file;
        std::thread::scope(|scope| {
            for thread in 0..4u64 {
                scope.spawn(move || {
                    let mut buffer = vec![0u8; 70_000];
                    let mut offset = thread * 1000;
                    loop {
                        let read =
                            rapidgzip_core::ReadAt::read_at(file, offset, &mut buffer).unwrap();
                        if read == 0 {
                            break;
                        }
                        // Each step starts inside the last one.
                        offset += read as u64 / 2 + 1;
                    }
                });
            }
        });
        assert_eq!(progress.bytes(), bytes.len() as u64);
        let _ = fs::remove_file(path);
    }
}
