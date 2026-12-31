//! Early writeback for files that a phase writes as it runs and closes at its
//! end.
//!
//! On NFS, a close sends the server whatever the file still holds in dirty
//! pages, and waits for it: that is close-to-open consistency. The kernel
//! writes dirty pages back by itself only once they are about 30 s old
//! (`vm.dirty_expire_centisecs`), or once dirty memory passes
//! `vm.dirty_background_ratio`, which on a large-memory host is tens of
//! gigabytes. So a phase shorter than that, which writes a few gigabytes into
//! files and closes them at its end, sends all of it at the end, at the speed
//! of the mount.
//!
//! [`Writeback`] starts that transfer while the phase still runs. Writers hand
//! it each range they have just written, and a thread of its own asks the
//! kernel to start writing the range back (`sync_file_range` with
//! `SYNC_FILE_RANGE_WRITE`), which returns without waiting for the server. It
//! keeps at most a window of bytes in flight, waiting for the oldest range
//! before it starts another. One NFS mount shares a connection among all of a
//! process's requests, so a backlog of writes would hold up the phase's own
//! reads.
//!
//! Only Linux has `sync_file_range`. Elsewhere the thread runs, but starts and
//! waits for nothing.

use std::collections::VecDeque;
use std::io;
use std::os::fd::RawFd;
use std::path::Path;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc;
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

/// Environment variable that overrides [`choice`] wherever a phase writes
/// back early: `on` or `off`.
pub(super) const OVERRIDE_VAR: &str = "CF3_RS_EARLY_WRITEBACK";
/// Overrides [`OVERRIDE_VAR`] for the path-info map's coordinate buckets
/// alone, for measurement.
pub(super) const COORDINATE_OVERRIDE_VAR: &str = "CF3_RS_MCOORD_WRITEBACK";

/// A range of an open file that was just written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct WrittenRange {
    pub(super) fd: RawFd,
    pub(super) offset: u64,
    pub(super) len: u64,
}

/// What the writeback thread did.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct WritebackStats {
    /// Ranges whose writeback was started, and their bytes.
    pub(super) started: u64,
    pub(super) started_bytes: u64,
    /// Ranges still queued when the writers finished, left to the closes.
    pub(super) left: u64,
    pub(super) left_bytes: u64,
    /// Time spent waiting on ranges in flight, to keep within the window.
    pub(super) waited: Duration,
    /// Calls the kernel refused. The data is still in the file; the close
    /// sends it.
    pub(super) errors: u64,
}

/// A thread that starts the writeback of ranges as writers queue them.
pub(super) struct Writeback {
    sender: Option<mpsc::Sender<WrittenRange>>,
    stop: Arc<AtomicBool>,
    thread: Option<JoinHandle<WritebackStats>>,
}

impl Writeback {
    /// Starts the thread, with at most `window_bytes` in flight; `None` if
    /// the thread cannot be spawned.
    pub(super) fn start(window_bytes: u64) -> Option<Self> {
        let (sender, receiver) = mpsc::channel();
        let stop = Arc::new(AtomicBool::new(false));
        let thread_stop = Arc::clone(&stop);
        let thread = std::thread::Builder::new()
            .name("writeback".into())
            .spawn(move || run(&receiver, &thread_stop, window_bytes))
            .ok()?;
        Some(Self {
            sender: Some(sender),
            stop,
            thread: Some(thread),
        })
    }

    /// Queues a range. Its file must stay open until [`Writeback::finish`]
    /// returns, or the `Writeback` is dropped.
    pub(super) fn queue(&self, range: WrittenRange) {
        if let Some(sender) = &self.sender {
            // Only a thread that has stopped drops the receiver; the close
            // then sends the range instead.
            let _ = sender.send(range);
        }
    }

    /// Stops the thread and returns what it did. Ranges it has not started
    /// are left to the closes; ranges in flight carry on in the kernel.
    pub(super) fn finish(mut self) -> WritebackStats {
        self.stop_thread()
    }

    fn stop_thread(&mut self) -> WritebackStats {
        self.stop.store(true, Ordering::Release);
        // With the sender gone, the thread drains the queue and returns.
        self.sender = None;
        self.thread
            .take()
            .and_then(|thread| thread.join().ok())
            .unwrap_or_default()
    }
}

impl Drop for Writeback {
    fn drop(&mut self) {
        if self.thread.is_some() {
            let _ = self.stop_thread();
        }
    }
}

fn run(
    receiver: &mpsc::Receiver<WrittenRange>,
    stop: &AtomicBool,
    window_bytes: u64,
) -> WritebackStats {
    let mut stats = WritebackStats::default();
    let mut in_flight = VecDeque::new();
    let mut in_flight_bytes = 0u64;
    while let Ok(range) = receiver.recv() {
        while !stop.load(Ordering::Acquire)
            && in_flight_bytes.saturating_add(range.len) > window_bytes
            && let Some(oldest) = in_flight.pop_front()
        {
            let waiting = Instant::now();
            if wait_for_writeback(oldest).is_err() {
                stats.errors += 1;
            }
            stats.waited += waiting.elapsed();
            in_flight_bytes -= oldest.len;
        }
        if stop.load(Ordering::Acquire) {
            stats.left += 1;
            stats.left_bytes += range.len;
            continue;
        }
        if start_writeback(range).is_err() {
            stats.errors += 1;
            continue;
        }
        in_flight.push_back(range);
        in_flight_bytes += range.len;
        stats.started += 1;
        stats.started_bytes += range.len;
    }
    stats
}

/// Whether to write back early, and why: by default on a network filesystem
/// under Linux, where a close waits on what is left. The first of
/// `overrides`, each an environment variable and its value, that says `on`
/// or `off` decides instead.
pub(super) fn choice(
    overrides: &[(&str, Option<&str>)],
    storage: &scratch_probe::Storage,
) -> Option<String> {
    for &(var, value) in overrides {
        match value.map(str::trim) {
            Some("on" | "1" | "true") => return Some(format!("{var}=on")),
            Some("off" | "0" | "false") => return None,
            _ => {}
        }
    }
    (cfg!(target_os = "linux") && storage.kind == scratch_probe::StorageKind::Network).then(|| {
        format!(
            "the work directory is on a network filesystem ({})",
            storage.filesystem
        )
    })
}

/// [`choice`] for expansion's path records, under `dir`.
pub(super) fn choice_for(dir: &Path) -> Option<String> {
    let value = std::env::var(OVERRIDE_VAR).ok();
    choice(
        &[(OVERRIDE_VAR, value.as_deref())],
        &scratch_probe::classify(dir),
    )
}

/// [`choice`] for the path-info map's coordinate buckets, under `dir`.
pub(super) fn coordinate_choice_for(dir: &Path) -> Option<String> {
    let coordinate = std::env::var(COORDINATE_OVERRIDE_VAR).ok();
    let general = std::env::var(OVERRIDE_VAR).ok();
    choice(
        &[
            (COORDINATE_OVERRIDE_VAR, coordinate.as_deref()),
            (OVERRIDE_VAR, general.as_deref()),
        ],
        &scratch_probe::classify(dir),
    )
}

#[cfg(target_os = "linux")]
fn sync_file_range(range: WrittenRange, flags: libc::c_uint) -> io::Result<()> {
    let offset = i64::try_from(range.offset).map_err(|_| io::ErrorKind::InvalidInput)?;
    let len = i64::try_from(range.len).map_err(|_| io::ErrorKind::InvalidInput)?;
    // SAFETY: a plain system call on a descriptor the writer keeps open until
    // this thread stops; it reads and writes no memory of this process.
    if unsafe { libc::sync_file_range(range.fd, offset, len, flags) } == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

#[cfg(target_os = "linux")]
fn start_writeback(range: WrittenRange) -> io::Result<()> {
    sync_file_range(range, libc::SYNC_FILE_RANGE_WRITE)
}

#[cfg(target_os = "linux")]
fn wait_for_writeback(range: WrittenRange) -> io::Result<()> {
    sync_file_range(range, libc::SYNC_FILE_RANGE_WAIT_BEFORE)
}

#[cfg(not(target_os = "linux"))]
fn start_writeback(_range: WrittenRange) -> io::Result<()> {
    Ok(())
}

#[cfg(not(target_os = "linux"))]
fn wait_for_writeback(_range: WrittenRange) -> io::Result<()> {
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::os::fd::AsRawFd;

    fn storage(kind: scratch_probe::StorageKind) -> scratch_probe::Storage {
        scratch_probe::Storage {
            filesystem: "nfs",
            kind,
            rotational: None,
        }
    }

    #[test]
    fn choice_follows_the_override_then_the_storage() {
        use scratch_probe::StorageKind::{Local, Network};
        let general = |value| [(OVERRIDE_VAR, value)];
        let on_network = choice(&general(None), &storage(Network));
        assert_eq!(on_network.is_some(), cfg!(target_os = "linux"));
        if let Some(reason) = on_network {
            assert!(reason.contains("network filesystem (nfs)"), "{reason}");
        }
        assert_eq!(choice(&general(None), &storage(Local)), None);
        assert_eq!(choice(&general(Some("maybe")), &storage(Local)), None);
        for value in ["on", "1", "true", " on "] {
            assert_eq!(
                choice(&general(Some(value)), &storage(Local)).as_deref(),
                Some("CF3_RS_EARLY_WRITEBACK=on"),
                "{value}"
            );
        }
        for value in ["off", "0", "false"] {
            assert_eq!(
                choice(&general(Some(value)), &storage(Network)),
                None,
                "{value}"
            );
        }

        // The coordinate buckets' own setting comes first; without one, or
        // with one that says neither, the general setting decides.
        let both = |coordinate, general| {
            [
                (COORDINATE_OVERRIDE_VAR, coordinate),
                (OVERRIDE_VAR, general),
            ]
        };
        assert_eq!(
            choice(&both(Some("off"), Some("on")), &storage(Local)),
            None
        );
        assert_eq!(
            choice(&both(Some("on"), Some("off")), &storage(Local)).as_deref(),
            Some("CF3_RS_MCOORD_WRITEBACK=on")
        );
        assert_eq!(
            choice(&both(None, Some("on")), &storage(Local)).as_deref(),
            Some("CF3_RS_EARLY_WRITEBACK=on")
        );
        assert_eq!(
            choice(&both(Some("maybe"), Some("off")), &storage(Network)),
            None
        );
        assert_eq!(
            choice(&both(None, None), &storage(Network)).is_some(),
            cfg!(target_os = "linux")
        );
    }

    fn temp_file(name: &str, bytes: usize) -> (std::path::PathBuf, std::fs::File) {
        let path = std::env::temp_dir().join(format!(
            "cf3-writeback-{name}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let mut file = std::fs::File::create(&path).unwrap();
        file.write_all(&vec![7u8; bytes]).unwrap();
        (path, file)
    }

    #[test]
    fn every_range_is_started_or_left() {
        let (path, file) = temp_file("ranges", 64 * 1024);
        let fd = file.as_raw_fd();
        let ranges = (0..16)
            .map(|chunk| WrittenRange {
                fd,
                offset: chunk * 4096,
                len: 4096,
            })
            .collect::<Vec<_>>();

        // A window smaller than a range makes every start wait for the one
        // before it.
        let writeback = Writeback::start(1).unwrap();
        for &range in &ranges {
            writeback.queue(range);
        }
        let stats = writeback.finish();
        assert_eq!(stats.errors, 0);
        assert_eq!(stats.started + stats.left, 16);
        assert_eq!(stats.started_bytes + stats.left_bytes, 16 * 4096);

        // Ranges queued after the stop are all left, and none is started.
        let (sender, receiver) = mpsc::channel();
        for &range in &ranges {
            sender.send(range).unwrap();
        }
        drop(sender);
        let stats = run(&receiver, &AtomicBool::new(true), u64::MAX);
        assert_eq!((stats.started, stats.left), (0, 16));
        assert_eq!(stats.left_bytes, 16 * 4096);

        // Without a stop, all of them are started.
        let (sender, receiver) = mpsc::channel();
        for &range in &ranges {
            sender.send(range).unwrap();
        }
        drop(sender);
        let stats = run(&receiver, &AtomicBool::new(false), 8192);
        assert_eq!((stats.started, stats.left, stats.errors), (16, 0, 0));
        assert_eq!(stats.started_bytes, 16 * 4096);

        drop(file);
        std::fs::remove_file(path).unwrap();
    }
}
