//! Threads that help one model compute its columns (see
//! [`UModel::calculate_columns`](crate::umodel::UModel::calculate_columns)).
//! Port of `ColumnTeam.hpp` / `ColumnTeam.cpp`.
//!
//! The model's own thread calls [`ColumnTeam::run`] with some work; the
//! helpers that are in the team at that moment ([`ColumnTeam::help`]) join
//! it, and `work(k, n)` runs once on each of the `n` threads (`k = 0` on the
//! model's thread), which share it out by `k`. `run` returns when every one
//! has returned. Helpers join and leave between runs: a run is shared only
//! among those that joined it, so `run` never waits for one that left, and
//! with none it just calls `work(0, 1)`.
//!
//! [`StreamScheduler`](crate::stream_scheduler) lends its idle threads this
//! way to the streams that are running, which is what lets one stream go
//! through a long satellite array on several cores. The result does not
//! depend on how many threads helped.

use std::cell::UnsafeCell;
use std::sync::atomic::{AtomicBool, AtomicI32, AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

/// Fields that threads write apart are aligned to this, to be on cache lines
/// of their own (128 bytes on Apple silicon).
pub const CACHE_LINE_BYTES: usize = 128;

/// A value on a cache line of its own.
#[repr(align(128))]
#[derive(Default)]
pub struct CachePadded<T>(pub T);

impl<T> std::ops::Deref for CachePadded<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}

/// A helper spins between runs (the next usually follows within
/// microseconds, a commit can take milliseconds) for this long before it
/// starts sleeping for `SLEEP_MICROSECONDS` at a time. It does not yield: on
/// some systems that lowers its priority for a while, and it would then miss
/// runs.
const SPIN_SECONDS: f64 = 0.005;
const SLEEP_MICROSECONDS: u64 = 50;
/// How long `run` waits for the helpers in the team to join: one that is
/// sleeping (or not on a core) is left out of that run.
const JOIN_SECONDS: f64 = 20e-6;
/// Spins between looks at the clock: while `run` waits for helpers to join,
/// and while a helper waits for a run.
const JOIN_SPINS: usize = 64;
const IDLE_SPINS: usize = 256;

const CLOSED: u64 = 1;
const JOINED: u64 = 2; // one helper, in claim
const LOW: u64 = 0xffff_ffff;

/// The helpers that have joined the run published in claim `c`.
#[inline]
fn joined(c: u64) -> i32 {
    ((c & LOW) >> 1) as i32
}

/// Spins once (a hint to the core that this is a wait loop).
#[inline(always)]
pub fn spin_pause() {
    std::hint::spin_loop();
}

/// Ends the process if dropped while its thread unwinds from a panic.
///
/// A panic in a run's work or a posted task cannot be recovered: the other
/// threads of the run would wait for the panicking one forever, or (when the
/// model's thread unwinds out of [`ColumnTeam::run`]) go on calling work whose
/// data lived on the unwound stack. The C++ has no unwinding; this ends the
/// process as a crash there would.
struct AbortOnUnwind;

impl Drop for AbortOnUnwind {
    fn drop(&mut self) {
        if std::thread::panicking() {
            eprintln!("Internal error: a thread of a column team panicked; stopping");
            std::process::abort();
        }
    }
}

/// The work of one run: called as `work(k, n)` on each of its `n` threads.
type Work<'a> = dyn Fn(usize, usize) + Sync + 'a;

/// A task posted for a helper (see [`ColumnTeam::post`]).
pub type Task = Arc<dyn Fn() + Send + Sync>;

pub struct ColumnTeam {
    /// A run is published in claim: its generation (high 32 bits), the
    /// helpers that have joined it (bits 1..30) and whether joining is over
    /// (bit 0). A helper joins with a compare-and-swap of the whole word, so
    /// it can only join the run it saw, and only while it is open.
    claim: CachePadded<AtomicU64>,
    /// The run's generation once its threads are known (in `threads`).
    go: CachePadded<AtomicU64>,
    /// Helpers done with the run.
    finished: CachePadded<AtomicI32>,
    /// Set before claim is published; valid until every thread of the run
    /// has returned from it.
    work: UnsafeCell<Option<*const Work<'static>>>,
    /// Set before go is published.
    threads: UnsafeCell<usize>,
    /// The model's thread only.
    generation: UnsafeCell<u64>,

    has_task: CachePadded<AtomicBool>,
    task: Mutex<Option<Task>>,
    helpers: CachePadded<AtomicI32>,
    dismissals: AtomicU64,
    open: AtomicBool,
}

// The cells are written by the model's thread only, before it publishes them
// with a release store (claim, go) that the helpers acquire before reading
// them; `work` stays valid until `run` has seen every helper finish.
unsafe impl Sync for ColumnTeam {}
unsafe impl Send for ColumnTeam {}

impl Default for ColumnTeam {
    fn default() -> Self {
        Self::new()
    }
}

impl ColumnTeam {
    /// Most threads in one run, the model's included (claim could count
    /// 2^30).
    pub const MAX_THREADS: i32 = 256;

    pub fn new() -> Self {
        ColumnTeam {
            claim: CachePadded(AtomicU64::new(0)),
            go: CachePadded(AtomicU64::new(0)),
            finished: CachePadded(AtomicI32::new(0)),
            work: UnsafeCell::new(None),
            threads: UnsafeCell::new(0),
            generation: UnsafeCell::new(0),
            has_task: CachePadded(AtomicBool::new(false)),
            task: Mutex::new(None),
            helpers: CachePadded(AtomicI32::new(0)),
            dismissals: AtomicU64::new(0),
            open: AtomicBool::new(false),
        }
    }

    /// The model's thread: runs `work` on itself and the helpers that join.
    /// Only one thread may call it, and not while it runs: crate-private,
    /// because that is not checked (each team belongs to one model, whose
    /// `&mut self` methods are the only callers).
    pub(crate) fn run(&self, work: &Work<'_>) {
        let h = self.helpers.load(Ordering::Acquire);
        if h == 0 {
            work(0, 1);
            return;
        }
        // From here helpers may hold `work`: it must not unwind past them.
        let _guard = AbortOnUnwind;
        // Every helper of the last run has finished it, so none uses work.
        // SAFETY: only the model's thread writes these, and no helper reads
        // them until claim is published below.
        let gen = unsafe {
            // The lifetime is erased: the helpers call it only until this
            // function has seen them finish.
            let w: *const Work<'static> = std::mem::transmute::<&Work<'_>, &'static Work<'static>>(work);
            *self.work.get() = Some(w);
            self.finished.store(0, Ordering::Relaxed);
            let g = &mut *self.generation.get();
            *g += 1;
            if *g & LOW == 0 {
                *g += 1;
            }
            (*g & LOW) << 32
        };
        self.claim.store(gen, Ordering::Release);
        // Wait (briefly) for the helpers to join, then close the run to
        // others.
        let mut c = self.claim.load(Ordering::Acquire);
        if joined(c) < h {
            let until = Instant::now() + Duration::from_secs_f64(JOIN_SECONDS);
            while joined(c) < h {
                for _ in 0..JOIN_SPINS {
                    spin_pause();
                }
                c = self.claim.load(Ordering::Acquire);
                if Instant::now() > until {
                    break;
                }
            }
        }
        loop {
            match self.claim.compare_exchange_weak(c, c | CLOSED, Ordering::AcqRel, Ordering::Acquire) {
                Ok(_) => break,
                Err(now) => c = now,
            }
        }
        let n_joined = joined(c);
        // SAFETY: as above; published by go.
        unsafe {
            *self.threads.get() = n_joined as usize + 1;
        }
        self.go.store(gen, Ordering::Release);
        work(0, n_joined as usize + 1);
        while self.finished.load(Ordering::Acquire) < n_joined {
            spin_pause();
        }
    }

    /// A helper: joins the team's runs until [`dismiss`](Self::dismiss) or
    /// [`close`](Self::close) (or `stop`).
    pub fn help(&self, stop: Option<&AtomicBool>) {
        let dismissal = self.dismissals.load(Ordering::Acquire);
        self.help_since(stop, dismissal);
    }

    /// [`help`](Self::help), leaving at the first [`dismiss`](Self::dismiss)
    /// after `dismissal` (a [`dismissals`](Self::dismissals) count read
    /// earlier, so that a dismissal between choosing the team and joining it
    /// is not missed).
    pub fn help_since(&self, stop: Option<&AtomicBool>, dismissal: u64) {
        if !self.open.load(Ordering::Acquire) {
            return;
        }
        let _guard = AbortOnUnwind;
        self.helpers.fetch_add(1, Ordering::AcqRel);
        let mut last = 0u64; // the generation of the last run it joined
        let mut latest = 0u64; // and of the last it saw
        let mut idle_since = Instant::now();
        let mut spins = 0usize;
        while self.open.load(Ordering::Acquire)
            && self.dismissals.load(Ordering::Acquire) == dismissal
            && !stop.is_some_and(|s| s.load(Ordering::Acquire))
        {
            if self.has_task.load(Ordering::Acquire) && self.has_task.swap(false, Ordering::AcqRel) {
                let task = self.task.lock().unwrap_or_else(|e| e.into_inner()).take();
                if let Some(t) = task {
                    t();
                    idle_since = Instant::now();
                    continue;
                }
            }
            let c = self.claim.load(Ordering::Acquire);
            let gen = c & !LOW;
            if gen != latest {
                // a run (it may have missed it): runs go on
                latest = gen;
                idle_since = Instant::now();
            }
            if gen == 0 || gen == last || (c & CLOSED) != 0 || joined(c) >= Self::MAX_THREADS - 1 {
                spin_pause();
                spins += 1;
                if spins == IDLE_SPINS {
                    spins = 0;
                    if idle_since.elapsed().as_secs_f64() > SPIN_SECONDS {
                        std::thread::sleep(Duration::from_micros(SLEEP_MICROSECONDS));
                    }
                }
                continue;
            }
            if self.claim.compare_exchange_weak(c, c + JOINED, Ordering::AcqRel, Ordering::Acquire).is_err() {
                continue;
            }
            last = gen;
            let k = joined(c) as usize + 1;
            // The model's thread closes the run and publishes its threads at
            // once
            while self.go.load(Ordering::Acquire) != gen {
                spin_pause();
            }
            // SAFETY: published by go; work stays valid until finished.
            unsafe {
                let threads = *self.threads.get();
                if let Some(w) = *self.work.get() {
                    (*w)(k, threads);
                }
            }
            self.finished.fetch_add(1, Ordering::AcqRel);
            idle_since = Instant::now();
        }
        self.helpers.fetch_sub(1, Ordering::AcqRel);
    }

    /// Asks a helper to run `task` once, between runs (a later post before
    /// one took it replaces it). False if the team has no helper: the caller
    /// does it.
    pub fn post(&self, task: Task) -> bool {
        if self.helpers.load(Ordering::Acquire) == 0 {
            return false;
        }
        *self.task.lock().unwrap_or_else(|e| e.into_inner()) = Some(task);
        self.has_task.store(true, Ordering::Release);
        true
    }

    /// How many times [`dismiss`](Self::dismiss) was called.
    pub fn dismissals(&self) -> u64 {
        self.dismissals.load(Ordering::Acquire)
    }

    /// Takes back `task` if it was posted and no helper has taken it yet (a
    /// stream that ends drops its posted extraction).
    pub fn forget(&self, task: &Task) {
        let mut slot = self.task.lock().unwrap_or_else(|e| e.into_inner());
        if slot.as_ref().is_some_and(|t| Arc::ptr_eq(t, task)) {
            *slot = None;
        }
    }

    /// Every helper leaves (after the run it is in); they may join again.
    pub fn dismiss(&self) {
        self.dismissals.fetch_add(1, Ordering::AcqRel);
    }

    /// Helpers may join (a stream started).
    pub fn open(&self) {
        self.open.store(true, Ordering::Release);
    }

    /// No more helpers may join, and those in the team have left when this
    /// returns.
    pub fn close(&self) {
        self.open.store(false, Ordering::Release);
        while self.helpers.load(Ordering::Acquire) > 0 {
            std::thread::yield_now();
        }
    }

    pub fn is_open(&self) -> bool {
        self.open.load(Ordering::Acquire)
    }

    pub fn helpers(&self) -> i32 {
        self.helpers.load(Ordering::Acquire)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::AtomicUsize;

    /// Every run's work is done exactly once by each of its threads, and
    /// helpers that come and go do not change that.
    #[test]
    fn runs_share_work_among_the_helpers() {
        let team = Arc::new(ColumnTeam::new());
        team.open();
        let stop = Arc::new(AtomicBool::new(false));
        let helpers: Vec<_> = (0..3)
            .map(|_| {
                let (team, stop) = (team.clone(), stop.clone());
                std::thread::spawn(move || team.help(Some(&stop)))
            })
            .collect();
        for _ in 0..2000 {
            let items: Vec<AtomicUsize> = (0..64).map(|_| AtomicUsize::new(0)).collect();
            team.run(&|k, n| {
                for (i, it) in items.iter().enumerate() {
                    if i % n == k {
                        it.fetch_add(1, Ordering::Relaxed);
                    }
                }
            });
            assert!(items.iter().all(|i| i.load(Ordering::Relaxed) == 1));
        }
        let ran = Arc::new(AtomicUsize::new(0));
        let r = ran.clone();
        let task: Task = Arc::new(move || {
            r.fetch_add(1, Ordering::Relaxed);
        });
        while !team.post(task.clone()) {}
        while ran.load(Ordering::Relaxed) == 0 {
            std::thread::yield_now();
        }
        stop.store(true, Ordering::Release);
        team.close();
        for h in helpers {
            h.join().unwrap();
        }
        assert_eq!(team.helpers(), 0);
        // With no helper the work runs on the caller alone
        let n = AtomicUsize::new(0);
        team.run(&|k, threads| {
            assert_eq!((k, threads), (0, 1));
            n.fetch_add(1, Ordering::Relaxed);
        });
        assert_eq!(n.load(Ordering::Relaxed), 1);
    }
}
