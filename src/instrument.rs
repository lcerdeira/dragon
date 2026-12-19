//! Software operation counters, for telling stalls from extra work.
//!
//! Sub-linear thread scaling has three live explanations: a serial section, work
//! whose cost grows under concurrency, and threads stalling on memory while
//! performing identical work. Timing cannot separate the last two — processor
//! time counts stalled cycles, so a thread waiting on a cache miss looks exactly
//! like a thread doing extra work. Hardware counters would separate them, and
//! `perf` is not available on the cluster this runs on.
//!
//! Counting the operations in software does separate them. If the operation
//! count per query is identical at one thread and at sixteen while the time per
//! query rises, the threads are doing the same work and waiting; if the count
//! rises, they are doing more work. Nothing else needs to be inferred.
//!
//! Two operations are counted: index lookups (binary searches over the suffix
//! array) and roaring-bitmap deserialisations. Together they are the bulk of
//! the per-query memory traffic.
//!
//! The counters are thread-local and non-atomic, so the measurement does not
//! introduce the very contention it is meant to detect — one relaxed add per
//! operation on a thread-private cell. They are read and reset per query.

use std::cell::Cell;

thread_local! {
    static FM_STEPS: Cell<u64> = const { Cell::new(0) };
    static BITMAPS: Cell<u64> = const { Cell::new(0) };
    static ALIGNMENTS: Cell<u64> = const { Cell::new(0) };
    static ALIGN_CELLS: Cell<u64> = const { Cell::new(0) };
}

/// One index lookup: a bounded binary search over the suffix array.
///
/// Named for what this implementation actually does. Each probe is a random
/// access into a large array and the next probe's address depends on this
/// probe's comparison, so a lookup is a dependent chain and is latency-bound
/// rather than bandwidth-bound — but it is a binary search, not the backward
/// search of a classical FM-index, and calling it one would misdescribe the
/// access pattern to anyone reading these numbers.
#[inline(always)]
pub fn index_lookup() {
    FM_STEPS.with(|c| c.set(c.get().wrapping_add(1)));
}

/// One colour lookup: reading a unitig's genome set out of the colour index.
///
/// Counted at the public entry point rather than at the deserialisation inside
/// it. A first attempt counted the inner `RoaringBitmap::deserialize_from`
/// calls and recorded exactly zero over 1,112 queries, because the branch taken
/// at run time does not go through them -- a counter in the wrong place reads as
/// "this never happens", which is indistinguishable from a real absence until
/// you check it against something else.
#[inline(always)]
pub fn colour_lookup() {
    BITMAPS.with(|c| c.set(c.get().wrapping_add(1)));
}

/// One alignment, with the size of the matrix it implies.
///
/// Added after the first counter run: at one thread the per-query cost was
/// 4.03 s of processor time against only 207 index lookups, i.e. 19 ms per
/// lookup, which no binary search costs. The arithmetic ruled the index out and
/// pointed here instead. `cells` is query length times reference length, the
/// natural work unit for a wavefront alignment, and the quantity that must stay
/// constant across thread counts if the threads are doing identical work.
#[inline(always)]
pub fn alignment(query_len: usize, ref_len: usize) {
    ALIGNMENTS.with(|c| c.set(c.get().wrapping_add(1)));
    ALIGN_CELLS.with(|c| c.set(c.get().wrapping_add((query_len as u64).saturating_mul(ref_len as u64))));
}

/// Read and clear this thread's counters: (index lookups, colour lookups,
/// alignments, alignment cells).
pub fn take() -> (u64, u64, u64, u64) {
    let f = FM_STEPS.with(|c| c.replace(0));
    let b = BITMAPS.with(|c| c.replace(0));
    let a = ALIGNMENTS.with(|c| c.replace(0));
    let k = ALIGN_CELLS.with(|c| c.replace(0));
    (f, b, a, k)
}

/// This thread's processor time, as distinct from wall time.
///
/// Wall time per query, summed over N threads, recovers roughly N times the
/// loop's wall time by construction — a published conclusion was withdrawn for
/// exactly that reason. Thread CPU time does not have that property: it counts
/// only cycles this thread was on a core, so comparing the two tells idle apart
/// from busy, and comparing either against the operation count tells busy apart
/// from stalled.
#[cfg(target_os = "linux")]
pub fn thread_cpu_time() -> std::time::Duration {
    // clock_gettime(CLOCK_THREAD_CPUTIME_ID). Declared here rather than taking a
    // libc dependency for two symbols.
    #[repr(C)]
    struct Timespec {
        tv_sec: i64,
        tv_nsec: i64,
    }
    extern "C" {
        fn clock_gettime(clk_id: i32, tp: *mut Timespec) -> i32;
    }
    const CLOCK_THREAD_CPUTIME_ID: i32 = 3;
    let mut ts = Timespec { tv_sec: 0, tv_nsec: 0 };
    let rc = unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut ts) };
    if rc != 0 {
        return std::time::Duration::ZERO;
    }
    std::time::Duration::new(ts.tv_sec as u64, ts.tv_nsec as u32)
}

#[cfg(not(target_os = "linux"))]
pub fn thread_cpu_time() -> std::time::Duration {
    // No portable per-thread clock; callers fall back to wall time, which is
    // only ever read on the cluster.
    std::time::Duration::ZERO
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counters_are_per_thread_and_reset_on_take() {
        index_lookup();
        index_lookup();
        colour_lookup();
        alignment(100, 200);
        assert_eq!(take(), (2, 1, 1, 20_000));
        assert_eq!(take(), (0, 0, 0, 0), "take must clear");

        // A second thread must not see the first thread's counts: the whole
        // point is that counting cannot itself be a shared-state bottleneck.
        index_lookup();
        let other = std::thread::spawn(|| {
            index_lookup();
            take()
        })
        .join()
        .unwrap();
        assert_eq!(other, (1, 0, 0, 0));
        assert_eq!(take(), (1, 0, 0, 0));
    }

    #[test]
    fn thread_cpu_time_advances_with_work_but_not_with_sleep() {
        let t0 = thread_cpu_time();
        let mut x: u64 = 0;
        for i in 0..5_000_000u64 {
            x = x.wrapping_add(i).rotate_left(3);
        }
        std::hint::black_box(x);
        let busy = thread_cpu_time().saturating_sub(t0);

        let t1 = thread_cpu_time();
        std::thread::sleep(std::time::Duration::from_millis(60));
        let slept = thread_cpu_time().saturating_sub(t1);

        if cfg!(target_os = "linux") {
            assert!(busy > std::time::Duration::ZERO, "spinning must cost CPU time");
            // This is the property the retracted measurement needed: 60 ms of
            // wall time spent asleep must not appear as processor time.
            assert!(
                slept < std::time::Duration::from_millis(30),
                "sleeping must not accrue processor time, got {slept:?}"
            );
        }
    }
}
