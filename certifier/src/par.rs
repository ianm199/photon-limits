//! Deterministic parallel map over numbered tasks.
//!
//! Workers take task indices from a shared counter, so the assignment of
//! tasks to threads varies between runs. Every result is stored under its
//! task index and callers reduce the results in index order, so the output
//! never depends on the schedule or on the thread count.

use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Runs `f(0..n_tasks)` on up to `threads` scoped threads and returns the
/// results in task order. A panic in any task propagates to the caller.
pub fn par_map<R, F>(n_tasks: usize, threads: usize, f: F) -> Vec<R>
where
    R: Send,
    F: Fn(usize) -> R + Sync,
{
    let slots: Vec<Mutex<Option<R>>> = (0..n_tasks).map(|_| Mutex::new(None)).collect();
    let next = AtomicUsize::new(0);
    let workers = threads.max(1).min(n_tasks.max(1));
    std::thread::scope(|sc| {
        for _ in 0..workers {
            sc.spawn(|| {
                // Each thread has its own floating-point control state.
                crate::exact::check_fp_env().expect("floating-point environment");
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n_tasks {
                        break;
                    }
                    let r = f(i);
                    if let Ok(mut slot) = slots[i].lock() {
                        *slot = Some(r);
                    }
                }
            });
        }
    });
    slots
        .into_iter()
        .map(|m| {
            m.into_inner()
                .ok()
                .flatten()
                .expect("every task stores its result")
        })
        .collect()
}
