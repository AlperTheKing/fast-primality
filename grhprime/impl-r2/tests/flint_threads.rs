//! Verify retained heap after many short-lived library callers on macOS.
#![cfg(target_os = "macos")]
use grhprime::{Config, Integer, Method, Verdict, check};
use std::ffi::c_void;

#[repr(C)]
#[derive(Default)]
struct ZoneStatistics {
    blocks_in_use: u32,
    size_in_use: usize,
    max_size_in_use: usize,
    size_allocated: usize,
}

fn bytes_in_use() -> usize {
    unsafe extern "C" {
        fn malloc_zone_statistics(zone: *mut c_void, stats: *mut ZoneStatistics);
    }
    let mut stats = ZoneStatistics::default();
    unsafe { malloc_zone_statistics(std::ptr::null_mut(), &mut stats) };
    stats.size_in_use
}

#[test]
fn releases_native_caches_after_thread_exit() {
    let prime = Integer::parse(include_str!("../bench/fixtures/1024-phi8.txt")).unwrap();
    let config = Config {
        method: Method::Flint,
        ..Config::default()
    };
    let run = || {
        std::thread::scope(|scope| {
            scope
                .spawn(|| {
                    for _ in 0..2 {
                        assert_eq!(check(&prime, &config).verdict, Verdict::ProbablePrime);
                    }
                })
                .join()
                .unwrap();
        })
    };
    run();
    let before = bytes_in_use();
    for _ in 0..64 {
        run();
    }
    let after = bytes_in_use();
    println!("64 short-lived calling threads: {before} -> {after} live heap bytes");
    // A missing cleanup previously retained over 13 MB across these 64 threads.
    assert!(after.saturating_sub(before) < 2 * 1024 * 1024);
}
