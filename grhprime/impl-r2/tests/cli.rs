use std::process::Command;

fn invoke(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_grhprime"))
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn decision_json_and_files() {
    let output = invoke(&[
        "--method",
        "ours",
        "--threads",
        "1",
        "--file",
        "bench/fixtures/1024-phi4.txt",
        "--bases",
        "wide",
    ]);
    assert!(output.status.success());
    let stdout = String::from_utf8(output.stdout).unwrap();
    assert_eq!(stdout.lines().count(), 1);
    assert!(stdout.starts_with(r#"{"verdict":"probable_prime","branch":"Phi4","rounds_run":4,"bases":"wide","false_pass_bound":0.00006103515625,"elapsed_ns":"#));
    let (elapsed, cpu) = stdout
        .split_once(r#""elapsed_ns":"#)
        .unwrap()
        .1
        .split_once(r#","cpu_ns":"#)
        .unwrap();
    assert!(elapsed.parse::<u64>().unwrap() > 0);
    assert!(cpu.trim().trim_end_matches('}').parse::<u64>().unwrap() > 0);

    for (n, verdict) in [
        ("0", "composite"),
        ("1", "composite"),
        ("-7", "composite"),
        ("0x03", "prime"),
        ("+000997", "prime"),
        ("18446744073709551616", "composite"),
    ] {
        let output = invoke(&[n]);
        assert!(output.status.success());
        let line = String::from_utf8(output.stdout).unwrap();
        assert!(line.starts_with(&format!(r#"{{"verdict":"{verdict}","branch":"exact","rounds_run":0,"bases":"none","false_pass_bound":0,"#)));
    }
}

#[test]
fn short_bound_is_explicitly_conditional() {
    let out = invoke(&["--method", "ours", "--file", "bench/fixtures/1024-s7.txt"]);
    assert!(out.status.success());
    let line = String::from_utf8(out.stdout).unwrap();
    assert!(line.contains(r#""false_pass_bound":0.0000610749012242,"#));
    assert!(line.contains(r#""bound_basis":"GRH""#));
}

#[test]
fn invalid_arguments_fail_without_a_verdict() {
    for args in [
        vec![],
        vec!["9", "11"],
        vec!["--threads", "0", "31"],
        vec!["--schedule", "unknown", "31"],
        vec!["--bases", "unknown", "31"],
        vec!["--method", "unknown", "31"],
        vec!["--file"],
        vec!["--file", "bench/missing-input-file.txt"],
        vec!["17 19"],
        vec!["0x"],
        vec!["--bad"],
        vec!["bench", "--reps", "8"],
        vec!["bench", "--bits", "32"],
    ] {
        let result = invoke(&args);
        assert!(!result.status.success(), "{args:?}");
        assert!(result.stdout.is_empty(), "{args:?}");
        assert!(!result.stderr.is_empty(), "{args:?}");
    }
}

#[test]
fn gated_stops_at_first_impossible_root_and_eager_runs_all_three() {
    // The factor 1019 is 3 modulo 4, so even a square root of -1 is impossible.
    let n = "1019000000000000003057";
    assert_eq!(n.parse::<u128>().unwrap() % 1019, 0);
    for (schedule, threads, expected) in [("eager", "1", 1), ("gated", "2", 1), ("eager", "2", 3)] {
        let out = invoke(&[
            "--method",
            "ours",
            "--schedule",
            schedule,
            "--threads",
            threads,
            "--bases",
            "short",
            n,
        ]);
        assert!(out.status.success());
        let line = String::from_utf8(out.stdout).unwrap();
        assert!(line.starts_with(&format!(
            r#"{{"verdict":"composite","branch":"Phi8","rounds_run":{expected},"bases":"short""#
        )));
    }
}

#[cfg(unix)]
#[test]
fn byte_paths_and_invalid_text_arguments() {
    use std::ffi::{OsStr, OsString};
    use std::os::unix::ffi::{OsStrExt, OsStringExt};
    let invalid = OsStr::from_bytes(b"\xff");
    let bin = env!("CARGO_BIN_EXE_grhprime");
    for prefix in [
        vec![],
        vec!["--method"],
        vec!["--kernel"],
        vec!["--schedule"],
    ] {
        let result = Command::new(bin)
            .args(prefix)
            .arg(invalid)
            .output()
            .unwrap();
        assert_eq!(result.status.code(), Some(2));
        assert!(result.stdout.is_empty());
    }
    let mut name = format!("target/cli-path-{}-", std::process::id()).into_bytes();
    name.push(0xff);
    let path = OsString::from_vec(name);
    let created = std::fs::write(&path, "17\n");
    let result = Command::new(bin).arg("--file").arg(&path).output().unwrap();
    if created.is_ok() {
        std::fs::remove_file(path).unwrap();
        assert!(result.status.success());
        assert!(result.stdout.starts_with(br#"{"verdict":"prime""#));
    } else {
        // Some filesystems reject this byte sequence in filenames. The CLI
        // still passes the original path to the filesystem in this case.
        assert_eq!(result.status.code(), Some(2));
        assert!(result.stderr.starts_with(b"input file:"));
    }
}

#[cfg(unix)]
#[test]
fn unusable_stdout_is_an_error() {
    use std::os::fd::OwnedFd;
    use std::process::Stdio;
    let bin = env!("CARGO_BIN_EXE_grhprime");
    let (reader, writer) = std::io::pipe().unwrap();
    drop(reader);
    let result = Command::new(bin)
        .arg("17")
        .stdout(Stdio::from(OwnedFd::from(writer)))
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(2));
    let closed = Command::new("sh")
        .args(["-c", "exec \"$1\" 17 >&-", "test", bin])
        .output()
        .unwrap();
    assert_eq!(closed.status.code(), Some(2));
}

#[test]
fn frobenius_bounds_and_combined_default() {
    for (method, basis, fraction) in [
        ("sqft3", "SQFT3 (unrefereed)", "16/331776"),
        ("rqft", "RQFT + strong (refereed)", "1/30840"),
    ] {
        let result = invoke(&["--method", method, "--file", "bench/fixtures/1024-s7.txt"]);
        assert!(result.status.success());
        let line = String::from_utf8(result.stdout).unwrap();
        for field in [
            format!(r#""branch":"{method}""#),
            format!(r#""bound_basis":"{basis}""#),
            format!(r#""bound_fraction":"{fraction}""#),
        ] {
            assert!(line.contains(&field), "{line}");
        }
    }
    for (class, procedure) in [("phi8", "Phi8"), ("phi4", "Phi4"), ("s7", "S7")] {
        let table = include_str!("../bench/results-2b2/single/dispatch.csv");
        let row = table
            .lines()
            .find(|l| l.starts_with(&format!("1024,{class},")))
            .unwrap();
        let chosen = if row.ends_with(",sqft3") {
            "sqft3"
        } else {
            procedure
        };
        let file = format!("bench/fixtures/1024-{class}.txt");
        for args in [
            vec!["--file", &file],
            vec![
                "--method", "best", "--bases", "wide", "--kernel", "ref", "--file", &file,
            ],
        ] {
            let result = invoke(&args);
            assert!(result.status.success());
            let line = String::from_utf8(result.stdout).unwrap();
            assert!(
                line.contains(&format!(r#""selected_method":"{chosen}""#)),
                "{line}"
            );
            assert!(line.contains(&format!(r#""branch":"{chosen}""#)), "{line}");
        }
    }
}
