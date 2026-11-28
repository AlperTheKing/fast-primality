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
    let out = invoke(&["--file", "bench/fixtures/1024-s7.txt"]);
    assert!(out.status.success());
    let line = String::from_utf8(out.stdout).unwrap();
    assert!(line.contains(r#""false_pass_bound":0.000061722041,"#));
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
