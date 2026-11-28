use std::{env, path::PathBuf, process::Command};

fn pkg(args: &[&str]) -> String {
    let output = Command::new("pkg-config")
        .args(args)
        .output()
        .expect("run pkg-config");
    assert!(
        output.status.success(),
        "pkg-config failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap().trim().to_owned()
}

fn main() {
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let cc = env::var_os("CC").unwrap_or_else(|| "cc".into());
    let flags = ["-O3", "-std=c11", "-Wall", "-Wextra", "-Werror"];
    let cflags = pkg(&["--cflags", "gmp", "flint"]);

    println!("cargo:rerun-if-changed=measure.c");
    assert!(
        Command::new(&cc)
            .args(flags)
            .args(cflags.split_whitespace())
            .args(["-c", "measure.c", "-o"])
            .arg(out.join("measure.o"))
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new("ar")
            .arg("rcs")
            .arg(out.join("librefmeasure.a"))
            .arg(out.join("measure.o"))
            .status()
            .unwrap()
            .success()
    );
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=refmeasure");
    for token in pkg(&["--libs", "flint", "gmp"]).split_whitespace() {
        if let Some(dir) = token.strip_prefix("-L") {
            println!("cargo:rustc-link-search=native={dir}");
        }
        if let Some(lib) = token.strip_prefix("-l") {
            println!("cargo:rustc-link-lib={lib}");
        }
    }
}
