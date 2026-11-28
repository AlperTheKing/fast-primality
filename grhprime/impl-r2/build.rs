use std::{env, path::PathBuf, process::Command};

fn pkg(args: &[&str]) -> String {
    let output = Command::new("pkg-config")
        .args(args)
        .output()
        .expect("run pkg-config");
    assert!(
        output.status.success(),
        "pkg-config: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    String::from_utf8(output.stdout).unwrap().trim().to_owned()
}

fn main() {
    for (package, version) in [("gmp", "6.3.0"), ("flint", "3.5.0")] {
        assert_eq!(
            pkg(&["--modversion", package]),
            version,
            "unsupported {package} ABI"
        );
        println!(
            "cargo:rustc-env=GRH_{}_VERSION={version}",
            package.to_uppercase()
        );
    }
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let cc = env::var_os("CC").unwrap_or_else(|| "cc".into());
    let flags = ["-O3", "-std=c11", "-Wall", "-Wextra", "-Werror"];
    let cflags = pkg(&["--cflags", "gmp", "flint"]);
    for stem in ["native", "grh_bound"] {
        let source = format!("{stem}.c");
        println!("cargo:rerun-if-changed={source}");
        assert!(
            Command::new(&cc)
                .args(flags)
                .args(cflags.split_whitespace())
                .args(["-c", &source, "-o"])
                .arg(out.join(format!("{stem}.o")))
                .status()
                .unwrap()
                .success()
        );
    }
    assert!(
        Command::new("ar")
            .arg("rcs")
            .arg(out.join("libgrhnative.a"))
            .arg(out.join("native.o"))
            .arg(out.join("grh_bound.o"))
            .status()
            .unwrap()
            .success()
    );
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=grhnative");
    for token in pkg(&["--libs", "flint", "gmp"]).split_whitespace() {
        if let Some(dir) = token.strip_prefix("-L") {
            println!("cargo:rustc-link-search=native={dir}");
        }
        if let Some(lib) = token.strip_prefix("-l") {
            println!("cargo:rustc-link-lib={lib}");
        }
    }
    let rustc = Command::new(env::var_os("RUSTC").unwrap())
        .arg("--version")
        .output()
        .unwrap();
    println!(
        "cargo:rustc-env=GRH_BUILD_RUSTC={}",
        String::from_utf8_lossy(&rustc.stdout).trim()
    );
    println!(
        "cargo:rustc-env=GRH_BUILD_RUSTFLAGS={}",
        env::var("CARGO_ENCODED_RUSTFLAGS")
            .unwrap_or_default()
            .replace('\x1f', " ")
    );
    println!("cargo:rustc-env=GRH_CFLAGS={} {cflags}", flags.join(" "));
    println!(
        "cargo:rustc-env=GRH_BUILD_OPT_LEVEL={}",
        env::var("OPT_LEVEL").unwrap()
    );
    for key in ["PROFILE", "DEBUG"] {
        println!("cargo:rustc-env=GRH_BUILD_{key}={}", env::var(key).unwrap());
    }
    for key in ["CC", "PKG_CONFIG_PATH", "PKG_CONFIG_LIBDIR"] {
        println!("cargo:rerun-if-env-changed={key}");
    }
}
