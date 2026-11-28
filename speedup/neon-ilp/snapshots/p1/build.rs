use std::env;
use std::path::PathBuf;
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-changed=src/sme/kernels.S");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");
    println!("cargo:rerun-if-env-changed=GMP_LIB_DIR");
    println!("cargo:rustc-check-cfg=cfg(has_sme2_asm)");

    // Assemble SME2 kernels on aarch64 if clang supports +sme2+sme-i16i64.
    let target_arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_default();
    if target_arch == "aarch64" {
        let out_dir = PathBuf::from(env::var("OUT_DIR").expect("OUT_DIR"));
        let asm_src = PathBuf::from("src/sme/kernels.S");
        if asm_src.exists() {
            let obj_path = out_dir.join("sme_kernels.o");
            let lib_path = out_dir.join("libsme_kernels.a");
            let clang = env::var("CC").unwrap_or_else(|_| "clang".to_string());
            let mut cmd = Command::new(&clang);
            cmd.args([
                "-O3",
                "-march=armv8.5-a+sme2+sme-i16i64",
                "-c",
                asm_src.to_str().unwrap(),
                "-o",
                obj_path.to_str().unwrap(),
            ]);
            let status = cmd.status();
            let ok = match status {
                Ok(s) if s.success() => true,
                _ => Command::new("/usr/bin/clang")
                    .args([
                        "-O3",
                        "-march=armv8.5-a+sme2+sme-i16i64",
                        "-c",
                        asm_src.to_str().unwrap(),
                        "-o",
                        obj_path.to_str().unwrap(),
                    ])
                    .status()
                    .map(|s| s.success())
                    .unwrap_or(false),
            };
            if ok {
                let ar_ok = Command::new("ar")
                    .args(["rcs", lib_path.to_str().unwrap(), obj_path.to_str().unwrap()])
                    .status()
                    .map(|s| s.success())
                    .unwrap_or(false);
                if ar_ok {
                    println!("cargo:rustc-link-search=native={}", out_dir.display());
                    println!("cargo:rustc-link-lib=static=sme_kernels");
                    println!("cargo:rustc-cfg=has_sme2_asm");
                }
            }
        }
    }

    if let Ok(dir) = env::var("GMP_LIB_DIR") {
        println!("cargo:rustc-link-search=native={dir}");
        println!("cargo:rustc-link-lib=gmp");
        return;
    }

    let output = Command::new("pkg-config")
        .args(["--libs", "gmp"])
        .output();

    if let Ok(out) = output {
        if out.status.success() {
            let flags = String::from_utf8_lossy(&out.stdout);
            for tok in flags.split_whitespace() {
                if let Some(path) = tok.strip_prefix("-L") {
                    if !path.is_empty() {
                        println!("cargo:rustc-link-search=native={path}");
                    }
                } else if let Some(lib) = tok.strip_prefix("-l") {
                    if !lib.is_empty() {
                        println!("cargo:rustc-link-lib={lib}");
                    }
                }
            }
            return;
        }
    }

    // Fallback for environments without pkg-config.
    println!("cargo:rustc-link-lib=gmp");
}
