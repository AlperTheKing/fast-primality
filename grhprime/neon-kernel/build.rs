use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=PKG_CONFIG_PATH");
    println!("cargo:rerun-if-env-changed=GMP_LIB_DIR");

    if let Ok(dir) = std::env::var("GMP_LIB_DIR") {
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
