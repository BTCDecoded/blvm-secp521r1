use std::env;
use std::process::Command;

fn main() {
    println!("cargo::rustc-check-cfg=cfg(has_stable_avx512)");
    println!("cargo::rustc-check-cfg=cfg(has_stable_avx512_probe)");
    println!("cargo::rustc-check-cfg=cfg(p521_have_r7)");
    println!("cargo::rustc-check-cfg=cfg(p521_have_r1)");
    println!("cargo::rerun-if-env-changed=RUSTC");
    println!("cargo::rerun-if-env-changed=BLVM_P521_DIFF_LINK");
    println!("cargo::rerun-if-env-changed=BLVM_P521_R7_DIR");
    println!("cargo::rerun-if-env-changed=BLVM_P521_R1_DIR");

    if env::var_os("BLVM_P521_DIFF_LINK").is_some() {
        link_reference_verifiers();
    }

    let rustc = env::var_os("RUSTC").unwrap_or_else(|| "rustc".into());
    let Ok(out) = Command::new(rustc).arg("--version").output() else {
        return;
    };
    let text = String::from_utf8_lossy(&out.stdout);
    // Expected format: `rustc 1.89.0 (...)` or `rustc 1.100.0-nightly (...)`.
    let Some(ver) = text.split_whitespace().nth(1) else {
        return;
    };
    let mut parts = ver.split('.');
    let major: u32 = parts.next().and_then(|s| s.parse().ok()).unwrap_or(0);
    let minor: u32 = parts
        .next()
        .and_then(|s| s.split('-').next())
        .and_then(|s| s.parse().ok())
        .unwrap_or(0);

    // AVX-512 target features (`avx512f`, `avx512vl`, `avx512ifma`) and `_mm512_*`
    // intrinsics stabilized in Rust 1.89. Older toolchains (1.85..1.88) fall back
    // automatically to the baseline x86-64 9x58 inline-assembly path.
    if major > 1 || (major == 1 && minor >= 89) {
        println!("cargo::rustc-cfg=has_stable_avx512");
        println!("cargo::rustc-cfg=has_stable_avx512_probe");
    }
}

fn link_reference_verifiers() {
    let manifest = env::var("CARGO_MANIFEST_DIR").unwrap();
    let out = env::var("OUT_DIR").unwrap();
    let r7 = env::var("BLVM_P521_R7_DIR")
        .unwrap_or_else(|_| "/mnt/data/bitcoin/p521-compare-build/R7/p521".into());
    let r1 = env::var("BLVM_P521_R1_DIR")
        .unwrap_or_else(|_| "/mnt/data/bitcoin/hashcover-refs/R1".into());

    let r7_lib = format!("{r7}/build/libsecp521r1.a");
    let r7_inc = format!("{r7}/include");
    let r7_src = format!("{manifest}/tests/native/r7_hashstone.c");
    if std::path::Path::new(&r7_lib).is_file() {
        let obj = format!("{out}/r7_hashstone.o");
        let status = Command::new("cc")
            .args(["-c", "-O2", "-I", &r7_inc, "-o", &obj, &r7_src])
            .status()
            .expect("cc r7_hashstone.c");
        assert!(status.success(), "cc r7_hashstone.c failed");
        println!("cargo::rustc-link-arg={obj}");
        println!("cargo::rustc-link-arg={r7_lib}");
        println!("cargo::rustc-cfg=p521_have_r7");
    }

    let r1_lib = format!("{r1}/build/lib/libbitcoin_crypto.a");
    let r1_inc = format!("{r1}/src");
    let r1_src = format!("{manifest}/tests/native/r1_delving.cpp");
    if std::path::Path::new(&r1_lib).is_file() {
        let obj = format!("{out}/r1_delving.o");
        let status = Command::new("c++")
            .args([
                "-c",
                "-O2",
                "-std=c++20",
                "-I",
                &r1_inc,
                "-o",
                &obj,
                &r1_src,
            ])
            .status()
            .expect("c++ r1_delving.cpp");
        assert!(status.success(), "c++ r1_delving.cpp failed");
        println!("cargo::rustc-link-arg={obj}");
        println!("cargo::rustc-link-arg={r1_lib}");
        println!("cargo::rustc-link-arg=-lstdc++");
        println!("cargo::rustc-cfg=p521_have_r1");
    }
}
