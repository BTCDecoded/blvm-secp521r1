use std::env;
use std::process::Command;

fn main() {
    println!("cargo::rustc-check-cfg=cfg(has_stable_avx512)");
    println!("cargo::rerun-if-env-changed=RUSTC");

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
    }
}
