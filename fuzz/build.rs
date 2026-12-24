use std::env;
use std::process::Command;

fn main() {
    println!("cargo::rustc-check-cfg=cfg(p521_have_r7)");
    println!("cargo::rustc-check-cfg=cfg(p521_have_r1)");
    println!("cargo::rerun-if-env-changed=BLVM_P521_DIFF_LINK");
    if env::var_os("BLVM_P521_DIFF_LINK").is_none() {
        return;
    }

    let manifest = env::var("CARGO_MANIFEST_DIR").unwrap();
    let crate_root = std::path::Path::new(&manifest).parent().unwrap();
    let out = env::var("OUT_DIR").unwrap();
    let r7 = env::var("BLVM_P521_R7_DIR")
        .unwrap_or_else(|_| "/mnt/data/bitcoin/p521-compare-build/R7/p521".into());
    let r1 = env::var("BLVM_P521_R1_DIR")
        .unwrap_or_else(|_| "/mnt/data/bitcoin/hashcover-refs/R1".into());

    let r7_lib = format!("{r7}/build/libsecp521r1.a");
    let r7_inc = format!("{r7}/include");
    let r7_src = crate_root.join("tests/native/r7_hashstone.c");
    if std::path::Path::new(&r7_lib).is_file() {
        let obj = format!("{out}/r7_hashstone.o");
        let status = Command::new("cc")
            .args([
                "-c",
                "-O2",
                "-I",
                &r7_inc,
                "-o",
                &obj,
                r7_src.to_str().unwrap(),
            ])
            .status()
            .expect("cc r7");
        assert!(status.success());
        println!("cargo::rustc-link-arg={obj}");
        println!("cargo::rustc-link-arg={r7_lib}");
        println!("cargo::rustc-cfg=p521_have_r7");
    }

    let r1_lib = format!("{r1}/build/lib/libbitcoin_crypto.a");
    let r1_inc = format!("{r1}/src");
    let r1_src = crate_root.join("tests/native/r1_delving.cpp");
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
                r1_src.to_str().unwrap(),
            ])
            .status()
            .expect("c++ r1");
        assert!(status.success());
        println!("cargo::rustc-link-arg={obj}");
        println!("cargo::rustc-link-arg={r1_lib}");
        println!("cargo::rustc-link-arg=-lstdc++");
        println!("cargo::rustc-cfg=p521_have_r1");
    }
}
