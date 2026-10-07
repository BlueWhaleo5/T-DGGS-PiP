// libh3 (C) chỉ dùng cho đường hiếm của encoder (điểm sát biên ô H3 → latLngToCell) và để dựng bảng ô gốc lúc khởi tạo.
// Bộ so sánh C++ tự liên kết libh3; PIP_H3_LIB_DIR chỉ cần cho `cargo test` (liên kết không gói libh3 vào staticlib).
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-env-changed=PIP_H3_LIB_DIR");
    if let Ok(dir) = std::env::var("PIP_H3_LIB_DIR") {
        println!("cargo:rustc-link-search=native={dir}");
        println!("cargo:rustc-link-lib=static:-bundle=h3");
    }
    // Ghi phiên bản rustc / LLVM vào thư viện (in ra trong env.txt của phép đo).
    let rustc = std::env::var("RUSTC").unwrap_or_else(|_| "rustc".into());
    let vv = Command::new(rustc).arg("-vV").output().map(|o| String::from_utf8_lossy(&o.stdout).into_owned()).unwrap_or_default();
    let release = vv.lines().find_map(|l| l.strip_prefix("release: ")).unwrap_or("?");
    let llvm = vv.lines().find_map(|l| l.strip_prefix("LLVM version: ")).unwrap_or("?");
    println!("cargo:rustc-env=PIP_RS_RUSTC=rustc {release}, LLVM {llvm}");
}
