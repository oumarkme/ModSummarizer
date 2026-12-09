# Third-party notices

The programs statically link open-source Rust crates, for example `noodles`, `rust_xlsxwriter`,
`tiny_http`, `serde_json`, `open`, and `rfd`. Checked with `cargo metadata` for Windows x64 on
2026-12-09 (88 packages): MIT, Apache-2.0, Zlib, Unlicense, CC0, Unicode-3.0, or the bzip2 license
(`libbz2-rs-sys`). `Cargo.lock` fixes the versions.

modkit (Oxford Nanopore Technologies) is not included, linked, or called. Its documentation was
used to match the meaning of its options and output columns.
