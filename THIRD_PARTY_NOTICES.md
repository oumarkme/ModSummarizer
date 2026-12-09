# Third-party notices

The programs statically link open-source Rust crates, for example `noodles`, `rust_xlsxwriter`,
`tiny_http`, `serde_json`, `open`, and `rfd`. Checked with `cargo metadata` for Windows x64 on
2026-12-09 (88 packages): MIT, Apache-2.0, Zlib, Unlicense, CC0, Unicode-3.0, or the bzip2 license
(`libbz2-rs-sys`). `Cargo.lock` fixes the versions.

modkit (Oxford Nanopore Technologies) is not included, linked, or called. Its documentation was
used to match the meaning of its options and output columns.

ModSummarizer itself is released under GPL-3.0-or-later (see `LICENSE`). Every package above is
under a license that GPL-3.0 allows to be combined with (MIT, Apache-2.0, Zlib, Unlicense, CC0,
Unicode-3.0, bzip2). modkit is not a dependency and none of its code is used. modkit is under the Oxford Nanopore Technologies PLC. Public License v1.0 (research use only), which is
not compatible with GPL-3.0; this is why no modkit code is used.
