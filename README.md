# ModSummarizer

ModSummarizer summarizes DNA base modifications (5mC, 5hmC, 6mA, and others) in user-defined
genomic regions of aligned, indexed CRAM or BAM files and writes the results to a single Excel
workbook or to CSV files. It reads the `MM` and `ML` tags directly, runs as one self-contained
program with a desktop window (Windows, macOS) or a browser-based interface (Linux), or as a
command-line tool, and keeps all data on the local machine.

Status: experimental. Version 0.7.0. License: GPL-3.0-or-later.

## Features

* Per-region and per-position modification frequencies for one or many alignment files.
* Haplotype-resolved results from the `HP` tag, with a test of haplotype 1 against haplotype 2.
* Comparison of designated case samples with all remaining samples (z-score and Fisher's exact
  test).
* Position-by-sample matrix with heat map, line charts, and fixed-size windows along each region.
* Wilson 95% confidence intervals, and region length, GC content, and CpG statistics from the
  reference sequence.
* Fixed, per-modification, and sample-estimated call-probability thresholds, each reported in its
  own columns.
* Parallel decoding of CRAM containers, using at most half of the logical cores of the machine.

## Installation

Download the file for your system from the Releases page of the repository. No further software
is required.

| System | File |
|---|---|
| Windows, x64 | `ModSummarizer_vX.Y.Z_windows_x64.exe` |
| Windows, ARM64 | `ModSummarizer_vX.Y.Z_windows_arm64.exe` |
| macOS, Apple Silicon | `ModSummarizer_vX.Y.Z_macos_arm64.app.zip` |
| Linux, x64 (command line) | `ModSummarizer_vX.Y.Z_linux_x64` |

The programs are not code-signed or notarized, so each system warns at the first start.

* **Windows**: SmartScreen may show a warning. Select "More info", then "Run anyway".
* **macOS**: unzip the `.app.zip` and move `ModSummarizer.app` to Applications. Open it once; macOS
  blocks it. Then open System Settings, Privacy & Security, scroll to the message about
  "ModSummarizer", and select **Open Anyway** (shown as 強制打開 in Traditional Chinese). Confirm
  the next dialog. Later starts need no further step. As an alternative, run
  `xattr -dr com.apple.quarantine /Applications/ModSummarizer.app` once in Terminal.

The command line is available as `ModSummarizer.app/Contents/MacOS/ModSummarizer run ...` on macOS
and as the Linux file on Linux.

## Quick start

1. Start the program. A window opens (on Linux, the interface opens in the default web browser).
2. Add one or more CRAM or BAM files. The index (`.crai`, `.bai`, or `.csi`) must be in the same
   folder.
3. Select the reference FASTA used for the alignment (for example GRCh38 or T2T-CHM13).
4. Enter target regions, one per line, for example `OCT4 chr6:31,180,592-31,180,800`.
5. Select **RUN**. The result is saved to the folder shown in step 6, the Downloads folder by
   default.

Closing the window (on Linux, the browser tab) ends the program.

## Input

| Item | Requirement |
|---|---|
| Alignments | Coordinate-sorted, indexed CRAM or BAM with `MM` and `ML` tags. Haplotype results require `HP` tags. |
| File list | **Load a list...** (or `--input-list` on the command line) reads a text file (`.txt`, `.csv`, or `.tsv`) with one path per line. Blank lines and lines starting with `#` are skipped. In a table, the field ending in `.cram` or `.bam` is used as the path. |
| Reference | FASTA, preferably with a `.fai` index. Compressed FASTA requires bgzip and a `.gzi` index. |
| Regions | `chr6:31180692-31180800`, `6:31180692-31180800`, or with thousands separators. Coordinates are 1-based and inclusive. An optional word is stored as the region name. Gene names are not resolved. |

## Output

The summary sheet is always written. The other sheets are optional.

| Sheet | Contents |
|---|---|
| `summary` | One row per sample and region: depth, read counts, and pooled values for each haplotype and filter. |
| `sites` | One row per position, haplotype, filter, and modification, with valid, modified, and filtered call counts. |
| `notes` | Settings and column definitions. |
| `matrix` | Percent modified at each position (rows) and sample (columns), with mean and standard deviation; heat map in Excel. |
| `charts` | Excel only: one line chart per region, drawn from `matrix`. |
| `allele` | Haplotype 1 against haplotype 2 per sample, region, and filter: pooled counts, difference, and Fisher's exact test. |
| `compare` | Written when case samples are named (`--case` or the interface): each case sample against all other samples. |
| `bins` | Written when a window size is set (`--bins N`): windows of N bases with pooled percent and Wilson 95% interval. |

Every sheet that refers to regions begins with the columns `region` (the name entered by the user,
empty when none was given), `chrom`, `start` (1-based), and `end`. Summary columns, decimal places,
and a minimum number of calls per site can be set in the interface. Excel output is a single
`.xlsx` file. CSV output is one file per sheet, named `<name>.<sheet>.csv`, without a row limit;
CSV is recommended for regions larger than a few megabases. An existing file is never replaced:
a number is appended to the new name.

## Methods

1. Records overlapping each region are read through the index
   ([noodles](https://github.com/zaeleus/noodles)). Files are processed in parallel, and the
   containers of one CRAM file are distributed among threads. The quality-score block of a CRAM
   container is not decompressed because it is not used (see `crates/core/src/cramfast.rs` for
   the verification and fallback).
2. `MM` and `ML` tags are parsed as defined in the
   [SAM optional fields specification](https://samtools.github.io/hts-specs/SAMtags.pdf).
3. Each candidate base is assigned its most probable state. An `ML` value *x* is converted to the
   probability (*x* + 0.5) / 256. A call below the threshold is counted as filtered.
4. Counts are accumulated per position: valid calls, modified calls, and filtered calls. A strand
   is counted only when its own position lies inside the region.
5. Percent modified is the number of modified calls divided by the number of valid calls, using
   the positions of each modification separately. The Wilson score interval is reported at the 95%
   level.
6. The Fisher's exact test is two-sided and follows the convention of common statistical
   software. The `compare` z-score uses the mean and standard deviation of the per-sample percent
   among the other samples.

The P values assume that calls are independent observations. Calls from the same read or sample
are correlated, so the P values should be used to rank differences and not as formal evidence.

### Validation and limitations

The counts were compared with an independent implementation for fixed thresholds, no filtering,
and sample-estimated thresholds ([RESULTS.md](RESULTS.md)). The additional statistics were
recomputed with SciPy and statsmodels.

* The estimated (percentile) threshold uses all calls at the reported positions. Methods that
  subsample reads can differ slightly in regions with many reads.
* Duplex (`C-m`) calls are ignored.
* Not supported: BED position lists, separate regions for threshold estimation, and
  hemi-methylation pileups.
* The macOS and Windows ARM64 programs are built by the release workflow but have not been run on
  those systems.

## Command line

`ModSummarizer run` produces the same output without a window. The Linux file is a static build.
The Windows program is a window application and prints nothing to a console; use the Linux file
(for example in WSL) for scripted runs on Windows.

```sh
ModSummarizer run -i sample1.cram -i sample2.bam -r genome.fa \
  -R "OCT4 chr6:31,180,592-31,180,800" -o results/ --threshold 0.75,0.9 --estimate 10
```

The command prints the path of the file written and exits with status 0, or with status 2 and a
message on error. `ModSummarizer run --help` lists all options, which correspond to the choices in
the interface. The default format is CSV on the command line (`-f xlsx` for Excel) and Excel in
the interface.

## Defaults

The **Defaults** button opens a window for settings that are reused between runs: named reference
genomes, named region lists, and a default set of choices for steps 4 to 6. A saved region list
that contains a single unnamed region gives that region the name of the list. Changes take effect
only after **Save**. The files and regions of a run are not stored.

## Build and test

Rust 1.100 (pinned in `rust-toolchain.toml`). The workspace has three crates: `crates/core` (the
analysis), `crates/app` (the shared interface logic, the command line, and the browser mode), and
`crates/gui` ([Tauri](https://tauri.app) window for Windows and macOS). Plain `cargo` commands use
the first two; the window needs the system web view libraries (WebView2 on Windows, WebKit on
macOS, WebKitGTK on Linux) and is built with `-p modsummarizer-gui`.

```sh
cargo test --release
cargo run --release -p modsummarizer          # command line and browser mode
cargo build --release -p modsummarizer-gui    # Tauri window (on Windows or macOS)
scripts/build_windows.sh x64                  # Windows window cross-built on Linux (cargo-xwin)
```

Pushing a tag `vX.Y.Z` triggers GitHub Actions, which tests the code, builds the programs, and
publishes a release. A manual run of the workflow builds the programs without a release.

## License and use

ModSummarizer is distributed under GPL-3.0-or-later (`LICENSE`); third-party components are listed
in `THIRD_PARTY_NOTICES.md`. ModSummarizer is intended for research use and is not a diagnostic device.
Problems can be reported in the Issues of the repository.
