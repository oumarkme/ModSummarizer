# ModSummarizer

Base modifications (5mC, 5hmC, 6mA, and others) in target regions of Oxford Nanopore CRAM or BAM
files, written to one Excel file. Version 0.5.1, experimental, GPL-3.0-or-later license.

ModSummarizer is a single small program with a page that opens in your web browser. It reads the
`MM`/`ML` tags itself, so you do not need modkit, samtools, Linux, or a container. Files stay on
your computer.

## Install

Download the file for your system from the repository's Releases page. Nothing else to install.

| System | File |
|---|---|
| Windows, 64-bit Intel or AMD | `ModSummarizer_vX.Y.Z_windows_x64.exe` |
| Windows on ARM | `ModSummarizer_vX.Y.Z_windows_arm64.exe` |
| macOS, Apple Silicon | `ModSummarizer_vX.Y.Z_macos_arm64` |
| Linux, x64 (command line) | `ModSummarizer_vX.Y.Z_linux_x64` |

The programs are not code-signed. Windows SmartScreen may warn at the first start ("More info",
then "Run anyway"). On macOS run `chmod +x <file>` and `xattr -d com.apple.quarantine <file>` once.

## Quick start

1. Start the program. The page opens in your browser.
2. Add one or more CRAM or BAM files. Each index (`.crai`, `.bai`, or `.csi`) must be in the same
   folder.
3. Choose the reference FASTA that the reads were aligned to (hg38, T2T-CHM13, or any other).
4. Type the target regions, one per line, for example `OCT4 chr6:31,180,592-31,180,800`.
5. Press **RUN**. The file is saved to the folder shown on the page (your Downloads folder at
   first).

Close the browser tab to quit.

## Input

* **Reads**: aligned, indexed CRAM or BAM with `MM` and `ML` tags. Haplotype columns need `HP`
  tags (from a phasing tool). Besides typing or choosing files, **Load a list...** adds the paths
  of a text file (`.txt`, `.csv`, `.tsv`): one path per line, blank lines and `#` lines skipped. In
  a table, the field that ends in `.cram` or `.bam` is the path (avoid commas inside paths there).
  The command line has `--input-list`.
* **Reference**: FASTA, ideally with `.fai` next to it. Gzipped FASTA needs bgzip and `.gzi`.
* **Regions**: `chr6:31180692-31180800`, `6:31180692-31180800`, or with thousands separators.
  Positions are 1-based and inclusive, as in IGV and samtools. `modkit --region` reads the same
  numbers with a 0-based start, so it begins one base later. An optional word is used as a label.
  Gene names are not looked up.

## Options on the page

* **Counting**: modifications; CpG, every position, or a motif (IUPAC codes); combined strands;
  combined modifications; read-edge filter; secondary and supplementary alignments; soft masking.
* **Filtering** (each choice adds its own columns): fixed thresholds, per-modification thresholds,
  a percentile estimated per sample and region, or no filtering.
* **File contents**: haplotype tracks, summary columns, decimals, a minimum number of calls per
  site, the sheets listed under Output, the window size of `bins`, and the case samples of
  `compare`.

## Command line (Linux, and any system)

`ModSummarizer run` makes the same Excel file without a browser, for servers and scripts. The
Linux file is a static build and needs no installation: `chmod +x` it and run it.

```
ModSummarizer run -i sample1.cram -i sample2.bam -r genome.fa \
  -R "OCT4 chr6:31,180,592-31,180,800" -o results/ --threshold 0.75,0.9 --estimate 10
```

It prints the path of the file it wrote and exits with 0, or with 2 and a message on a mistake.
`ModSummarizer run --help` lists every option; they match the choices on the page.

## Defaults

The **Defaults** button (top right) opens a window for things you use again and again. Nothing
here is needed for a first run.

* **My reference genomes**: a short name and a FASTA file for each genome; one starts filled in.
* **My region lists**: named lists of regions that you add to the Target regions box with one click.
  You can also save the regions you just typed under a name.
* **My usual choices**: set steps 4 to 6 the way you like them, then copy them as your start-up
  choices. "Go back to the original choices" undoes this.

Changes are kept only after you press Save. Files and regions of a run are not remembered.

## Output

| Sheet | Contents |
|---|---|
| `summary` | One row per file and region: depth, read counts, and pooled values per haplotype and filter |
| `sites` | One row per position, haplotype, filter, and modification, with the counts of a bedMethyl row |
| `notes` | Settings, column definitions, and the equivalent `modkit pileup` command |
| `matrix` | Percent modified for every position (rows) and sample (columns), with mean and SD; a white to blue heat map in Excel |
| `charts` | Excel only: one line chart per region from `matrix` |
| `allele` | Haplotype 1 against 2 per sample, region, and filter: pooled counts, difference, Fisher's exact test |
| `compare` | Only with `--case` or the page's case box: each case sample against all other samples (z-score, Fisher's exact test) |
| `bins` | Only with `--bins N`: windows of N bases with pooled percent and Wilson 95% interval |

Every sheet with regions starts with `region` (the name you typed, empty when none), then `CHR`, `START` (1-based) and `END`.

The summary also gets a Wilson 95% interval next to each percent and, per region, the length, GC
percent, CpG count, and observed/expected CpG from the reference. Each extra can be switched off.
These add to the counts and never change them. P values treat calls as independent, so use them to
rank differences, not as proof; the notes sheet says so too.

Files are saved to your Downloads folder unless you choose another one. Choose **Excel** (one `.xlsx` file) or **CSV** (three files: `<name>.summary.csv`,
`<name>.sites.csv`, `<name>.notes.csv`; no row limit). The page starts with Excel and the command
line (`-f`) with CSV. Both hold the same values. An existing file is never replaced; a number is
added to the new name.

## Method

1. Read only the records that overlap each region through the index
   ([noodles](https://github.com/zaeleus/noodles)). Several files run in parallel, and the
   containers of one CRAM are shared among threads. The program never uses more than half of the
   machine's logical cores. Quality scores are not needed, so their block is not decompressed
   (CRAM only; the check and the fallback are described in `crates/core/src/cramfast.rs`).
2. Parse `MM`/`ML` as defined in the
   [SAM optional fields specification](https://samtools.github.io/hts-specs/SAMtags.pdf).
3. Call each base as its most likely state. An `ML` value *x* counts as probability
   (*x* + 0.5) / 256, and a call below the threshold counts as `fail`.
4. Count per position as in a
   [modkit](https://github.com/nanoporetech/modkit) `pileup` bedMethyl row.

Counts matched modkit 0.6.4 on the tested data for fixed thresholds, no filtering, and the
estimated threshold ([RESULTS.md](RESULTS.md)). Known limits:

* The estimated (percentile) threshold uses all calls at the reported positions. modkit samples up
  to 10,042 reads, so on a large region it can differ slightly.
* Duplex (`C-m`) calls are ignored.
* modkit options not offered: BED position lists, separate threshold-sampling regions, bedRMod
  output, and `pileup-hemi`.

## Build and test

Rust 1.100 (pinned in `rust-toolchain.toml`).

```sh
cargo test --workspace --release
cargo run --release -p modsummarizer
scripts/build_windows.sh x64          # Windows exe from Linux or WSL, needs cargo-xwin
```

Pushing a tag `vX.Y.Z` makes GitHub Actions build the three programs and publish a release.
`scripts/compare_modkit.sh` repeats the comparison with modkit.

## License

GPL-3.0-or-later; see `LICENSE` and `THIRD_PARTY_NOTICES.md`.

### Relation to modkit

ModSummarizer is an independent program. It is not made, endorsed, or supported by Oxford
Nanopore Technologies, and it contains no modkit code. It follows the SAM specification and
modkit's public documentation, and its counts were compared with the output of modkit 0.6.4.
"modkit" is named only to say which output the counts match.

modkit is distributed under the Oxford Nanopore Technologies PLC. Public License v1.0, which
allows use for research only. That license is separate from this one. Running
`scripts/compare_modkit.sh` runs modkit, so its terms apply to that run.

Report problems in the repository's Issues. ModSummarizer is for research use and is not a
diagnostic device.
