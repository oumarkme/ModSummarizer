// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Command-line mode: `ModSummarizer run ...` makes the same Excel file as the page, with no
//! browser and no local server. The flags fill the same form the page sends, so both modes
//! share one parser and one set of rules.

use std::sync::atomic::AtomicBool;
use std::time::Instant;

use modsum_core::report::{default_file_name, free_path, write, ReportInfo};
use modsum_core::run::run;
use serde_json::{json, Map, Value};

use modsummarizer::{parse_form, VERSION};

const HELP: &str = "\
ModSummarizer run: summarize base modifications in target regions into one Excel file

Usage:
  ModSummarizer run -i FILE.cram [-i FILE2.bam ...] -r REF.fa -R chr6:31180592-31180800 [options]

Required:
  -i, --input FILE         CRAM or BAM with its index next to it (repeat for several files)
      --input-list FILE    text file with one path per line (blank lines and # lines skipped;
                           in a csv or tsv table, the field ending in .cram or .bam)
  -r, --reference FASTA    reference genome the reads were aligned to
  -R, --region TEXT        region, for example chr6:31,180,592-31,180,800 or 'OCT4 chr6:1-100'
                           (repeat for several), or use --regions-file
      --regions-file FILE  text file with one region per line

Output:
  -o, --out-dir DIR        folder for the Excel file (default: current folder)
      -f, --format csv|xlsx  csv (default): three files, <name>.summary.csv, .sites.csv, .notes.csv;
                           xlsx: one Excel workbook with the same three sheets
      --name NAME      file name without or with the extension
                           (default: meth-<label>-<chrom>_<start>_<end>)
  -t, --threads N          threads (default and maximum: half of the machine's cores)
  -q, --quiet              print only the output path

What to count:
      --mods LIST          comma-separated, default 5mC,5hmC (also 6mA, 4mC, or C:f, A:17596)
      --context cpg|all|motif   default cpg; with motif give --motif 'GATC 1'
      --motif TEXT         motif and the 0-based position of the marked base
      --no-combine-strands count the two strands of a CpG apart
      --combine-mods       count all modifications together as modified
Filters (each setting adds columns; defaults: fixed 0.75 and unfiltered):
      --threshold LIST     fixed pass thresholds from 0 to 1, comma-separated
      --no-fixed           drop the fixed threshold setting
      --no-unfiltered      drop the unfiltered setting
      --estimate PCT       also estimate a threshold per sample: lowest PCT % of calls fail
      --max-threshold V    cap for the estimated threshold
      --mod-threshold LIST per-modification thresholds, for example h:0.8
      --edge A,B           ignore calls within A bases of the read start and B of the end
      --non-primary        use secondary and supplementary alignments too
      --mask               skip soft-masked (lowercase) reference positions
Excel contents:
      --haps LIST          any of all,hap1,hap2 (default all three)
      --no-sites           leave out the sites sheet
      --no-notes           leave out the notes sheet
      --counts             add call counts to the summary
      --decimals N         decimals of percentages (default 2)
      --min-cov N          minimum calls per site for the summary (default 1)
      --no-ci              leave out the 95% interval columns
      --no-region-stats    leave out region length, GC, and CpG columns
Extra sheets (on unless noted; the charts are Excel only):
      --no-matrix          leave out the matrix sheet (% per position and sample)
      --no-charts          leave out the charts sheet
      --no-allele          leave out the allele sheet (haplotype 1 against 2)
      --bins N             add a sheet of N-base windows along each region (default off)
      --case TEXT          compare samples whose file name contains TEXT (comma-separated)
                           with all the others: sheet compare with z-score and Fisher test
      --form FILE.json     start from a saved form (same fields as the page); flags override it

  -h, --help               this text
";

/// Flags that take a value and the form field they set.
const VALUE_FLAGS: &[(&str, &str)] = &[
    ("--reference", "reference"),
    ("-r", "reference"),
    ("--out-dir", "out_dir"),
    ("-o", "out_dir"),
    ("--name", "out_name"),
    ("--format", "format"),
    ("-f", "format"),
    ("--motif", "motifs"),
    ("--threshold", "thresholds"),
    ("--estimate", "percentile"),
    ("--max-threshold", "max_threshold"),
    ("--mod-threshold", "mod_thresholds"),
    ("--decimals", "decimals"),
    ("--min-cov", "min_cov"),
    ("--bins", "bins"),
    ("--case", "case"),
];

/// Switches and the form fields they set to true or false.
const SWITCHES: &[(&str, &str, bool)] = &[
    ("--no-combine-strands", "combine_strands", false),
    ("--combine-mods", "combine_mods", true),
    ("--no-fixed", "use_threshold", false),
    ("--no-unfiltered", "use_nofilter", false),
    ("--non-primary", "non_primary", true),
    ("--mask", "mask", true),
    ("--no-sites", "sheet_sites", false),
    ("--no-notes", "sheet_notes", false),
    ("--counts", "col_counts", true),
    ("--no-matrix", "sheet_matrix", false),
    ("--no-charts", "sheet_charts", false),
    ("--no-allele", "sheet_allele", false),
    ("--no-ci", "col_ci", false),
    ("--no-region-stats", "col_region", false),
];

/// The page's start-up choices.
fn base_form() -> Map<String, Value> {
    let Value::Object(m) = json!({
        "mods": ["5mC", "5hmC"], "context": "cpg", "combine_strands": true,
        "use_threshold": true, "thresholds": "0.75", "use_nofilter": true, "percentile": "10",
        "hap_combined": true, "hap1": true, "hap2": true, "sheet_sites": true,
        "sheet_notes": true, "col_pct": true, "col_n_sites": true, "col_mean_cov": true,
        "col_depth": true, "col_reads": true, "col_filtered": true, "col_file": true,
        "decimals": "2", "min_cov": "1", "out_dir": ".", "format": "csv",
        "col_ci": true, "col_region": true, "sheet_matrix": true, "sheet_charts": true,
        "sheet_allele": true, "bins": "0",
    }) else {
        unreachable!()
    };
    m
}

/// Paths in a list file, as the page reads them: one per line; blank and `#` lines skipped.
/// A tab-separated line gives its first field that ends in .cram or .bam. A line with commas is
/// one path when it ends in .cram or .bam and its first field looks like a path (has / \ or :);
/// otherwise it is a table row and gives the field that ends in .cram or .bam. Table lines with
/// no such field (headers) are skipped. Avoid commas in paths inside a table.
fn paths_from_list(text: &str) -> Vec<String> {
    let unquote = |t: &str| t.trim().trim_matches('"').to_string();
    let aln = |f: &str| {
        let l = f.to_ascii_lowercase();
        l.ends_with(".cram") || l.ends_with(".bam")
    };
    let mut out = Vec::new();
    for line in text.trim_start_matches('\u{feff}').lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if line.contains('\t') {
            out.extend(line.split('\t').map(unquote).find(|f| aln(f)));
        } else if line.contains(',') {
            let first = line.split(',').next().unwrap_or("");
            if aln(&unquote(line)) && first.contains(['/', '\\', ':']) {
                out.push(unquote(line));
            } else {
                out.extend(line.split(',').map(unquote).find(|f| aln(f)));
            }
        } else {
            out.push(unquote(line));
        }
    }
    out
}

/// Runs the command line; returns the exit code.
pub fn main(args: &[String]) -> i32 {
    match go(args) {
        Ok(()) => 0,
        Err(e) => {
            eprintln!("Error: {e}\nRun 'ModSummarizer run --help' for the options.");
            2
        }
    }
}

fn need<'a>(args: &'a [String], i: usize, flag: &str) -> Result<&'a str, String> {
    args.get(i + 1)
        .map(String::as_str)
        .ok_or_else(|| format!("{flag} needs a value."))
}

fn go(args: &[String]) -> Result<(), String> {
    if args.iter().any(|a| a == "-h" || a == "--help") {
        print!("{HELP}");
        return Ok(());
    }
    let mut form = base_form();
    if let Some(i) = args.iter().position(|a| a == "--form") {
        let p = need(args, i, "--form")?;
        let text = std::fs::read_to_string(p).map_err(|e| format!("Cannot read {p}: {e}"))?;
        match serde_json::from_str::<Value>(&text) {
            Ok(Value::Object(m)) => form.extend(m),
            _ => return Err(format!("{p} is not a saved form.")),
        }
    }
    let (mut files, mut regions) = (Vec::new(), Vec::new());
    let (mut quiet, mut threads) = (false, 0usize);
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        if let Some((_, k)) = VALUE_FLAGS.iter().find(|(f, _)| *f == a) {
            let v = need(args, i, a)?.to_string();
            if *k == "percentile" {
                form.insert("use_estimate".into(), json!(true));
            }
            form.insert((*k).into(), json!(v));
            i += 2;
            continue;
        }
        if let Some((_, k, on)) = SWITCHES.iter().find(|(f, _, _)| *f == a) {
            form.insert((*k).into(), json!(on));
            i += 1;
            continue;
        }
        match a {
            "run" if i == 0 => {}
            "--form" => i += 1,
            "-i" | "--input" => {
                files.push(need(args, i, a)?.to_string());
                i += 1;
            }
            "--input-list" => {
                let p = need(args, i, a)?;
                let text =
                    std::fs::read_to_string(p).map_err(|e| format!("Cannot read {p}: {e}"))?;
                files.extend(paths_from_list(&text));
                i += 1;
            }
            "-R" | "--region" => {
                regions.push(need(args, i, a)?.to_string());
                i += 1;
            }
            "--regions-file" => {
                let p = need(args, i, a)?;
                regions
                    .push(std::fs::read_to_string(p).map_err(|e| format!("Cannot read {p}: {e}"))?);
                i += 1;
            }
            "-t" | "--threads" => {
                threads = need(args, i, a)?
                    .parse()
                    .map_err(|_| "--threads needs a whole number.".to_string())?;
                i += 1;
            }
            "-q" | "--quiet" => quiet = true,
            "--mods" => {
                let v = need(args, i, a)?;
                let (std, other): (Vec<&str>, Vec<&str>) = v
                    .split(',')
                    .filter(|t| !t.is_empty())
                    .partition(|t| matches!(*t, "5mC" | "5hmC" | "6mA" | "4mC"));
                form.insert("mods".into(), json!(std));
                form.insert("mods_other".into(), json!(other.join(",")));
                i += 1;
            }
            "--context" => {
                let v = need(args, i, a)?;
                if !matches!(v, "cpg" | "all" | "motif") {
                    return Err("--context is cpg, all, or motif.".into());
                }
                form.insert("context".into(), json!(v));
                i += 1;
            }
            "--edge" => {
                let v = need(args, i, a)?;
                let (a5, a3) = v.split_once(',').unwrap_or((v, v));
                form.insert("edge5".into(), json!(a5));
                form.insert("edge3".into(), json!(a3));
                i += 1;
            }
            "--haps" => {
                let v = need(args, i, a)?;
                for (name, key) in [("all", "hap_combined"), ("hap1", "hap1"), ("hap2", "hap2")] {
                    form.insert(key.into(), json!(v.split(',').any(|t| t == name)));
                }
                i += 1;
            }
            other => return Err(format!("Unknown option {other}.")),
        }
        i += 1;
    }
    if !files.is_empty() {
        form.insert("files".into(), json!(files.join("\n")));
    }
    if !regions.is_empty() {
        form.insert("targets".into(), json!(regions.join("\n")));
    }
    let (job, layout, out_dir, name) = parse_form(&Value::Object(form))?;
    if !out_dir.is_dir() {
        return Err(format!(
            "The output folder does not exist: {}",
            out_dir.display()
        ));
    }
    // Half of the cores at most, however many are asked for.
    let cap = modsum_core::run::max_threads();
    let threads = if threads == 0 { cap } else { threads.min(cap) };
    let t0 = Instant::now();
    let log = |m: String| {
        if !quiet {
            eprintln!("{m}");
        }
    };
    let results = run(&job, threads, &log, &AtomicBool::new(false))?;
    let name = if name.is_empty() {
        default_file_name(&job.targets)
    } else {
        name
    };
    let path = free_path(&out_dir, &name, layout.format);
    let info = ReportInfo {
        job: &job,
        layout,
        app_version: VERSION,
    };
    let files = write(&path, &info, &results)?;
    if !quiet {
        eprintln!("Done in {:.1} s", t0.elapsed().as_secs_f64());
    }
    for f in files {
        println!("{}", f.display());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::paths_from_list;

    #[test]
    fn list_files_are_read_one_path_per_line() {
        let t = "\u{feff}# cases\n/a/x.cram\n\n\"/b/y.bam\"\r\nsample\t/c/z.cram\tnote\nid,path\nS1,/d/w.bam\n/e/with,comma/v.cram\n";
        assert_eq!(
            paths_from_list(t),
            [
                "/a/x.cram",
                "/b/y.bam",
                "/c/z.cram",
                "/d/w.bam",
                "/e/with,comma/v.cram"
            ]
        );
    }
}
