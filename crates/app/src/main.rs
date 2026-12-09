// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

// On Windows the app is a GUI program: no console window opens.
#![cfg_attr(windows, windows_subsystem = "windows")]
//! ModSummarizer: local server (127.0.0.1 only) with a one-page UI. Exits when the page is closed.

use std::collections::HashMap;
use std::io::Cursor;
use std::panic::AssertUnwindSafe;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicI64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use modsum_core::io::{Alignment, Reference};
use modsum_core::modtags::{self, ModCode};
use modsum_core::pileup::{BaseThreshold, FilterMode, ModSel, Motif, Options, ReadView};
use modsum_core::region::{parse_targets, resolve_contig};
use modsum_core::report::{
    default_file_name, free_path, mod_names, pool, write, Layout, OutFormat, ReportInfo,
};
use modsum_core::run::{run, Job, SampleResult};
use serde_json::{json, Value};
use tiny_http::{Header, Method, Request, Response, Server};

mod cli;

const INDEX: &str = include_str!("../index.html");
const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Requests that change anything must carry this header; a page from another site cannot add
/// it without a CORS preflight, which this server never answers.
const GUARD: &str = "X-ModSummarizer";

/// Held while a report is named and written.
static WRITING: Mutex<()> = Mutex::new(());

type Resp = Response<Cursor<Vec<u8>>>;

/// One run started from the page.
#[derive(Default)]
struct JobState {
    log: Vec<String>,
    done: bool,
    error: Option<String>,
    output: Option<PathBuf>,
    preview: Value,
}

struct State {
    home: PathBuf,
    jobs: Mutex<HashMap<usize, Arc<Mutex<JobState>>>>,
    cancel: Mutex<HashMap<usize, Arc<AtomicBool>>>,
    counter: AtomicUsize,
    busy: AtomicUsize,
    /// Files written by this session; only these may be opened from the page.
    outputs: Mutex<Vec<PathBuf>>,
    start: Instant,
    last_ping: AtomicI64,
    bye_at: AtomicI64,
    seen: AtomicBool,
}

impl State {
    fn now_ms(&self) -> i64 {
        self.start.elapsed().as_millis() as i64
    }
}

/// Folder for settings: `%LOCALAPPDATA%\ModSummarizer`, `~/Library/Application Support/...`,
/// or `$XDG_DATA_HOME/ModSummarizer`; `MODSUM_HOME` overrides.
fn data_home() -> PathBuf {
    if let Ok(p) = std::env::var("MODSUM_HOME") {
        return PathBuf::from(p);
    }
    let var = |v: &str| std::env::var(v).map(PathBuf::from).ok();
    if cfg!(windows) {
        var("LOCALAPPDATA")
            .or_else(|| var("USERPROFILE"))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("ModSummarizer")
    } else if cfg!(target_os = "macos") {
        var("HOME")
            .unwrap_or_else(|| PathBuf::from("."))
            .join("Library/Application Support/ModSummarizer")
    } else {
        var("XDG_DATA_HOME")
            .or_else(|| var("HOME").map(|h| h.join(".local/share")))
            .unwrap_or_else(|| PathBuf::from("."))
            .join("ModSummarizer")
    }
}

/// Default output folder: Documents if it exists, else the home folder.
fn default_out_dir() -> PathBuf {
    let home = std::env::var("USERPROFILE")
        .or_else(|_| std::env::var("HOME"))
        .map(PathBuf::from)
        .unwrap_or_else(|_| PathBuf::from("."));
    // The user's Downloads folder, else Documents, else the home folder.
    ["Downloads", "Documents"]
        .iter()
        .map(|d| home.join(d))
        .find(|d| d.is_dir())
        .unwrap_or(home)
}

fn json_resp(code: u16, v: Value) -> Resp {
    Response::from_string(v.to_string())
        .with_status_code(code)
        .with_header(Header::from_bytes("Content-Type", "application/json").unwrap())
}

fn err(code: u16, m: &str) -> Resp {
    json_resp(code, json!({ "error": m }))
}

fn s(v: &Value, k: &str) -> String {
    v.get(k)
        .and_then(Value::as_str)
        .unwrap_or("")
        .trim()
        .to_string()
}

fn b(v: &Value, k: &str) -> bool {
    v.get(k).and_then(Value::as_bool).unwrap_or(false)
}

/// Paths typed or picked, one per line; surrounding quotes (Windows "Copy as path") removed.
fn paths(v: &Value, k: &str) -> Vec<PathBuf> {
    let list: Vec<String> = match v.get(k) {
        Some(Value::Array(a)) => a
            .iter()
            .filter_map(|x| x.as_str().map(String::from))
            .collect(),
        Some(Value::String(t)) => t.lines().map(String::from).collect(),
        _ => Vec::new(),
    };
    list.iter()
        .map(|p| p.trim().trim_matches('"').trim())
        .filter(|p| !p.is_empty())
        .map(PathBuf::from)
        .collect()
}

/// Modification typed on the page: `5mC`, `C:m`, or a bare code with a known base.
fn parse_mod(t: &str) -> Result<ModSel, String> {
    let (base, code) = ModCode::parse(t)
        .ok_or_else(|| format!("'{t}' is not a modification (try 5mC or C:m)."))?;
    let base = base
        .or(match code {
            ModCode::Char(b'm' | b'h' | b'f' | b'c') => Some(b'C'),
            ModCode::Char(b'a') => Some(b'A'),
            ModCode::Char(b'g' | b'e' | b'b') => Some(b'T'),
            ModCode::Char(b'o') => Some(b'G'),
            _ => None,
        })
        .ok_or_else(|| format!("Write '{t}' with its base, for example C:{t}."))?;
    if !b"ACGTU".contains(&base) {
        return Err(format!("'{t}': the base must be A, C, G, or T."));
    }
    Ok(ModSel { base, code })
}

/// Comma- or space-separated numbers between 0 and 1.
fn numbers(text: &str, what: &str) -> Result<Vec<f32>, String> {
    text.split([',', ' ', ';'])
        .filter(|x| !x.trim().is_empty())
        .map(|x| {
            x.trim()
                .parse::<f32>()
                .ok()
                .filter(|v| (0.0..=1.0).contains(v))
                .ok_or_else(|| format!("{what} '{}' must be a number from 0 to 1.", x.trim()))
        })
        .collect()
}

/// Builds the job and report settings from the page's form.
fn parse_form(v: &Value) -> Result<(Job, Layout, PathBuf, String), String> {
    let files = paths(v, "files");
    if files.is_empty() {
        return Err("Add at least one CRAM or BAM file.".into());
    }
    let reference = PathBuf::from(s(v, "reference").trim_matches('"'));
    if reference.as_os_str().is_empty() {
        return Err("Choose the reference genome (FASTA) the reads were aligned to.".into());
    }
    let targets = parse_targets(&s(v, "targets"))?;
    let mut mods = Vec::new();
    for m in v
        .get("mods")
        .and_then(Value::as_array)
        .into_iter()
        .flatten()
    {
        if let Some(t) = m.as_str() {
            mods.push(parse_mod(t)?);
        }
    }
    for t in s(v, "mods_other")
        .split([',', ' ', ';'])
        .filter(|t| !t.is_empty())
    {
        let m = parse_mod(t)?;
        if !mods.contains(&m) {
            mods.push(m);
        }
    }
    let motifs = match s(v, "context").as_str() {
        "all" => Vec::new(),
        "motif" => {
            let text = s(v, "motifs");
            let mut out = Vec::new();
            for part in text.split([';', '\n']).filter(|p| !p.trim().is_empty()) {
                let w: Vec<&str> = part.split_whitespace().collect();
                let (seq, off) = match w.as_slice() {
                    [m] => (*m, 0),
                    [m, o] => (
                        *m,
                        o.parse()
                            .map_err(|_| format!("Motif offset '{o}' is not a number."))?,
                    ),
                    _ => {
                        return Err(format!(
                            "Write a motif as 'GATC 1' (sequence, offset); got '{part}'."
                        ))
                    }
                };
                out.push(Motif::new(seq, off)?);
            }
            if out.is_empty() {
                return Err("Type a motif, for example 'GATC 1'.".into());
            }
            out
        }
        _ => vec![Motif::cpg()],
    };
    let mut mod_thresholds = Vec::new();
    for t in s(v, "mod_thresholds")
        .split([',', ' ', ';'])
        .filter(|t| !t.is_empty())
    {
        let (code, val) = t
            .split_once(':')
            .ok_or_else(|| format!("Write a modification threshold as h:0.8; got '{t}'."))?;
        let (_, code) =
            ModCode::parse(code).ok_or_else(|| format!("'{code}' is not a modification code."))?;
        let val = numbers(val, "Threshold")?;
        mod_thresholds.push((code, *val.first().ok_or("Missing threshold.")?));
    }
    let mut filters = Vec::new();
    if b(v, "use_threshold") {
        let mut values = numbers(&s(v, "thresholds"), "Threshold")?;
        values.sort_by(f32::total_cmp);
        values.dedup();
        for t in values {
            let th = BaseThreshold::Fixed(t);
            filters.push(FilterMode {
                label: FilterMode::label_for(&th),
                threshold: th,
                mod_thresholds: mod_thresholds.clone(),
            });
        }
    }
    if b(v, "use_estimate") {
        let p: f32 = s(v, "percentile")
            .parse()
            .ok()
            .filter(|p| (0.0..100.0).contains(p))
            .ok_or("The percentile must be a number from 0 to 100.")?;
        let max = numbers(&s(v, "max_threshold"), "Maximum threshold")?
            .first()
            .copied();
        let th = BaseThreshold::Percentile { p: p / 100.0, max };
        filters.push(FilterMode {
            label: FilterMode::label_for(&th),
            threshold: th,
            mod_thresholds: mod_thresholds.clone(),
        });
    }
    if b(v, "use_nofilter") {
        filters.push(FilterMode {
            label: "nofilter".into(),
            threshold: BaseThreshold::None,
            mod_thresholds: Vec::new(),
        });
    }
    let edge = |k: &str| -> Result<u32, String> {
        let t = s(v, k);
        if t.is_empty() {
            return Ok(0);
        }
        t.parse()
            .map_err(|_| format!("Edge filter '{t}' must be a whole number."))
    };
    let opts = Options {
        mods,
        motifs,
        combine_strands: b(v, "combine_strands") && s(v, "context") != "all",
        combine_mods: b(v, "combine_mods"),
        edge_filter: (edge("edge5")?, edge("edge3")?),
        allow_non_primary: b(v, "non_primary"),
        mask: b(v, "mask"),
        filters,
    };
    opts.validate()?;
    let out_dir = {
        let d = s(v, "out_dir");
        if d.is_empty() {
            default_out_dir()
        } else {
            PathBuf::from(d.trim_matches('"'))
        }
    };
    // The extension follows the chosen format, so a typed one is ignored.
    let name = s(v, "out_name");
    if name.contains(['/', '\\', ':']) {
        return Err("The file name may not contain / \\ or :.".into());
    }
    let on = |k: &str| v.get(k).and_then(Value::as_bool).unwrap_or(true);
    let format = match s(v, "format").trim() {
        "" => OutFormat::Xlsx,
        t => OutFormat::parse(t).ok_or("The output format is xlsx or csv.")?,
    };
    let layout = Layout {
        format,
        haps: [on("hap_combined"), on("hap1"), on("hap2")],
        depth: on("col_depth"),
        reads: on("col_reads"),
        n_sites: on("col_n_sites"),
        mean_cov: on("col_mean_cov"),
        mod_pct: on("col_pct"),
        counts: b(v, "col_counts"),
        filtered_pct: on("col_filtered"),
        file_path: on("col_file"),
        sites_sheet: on("sheet_sites"),
        notes_sheet: on("sheet_notes"),
        decimals: s(v, "decimals")
            .parse()
            .ok()
            .filter(|d| *d <= 6)
            .unwrap_or(2),
        min_cov: s(v, "min_cov")
            .parse()
            .ok()
            .filter(|m| *m >= 1)
            .unwrap_or(1),
        ci: on("col_ci"),
        region_stats: on("col_region"),
        matrix: on("sheet_matrix"),
        charts: on("sheet_charts"),
        allele: on("sheet_allele"),
        bins: s(v, "bins").trim().parse().unwrap_or(0),
        case: s(v, "case")
            .split([',', '\n', ';'])
            .map(|t| t.trim().to_string())
            .filter(|t| !t.is_empty())
            .collect(),
    };
    if layout.bins > 0 && layout.bins < 10 {
        return Err("Bin size must be 0 (off) or at least 10 bases.".into());
    }
    if !layout.case.is_empty() {
        let stems: Vec<String> = files
            .iter()
            .filter_map(|f| f.file_stem().map(|s| s.to_string_lossy().into_owned()))
            .collect();
        let hits = stems
            .iter()
            .filter(|n| modsum_core::report::is_case(n, &layout.case))
            .count();
        if hits == 0 {
            return Err(format!(
                "No file name contains the case text ({}).",
                layout.case.join(", ")
            ));
        }
    }
    if !layout.haps.iter().any(|&h| h) {
        return Err("Choose at least one haplotype track (combined, hap1, or hap2).".into());
    }
    Ok((
        Job {
            files,
            reference,
            targets,
            opts,
        },
        layout,
        out_dir,
        name,
    ))
}

/// Quick checks before a run: indexes, reference, contigs, and what the first reads carry.
fn check(v: &Value) -> Value {
    let mut files_out = Vec::new();
    let reference = PathBuf::from(s(v, "reference").trim_matches('"'));
    // Without .fai, opening reads the whole FASTA: leave that to the run, not to typing.
    let mut fai = reference.as_os_str().to_owned();
    fai.push(".fai");
    let unindexed = reference.is_file() && !PathBuf::from(fai).is_file();
    let refr =
        (!reference.as_os_str().is_empty() && !unindexed).then(|| Reference::open(&reference));
    let targets = parse_targets(&s(v, "targets"));
    let mut seen_mods: Vec<String> = Vec::new();
    let mut hp_seen = false;
    let mut first = true;
    for p in paths(v, "files") {
        let mut entry = json!({ "path": p.display().to_string() });
        match Alignment::open(&p) {
            Err(e) => entry["error"] = json!(e),
            Ok(aln) => {
                entry["name"] = json!(p.file_stem().map(|s| s.to_string_lossy().into_owned()));
                entry["index"] = json!(aln.index.display().to_string());
                let contigs = aln.contigs();
                if let (Some(Ok(r)), Ok(ts)) = (&refr, &targets) {
                    let rc = r.contigs();
                    for t in ts {
                        let a = resolve_contig(&t.chrom, contigs.iter().map(|(n, _)| n.as_str()));
                        let b = resolve_contig(&t.chrom, rc.iter().map(|(n, _)| n.as_str()));
                        let la = a
                            .and_then(|a| contigs.iter().find(|(n, _)| n == a))
                            .map(|x| x.1);
                        let lb = b.and_then(|b| rc.iter().find(|(n, _)| n == b)).map(|x| x.1);
                        if a.is_none() {
                            entry["error"] = json!(format!("'{}' is not in this file.", t.chrom));
                        } else if la != lb {
                            entry["error"] = json!(
                                "The reference does not match this file (contig lengths differ)."
                            );
                        }
                    }
                    // Look at a few reads of the first target in the first file.
                    if first && entry.get("error").is_none() {
                        if let (Some(t), Ok(repo)) = (ts.first(), r.repository()) {
                            let contig =
                                resolve_contig(&t.chrom, contigs.iter().map(|(n, _)| n.as_str()))
                                    .unwrap_or_default()
                                    .to_string();
                            let mut n = 0;
                            // The first 1 kb is enough to see the tags; a long target must
                            // not make typing slow.
                            let _ = aln.for_each_read(
                                &repo,
                                &contig,
                                t.start,
                                t.end.min(t.start + 1000),
                                |rd: &ReadView| {
                                    n += 1;
                                    hp_seen |= rd.hp.is_some();
                                    let rev = rd.flags & 0x10 != 0;
                                    if let (Some(mm), Some(ml)) = (rd.mm, rd.ml) {
                                        if let Ok(calls) =
                                            modtags::parse(mm, ml, rd.seq, rev, rd.mn, b"ACGT")
                                        {
                                            for c in calls {
                                                for code in c.codes {
                                                    let nme = code.long_name(c.base);
                                                    if !seen_mods.contains(&nme) {
                                                        seen_mods.push(nme);
                                                    }
                                                }
                                            }
                                        }
                                    }
                                    n < 50
                                },
                            );
                            entry["reads_checked"] = json!(n);
                        }
                        first = false;
                    }
                }
            }
        }
        files_out.push(entry);
    }
    let reference_json = match &refr {
        None if unindexed => {
            json!({ "note": "No .fai next to this FASTA: it is indexed during the run (slower)." })
        }
        None => json!(null),
        Some(Ok(r)) => json!({ "ok": true, "contigs": r.contigs().len() }),
        Some(Err(e)) => json!({ "error": e }),
    };
    json!({
        "files": files_out,
        "reference": reference_json,
        "targets": match &targets {
            Ok(ts) => json!(ts.iter().map(|t| json!({
                "label": t.label, "region": t.display(), "length": t.end - t.start
            })).collect::<Vec<_>>()),
            Err(e) => json!({ "error": e }),
        },
        "mods_seen": seen_mods,
        "hp_seen": hp_seen,
        "default_name": targets.as_ref().ok().map(|t| default_file_name(t)),
    })
}

/// Main values of the summary for the page.
fn preview(results: &[SampleResult], job: &Job, layout: &Layout) -> Value {
    let names = mod_names(&job.opts);
    let mut rows = Vec::new();
    for r in results {
        if let Some(e) = &r.error {
            rows.push(json!({ "sample": r.name, "error": e }));
            continue;
        }
        for t in &r.targets {
            let mut cells = Vec::new();
            for m in &t.modes {
                for h in (0..3).filter(|&h| layout.haps[h]) {
                    let p = pool(&m.rows[h], &names, layout.min_cov, m.failed_only[h]);
                    cells.push(json!({
                        "filter": m.label,
                        "hap": modsum_core::pileup::HAPS[h],
                        "sites": p.n_sites,
                        "pct": p.pct,
                    }));
                }
            }
            rows.push(json!({
                "sample": r.name,
                "region": t.target.display(),
                "label": t.target.label,
                "depth": t.cov.mean_depth,
                "reads": t.cov.reads_total,
                "cells": cells,
            }));
        }
    }
    json!({ "names": names, "rows": rows })
}

fn start_run(st: &Arc<State>, v: &Value) -> Resp {
    let (job, layout, out_dir, name) = match parse_form(v) {
        Ok(x) => x,
        Err(e) => return err(400, &e),
    };
    if !out_dir.is_dir() {
        return err(
            400,
            &format!("The output folder does not exist: {}", out_dir.display()),
        );
    }
    // One run at a time: a second one would double the cores in use (and hide the first from Stop).
    if st
        .busy
        .compare_exchange(0, 1, Ordering::SeqCst, Ordering::SeqCst)
        .is_err()
    {
        return err(
            409,
            "A run is already in progress. Wait for it to finish or press Stop.",
        );
    }
    let id = st.counter.fetch_add(1, Ordering::SeqCst);
    let js = Arc::new(Mutex::new(JobState::default()));
    let cancel = Arc::new(AtomicBool::new(false));
    st.jobs.lock().unwrap().insert(id, Arc::clone(&js));
    st.cancel.lock().unwrap().insert(id, Arc::clone(&cancel));
    let st2 = Arc::clone(st);
    std::thread::spawn(move || {
        let t0 = Instant::now();
        let threads = modsum_core::run::max_threads();
        let log = |m: String| js.lock().unwrap().log.push(m);
        log(format!(
            "{} file(s), {} region(s), {} thread(s)",
            job.files.len(),
            job.targets.len(),
            threads.min(job.files.len())
        ));
        // A panic must still end the job, or the page would wait and the app never quit.
        let res = std::panic::catch_unwind(AssertUnwindSafe(|| run(&job, threads, &log, &cancel)))
            .unwrap_or_else(|_| Err("Internal error while reading the files.".into()));
        let outcome = res.and_then(|results| {
            let name = if name.is_empty() {
                default_file_name(&job.targets)
            } else {
                name
            };
            // Choosing the name and writing happen together, so two runs never share a file.
            let _writing = WRITING.lock().unwrap_or_else(|e| e.into_inner());
            let path = free_path(&out_dir, &name, layout.format);
            let pv = preview(&results, &job, &layout);
            let info = ReportInfo {
                job: &job,
                layout,
                app_version: VERSION,
            };
            let files = write(&path, &info, &results)?;
            Ok((files, pv))
        });
        {
            let mut j = js.lock().unwrap();
            match outcome {
                Ok((files, pv)) => {
                    for f in &files {
                        j.log.push(format!("Saved {}", f.display()));
                        st2.outputs.lock().unwrap().push(f.clone());
                    }
                    j.log
                        .push(format!("Done in {:.1} s", t0.elapsed().as_secs_f64()));
                    j.output = files.first().cloned();
                    j.preview = pv;
                }
                Err(e) => j.error = Some(e),
            }
            j.done = true;
        }
        st2.busy.fetch_sub(1, Ordering::SeqCst);
    });
    json_resp(200, json!({ "id": id }))
}

/// Saves the user's defaults (start-up choices, reference genomes, saved regions) as one file
/// in the settings folder. Only strings, numbers, booleans, lists, and objects are accepted;
/// nothing in it is ever run.
fn save_defaults(st: &State, v: &Value) -> Resp {
    if !v.is_object() {
        return err(400, "The defaults must be an object.");
    }
    let text = serde_json::to_string_pretty(v).unwrap_or_default();
    let path = st.home.join("defaults.json");
    let tmp = st.home.join("defaults.json.part");
    let saved = std::fs::create_dir_all(&st.home)
        .and_then(|_| std::fs::write(&tmp, text))
        .and_then(|_| std::fs::rename(&tmp, &path));
    match saved {
        Ok(()) => json_resp(200, json!({ "ok": true })),
        Err(e) => err(
            500,
            &format!("Cannot save the defaults to {}: {e}", path.display()),
        ),
    }
}

fn status(st: &State, q: &str) -> Resp {
    let id: usize = q
        .split('&')
        .find_map(|kv| kv.strip_prefix("id="))
        .and_then(|v| v.parse().ok())
        .unwrap_or(usize::MAX);
    let Some(js) = st.jobs.lock().unwrap().get(&id).cloned() else {
        return err(404, "No such run.");
    };
    let j = js.lock().unwrap();
    json_resp(
        200,
        json!({
            "log": j.log, "done": j.done, "error": j.error,
            "output": j.output.as_ref().map(|p| p.display().to_string()),
            "preview": j.preview,
        }),
    )
}

/// Native file dialog (Windows and macOS). Elsewhere the page asks for typed paths.
#[cfg(any(windows, target_os = "macos"))]
fn pick(v: &Value) -> Resp {
    let start = PathBuf::from(s(v, "start"));
    let mut d = rfd::FileDialog::new();
    let dir = if start.is_dir() {
        Some(start.clone())
    } else {
        start.parent().map(Path::to_path_buf)
    };
    if let Some(dir) = dir.filter(|d| d.is_dir()) {
        d = d.set_directory(dir);
    }
    let picked: Vec<PathBuf> = match s(v, "kind").as_str() {
        "alignments" => d
            .set_title("Choose CRAM or BAM files")
            .add_filter("CRAM or BAM", &["cram", "bam"])
            .add_filter("All files", &["*"])
            .pick_files()
            .unwrap_or_default(),
        "reference" => d
            .set_title("Choose the reference genome (FASTA)")
            .add_filter(
                "FASTA",
                &["fa", "fasta", "fna", "fa.gz", "fasta.gz", "fna.gz", "gz"],
            )
            .add_filter("All files", &["*"])
            .pick_file()
            .into_iter()
            .collect(),
        _ => d
            .set_title("Choose the output folder")
            .pick_folder()
            .into_iter()
            .collect(),
    };
    json_resp(
        200,
        json!({ "paths": picked.iter().map(|p| p.display().to_string()).collect::<Vec<_>>() }),
    )
}

#[cfg(not(any(windows, target_os = "macos")))]
fn pick(_: &Value) -> Resp {
    err(
        501,
        "File windows are not available here; type or paste the path.",
    )
}

/// `127.0.0.1` or `localhost`, with or without a port, and nothing longer.
fn is_local_host(host: &str) -> bool {
    let name = match host.rsplit_once(':') {
        Some((name, port)) if port.parse::<u16>().is_ok() => name,
        _ => host,
    };
    name == "127.0.0.1" || name.eq_ignore_ascii_case("localhost")
}

fn handle(st: &Arc<State>, mut req: Request) {
    let full = req.url().to_string();
    let (url, query) = full.split_once('?').unwrap_or((full.as_str(), ""));
    let method = req.method().clone();
    let guarded = req
        .headers()
        .iter()
        .any(|h| h.field.as_str().as_str().eq_ignore_ascii_case(GUARD));
    let mut body = String::new();
    if method == Method::Post {
        use std::io::Read as _;
        let _ = req.as_reader().take(1 << 20).read_to_string(&mut body);
    }
    let v: Value = serde_json::from_str(&body).unwrap_or(Value::Null);
    // Only this computer's own address: stops another site that points its name at 127.0.0.1.
    let local = req
        .headers()
        .iter()
        .any(|h| h.field.equiv("Host") && is_local_host(h.value.as_str()));
    if !local {
        let _ = req.respond(err(403, "Forbidden."));
        return;
    }
    // Ping and bye change nothing and come from sendBeacon, which cannot add headers.
    let open_post = url == "/api/ping" || url == "/api/bye";
    if method == Method::Post && !guarded && !open_post {
        let _ = req.respond(err(403, "Forbidden."));
        return;
    }
    let resp = match (method, url) {
        (Method::Get, "/") => Response::from_string(INDEX)
            .with_header(Header::from_bytes("Content-Type", "text/html; charset=utf-8").unwrap())
            .with_header(Header::from_bytes("Cache-Control", "no-store").unwrap()),
        (Method::Get, "/api/info") => {
            let saved = std::fs::read_to_string(st.home.join("defaults.json"))
                .ok()
                .and_then(|t| serde_json::from_str::<Value>(&t).ok())
                .filter(Value::is_object);
            json_resp(
                200,
                json!({
                    "version": VERSION,
                    "out_dir": default_out_dir().display().to_string(),
                    "dialogs": cfg!(any(windows, target_os = "macos")),
                    "defaults": saved,
                }),
            )
        }
        (Method::Get, "/api/status") => status(st, query),
        (Method::Post, "/api/ping") => {
            st.seen.store(true, Ordering::SeqCst);
            st.last_ping.store(st.now_ms(), Ordering::SeqCst);
            st.bye_at.store(0, Ordering::SeqCst);
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/bye") => {
            st.bye_at.store(st.now_ms() + 5000, Ordering::SeqCst);
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/defaults") => save_defaults(st, &v),
        (Method::Post, "/api/pick") => pick(&v),
        (Method::Post, "/api/check") => json_resp(200, check(&v)),
        (Method::Post, "/api/run") => start_run(st, &v),
        (Method::Post, "/api/stop") => {
            let id = v.get("id").and_then(Value::as_u64).unwrap_or(u64::MAX) as usize;
            if let Some(c) = st.cancel.lock().unwrap().get(&id) {
                c.store(true, Ordering::SeqCst);
            }
            json_resp(200, json!({ "ok": true }))
        }
        (Method::Post, "/api/open") => {
            let p = PathBuf::from(s(&v, "path"));
            let known = st.outputs.lock().unwrap().contains(&p);
            if !known {
                err(403, "Only files made in this session can be opened.")
            } else {
                let target = if b(&v, "folder") {
                    p.parent().map(Path::to_path_buf).unwrap_or(p)
                } else {
                    p
                };
                match open::that_detached(&target) {
                    Ok(()) => json_resp(200, json!({ "ok": true })),
                    Err(e) => err(500, &format!("Cannot open {}: {e}", target.display())),
                }
            }
        }
        _ => err(404, "Not found."),
    };
    let _ = req.respond(resp);
}

/// tiny_http 0.12 can leave a new connection waiting while another stays open; a connection
/// made twice a second makes a free thread take what is waiting.
fn keep_serving(mut own: std::net::SocketAddr) {
    if own.ip().is_unspecified() {
        own.set_ip(std::net::Ipv4Addr::LOCALHOST.into());
    }
    loop {
        std::thread::sleep(Duration::from_millis(500));
        let _ = std::net::TcpStream::connect_timeout(&own, Duration::from_secs(1));
    }
}

/// Returns when the page has gone: closed (bye without a later ping), never opened within 60 s,
/// or silent for 120 s. Never while a run is going.
fn watchdog(st: &State) {
    loop {
        std::thread::sleep(Duration::from_millis(500));
        if st.busy.load(Ordering::SeqCst) > 0 {
            continue;
        }
        let now = st.now_ms();
        let bye = st.bye_at.load(Ordering::SeqCst);
        let seen = st.seen.load(Ordering::SeqCst);
        if (bye > 0 && now > bye)
            || (!seen && now > 60_000)
            || (seen && now - st.last_ping.load(Ordering::SeqCst) > 120_000)
        {
            break;
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.first().is_some_and(|a| a == "run") {
        std::process::exit(cli::main(&args));
    }
    if args.iter().any(|a| a == "-h" || a == "--help") {
        println!(
            "ModSummarizer {VERSION}\n\nNo arguments: open the page in your browser.\n  --no-browser  do not open a browser\n  --port N      use this port\n\nCommand line, no browser:\n  ModSummarizer run --help"
        );
        return;
    }
    if args.iter().any(|a| a == "--version") {
        println!("ModSummarizer {VERSION}");
        return;
    }
    let no_browser = args.iter().any(|a| a == "--no-browser");
    let port: u16 = args
        .iter()
        .position(|a| a == "--port")
        .and_then(|i| args.get(i + 1))
        .and_then(|p| p.parse().ok())
        .unwrap_or(0);
    let st = Arc::new(State {
        home: data_home(),
        jobs: Mutex::new(HashMap::new()),
        cancel: Mutex::new(HashMap::new()),
        counter: AtomicUsize::new(0),
        busy: AtomicUsize::new(0),
        outputs: Mutex::new(Vec::new()),
        start: Instant::now(),
        last_ping: AtomicI64::new(0),
        bye_at: AtomicI64::new(0),
        seen: AtomicBool::new(false),
    });
    let server = Arc::new(
        Server::http(format!("127.0.0.1:{port}")).unwrap_or_else(|e| {
            eprintln!("Cannot start the local server: {e}");
            std::process::exit(1);
        }),
    );
    let addr = server.server_addr().to_ip();
    let url = addr.map(|a| format!("http://{a}/")).unwrap_or_default();
    println!("ModSummarizer {VERSION} is running at {url}\nClose the browser tab to quit.");
    for _ in 0..4 {
        let (srv, st) = (Arc::clone(&server), Arc::clone(&st));
        std::thread::spawn(move || {
            while let Ok(req) = srv.recv() {
                let st = Arc::clone(&st);
                std::thread::spawn(move || handle(&st, req));
            }
        });
    }
    if let Some(own) = addr {
        std::thread::spawn(move || keep_serving(own));
    }
    if !no_browser && open::that(&url).is_err() {
        println!("Open this address in a web browser: {url}");
    }
    watchdog(&st);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_local_hosts() {
        for ok in ["127.0.0.1:8793", "localhost:1", "localhost", "127.0.0.1"] {
            assert!(is_local_host(ok), "{ok}");
        }
        for bad in [
            "localhost.evil.example:80",
            "127.0.0.1.evil.example",
            "evil.example",
        ] {
            assert!(!is_local_host(bad), "{bad}");
        }
    }
}
