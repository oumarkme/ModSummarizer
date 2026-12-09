// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! A whole job: several alignment files, several targets, one reference.

use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;
use std::time::Instant;

use crate::io::{Alignment, Reference};
use crate::pileup::{Coverage, ModeResult, Options, Pileup};
use crate::region::{resolve_contig, Target};

pub struct Job {
    pub files: Vec<PathBuf>,
    pub reference: PathBuf,
    pub targets: Vec<Target>,
    pub opts: Options,
}

/// Result of one target in one sample.
pub struct TargetResult {
    pub target: Target,
    /// Contig name in the alignment file.
    pub contig: String,
    pub cov: Coverage,
    pub modes: Vec<ModeResult>,
    /// Sequence composition of the region in the reference.
    pub composition: crate::stats::Composition,
}

/// Result of one alignment file.
pub struct SampleResult {
    pub path: PathBuf,
    /// File name without the extension.
    pub name: String,
    pub read_group_sample: Option<String>,
    /// Same order as `Job::targets`; empty when `error` is set.
    pub targets: Vec<TargetResult>,
    pub error: Option<String>,
    pub seconds: f64,
}

/// Most threads the app ever uses: half of the machine's logical cores, at least one. Every
/// caller is held to this inside [`run`].
pub fn max_threads() -> usize {
    let cores = std::thread::available_parallelism().map_or(2, |n| n.get());
    (cores / 2).max(1)
}

/// Longest target accepted. This is a tool for target regions; a longer one needs gigabytes.
pub const MAX_TARGET: u64 = 10_000_000;

/// A target checked against the reference, with its padded reference window.
struct Prepared {
    contig: String,
    win: u64,
    bases: Vec<u8>,
}

/// Runs the job on at most `threads` threads, and never more than [`max_threads`]. Files are
/// shared among the threads; when there are fewer files than threads, the rest read containers of
/// the same file. `progress` receives one line per event;
/// `cancel` stops before the next file.
pub fn run(
    job: &Job,
    threads: usize,
    progress: &(dyn Fn(String) + Sync),
    cancel: &AtomicBool,
) -> Result<Vec<SampleResult>, String> {
    job.opts.validate()?;
    if job.files.is_empty() {
        return Err("Choose at least one CRAM or BAM file.".into());
    }
    let reference = Reference::open(&job.reference)?;
    let ref_contigs = reference.contigs();
    let pad = Pileup::pad(&job.opts);
    let mut prepared = Vec::new();
    for t in &job.targets {
        if t.end - t.start > MAX_TARGET {
            return Err(format!(
                "{} is longer than {} Mb, the longest region this app accepts.",
                t.display(),
                MAX_TARGET / 1_000_000
            ));
        }
        let contig = resolve_contig(&t.chrom, ref_contigs.iter().map(|(n, _)| n.as_str()))
            .ok_or_else(|| {
                format!(
                    "Chromosome '{}' of {} is not in the reference {}.",
                    t.chrom,
                    t.display(),
                    reference.path.display()
                )
            })?
            .to_string();
        let len = ref_contigs.iter().find(|(n, _)| *n == contig).unwrap().1;
        if t.end > len {
            return Err(format!(
                "{} ends after the end of {contig} ({len} bp) in the reference.",
                t.display()
            ));
        }
        let win = t.start.saturating_sub(pad);
        let bases = reference.fetch(&contig, win, (t.end + pad).min(len))?;
        prepared.push(Prepared { contig, win, bases });
    }
    let repo = reference.repository()?;
    let next = AtomicUsize::new(0);
    let results: Mutex<Vec<Option<SampleResult>>> =
        Mutex::new((0..job.files.len()).map(|_| None).collect());
    let threads_total = threads.clamp(1, max_threads());
    let threads = threads_total.clamp(1, job.files.len());
    // Threads left over when there are fewer files than threads read containers of one file.
    let workers = (threads_total / threads).max(1);
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= job.files.len() || cancel.load(Ordering::SeqCst) {
                    break;
                }
                let path = &job.files[i];
                let name = path
                    .file_stem()
                    .map(|s| s.to_string_lossy().into_owned())
                    .unwrap_or_default();
                progress(format!("Started {name}"));
                let t0 = Instant::now();
                let mut res = SampleResult {
                    path: path.clone(),
                    name: name.clone(),
                    read_group_sample: None,
                    targets: Vec::new(),
                    error: None,
                    seconds: 0.0,
                };
                match one_file(
                    job,
                    &prepared,
                    &ref_contigs,
                    &repo,
                    workers,
                    cancel,
                    &mut res,
                ) {
                    Ok(()) => progress(format!(
                        "Finished {name} in {:.1} s",
                        t0.elapsed().as_secs_f64()
                    )),
                    Err(e) => {
                        progress(format!("Failed {name}: {e}"));
                        res.targets.clear();
                        res.error = Some(e);
                    }
                }
                res.seconds = t0.elapsed().as_secs_f64();
                results.lock().unwrap()[i] = Some(res);
            });
        }
    });
    if cancel.load(Ordering::SeqCst) {
        return Err("Stopped.".into());
    }
    Ok(results
        .into_inner()
        .unwrap()
        .into_iter()
        .flatten()
        .collect())
}

fn one_file(
    job: &Job,
    prepared: &[Prepared],
    ref_contigs: &[(String, u64)],
    repo: &noodles::fasta::Repository,
    workers: usize,
    cancel: &AtomicBool,
    res: &mut SampleResult,
) -> Result<(), String> {
    let aln = Alignment::open(&res.path)?;
    res.read_group_sample = aln.read_group_sample();
    let contigs = aln.contigs();
    for (t, p) in job.targets.iter().zip(prepared) {
        let contig = resolve_contig(&t.chrom, contigs.iter().map(|(n, _)| n.as_str()))
            .ok_or_else(|| format!("Chromosome '{}' is not in this file's header.", t.chrom))?
            .to_string();
        let len = contigs.iter().find(|(n, _)| *n == contig).unwrap().1;
        let ref_len = ref_contigs.iter().find(|(n, _)| *n == p.contig).unwrap().1;
        if len != ref_len {
            return Err(format!(
                "The reference does not match this file: {contig} is {len} bp here but {} is \
                 {ref_len} bp in the reference. Choose the reference the reads were aligned to.",
                p.contig
            ));
        }
        let mut pile = Pileup::new(&job.opts, t.start, t.end, p.win, p.bases.clone());
        let parts = aln.read_parallel(
            repo,
            &contig,
            t.start,
            t.end,
            workers,
            cancel,
            || pile.fork(),
            |p, r| p.add_read(r),
        )?;
        for part in parts {
            pile.merge(part);
        }
        if cancel.load(Ordering::SeqCst) {
            return Err("Stopped.".into());
        }
        let (cov, modes) = pile.finish();
        let from = (t.start - p.win) as usize;
        let composition =
            crate::stats::composition(&p.bases[from..from + (t.end - t.start) as usize]);
        res.targets.push(TargetResult {
            target: t.clone(),
            contig,
            cov,
            modes,
            composition,
        });
    }
    Ok(())
}
