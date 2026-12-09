// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Writes modkit-style bedMethyl rows for checking against `modkit pileup`.
//!
//! Usage: bedmethyl <reference.fa> <region chr:start-end (1-based)> <out_prefix> <threshold|none|auto>
//!        [--no-combine] [--no-cpg] [--edge a,b] [--mods 5mC,5hmC] [--combine-mods] files...
//! Writes <out_prefix><sample>_{combined,hp1,hp2}.bedmethyl.

use std::io::Write;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

use modsum_core::modtags::ModCode;
use modsum_core::pileup::{BaseThreshold, FilterMode, ModSel, Motif, Options};
use modsum_core::region::parse_targets;
use modsum_core::run::{run, Job};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (reference, region, prefix, thr) = (&a[0], &a[1], &a[2], &a[3]);
    let mut opts = Options {
        mods: vec![],
        motifs: vec![Motif::cpg()],
        combine_strands: true,
        combine_mods: false,
        edge_filter: (0, 0),
        allow_non_primary: false,
        mask: false,
        filters: vec![],
    };
    let mut mods = "5mC,5hmC".to_string();
    let mut files = Vec::new();
    let mut i = 4;
    while i < a.len() {
        match a[i].as_str() {
            "--no-combine" => opts.combine_strands = false,
            "--no-cpg" => {
                opts.motifs.clear();
                opts.combine_strands = false
            }
            "--combine-mods" => opts.combine_mods = true,
            "--edge" => {
                i += 1;
                let (x, y) = a[i].split_once(',').unwrap();
                opts.edge_filter = (x.parse().unwrap(), y.parse().unwrap());
            }
            "--mods" => {
                i += 1;
                mods = a[i].clone();
            }
            f => files.push(PathBuf::from(f)),
        }
        i += 1;
    }
    opts.mods = mods
        .split(',')
        .map(|m| {
            let (b, c) = ModCode::parse(m).unwrap();
            ModSel {
                base: b.unwrap(),
                code: c,
            }
        })
        .collect();
    let threshold = match thr.as_str() {
        "none" => BaseThreshold::None,
        "auto" => BaseThreshold::Percentile { p: 0.1, max: None },
        v => BaseThreshold::Fixed(v.parse().unwrap()),
    };
    opts.filters = vec![FilterMode {
        label: FilterMode::label_for(&threshold),
        threshold,
        mod_thresholds: vec![],
    }];
    let job = Job {
        files,
        reference: PathBuf::from(reference),
        targets: parse_targets(region).unwrap(),
        opts,
    };
    let t0 = std::time::Instant::now();
    let threads = std::env::var("MODSUM_THREADS")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(4);
    let res = run(
        &job,
        threads,
        &|m| eprintln!("{m}"),
        &AtomicBool::new(false),
    )
    .unwrap();
    eprintln!("total {:.2} s", t0.elapsed().as_secs_f64());
    for s in res {
        if let Some(e) = &s.error {
            eprintln!("{}: {e}", s.name);
            continue;
        }
        let t = &s.targets[0];
        let m = &t.modes[0];
        eprintln!("{} thresholds {:?} cov {:?}", s.name, m.thresholds, t.cov);
        for (h, suffix) in ["combined", "hp1", "hp2"].iter().enumerate() {
            let mut f = std::io::BufWriter::new(
                std::fs::File::create(format!("{prefix}{}_{suffix}.bedmethyl", s.name)).unwrap(),
            );
            for r in &m.rows[h] {
                let name = match &r.motif {
                    Some(mo) => format!("{},{mo}", r.code),
                    None => r.code.clone(),
                };
                writeln!(
                    f,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255,0,0\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    t.contig, r.pos, r.pos + 1, name, r.valid, r.strand, r.pos, r.pos + 1,
                    r.valid, r.percent().unwrap_or(0.0), r.n_mod, r.n_canonical, r.n_other,
                    r.n_delete, r.n_fail, r.n_diff, r.n_nocall
                )
                .unwrap();
            }
        }
    }
}
