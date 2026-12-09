// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Extra sheets built from the counts of the main tally: `matrix` (percent modified per position
//! and sample, with a heat map and charts in Excel), `allele` (haplotype 1 against 2), `compare`
//! (case samples against the others), and `bins` (fixed-size windows). They only read the rows;
//! no count changes.

use std::collections::BTreeMap;

use super::{mod_names, num, pool, Book, ChartSpec, Look, ReportInfo, V};
use crate::run::SampleResult;
use crate::stats::{fisher_exact, mean_sd, wilson_95};

/// Samples that were read, with their index in `results`.
fn ok_samples(results: &[SampleResult]) -> Vec<usize> {
    (0..results.len())
        .filter(|&i| results[i].error.is_none() && !results[i].targets.is_empty())
        .collect()
}

/// Case samples: names that contain any of the case texts, ignoring case.
pub fn is_case(name: &str, case: &[String]) -> bool {
    let n = name.to_lowercase();
    case.iter()
        .any(|c| !c.is_empty() && n.contains(&c.to_lowercase()))
}

fn pct_of(m: u64, v: u64) -> Option<f64> {
    (v > 0).then(|| 100.0 * m as f64 / v as f64)
}

/// `matrix` sheet and the charts of it. Uses the first filter setting, the first modification,
/// and all reads.
pub fn matrix(
    book: &mut dyn Book,
    info: &ReportInfo,
    results: &[SampleResult],
) -> Result<(), String> {
    let lay = &info.layout;
    if !(lay.matrix || lay.charts) {
        return Ok(());
    }
    let ok = ok_samples(results);
    if ok.is_empty() {
        return Ok(());
    }
    let names = mod_names(&info.job.opts);
    let dec = lay.decimals;
    let mut ws = book.sheet("matrix", false)?;
    let mut cols: Vec<String> = ["region", "chrom", "start", "end", "position", "strand"]
        .map(String::from)
        .to_vec();
    cols.extend(ok.iter().map(|&i| results[i].name.clone()));
    cols.extend(["mean_pct", "sd_pct", "n_samples"].map(String::from));
    ws.header(&cols)?;
    let mut charts: Vec<ChartSpec> = Vec::new();
    for (ti, t) in info.job.targets.iter().enumerate() {
        let mut cells: BTreeMap<(u64, char), Vec<Option<f64>>> = BTreeMap::new();
        for (k, &si) in ok.iter().enumerate() {
            let Some(mode) = results[si].targets[ti].modes.first() else {
                continue;
            };
            for r in &mode.rows[0] {
                if r.name == names[0] && r.valid >= lay.min_cov {
                    cells
                        .entry((r.pos, r.strand))
                        .or_insert_with(|| vec![None; ok.len()])[k] = r.percent();
                }
            }
        }
        let first = ws.rows();
        for ((pos, strand), v) in &cells {
            let have: Vec<f64> = v.iter().flatten().copied().collect();
            let mut vals = vec![
                V::S(t.label.clone()),
                V::S(results[ok[0]].targets[ti].contig.clone()),
                V::N((t.start + 1) as f64),
                V::N(t.end as f64),
                V::N((pos + 1) as f64),
                V::S(strand.to_string()),
            ];
            vals.extend(v.iter().map(|x| num(*x, dec)));
            let sd = mean_sd(&have);
            vals.push(num(
                (!have.is_empty()).then(|| have.iter().sum::<f64>() / have.len() as f64),
                dec,
            ));
            vals.push(num(sd.map(|s| s.1), dec));
            vals.push(V::N(have.len() as f64));
            ws.row(&vals)?;
        }
        let last = ws.rows();
        if lay.charts && last > first {
            charts.push(ChartSpec {
                title: format!("{} {}: % {} per position", t.label, t.display(), names[0]),
                first_row: first,
                last_row: last - 1,
                series: ok
                    .iter()
                    .enumerate()
                    .take(40)
                    .map(|(k, &si)| (results[si].name.clone(), 6 + k as u16))
                    .collect(),
            });
        }
    }
    let rows = ws.rows();
    ws.done(&Look {
        widths: vec![(0, 28.0)],
        freeze_and_filter: true,
        heat: (rows > 1).then_some((1, rows - 1, 4, 3 + ok.len() as u16)),
    })?;
    book.charts(&charts)
}

/// `allele` sheet: haplotype 1 against haplotype 2 per sample, region, filter, modification.
pub fn allele(
    book: &mut dyn Book,
    info: &ReportInfo,
    results: &[SampleResult],
) -> Result<(), String> {
    let lay = &info.layout;
    if !(lay.allele && lay.haps[1] && lay.haps[2]) {
        return Ok(());
    }
    let names = mod_names(&info.job.opts);
    let dec = lay.decimals;
    let mut ws = book.sheet("allele", false)?;
    ws.header(
        &[
            "sample",
            "region",
            "chrom",
            "start",
            "end",
            "filter",
            "modification",
            "hap1_sites",
            "hap1_valid_calls",
            "hap1_mod_calls",
            "hap1_pct",
            "hap2_sites",
            "hap2_valid_calls",
            "hap2_mod_calls",
            "hap2_pct",
            "diff_pct_hap1_minus_hap2",
            "fisher_p",
        ]
        .map(String::from),
    )?;
    for &si in &ok_samples(results) {
        let s = &results[si];
        for t in &s.targets {
            for m in &t.modes {
                let p1 = pool(&m.rows[1], &names, lay.min_cov, m.failed_only[1]);
                let p2 = pool(&m.rows[2], &names, lay.min_cov, m.failed_only[2]);
                for (k, name) in names.iter().enumerate() {
                    let (v1, m1, v2, m2) = (p1.n_valid[k], p1.n_mod[k], p2.n_valid[k], p2.n_mod[k]);
                    let both = v1 > 0 && v2 > 0;
                    ws.row(&[
                        V::S(s.name.clone()),
                        V::S(t.target.label.clone()),
                        V::S(t.contig.clone()),
                        V::N((t.target.start + 1) as f64),
                        V::N(t.target.end as f64),
                        V::S(m.label.clone()),
                        V::S(name.clone()),
                        V::N(p1.n_sites as f64),
                        V::N(v1 as f64),
                        V::N(m1 as f64),
                        num(pct_of(m1, v1), dec),
                        V::N(p2.n_sites as f64),
                        V::N(v2 as f64),
                        V::N(m2 as f64),
                        num(pct_of(m2, v2), dec),
                        num(
                            both.then(|| pct_of(m1, v1).unwrap() - pct_of(m2, v2).unwrap()),
                            dec,
                        ),
                        if both {
                            V::N(fisher_exact(m1, v1 - m1, m2, v2 - m2))
                        } else {
                            V::Empty
                        },
                    ])?;
                }
            }
        }
    }
    ws.done(&Look {
        widths: vec![(0, 28.0)],
        freeze_and_filter: true,
        heat: None,
    })
}

/// `compare` sheet: each case sample against the other samples (all reads).
pub fn compare(
    book: &mut dyn Book,
    info: &ReportInfo,
    results: &[SampleResult],
) -> Result<(), String> {
    let lay = &info.layout;
    if lay.case.is_empty() {
        return Ok(());
    }
    let names = mod_names(&info.job.opts);
    let dec = lay.decimals;
    let ok = ok_samples(results);
    let (cases, controls): (Vec<usize>, Vec<usize>) = ok
        .iter()
        .partition(|&&i| is_case(&results[i].name, &lay.case));
    let mut ws = book.sheet("compare", false)?;
    ws.header(
        &[
            "case_sample",
            "region",
            "chrom",
            "start",
            "end",
            "filter",
            "modification",
            "case_valid_calls",
            "case_mod_calls",
            "case_pct",
            "controls_n",
            "controls_mean_pct",
            "controls_sd_pct",
            "diff_pct_case_minus_controls_mean",
            "z_score",
            "controls_pooled_valid_calls",
            "controls_pooled_pct",
            "fisher_p_vs_pooled_controls",
        ]
        .map(String::from),
    )?;
    for &ci in &cases {
        for (ti, t) in results[ci].targets.iter().enumerate() {
            for (mi, m) in t.modes.iter().enumerate() {
                let pc = pool(&m.rows[0], &names, lay.min_cov, m.failed_only[0]);
                let ctrl: Vec<_> = controls
                    .iter()
                    .map(|&si| {
                        let cm = &results[si].targets[ti].modes[mi];
                        pool(&cm.rows[0], &names, lay.min_cov, cm.failed_only[0])
                    })
                    .collect();
                for (k, name) in names.iter().enumerate() {
                    let (cv, cmod) = (pc.n_valid[k], pc.n_mod[k]);
                    let each: Vec<f64> = ctrl
                        .iter()
                        .filter_map(|p| pct_of(p.n_mod[k], p.n_valid[k]))
                        .collect();
                    let (tv, tm): (u64, u64) = ctrl
                        .iter()
                        .fold((0, 0), |a, p| (a.0 + p.n_valid[k], a.1 + p.n_mod[k]));
                    let stats = mean_sd(&each);
                    let case_pct = pct_of(cmod, cv);
                    let z = match (case_pct, stats) {
                        (Some(x), Some((mean, sd))) if sd > 0.0 => Some((x - mean) / sd),
                        _ => None,
                    };
                    ws.row(&[
                        V::S(results[ci].name.clone()),
                        V::S(t.target.label.clone()),
                        V::S(t.contig.clone()),
                        V::N((t.target.start + 1) as f64),
                        V::N(t.target.end as f64),
                        V::S(m.label.clone()),
                        V::S(name.clone()),
                        V::N(cv as f64),
                        V::N(cmod as f64),
                        num(case_pct, dec),
                        V::N(each.len() as f64),
                        num(stats.map(|s| s.0), dec),
                        num(stats.map(|s| s.1), dec),
                        num(case_pct.zip(stats).map(|(x, s)| x - s.0), dec),
                        num(z, dec),
                        V::N(tv as f64),
                        num(pct_of(tm, tv), dec),
                        if cv > 0 && tv > 0 {
                            V::N(fisher_exact(cmod, cv - cmod, tm, tv - tm))
                        } else {
                            V::Empty
                        },
                    ])?;
                }
            }
        }
    }
    if cases.is_empty() {
        ws.row(&[V::S(format!(
            "no sample name contains: {}",
            lay.case.join(", ")
        ))])?;
    }
    ws.done(&Look {
        widths: vec![(0, 28.0)],
        freeze_and_filter: true,
        heat: None,
    })
}

/// `bins` sheet: windows of `bins` bases from the region start (all reads).
pub fn bins(
    book: &mut dyn Book,
    info: &ReportInfo,
    results: &[SampleResult],
) -> Result<(), String> {
    let lay = &info.layout;
    if lay.bins == 0 {
        return Ok(());
    }
    let names = mod_names(&info.job.opts);
    let dec = lay.decimals;
    let size = lay.bins as u64;
    let mut ws = book.sheet("bins", false)?;
    ws.header(
        &[
            "sample",
            "region",
            "chrom",
            "start",
            "end",
            "filter",
            "modification",
            "bin_start",
            "bin_end",
            "n_sites",
            "valid_calls",
            "mod_calls",
            "pct",
            "pct_ci_low",
            "pct_ci_high",
        ]
        .map(String::from),
    )?;
    for &si in &ok_samples(results) {
        let s = &results[si];
        for t in &s.targets {
            for m in &t.modes {
                for name in &names {
                    // bin -> (sites, valid, mod), each position counted once per strand
                    let mut acc: BTreeMap<u64, (u64, u64, u64)> = BTreeMap::new();
                    let mut seen = std::collections::HashSet::new();
                    for r in &m.rows[0] {
                        if &r.name != name
                            || r.valid < lay.min_cov
                            || !seen.insert((r.pos, r.strand, r.motif.clone()))
                        {
                            continue;
                        }
                        let b = (r.pos - t.target.start) / size;
                        let e = acc.entry(b).or_default();
                        e.0 += 1;
                        e.1 += r.valid as u64;
                        e.2 += r.n_mod as u64;
                    }
                    for (b, (n, v, md)) in acc {
                        let lo = t.target.start + b * size;
                        let hi = (lo + size).min(t.target.end);
                        let ci = wilson_95(md, v);
                        ws.row(&[
                            V::S(s.name.clone()),
                            V::S(t.target.label.clone()),
                            V::S(t.contig.clone()),
                            V::N((t.target.start + 1) as f64),
                            V::N(t.target.end as f64),
                            V::S(m.label.clone()),
                            V::S(name.clone()),
                            V::N((lo + 1) as f64),
                            V::N(hi as f64),
                            V::N(n as f64),
                            V::N(v as f64),
                            V::N(md as f64),
                            num(pct_of(md, v), dec),
                            num(ci.map(|c| c.0), dec),
                            num(ci.map(|c| c.1), dec),
                        ])?;
                    }
                }
            }
        }
    }
    ws.done(&Look {
        widths: vec![(0, 28.0)],
        freeze_and_filter: true,
        heat: None,
    })
}

/// Notes rows for the extra sheets that are in the report.
pub fn notes(info: &ReportInfo) -> Vec<(String, String)> {
    let lay = &info.layout;
    let mut v = Vec::new();
    if lay.matrix || lay.charts {
        v.push((
            "matrix sheet".to_string(),
            "percent modified per position (rows) and sample (columns): the first filter setting, \
             the first modification, all reads; empty where the sample has fewer valid calls than \
             the minimum; mean_pct and sd_pct are over the samples that have a value. In Excel the \
             cells carry a white to blue color scale (0 to 100) and the charts sheet plots the \
             same numbers."
                .to_string(),
        ));
    }
    if lay.allele && lay.haps[1] && lay.haps[2] {
        v.push((
            "allele sheet".to_string(),
            "haplotype 1 against haplotype 2 per sample, region, filter, and modification, from \
             the pooled calls. fisher_p is a two-sided Fisher's exact test on pooled calls; calls \
             of one read and one position are not independent, so read it as a ranking of \
             differences, not as proof. Haplotype labels are arbitrary per phase block."
                .to_string(),
        ));
    }
    if !lay.case.is_empty() {
        v.push((
            "compare sheet".to_string(),
            format!(
                "each case sample (name contains: {}) against all other samples, all reads. \
                 z_score = (case % - mean of control %) / sd of control %, with each control's \
                 pooled % for the region; it needs at least two controls with calls. fisher_p \
                 compares the case's calls with the pooled calls of the controls (same caution \
                 as the allele sheet).",
                lay.case.join(", ")
            ),
        ));
    }
    if lay.bins > 0 {
        v.push((
            "bins sheet".to_string(),
            format!(
                "windows of {} bases from the region start, all reads; the interval is the \
                 Wilson 95% score interval of the pooled calls.",
                lay.bins
            ),
        ));
    }
    if lay.ci {
        v.push((
            "<modification>_pct_ci_low / _high".to_string(),
            "Wilson 95% score interval of the pooled percent, treating calls as independent."
                .to_string(),
        ));
    }
    if lay.region_stats {
        v.push((
            "region_length / gc_pct / cpg_n / cpg_oe".to_string(),
            "from the reference: length as typed; G+C as % of A, C, G, T; CG dinucleotides inside \
             the region; observed/expected CpG = CpG x (A+C+G+T) / (C x G)."
                .to_string(),
        ));
    }
    v
}
