// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Per-position tally of base-modification calls in one region, with the counts of a modkit
//! bedMethyl row (valid, mod, canonical, other mod, delete, fail, diff, no call).
//!
//! Reads are added one at a time ([`Pileup::add_read`]); calls are kept compactly so that each
//! filter mode, including thresholds estimated from the same reads, is applied at the end
//! ([`Pileup::finish`]). Coordinates are 0-based half-open throughout.

use std::sync::Arc;

use crate::modtags::{self, ModCode};

/// SAM flags used here.
const UNMAPPED: u16 = 0x4;
const REVERSE: u16 = 0x10;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;
const SUPPLEMENTARY: u16 = 0x800;

/// Haplotype slots: all reads, `HP:1`, `HP:2`.
pub const HAPS: [&str; 3] = ["combined", "hap1", "hap2"];

/// A sequence motif with IUPAC codes and the 0-based offset of the modified base.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Motif {
    pub seq: Vec<u8>,
    pub offset: usize,
}

impl Motif {
    pub fn new(seq: &str, offset: usize) -> Result<Motif, String> {
        let seq = seq.trim().to_ascii_uppercase().into_bytes();
        if seq.is_empty() || !seq.iter().all(|&b| iupac(b).is_some()) {
            return Err(format!(
                "Motif '{}' may hold only IUPAC bases (ACGTRYSWKMBDHVN).",
                String::from_utf8_lossy(&seq)
            ));
        }
        if offset >= seq.len() {
            return Err(format!(
                "Motif offset {offset} is outside '{}'.",
                String::from_utf8_lossy(&seq)
            ));
        }
        Ok(Motif { seq, offset })
    }

    pub fn cpg() -> Motif {
        Motif::new("CG", 0).unwrap()
    }

    /// True when the motif reads the same on both strands, as `--combine-strands` needs.
    pub fn is_palindrome(&self) -> bool {
        let rc: Vec<u8> = self
            .seq
            .iter()
            .rev()
            .map(|&b| iupac_complement(b))
            .collect();
        rc == self.seq
    }

    /// `CG,0` as in a modkit name field.
    pub fn name(&self) -> String {
        format!("{},{}", String::from_utf8_lossy(&self.seq), self.offset)
    }
}

/// Bit set of the bases an IUPAC code stands for (A=1, C=2, G=4, T=8).
fn iupac(b: u8) -> Option<u8> {
    Some(match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 5,
        b'Y' => 10,
        b'S' => 6,
        b'W' => 9,
        b'K' => 12,
        b'M' => 3,
        b'B' => 14,
        b'D' => 13,
        b'H' => 11,
        b'V' => 7,
        b'N' => 15,
        _ => return None,
    })
}

fn iupac_complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other, // S, W, N are their own complement
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// `true` when reference base `r` (uppercase A/C/G/T) is one of the bases of IUPAC code `m`.
fn matches(m: u8, r: u8) -> bool {
    match (iupac(m), iupac(r)) {
        (Some(a), Some(b)) => r != b'N' && a & b == b,
        _ => false,
    }
}

/// A selected modification: canonical base and code.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ModSel {
    pub base: u8,
    pub code: ModCode,
}

/// Pass threshold for calls of a canonical base.
#[derive(Clone, Debug, PartialEq)]
pub enum BaseThreshold {
    /// Every call passes (`--no-filtering`).
    None,
    /// Fixed value for every base (`--filter-threshold 0.75`).
    Fixed(f32),
    /// Estimated from the calls of the sample: the given quantile of call confidence
    /// (`--filter-percentile`), capped by `max` (`--max-filter-threshold`).
    Percentile { p: f32, max: Option<f32> },
}

/// One way of filtering calls; several can be run on the same reads.
#[derive(Clone, Debug, PartialEq)]
pub struct FilterMode {
    /// Column prefix in the report, for example `filter0.75` or `nofilter`.
    pub label: String,
    pub threshold: BaseThreshold,
    /// Thresholds for single modifications (`--mod-threshold h:0.8`).
    pub mod_thresholds: Vec<(ModCode, f32)>,
}

impl FilterMode {
    /// Default label for a threshold.
    pub fn label_for(t: &BaseThreshold) -> String {
        match t {
            BaseThreshold::None => "nofilter".into(),
            BaseThreshold::Fixed(v) => format!("filter{v}"),
            BaseThreshold::Percentile { p, .. } => {
                format!("auto_p{}", (p * 10_000.0).round() / 100.0)
            }
        }
    }
}

/// Options that change how calls are tabulated (see modkit `pileup`).
#[derive(Clone, Debug)]
pub struct Options {
    pub mods: Vec<ModSel>,
    /// Empty: every position with the canonical base.
    pub motifs: Vec<Motif>,
    pub combine_strands: bool,
    pub combine_mods: bool,
    /// Calls this many bases from the start and end of the read (original orientation) are
    /// dropped.
    pub edge_filter: (u32, u32),
    pub allow_non_primary: bool,
    /// Skip soft-masked (lowercase) reference positions.
    pub mask: bool,
    pub filters: Vec<FilterMode>,
}

impl Options {
    /// Checks combinations modkit also refuses.
    pub fn validate(&self) -> Result<(), String> {
        if self.mods.is_empty() {
            return Err("Choose at least one modification.".into());
        }
        if self.filters.is_empty() {
            return Err("Choose at least one filter setting.".into());
        }
        if !self.motifs.is_empty() {
            for m in &self.mods {
                if !self
                    .motifs
                    .iter()
                    .any(|mo| matches(mo.seq[mo.offset], m.base))
                {
                    return Err(format!(
                        "{} has no positions in the chosen context. Choose 'every position' or a \
                         motif whose marked base is {}.",
                        m.code.long_name(m.base),
                        m.base as char
                    ));
                }
            }
        }
        for mo in &self.motifs {
            if !self.mods.iter().any(|m| matches(mo.seq[mo.offset], m.base)) {
                return Err(format!(
                    "Motif {} marks a base that none of the chosen modifications is on.",
                    mo.name()
                ));
            }
        }
        if self.combine_strands {
            if self.motifs.len() != 1 {
                return Err("Combining strands needs exactly one motif (for example CpG).".into());
            }
            if !self.motifs[0].is_palindrome() {
                return Err(format!(
                    "Combining strands needs a motif that reads the same on both strands; {} does not.",
                    self.motifs[0].name()
                ));
            }
        }
        for f in &self.filters {
            let bad = |v: f32| !(0.0..=1.0).contains(&v);
            match f.threshold {
                BaseThreshold::Fixed(v) if bad(v) => {
                    return Err(format!("Threshold {v} must be between 0 and 1."))
                }
                BaseThreshold::Percentile { p, max } if bad(p) || max.is_some_and(bad) => {
                    return Err("Percentile and maximum threshold must be between 0 and 1.".into())
                }
                _ => {}
            }
            if f.mod_thresholds.iter().any(|(_, v)| bad(*v)) {
                return Err("Modification thresholds must be between 0 and 1.".into());
            }
        }
        Ok(())
    }

    fn bases(&self) -> Vec<u8> {
        let mut b: Vec<u8> = self.mods.iter().map(|m| m.base).collect();
        b.sort_unstable();
        b.dedup();
        b
    }
}

/// Probability of an ML value. ML value x stands for the range [x/256, (x+1)/256); the middle
/// of the range is used.
pub fn ml_prob(x: u8) -> f32 {
    (x as f32 + 0.5) / 256.0
}

/// A read reduced to what the tally needs. CIGAR kinds use the SAM letters.
pub struct ReadView<'a> {
    pub flags: u16,
    /// 0-based position of the first aligned reference base.
    pub ref_start: u64,
    pub cigar: &'a [(u8, u32)],
    pub seq: &'a [u8],
    pub mm: Option<&'a [u8]>,
    pub ml: Option<&'a [u8]>,
    pub mn: Option<usize>,
    pub hp: Option<i64>,
}

impl ReadView<'_> {
    /// Reference end (exclusive) of the alignment.
    pub fn ref_end(&self) -> u64 {
        self.ref_start
            + self
                .cigar
                .iter()
                .filter(|(k, _)| matches!(k, b'M' | b'D' | b'N' | b'=' | b'X'))
                .map(|&(_, n)| n as u64)
                .sum::<u64>()
    }
}

/// A reported position: one row per selected code (and motif).
#[derive(Clone, Debug)]
struct Site {
    pos: u64,
    strand: u8,
    base: u8,
    motifs: Vec<u16>,
}

/// One call: site, haplotype slot, class (0 canonical, k = code k-1), confidence.
#[derive(Clone, Copy)]
struct Call {
    site: u32,
    hap: u8,
    class: u8,
    /// Confidence as a bin of width 1/256 (0 to 255).
    q: u8,
}

#[derive(Clone, Copy, Default)]
struct Other {
    delete: u32,
    diff: u32,
    nocall: u32,
}

/// One bedMethyl-like row.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub pos: u64,
    /// `+`, `-`, or `.` when strands are combined.
    pub strand: char,
    /// Code as in modkit's name field (`m`, `h`, or the base for combined mods).
    pub code: String,
    /// Report name, for example `5mC`.
    pub name: String,
    pub motif: Option<String>,
    pub valid: u32,
    pub n_mod: u32,
    pub n_canonical: u32,
    pub n_other: u32,
    pub n_delete: u32,
    pub n_fail: u32,
    pub n_diff: u32,
    pub n_nocall: u32,
}

impl Row {
    pub fn percent(&self) -> Option<f64> {
        (self.valid > 0).then(|| 100.0 * self.n_mod as f64 / self.valid as f64)
    }
}

/// Result of one filter mode.
#[derive(Clone, Debug)]
pub struct ModeResult {
    pub label: String,
    /// Threshold used per canonical base (None: no filtering).
    pub thresholds: Vec<(u8, Option<f32>)>,
    /// Rows per haplotype slot ([`HAPS`]).
    pub rows: [Vec<Row>; 3],
    /// Failed calls at positions that have no row (no call passed), per haplotype slot.
    pub failed_only: [u64; 3],
}

/// Read counts and depth over the target.
#[derive(Clone, Debug, Default)]
pub struct Coverage {
    /// Mean base depth (samtools depth -a: no unmapped, secondary, QC-fail, or duplicate
    /// reads; deletions not counted).
    pub mean_depth: f64,
    /// Primary mapped reads overlapping the target (`samtools view -F 0x904`), by `HP`.
    pub reads_total: u32,
    pub reads_hap1: u32,
    pub reads_hap2: u32,
    pub reads_unphased: u32,
    /// Reads whose MM/ML tags could not be used.
    pub reads_bad_tags: u32,
}

/// Tally for one target of one sample.
pub struct Pileup<'o> {
    opts: &'o Options,
    start: u64,
    end: u64,
    /// Reference window [win, win + ref.len()).
    win: u64,
    reference: Arc<Vec<u8>>,
    /// Site index per window position and read strand (2 * i + strand), u32::MAX = none.
    site_at: Arc<Vec<u32>>,
    sites: Arc<Vec<Site>>,
    /// Codes per canonical base: selected first, then codes seen in reads.
    codes: Vec<(u8, Vec<ModCode>)>,
    calls: Vec<Call>,
    other: Vec<[Other; 3]>,
    depth_diff: Vec<i64>,
    cov: Coverage,
}

impl<'o> Pileup<'o> {
    /// Pads needed on each side of the target for motif matching.
    pub fn pad(opts: &Options) -> u64 {
        opts.motifs.iter().map(|m| m.seq.len()).max().unwrap_or(1) as u64
    }

    /// `reference` covers `[win, win + reference.len())`, which must contain the target
    /// `[start, end)` padded by [`Pileup::pad`] where the contig allows.
    pub fn new(opts: &'o Options, start: u64, end: u64, win: u64, reference: Vec<u8>) -> Self {
        let bases = opts.bases();
        let mut codes: Vec<(u8, Vec<ModCode>)> = bases.iter().map(|&b| (b, Vec::new())).collect();
        for m in &opts.mods {
            let slot = &mut codes.iter_mut().find(|(b, _)| *b == m.base).unwrap().1;
            if !slot.contains(&m.code) {
                slot.push(m.code.clone());
            }
        }
        let mut p = Pileup {
            opts,
            start,
            end,
            win,
            site_at: Arc::new(vec![u32::MAX; 2 * reference.len()]),
            reference: Arc::new(reference),
            sites: Arc::new(Vec::new()),
            codes,
            calls: Vec::new(),
            other: Vec::new(),
            depth_diff: vec![0; (end - start + 1) as usize],
            cov: Coverage::default(),
        };
        p.find_sites(&bases);
        p
    }

    fn find_sites(&mut self, bases: &[u8]) {
        let r = &self.reference;
        let n = r.len();
        let masked = |i: usize| self.opts.mask && r[i].is_ascii_lowercase();
        let up = |i: usize| r[i].to_ascii_uppercase();
        // Index of an output site by (reported position, strand), so combined strands share one.
        let mut index: std::collections::HashMap<(u64, u8), u32> = Default::default();
        for i in 0..n {
            // As in modkit, a strand counts only where its own position is inside the target;
            // a combined CpG cut by the target edge keeps only the strand inside.
            let here = self.win + i as u64;
            if masked(i) || here < self.start || here >= self.end {
                continue;
            }
            for strand in 0..2u8 {
                let rb = up(i);
                for &b in bases {
                    let want = if strand == 0 { b } else { complement(b) };
                    if rb != want {
                        continue;
                    }
                    let mut hits: Vec<u16> = Vec::new();
                    let mut report = self.win + i as u64;
                    for (k, m) in self.opts.motifs.iter().enumerate() {
                        let len = m.seq.len();
                        if !matches(m.seq[m.offset], b) {
                            continue;
                        }
                        let ok = if strand == 0 {
                            i >= m.offset
                                && i - m.offset + len <= n
                                && (0..len).all(|j| {
                                    let at = i - m.offset + j;
                                    !masked(at) && matches(m.seq[j], up(at))
                                })
                        } else {
                            // On the minus strand the motif runs right to left on the reference.
                            let back = len - 1 - m.offset;
                            i >= back
                                && i - back + len <= n
                                && (0..len).all(|j| {
                                    let at = i - back + j;
                                    !masked(at)
                                        && matches(iupac_complement(m.seq[len - 1 - j]), up(at))
                                })
                        };
                        if ok {
                            hits.push(k as u16);
                            if strand == 1 && self.opts.combine_strands {
                                let first = self.win + (i - back_of(m)) as u64;
                                report = first + m.offset as u64;
                            }
                        }
                    }
                    if !self.opts.motifs.is_empty() && hits.is_empty() {
                        continue;
                    }
                    if report < self.start || report >= self.end {
                        continue;
                    }
                    let out_strand = if self.opts.combine_strands {
                        b'.'
                    } else if strand == 0 {
                        b'+'
                    } else {
                        b'-'
                    };
                    let id = *index.entry((report, out_strand)).or_insert_with(|| {
                        let sites = Arc::get_mut(&mut self.sites).unwrap();
                        sites.push(Site {
                            pos: report,
                            strand: out_strand,
                            base: b,
                            motifs: hits.clone(),
                        });
                        self.other.push([Other::default(); 3]);
                        (sites.len() - 1) as u32
                    });
                    Arc::get_mut(&mut self.site_at).unwrap()[2 * i + strand as usize] = id;
                }
            }
        }
    }

    fn code_slot(&mut self, base: u8, code: &ModCode) -> u8 {
        let list = &mut self.codes.iter_mut().find(|(b, _)| *b == base).unwrap().1;
        match list.iter().position(|c| c == code) {
            Some(i) => i as u8 + 1,
            None => {
                list.push(code.clone());
                list.len() as u8
            }
        }
    }

    /// An empty tally for the same target that shares the reference and the site list, for
    /// another thread. Combine the parts with [`Pileup::merge`].
    pub fn fork(&self) -> Pileup<'o> {
        Pileup {
            opts: self.opts,
            start: self.start,
            end: self.end,
            win: self.win,
            reference: Arc::clone(&self.reference),
            site_at: Arc::clone(&self.site_at),
            sites: Arc::clone(&self.sites),
            codes: self.codes.clone(),
            calls: Vec::new(),
            other: vec![[Other::default(); 3]; self.sites.len()],
            depth_diff: vec![0; self.depth_diff.len()],
            cov: Coverage::default(),
        }
    }

    /// Adds the reads tallied in `part` (made by [`Pileup::fork`]). Counts only add up, so the
    /// result does not depend on how reads were split or in which order parts are merged.
    pub fn merge(&mut self, part: Pileup<'o>) {
        // Modification codes are numbered in the order a tally first saw them; renumber the
        // part's classes to this tally's numbering.
        let mut map: Vec<(u8, Vec<u8>)> = Vec::new();
        for (base, list) in &part.codes {
            let ids = list.iter().map(|c| self.code_slot(*base, c)).collect();
            map.push((*base, ids));
        }
        for mut c in part.calls {
            if c.class > 0 {
                let base = self.sites[c.site as usize].base;
                let ids = &map.iter().find(|(b, _)| *b == base).unwrap().1;
                c.class = ids[c.class as usize - 1];
            }
            self.calls.push(c);
        }
        for (a, b) in self.other.iter_mut().zip(&part.other) {
            for h in 0..3 {
                a[h].delete += b[h].delete;
                a[h].diff += b[h].diff;
                a[h].nocall += b[h].nocall;
            }
        }
        for (a, b) in self.depth_diff.iter_mut().zip(&part.depth_diff) {
            *a += b;
        }
        let (a, b) = (&mut self.cov, &part.cov);
        a.reads_total += b.reads_total;
        a.reads_hap1 += b.reads_hap1;
        a.reads_hap2 += b.reads_hap2;
        a.reads_unphased += b.reads_unphased;
        a.reads_bad_tags += b.reads_bad_tags;
    }

    /// Adds one read that overlaps the target.
    pub fn add_read(&mut self, read: &ReadView) {
        let flags = read.flags;
        if flags & UNMAPPED != 0 {
            return;
        }
        let rend = read.ref_end();
        let overlaps = read.ref_start < self.end && rend > self.start;
        let hap = match read.hp {
            Some(1) => 1u8,
            Some(2) => 2,
            _ => 0,
        };
        if overlaps && flags & (SECONDARY | SUPPLEMENTARY) == 0 {
            self.cov.reads_total += 1;
            match hap {
                1 => self.cov.reads_hap1 += 1,
                2 => self.cov.reads_hap2 += 1,
                _ => self.cov.reads_unphased += 1,
            }
        }
        let depth_ok = flags & (SECONDARY | QC_FAIL | DUPLICATE) == 0;
        let use_mods = flags & (SECONDARY | SUPPLEMENTARY) == 0 || self.opts.allow_non_primary;
        if depth_ok {
            self.add_depth(read);
        }
        if !use_mods || !overlaps {
            return;
        }
        // SEQ may be '*' (secondary records) and a hard-clipped record without MN would shift
        // every MM position, so such reads cannot give calls.
        let query_len: u64 = read
            .cigar
            .iter()
            .filter(|(k, _)| matches!(k, b'M' | b'I' | b'S' | b'=' | b'X'))
            .map(|&(_, n)| n as u64)
            .sum();
        let hard_clipped = read.cigar.iter().any(|&(k, _)| k == b'H');
        if query_len != read.seq.len() as u64 || (hard_clipped && read.mn.is_none()) {
            self.cov.reads_bad_tags += 1;
            return;
        }
        let reverse = flags & REVERSE != 0;
        let bases = self.opts.bases();
        let calls = match (read.mm, read.ml) {
            (Some(mm), ml) => {
                match modtags::parse(mm, ml.unwrap_or(&[]), read.seq, reverse, read.mn, &bases) {
                    Ok(c) => c,
                    Err(_) => {
                        self.cov.reads_bad_tags += 1;
                        return;
                    }
                }
            }
            (None, _) => Vec::new(),
        };
        // Map each read code column to the global class index per base.
        let class_of: Vec<Vec<u8>> = calls
            .iter()
            .map(|c| {
                c.codes
                    .iter()
                    .map(|code| self.code_slot(c.base, code))
                    .collect()
            })
            .collect();
        let len = read.seq.len() as u64;
        let (edge5, edge3) = self.opts.edge_filter;
        let strand = usize::from(reverse);
        let mut ptr = vec![0usize; calls.len()];
        let wend = self.win + self.reference.len() as u64;
        let (mut r, mut q) = (read.ref_start, 0u64);
        for &(kind, n) in read.cigar {
            let n = n as u64;
            match kind {
                b'M' | b'=' | b'X' => {
                    let lo = r.max(self.win);
                    let hi = (r + n).min(wend);
                    for rr in lo..hi {
                        let i = (rr - self.win) as usize;
                        let qq = q + (rr - r);
                        let site = self.site_at[2 * i + strand];
                        if site == u32::MAX {
                            continue;
                        }
                        // A base within the edge filter is dropped whole: no call, no mismatch.
                        let orig = if reverse { len - 1 - qq } else { qq };
                        if orig < edge5 as u64 || orig + (edge3 as u64) >= len {
                            continue;
                        }
                        let sb = self.sites[site as usize].base;
                        let read_base = read.seq[qq as usize].to_ascii_uppercase();
                        let want = if reverse { complement(sb) } else { sb };
                        let slot = &mut self.other[site as usize];
                        if read_base != want {
                            slot[0].diff += 1;
                            if hap > 0 {
                                slot[hap as usize].diff += 1;
                            }
                            continue;
                        }
                        let Some(ci) = calls.iter().position(|c| c.base == sb) else {
                            slot[0].nocall += 1;
                            if hap > 0 {
                                slot[hap as usize].nocall += 1;
                            }
                            continue;
                        };
                        let c = &calls[ci];
                        let p = &mut ptr[ci];
                        while *p < c.seq_idx.len() && (c.seq_idx[*p] as u64) < qq {
                            *p += 1;
                        }
                        let listed = *p < c.seq_idx.len() && c.seq_idx[*p] as u64 == qq;
                        let call = if listed {
                            let w = c.codes.len();
                            Some(classify(&c.ml[*p * w..(*p + 1) * w], &class_of[ci]))
                        } else if c.implicit {
                            Some((0u8, 255u8))
                        } else {
                            None
                        };
                        match call {
                            Some((class, conf)) => self.calls.push(Call {
                                site,
                                hap,
                                class,
                                q: conf,
                            }),
                            None => {
                                let slot = &mut self.other[site as usize];
                                slot[0].nocall += 1;
                                if hap > 0 {
                                    slot[hap as usize].nocall += 1;
                                }
                            }
                        }
                    }
                    r += n;
                    q += n;
                }
                b'D' => {
                    let lo = r.max(self.win);
                    let hi = (r + n).min(wend);
                    for rr in lo..hi {
                        let i = (rr - self.win) as usize;
                        let site = self.site_at[2 * i + strand];
                        if site != u32::MAX {
                            let slot = &mut self.other[site as usize];
                            slot[0].delete += 1;
                            if hap > 0 {
                                slot[hap as usize].delete += 1;
                            }
                        }
                    }
                    r += n;
                }
                b'N' => r += n,
                b'I' | b'S' => q += n,
                _ => {}
            }
        }
    }

    fn add_depth(&mut self, read: &ReadView) {
        let mut r = read.ref_start;
        for &(kind, n) in read.cigar {
            let n = n as u64;
            match kind {
                b'M' | b'=' | b'X' => {
                    let lo = r.max(self.start);
                    let hi = (r + n).min(self.end);
                    if lo < hi {
                        self.depth_diff[(lo - self.start) as usize] += 1;
                        self.depth_diff[(hi - self.start) as usize] -= 1;
                    }
                    r += n;
                }
                b'D' | b'N' => r += n,
                _ => {}
            }
        }
    }

    /// Applies every filter mode and returns the rows and coverage.
    pub fn finish(mut self) -> (Coverage, Vec<ModeResult>) {
        let (mut run, mut total) = (0i64, 0i64);
        for d in &self.depth_diff[..(self.end - self.start) as usize] {
            run += d;
            total += run;
        }
        self.cov.mean_depth = total as f64 / (self.end - self.start) as f64;
        // Confidence of every call at a reported position, per canonical base: the pool a
        // percentile threshold is taken from (modkit pools the same calls).
        let mut pool: Vec<(u8, Vec<u8>)> =
            self.opts.bases().iter().map(|&b| (b, Vec::new())).collect();
        for c in &self.calls {
            let base = self.sites[c.site as usize].base;
            pool.iter_mut()
                .find(|(b, _)| *b == base)
                .unwrap()
                .1
                .push(c.q);
        }
        for (_, q) in pool.iter_mut() {
            q.sort_unstable();
        }
        let modes = self
            .opts
            .filters
            .iter()
            .map(|f| self.apply(f, &pool))
            .collect();
        (self.cov, modes)
    }

    fn apply(&self, f: &FilterMode, pool: &[(u8, Vec<u8>)]) -> ModeResult {
        // Threshold per canonical base as a confidence bin; the report shows its value.
        let bins: Vec<(u8, Option<u8>)> = pool
            .iter()
            .map(|(b, q)| {
                let t = match f.threshold {
                    BaseThreshold::None => None,
                    BaseThreshold::Fixed(v) => Some(bin_of(v)),
                    BaseThreshold::Percentile { p, max } => {
                        let est = percentile(q, p);
                        Some(max.map_or(est, |m| est.min(bin_of(m))))
                    }
                };
                (*b, t)
            })
            .collect();
        let thresholds: Vec<(u8, Option<f32>)> = bins
            .iter()
            .map(|&(b, t)| {
                let shown = match (&f.threshold, t) {
                    (BaseThreshold::Fixed(v), _) => Some(*v),
                    (_, Some(bin)) => Some((bin as f32 + 0.5) / 256.0),
                    (_, None) => None,
                };
                (b, shown)
            })
            .collect();
        // Per site and haplotype: counts per class (0 canonical, k code) and fails.
        let width = 1 + self.codes.iter().map(|(_, c)| c.len()).max().unwrap_or(0);
        let mut counts = vec![0u32; self.sites.len() * 3 * width];
        let mut fails = vec![0u32; self.sites.len() * 3];
        for c in &self.calls {
            let site = &self.sites[c.site as usize];
            let base_t = bins.iter().find(|(b, _)| *b == site.base).unwrap().1;
            let pass = match base_t {
                None => true,
                Some(t) => {
                    let t = if c.class > 0 {
                        let code = &self.codes_of(site.base)[c.class as usize - 1];
                        f.mod_thresholds
                            .iter()
                            .find(|(m, _)| m == code)
                            .map_or(t, |&(_, v)| bin_of(v))
                    } else {
                        t
                    };
                    c.q >= t
                }
            };
            let haps: &[u8] = if c.hap == 0 { &[0] } else { &[0, c.hap] };
            for &h in haps {
                let at = c.site as usize * 3 + h as usize;
                if pass {
                    counts[at * width + c.class as usize] += 1;
                } else {
                    fails[at] += 1;
                }
            }
        }
        let mut rows: [Vec<Row>; 3] = Default::default();
        let mut failed_only = [0u64; 3];
        for (si, site) in self.sites.iter().enumerate() {
            let codes = self.codes_of(site.base);
            let selected: Vec<(usize, &ModCode)> = codes
                .iter()
                .enumerate()
                .filter(|(_, c)| {
                    self.opts
                        .mods
                        .iter()
                        .any(|m| m.base == site.base && &m.code == *c)
                })
                .collect();
            for (h, out) in rows.iter_mut().enumerate() {
                let at = si * 3 + h;
                let cls = &counts[at * width..(at + 1) * width];
                let valid: u32 = cls.iter().sum();
                let o = self.other[si][h];
                let fail = fails[at];
                // modkit writes a row only where at least one call passed.
                if valid == 0 {
                    failed_only[h] += fail as u64;
                    continue;
                }
                let motif_names: Vec<Option<String>> = if self.opts.motifs.len() > 1 {
                    site.motifs
                        .iter()
                        .map(|&k| Some(self.opts.motifs[k as usize].name()))
                        .collect()
                } else {
                    vec![None]
                };
                let mut push = |code: String, name: String, n_mod: u32| {
                    for m in &motif_names {
                        out.push(Row {
                            pos: site.pos,
                            strand: site.strand as char,
                            code: code.clone(),
                            name: name.clone(),
                            motif: m.clone(),
                            valid,
                            n_mod,
                            n_canonical: cls[0],
                            n_other: valid - n_mod - cls[0],
                            n_delete: o.delete,
                            n_fail: fail,
                            n_diff: o.diff,
                            n_nocall: o.nocall,
                        });
                    }
                };
                if self.opts.combine_mods {
                    push(
                        (site.base as char).to_string(),
                        format!("mod{}", site.base as char),
                        valid - cls[0],
                    );
                } else {
                    for (k, code) in &selected {
                        push(code.to_string(), code.long_name(site.base), cls[k + 1]);
                    }
                }
            }
        }
        for r in rows.iter_mut() {
            r.sort_by(|a, b| {
                (a.pos, a.strand, &a.motif, &a.code).cmp(&(b.pos, b.strand, &b.motif, &b.code))
            });
        }
        ModeResult {
            label: f.label.clone(),
            thresholds,
            rows,
            failed_only,
        }
    }

    fn codes_of(&self, base: u8) -> &[ModCode] {
        &self.codes.iter().find(|(b, _)| *b == base).unwrap().1
    }
}

fn back_of(m: &Motif) -> usize {
    m.seq.len() - 1 - m.offset
}

/// Most likely class of a call and its confidence bin. `ml` has one value per read code,
/// `class` maps those codes to global classes (1-based). An `ML` value x stands for the
/// probability (x + 0.5) / 256 and lies in bin x; the canonical probability is one minus the sum
/// of the modification probabilities. Arithmetic is on integers (probability times 512) so
/// calls at a bin edge are not lost to rounding.
fn classify(ml: &[u8], class: &[u8]) -> (u8, u8) {
    let mut sum = 0i32;
    let (mut best, mut best_p, mut best_x) = (0u8, 0i32, 0u8);
    for (k, &x) in ml.iter().enumerate() {
        let p2 = 2 * x as i32 + 1;
        sum += p2;
        if p2 > best_p {
            best = class[k];
            best_p = p2;
            best_x = x;
        }
    }
    let canonical = (512 - sum).max(0);
    if canonical >= best_p {
        (0, (canonical / 2).min(255) as u8)
    } else {
        (best, best_x)
    }
}

/// Lowest confidence bin that passes a typed threshold between 0 and 1. A call is judged by the
/// center of its bin, (bin + 0.5) / 256, so it passes when that is at least the threshold.
fn bin_of(t: f32) -> u8 {
    (t as f64 * 256.0 - 0.5).ceil().clamp(0.0, 255.0) as u8
}

/// Bin of the threshold at quantile `p` of sorted call bins: the `ceil(n * p)`-th lowest call,
/// as in modkit. Calls in lower bins fail.
fn percentile(sorted: &[u8], p: f32) -> u8 {
    if sorted.is_empty() {
        return 0;
    }
    // Integer arithmetic on hundredths of a percent: 0.1f32 is slightly above 0.1, which would
    // push `ceil(n * p)` one call too high when n * p is whole.
    let basis_points = (p as f64 * 10_000.0).round() as usize;
    let i = (sorted.len() * basis_points)
        .div_ceil(10_000)
        .saturating_sub(1)
        .min(sorted.len() - 1);
    sorted[i]
}

#[cfg(test)]
mod tests {
    use super::*;

    // Reference AACGTTCGAA: CpGs with C at 2 and 6 (G at 3 and 7).
    const REF: &[u8] = b"AACGTTCGAA";

    fn opts(combine: bool, t: BaseThreshold) -> Options {
        Options {
            mods: vec![ModSel {
                base: b'C',
                code: ModCode::Char(b'm'),
            }],
            motifs: vec![Motif::cpg()],
            combine_strands: combine,
            combine_mods: false,
            edge_filter: (0, 0),
            allow_non_primary: false,
            mask: false,
            filters: vec![FilterMode {
                label: FilterMode::label_for(&t),
                threshold: t,
                mod_thresholds: vec![],
            }],
        }
    }

    struct R {
        flags: u16,
        start: u64,
        cigar: Vec<(u8, u32)>,
        seq: &'static [u8],
        mm: &'static [u8],
        ml: Vec<u8>,
        hp: Option<i64>,
    }

    fn reads() -> Vec<R> {
        vec![
            // Forward, HP 1: 5mC at C2 (ML 230), canonical at C6 (ML 10).
            R {
                flags: 0,
                start: 0,
                cigar: vec![(b'M', 10)],
                seq: REF,
                mm: b"C+m?,0,0;",
                ml: vec![230, 10],
                hp: Some(1),
            },
            // Reverse, HP 1: original TTCGAACGTT; its Cs sit on reference G7 then G3.
            R {
                flags: REVERSE,
                start: 0,
                cigar: vec![(b'M', 10)],
                seq: REF,
                mm: b"C+m?,0,0;",
                ml: vec![250, 250],
                hp: Some(1),
            },
            // Forward, HP 2: deletion over 2-3; uncertain call at C6 (ML 128, fails at 0.75).
            R {
                flags: 0,
                start: 0,
                cigar: vec![(b'M', 2), (b'D', 2), (b'M', 6)],
                seq: b"AATTCGAA",
                mm: b"C+m?,0;",
                ml: vec![128],
                hp: Some(2),
            },
            // Forward, no HP: T at C2 (diff); C6 without a call (no call).
            R {
                flags: 0,
                start: 0,
                cigar: vec![(b'M', 10)],
                seq: b"AATGTTCGAA",
                mm: b"C+m?;",
                ml: vec![],
                hp: None,
            },
            // Secondary: ignored for calls.
            R {
                flags: SECONDARY,
                start: 0,
                cigar: vec![(b'M', 10)],
                seq: REF,
                mm: b"C+m?,0,0;",
                ml: vec![250, 250],
                hp: None,
            },
        ]
    }

    fn run(o: &Options) -> (Coverage, Vec<ModeResult>) {
        let mut p = Pileup::new(o, 0, 10, 0, REF.to_vec());
        for r in reads() {
            p.add_read(&ReadView {
                flags: r.flags,
                ref_start: r.start,
                cigar: &r.cigar,
                seq: r.seq,
                mm: Some(r.mm),
                ml: Some(&r.ml),
                mn: None,
                hp: r.hp,
            });
        }
        p.finish()
    }

    /// (pos, strand, valid, mod, canonical, delete, fail, diff, nocall)
    type Brief = (u64, char, u32, u32, u32, u32, u32, u32, u32);

    fn brief(rows: &[Row]) -> Vec<Brief> {
        rows.iter()
            .map(|r| {
                (
                    r.pos,
                    r.strand,
                    r.valid,
                    r.n_mod,
                    r.n_canonical,
                    r.n_delete,
                    r.n_fail,
                    r.n_diff,
                    r.n_nocall,
                )
            })
            .collect()
    }

    #[test]
    fn combined_strands_with_threshold() {
        let (cov, modes) = run(&opts(true, BaseThreshold::Fixed(0.75)));
        let m = &modes[0];
        assert_eq!(
            brief(&m.rows[0]),
            vec![(2, '.', 2, 2, 0, 1, 0, 1, 0), (6, '.', 2, 1, 1, 0, 1, 0, 1)]
        );
        // HP 1 holds reads 1 and 2; HP 2 only a failed call, so no row (modkit writes none).
        assert_eq!(
            brief(&m.rows[1]),
            vec![(2, '.', 2, 2, 0, 0, 0, 0, 0), (6, '.', 2, 1, 1, 0, 0, 0, 0)]
        );
        assert!(m.rows[2].is_empty());
        assert_eq!(
            (
                cov.reads_total,
                cov.reads_hap1,
                cov.reads_hap2,
                cov.reads_unphased
            ),
            (4, 2, 1, 1)
        );
        // Depth: positions 2 and 3 lose the deleted read; secondary is excluded.
        assert!((cov.mean_depth - 3.8).abs() < 1e-9);
    }

    #[test]
    fn strands_apart_and_no_filter() {
        let (_, modes) = run(&opts(false, BaseThreshold::None));
        let rows = brief(&modes[0].rows[0]);
        assert_eq!(
            rows,
            vec![
                (2, '+', 1, 1, 0, 1, 0, 1, 0),
                (3, '-', 1, 1, 0, 0, 0, 0, 0),
                (6, '+', 2, 1, 1, 0, 0, 0, 1),
                (7, '-', 1, 1, 0, 0, 0, 0, 0),
            ]
        );
    }

    #[test]
    fn region_edge_keeps_strand_inside() {
        // Target [3, 10): C2 is outside, so the first CpG keeps only its minus strand, which
        // is reported at C2, outside the target, and therefore dropped (as modkit does).
        let o = opts(true, BaseThreshold::None);
        let mut p = Pileup::new(&o, 3, 10, 0, REF.to_vec());
        let r = &reads()[1];
        p.add_read(&ReadView {
            flags: r.flags,
            ref_start: 0,
            cigar: &r.cigar,
            seq: r.seq,
            mm: Some(r.mm),
            ml: Some(&r.ml),
            mn: None,
            hp: None,
        });
        let (_, modes) = p.finish();
        assert_eq!(
            brief(&modes[0].rows[0]),
            vec![(6, '.', 1, 1, 0, 0, 0, 0, 0)]
        );
    }

    #[test]
    fn unusable_reads_and_edge_filter() {
        let mut o = opts(false, BaseThreshold::None);
        let read = |cigar: &[(u8, u32)], seq: &'static [u8], o: &Options| {
            let mut p = Pileup::new(o, 0, 10, 0, REF.to_vec());
            p.add_read(&ReadView {
                flags: 0,
                ref_start: 0,
                cigar,
                seq,
                mm: Some(b"C+m?,0,0;"),
                ml: Some(&[250, 250]),
                mn: None,
                hp: None,
            });
            let (cov, modes) = p.finish();
            (cov.reads_bad_tags, brief(&modes[0].rows[0]))
        };
        // SEQ '*', and a hard clip without MN.
        assert_eq!(read(&[(b'M', 10)], b"", &o), (1, vec![]));
        assert_eq!(read(&[(b'H', 5), (b'M', 10)], REF, &o), (1, vec![]));
        // The call at read position 2 is within 3 bases of the start: dropped, not "no call".
        o.edge_filter = (3, 0);
        assert_eq!(
            read(&[(b'M', 10)], REF, &o),
            (0, vec![(6, '+', 1, 1, 0, 0, 0, 0, 0)])
        );
    }

    #[test]
    fn probabilities_and_classes() {
        assert_eq!(ml_prob(192), 192.5 / 256.0);
        // m and h each 25.5/256: canonical is 205/256 (0.80), bin 205, and wins.
        assert_eq!(classify(&[25, 25], &[1, 2]), (0, 205));
        // h most likely, in bin 200.
        assert_eq!(classify(&[10, 200], &[1, 2]), (2, 200));
        // One code: canonical is 255.5 - x, in bin 255 - x.
        assert_eq!(classify(&[54], &[1]), (0, 201));
        assert_eq!(bin_of(0.75), 192);
        assert_eq!(bin_of(0.66), 169);
        assert_eq!(bin_of(194.5 / 256.0), 194);
        // Ten calls in bins 10 to 100: the 10th percentile is the lowest, the 15th the second.
        let ten = [10u8, 20, 30, 40, 50, 60, 70, 80, 90, 100];
        assert_eq!(percentile(&ten, 0.1), 10);
        assert_eq!(percentile(&ten, 0.15), 20);
    }

    #[test]
    fn options_checked() {
        let mut o = opts(true, BaseThreshold::Fixed(1.5));
        assert!(o.validate().is_err());
        o.filters[0].threshold = BaseThreshold::Fixed(0.5);
        assert!(o.validate().is_ok());
        o.motifs = vec![Motif::new("CHH", 0).unwrap()];
        assert!(o.validate().unwrap_err().contains("both strands"));
        o.motifs = vec![Motif::cpg()];
        o.mods.push(ModSel {
            base: b'A',
            code: ModCode::Char(b'a'),
        });
        assert!(o.validate().unwrap_err().contains("6mA"));
        assert!(Motif::new("CX", 0).is_err());
        assert!(Motif::new("CG", 2).is_err());
    }
}
