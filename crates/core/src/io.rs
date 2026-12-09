// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Reading the reference FASTA and indexed CRAM or BAM files.

use std::fs::File;
use std::io::Read;
use std::path::{Path, PathBuf};

use noodles::core::{Position, Region};
use noodles::fasta::repository::adapters::IndexedReader as FastaAdapter;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::{Record as _, RecordBuf};
use noodles::{bam, cram, csi, fasta, sam};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;

use crate::cramfast;
use crate::pileup::ReadView;

/// Indexed reference FASTA (plain, or bgzip with `.gzi`).
pub struct Reference {
    pub path: PathBuf,
    index: fasta::fai::Index,
}

impl Reference {
    /// Opens the FASTA and its `.fai`. Without a `.fai` the index is built in memory, which
    /// reads the whole file once.
    pub fn open(path: &Path) -> Result<Reference, String> {
        if !path.is_file() {
            return Err(format!("Reference file not found: {}", path.display()));
        }
        let fai = with_suffix(path, ".fai");
        let index = if fai.is_file() {
            fasta::fai::fs::read(&fai).map_err(|e| format!("Cannot read {}: {e}", fai.display()))?
        } else {
            fasta::fs::index(path).map_err(|e| {
                format!(
                    "{} has no .fai index and could not be indexed: {e}",
                    path.display()
                )
            })?
        };
        Ok(Reference {
            path: path.to_path_buf(),
            index,
        })
    }

    /// Contig names and lengths.
    pub fn contigs(&self) -> Vec<(String, u64)> {
        self.index
            .as_ref()
            .iter()
            .map(|r| (String::from_utf8_lossy(r.name()).into_owned(), r.length()))
            .collect()
    }

    fn reader(&self) -> Result<fasta::io::IndexedReader<fasta::io::BufReader<File>>, String> {
        fasta::io::indexed_reader::Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| format!("Cannot open {}: {e}", self.path.display()))
    }

    /// Bases of `[start, end)` (0-based) of a contig, case kept.
    pub fn fetch(&self, contig: &str, start: u64, end: u64) -> Result<Vec<u8>, String> {
        let region = region(contig, start, end)?;
        let rec = self.reader()?.query(&region).map_err(|e| {
            format!(
                "Cannot read {contig}:{}-{end} from the reference: {e}",
                start + 1
            )
        })?;
        Ok(rec.sequence().as_ref().to_vec())
    }

    /// Reference source for decoding CRAM; loaded contigs are cached and shared.
    pub fn repository(&self) -> Result<fasta::Repository, String> {
        Ok(fasta::Repository::new(FastaAdapter::new(self.reader()?)))
    }
}

/// A 0-based half-open interval as a noodles region (1-based inclusive).
fn region(contig: &str, start: u64, end: u64) -> Result<Region, String> {
    let s = Position::try_from(start as usize + 1).map_err(|e| e.to_string())?;
    let e = Position::try_from(end as usize).map_err(|e| e.to_string())?;
    Ok(Region::new(contig, s..=e))
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(suffix);
    PathBuf::from(s)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Cram,
    Bam,
}

/// An alignment file with its header and index path.
pub struct Alignment {
    pub path: PathBuf,
    pub format: Format,
    pub index: PathBuf,
    pub header: sam::Header,
}

impl Alignment {
    /// Opens a CRAM or BAM (format from the first bytes) and finds its index in the same
    /// folder: `x.cram.crai` or `x.crai`; `x.bam.bai`, `x.bai`, or `x.bam.csi`.
    pub fn open(path: &Path) -> Result<Alignment, String> {
        let mut magic = [0u8; 4];
        File::open(path)
            .and_then(|mut f| f.read_exact(&mut magic))
            .map_err(|e| format!("Cannot read {}: {e}", path.display()))?;
        let format = match &magic {
            b"CRAM" => Format::Cram,
            [0x1f, 0x8b, ..] => Format::Bam,
            _ => return Err(format!("{} is neither CRAM nor BAM.", path.display())),
        };
        let candidates: Vec<PathBuf> = match format {
            Format::Cram => vec![with_suffix(path, ".crai"), path.with_extension("crai")],
            Format::Bam => vec![
                with_suffix(path, ".bai"),
                path.with_extension("bai"),
                with_suffix(path, ".csi"),
            ],
        };
        let index = candidates
            .into_iter()
            .find(|p| p.is_file())
            .ok_or_else(|| {
                format!(
                    "No index found next to {} (expected {}).",
                    path.display(),
                    if format == Format::Cram {
                        ".crai"
                    } else {
                        ".bai or .csi"
                    }
                )
            })?;
        let header = match format {
            Format::Cram => cram::io::reader::Builder::default()
                .build_from_path(path)
                .and_then(|mut r| r.read_header()),
            Format::Bam => bam::io::reader::Builder
                .build_from_path(path)
                .and_then(|mut r| r.read_header()),
        }
        .map_err(|e| format!("Cannot read the header of {}: {e}", path.display()))?;
        Ok(Alignment {
            path: path.to_path_buf(),
            format,
            index,
            header,
        })
    }

    /// Contig names and lengths from the header.
    pub fn contigs(&self) -> Vec<(String, u64)> {
        self.header
            .reference_sequences()
            .iter()
            .map(|(n, rs)| (n.to_string(), usize::from(rs.length()) as u64))
            .collect()
    }

    /// `SM` of the first read group, if any.
    pub fn read_group_sample(&self) -> Option<String> {
        self.header.read_groups().values().find_map(|rg| {
            rg.other_fields()
                .get(&sam::header::record::value::map::read_group::tag::SAMPLE)
                .map(|v| v.to_string())
        })
    }

    /// Calls `f` for every record overlapping `[start, end)` of `contig` until it returns
    /// false.
    /// Calls `feed` on every read that overlaps the region. CRAM containers are shared among
    /// `workers` threads, each with its own state from `make`; the states are returned for the
    /// caller to merge. Reads reach `feed` in no fixed order. A BAM, or one worker, reads on the
    /// calling thread. Stops early (without an error) when `cancel` is set.
    #[allow(clippy::too_many_arguments)]
    pub fn read_parallel<W: Send>(
        &self,
        repo: &fasta::Repository,
        contig: &str,
        start: u64,
        end: u64,
        workers: usize,
        cancel: &AtomicBool,
        make: impl Fn() -> W + Sync,
        feed: impl Fn(&mut W, &ReadView) + Sync,
    ) -> Result<Vec<W>, String> {
        if self.format == Format::Bam {
            let mut w = make();
            self.for_each_read(repo, contig, start, end, |r| {
                feed(&mut w, r);
                !cancel.load(Ordering::Relaxed)
            })?;
            return Ok(vec![w]);
        }
        let ctx = |e: std::io::Error| format!("Error reading {}: {e}", self.path.display());
        let rid = self
            .header
            .reference_sequences()
            .get_index_of(contig.as_bytes())
            .ok_or_else(|| format!("{contig} is not in the header of {}.", self.path.display()))?;
        let index = cram::crai::fs::read(&self.index).map_err(ctx)?;
        // One container can hold several slices and so appear several times in the index.
        let offsets: std::collections::BTreeSet<u64> = index
            .iter()
            .filter(|r| {
                r.reference_sequence_id() == Some(rid)
                    && r.alignment_start().is_some_and(|s| {
                        let (s, span) = (usize::from(s) as u64, r.alignment_span() as u64);
                        span > 0 && s <= end && s + span > start + 1
                    })
            })
            .map(|r| r.offset())
            .collect();
        let offsets: Vec<u64> = offsets.into_iter().collect();
        let n = workers.clamp(1, offsets.len().max(1));
        let next = AtomicUsize::new(0);
        let failed: Mutex<Option<String>> = Mutex::new(None);
        let states: Mutex<Vec<W>> = Mutex::new(Vec::new());
        std::thread::scope(|sc| {
            for _ in 0..n {
                sc.spawn(|| {
                    let mut w = make();
                    let r = self.cram_worker(
                        repo, rid, start, end, &offsets, &next, cancel, &mut w, &feed,
                    );
                    if let Err(e) = r {
                        failed.lock().unwrap().get_or_insert(e);
                        cancel_all(&next, offsets.len());
                    }
                    states.lock().unwrap().push(w);
                });
            }
        });
        if let Some(e) = failed.into_inner().unwrap() {
            return Err(e);
        }
        Ok(states.into_inner().unwrap())
    }

    #[allow(clippy::too_many_arguments)]
    fn cram_worker<W>(
        &self,
        repo: &fasta::Repository,
        rid: usize,
        start: u64,
        end: u64,
        offsets: &[u64],
        next: &AtomicUsize,
        cancel: &AtomicBool,
        state: &mut W,
        feed: &impl Fn(&mut W, &ReadView),
    ) -> Result<(), String> {
        let ctx = |e: std::io::Error| format!("Error reading {}: {e}", self.path.display());
        let mut file = File::open(&self.path).map_err(ctx)?;
        let mut scratch = Scratch::default();
        let mut container = cram::io::reader::Container::default();
        loop {
            let i = next.fetch_add(1, Ordering::SeqCst);
            if i >= offsets.len() || cancel.load(Ordering::Relaxed) {
                return Ok(());
            }
            let raw = cramfast::read_raw_container(&mut file, offsets[i]).map_err(ctx)?;
            let patched = cramfast::without_quality_scores(&raw);
            let bytes: &[u8] = patched.as_deref().unwrap_or(&raw);
            cram::io::Reader::new(bytes)
                .read_container(&mut container)
                .map_err(ctx)?;
            let ch = container.compression_header().map_err(ctx)?;
            for slice in container.slices() {
                let slice = slice.map_err(ctx)?;
                let (core, ext) = slice.decode_blocks().map_err(ctx)?;
                let records = slice
                    .records(repo.clone(), &self.header, &ch, &core, &ext)
                    .map_err(ctx)?;
                for rec in &records {
                    if rec
                        .reference_sequence_id(&self.header)
                        .transpose()
                        .map_err(ctx)?
                        != Some(rid)
                    {
                        continue;
                    }
                    let (Some(s), Some(e)) = (rec.alignment_start(), rec.alignment_end()) else {
                        continue;
                    };
                    let (s, e) = (
                        usize::from(s.map_err(ctx)?) as u64,
                        usize::from(e.map_err(ctx)?) as u64,
                    );
                    if s > end || e <= start {
                        continue;
                    }
                    let view = scratch.view_lazy(&rec).map_err(ctx)?;
                    feed(state, &view);
                }
            }
        }
    }

    pub fn for_each_read(
        &self,
        repo: &fasta::Repository,
        contig: &str,
        start: u64,
        end: u64,
        mut f: impl FnMut(&ReadView) -> bool,
    ) -> Result<(), String> {
        let region = region(contig, start, end)?;
        let ctx = |e: std::io::Error| format!("Error reading {}: {e}", self.path.display());
        let mut buf = Scratch::default();
        match self.format {
            Format::Cram => {
                let index = cram::crai::fs::read(&self.index).map_err(ctx)?;
                let mut reader = cram::io::reader::Builder::default()
                    .set_reference_sequence_repository(repo.clone())
                    .build_from_path(&self.path)
                    .map_err(ctx)?;
                reader.read_header().map_err(ctx)?;
                for rec in reader
                    .query(&self.header, &index, &region)
                    .map_err(ctx)?
                    .records()
                {
                    let rec = rec.map_err(ctx)?;
                    if !f(&buf.view(&rec)) {
                        break;
                    }
                }
            }
            Format::Bam => {
                let builder = bam::io::indexed_reader::Builder::default();
                let builder = if self.index.extension().is_some_and(|e| e == "csi") {
                    builder.set_index(csi::fs::read(&self.index).map_err(ctx)?)
                } else {
                    builder.set_index(bam::bai::fs::read(&self.index).map_err(ctx)?)
                };
                let mut reader = builder.build_from_path(&self.path).map_err(ctx)?;
                reader.read_header().map_err(ctx)?;
                for rec in reader.query(&self.header, &region).map_err(ctx)?.records() {
                    let rec = rec.map_err(ctx)?;
                    let rec =
                        RecordBuf::try_from_alignment_record(&self.header, &rec).map_err(ctx)?;
                    if !f(&buf.view(&rec)) {
                        break;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Reused buffers for converting records.
#[derive(Default)]
struct Scratch {
    cigar: Vec<(u8, u32)>,
    ml: Vec<u8>,
    seq: Vec<u8>,
    mm_buf: Option<Vec<u8>>,
}

/// Makes the other workers stop taking containers after an error.
fn cancel_all(next: &AtomicUsize, n: usize) {
    next.store(n, Ordering::SeqCst);
}

fn kind_letter(k: Kind) -> u8 {
    match k {
        Kind::Match => b'M',
        Kind::Insertion => b'I',
        Kind::Deletion => b'D',
        Kind::Skip => b'N',
        Kind::SoftClip => b'S',
        Kind::HardClip => b'H',
        Kind::Pad => b'P',
        Kind::SequenceMatch => b'=',
        Kind::SequenceMismatch => b'X',
    }
}

impl Scratch {
    /// Fills the buffers from a lazily decoded record (CRAM) without building a `RecordBuf`:
    /// read names and quality scores are never touched.
    fn view_lazy<'a>(
        &'a mut self,
        rec: &impl noodles::sam::alignment::Record,
    ) -> std::io::Result<ReadView<'a>> {
        use noodles::sam::alignment::record::data::field::Value as V;
        let flags = rec.flags()?.bits();
        let ref_start = match rec.alignment_start() {
            Some(p) => usize::from(p?) as u64 - 1,
            None => 0,
        };
        self.cigar.clear();
        for op in rec.cigar().iter() {
            let op = op?;
            self.cigar.push((kind_letter(op.kind()), op.len() as u32));
        }
        self.seq.clear();
        self.seq.extend(rec.sequence().iter());
        let data = rec.data();
        let (mut mm, mut ml, mut mn, mut hp) = (None, None, None, None);
        // Older basecallers wrote Mm/Ml before the tags were standardized; MM and ML win.
        let (mut mm_old, mut ml_old) = (None, None);
        for field in data.iter() {
            let (tag, value) = field?;
            let t: [u8; 2] = *tag.as_ref();
            match (&t, value) {
                (b"MM", V::String(v)) => mm = Some(v.to_vec()),
                (b"Mm", V::String(v)) => mm_old = Some(v.to_vec()),
                (b"ML" | b"Ml", V::Array(a)) => {
                    let mut buf = Vec::new();
                    match a {
                        noodles::sam::alignment::record::data::field::value::Array::UInt8(v) => {
                            for x in v.iter() {
                                buf.push(x?);
                            }
                        }
                        noodles::sam::alignment::record::data::field::value::Array::Int8(v) => {
                            for x in v.iter() {
                                buf.push(x? as u8);
                            }
                        }
                        _ => continue,
                    }
                    if &t == b"ML" {
                        ml = Some(buf);
                    } else {
                        ml_old = Some(buf);
                    }
                }
                (b"MN", v) => mn = v.as_int().and_then(|v| usize::try_from(v).ok()),
                (b"HP", v) => hp = v.as_int(),
                _ => {}
            }
        }
        self.mm_buf = mm.or(mm_old);
        self.ml.clear();
        let has_ml = ml.is_some() || ml_old.is_some();
        if let Some(v) = ml.or(ml_old) {
            self.ml = v;
        }
        Ok(ReadView {
            flags,
            ref_start,
            cigar: &self.cigar,
            seq: &self.seq,
            mm: self.mm_buf.as_deref(),
            ml: has_ml.then_some(self.ml.as_slice()),
            mn,
            hp,
        })
    }

    fn view<'a>(&'a mut self, rec: &'a RecordBuf) -> ReadView<'a> {
        self.cigar.clear();
        self.cigar.extend(
            rec.cigar()
                .as_ref()
                .iter()
                .map(|op| (kind_letter(op.kind()), op.len() as u32)),
        );
        let data = rec.data();
        // Older basecallers wrote Mm/Ml before the tags were standardized.
        let get = |a: &[u8; 2], b: &[u8; 2]| {
            data.get(&Tag::from(*a))
                .or_else(|| data.get(&Tag::from(*b)))
        };
        let mm = match get(b"MM", b"Mm") {
            Some(Value::String(s)) => Some(s.as_ref() as &[u8]),
            _ => None,
        };
        self.ml.clear();
        let ml = match get(b"ML", b"Ml") {
            Some(Value::Array(Array::UInt8(v))) => Some(v.as_slice()),
            Some(Value::Array(Array::Int8(v))) => {
                self.ml.extend(v.iter().map(|&x| x as u8));
                Some(self.ml.as_slice())
            }
            _ => None,
        };
        let int = |t: &[u8; 2]| data.get(&Tag::from(*t)).and_then(Value::as_int);
        ReadView {
            flags: rec.flags().bits(),
            ref_start: rec
                .alignment_start()
                .map_or(0, |p| usize::from(p) as u64 - 1),
            cigar: &self.cigar,
            seq: rec.sequence().as_ref(),
            mm,
            ml,
            mn: int(b"MN").and_then(|v| usize::try_from(v).ok()),
            hp: int(b"HP"),
        }
    }
}
