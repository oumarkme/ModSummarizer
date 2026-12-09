// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! The Excel report: sheet `summary` (one row per sample and region), sheet `sites` (one row
//! per position, haplotype, filter setting, and modification), and sheet `notes`.

mod extras;

pub use extras::is_case;

use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use rust_xlsxwriter::{Color, Format, FormatAlign, Workbook, Worksheet, XlsxError};

use crate::pileup::{BaseThreshold, Options, Row, HAPS};
use crate::region::Target;
use crate::run::{Job, SampleResult};

/// Excel's row limit; the sites sheet stops there and says so.
const MAX_ROWS: u32 = 1_048_576;

/// Output file type.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFormat {
    /// One `.xlsx` workbook with the sheets summary, sites, and notes.
    Xlsx,
    /// One `.csv` file per sheet: `<name>.summary.csv`, `<name>.sites.csv`, `<name>.notes.csv`.
    Csv,
}

impl OutFormat {
    pub fn parse(t: &str) -> Option<OutFormat> {
        match t.trim().to_ascii_lowercase().as_str() {
            "xlsx" | "excel" => Some(OutFormat::Xlsx),
            "csv" => Some(OutFormat::Csv),
            _ => None,
        }
    }

    pub fn ext(self) -> &'static str {
        match self {
            OutFormat::Xlsx => "xlsx",
            OutFormat::Csv => "csv",
        }
    }
}

/// What goes into the workbook.
#[derive(Clone, Debug)]
pub struct Layout {
    pub format: OutFormat,
    /// Haplotype tracks to report: combined, hap1, hap2 ([`HAPS`]).
    pub haps: [bool; 3],
    pub depth: bool,
    pub reads: bool,
    pub n_sites: bool,
    pub mean_cov: bool,
    pub mod_pct: bool,
    /// Pooled call counts: valid calls and calls per modification.
    pub counts: bool,
    pub filtered_pct: bool,
    pub file_path: bool,
    pub sites_sheet: bool,
    pub notes_sheet: bool,
    /// Decimal places of percentages, depth, and coverage.
    pub decimals: u8,
    /// Positions with fewer valid calls are left out of the summary (not of the sites sheet).
    pub min_cov: u32,
    /// Wilson 95% interval next to each percent in the summary.
    pub ci: bool,
    /// Length, GC, and CpG statistics of each region in the summary.
    pub region_stats: bool,
    /// `matrix` sheet: percent per position and sample.
    pub matrix: bool,
    /// Charts of the matrix (Excel only).
    pub charts: bool,
    /// `allele` sheet: haplotype 1 against 2.
    pub allele: bool,
    /// `bins` sheet with windows of this many bases; 0 leaves it out.
    pub bins: u32,
    /// Texts that mark case samples for the `compare` sheet; empty leaves it out.
    pub case: Vec<String>,
}

impl Default for Layout {
    fn default() -> Layout {
        Layout {
            format: OutFormat::Xlsx,
            haps: [true; 3],
            depth: true,
            reads: true,
            n_sites: true,
            mean_cov: true,
            mod_pct: true,
            counts: false,
            filtered_pct: true,
            file_path: true,
            sites_sheet: true,
            notes_sheet: true,
            decimals: 2,
            min_cov: 1,
            ci: true,
            region_stats: true,
            matrix: true,
            charts: true,
            allele: true,
            bins: 0,
            case: Vec::new(),
        }
    }
}

impl Layout {
    /// True when any haplotype track (hap1, hap2) is reported, i.e. reads are split by `HP`.
    pub fn phased(&self) -> bool {
        self.haps[1] || self.haps[2]
    }
}

/// What the report needs besides the results.
pub struct ReportInfo<'a> {
    pub job: &'a Job,
    pub layout: Layout,
    pub app_version: &'a str,
}

/// `meth-OCT4-chr6_31180692_31180800.xlsx` for one region (label optional),
/// `meth-<label or regions>-<n>_regions-<yyyymmdd>.xlsx` for several.
pub fn default_file_name(targets: &[Target]) -> String {
    let clean = |s: &str| -> String {
        s.chars()
            .map(|c| {
                if c.is_ascii_alphanumeric() || c == '.' || c == '-' {
                    c
                } else {
                    '_'
                }
            })
            .collect::<String>()
            .trim_matches('_')
            .to_string()
    };
    match targets {
        [t] => {
            let label = clean(&t.label);
            let region = format!("{}_{}_{}", clean(&t.chrom), t.start + 1, t.end);
            if label.is_empty() {
                format!("meth-{region}.xlsx")
            } else {
                format!("meth-{label}-{region}.xlsx")
            }
        }
        _ => {
            let label = clean(&targets.first().map(|t| t.label.clone()).unwrap_or_default());
            let label = if label.is_empty() {
                "regions".to_string()
            } else {
                label
            };
            format!(
                "meth-{label}-{}_regions-{}.xlsx",
                targets.len(),
                now_utc().0.replace('-', "")
            )
        }
    }
}

/// The output path for `name` in `dir` that does not exist yet, with the extension of `format`:
/// `name.xlsx`, else `name-2.xlsx`, `name-3.xlsx`, ... For CSV the returned path is the base;
/// the files are `<stem>.summary.csv`, `<stem>.sites.csv`, and `<stem>.notes.csv`, and a number
/// is added when any of them exists.
pub fn free_path(dir: &Path, name: &str, format: OutFormat) -> PathBuf {
    let stem = name
        .strip_suffix(".xlsx")
        .or_else(|| name.strip_suffix(".csv"))
        .unwrap_or(name);
    let taken = |stem: &str| match format {
        OutFormat::Xlsx => dir.join(format!("{stem}.xlsx")).exists(),
        OutFormat::Csv => SHEETS
            .iter()
            .any(|n| dir.join(format!("{stem}.{n}.csv")).exists()),
    };
    let chosen = if !taken(stem) {
        stem.to_string()
    } else {
        (2..)
            .map(|i| format!("{stem}-{i}"))
            .find(|c| !taken(c))
            .unwrap()
    };
    dir.join(format!("{chosen}.{}", format.ext()))
}

/// Sheet names, in order; also the part of a CSV file name before `.csv`.
const SHEETS: [&str; 3] = ["summary", "sites", "notes"];

/// (`yyyy-mm-dd`, `hh:mm`) in UTC.
fn now_utc() -> (String, String) {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs());
    let days = (secs / 86_400) as i64;
    // Civil date from days since 1970-01-01 (H. Hinnant's algorithm).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    let t = secs % 86_400;
    (
        format!("{y:04}-{m:02}-{d:02}"),
        format!("{:02}:{:02}", t / 3600, (t % 3600) / 60),
    )
}

/// Pooled values over the rows of one code.
pub struct Pooled {
    pub n_sites: u32,
    pub valid: u64,
    pub mean_cov: Option<f64>,
    /// Calls and percentage per modification name, in `names` order.
    pub n_mod: Vec<u64>,
    pub pct: Vec<Option<f64>>,
    pub filtered_pct: Option<f64>,
    /// Valid calls per modification (its own positions), in `names` order.
    pub n_valid: Vec<u64>,
}

/// Pools rows of positions with at least `min_cov` valid calls. Each percentage is taken over
/// the positions of its own modification, so 5mC and 6mA keep separate denominators. Position
/// statistics (`n_sites`, `valid`, `filtered_pct`) count each position once.
pub fn pool(rows: &[Row], names: &[String], min_cov: u32, failed_only: u64) -> Pooled {
    // A position listed under two motifs has two identical rows; keep one.
    let mut seen = HashSet::new();
    let rows: Vec<&Row> = rows
        .iter()
        .filter(|r| r.valid >= min_cov && seen.insert((r.pos, r.strand, r.name.as_str())))
        .collect();
    let mut at = HashSet::new();
    let sites: Vec<&&Row> = rows
        .iter()
        .filter(|r| at.insert((r.pos, r.strand)))
        .collect();
    let valid: u64 = sites.iter().map(|r| r.valid as u64).sum();
    // Positions where every call failed have no row; they count unless a minimum above 1
    // leaves low-coverage positions out.
    let fail: u64 = sites.iter().map(|r| r.n_fail as u64).sum::<u64>()
        + if min_cov <= 1 { failed_only } else { 0 };
    let mut n_mod = Vec::new();
    let mut pct = Vec::new();
    let mut n_valid = Vec::new();
    for name in names {
        let own = rows.iter().filter(|r| &r.name == name);
        let (m, v) = own.fold((0u64, 0u64), |(m, v), r| {
            (m + r.n_mod as u64, v + r.valid as u64)
        });
        n_mod.push(m);
        n_valid.push(v);
        pct.push((v > 0).then(|| 100.0 * m as f64 / v as f64));
    }
    Pooled {
        n_sites: sites.len() as u32,
        valid,
        mean_cov: (!sites.is_empty()).then(|| valid as f64 / sites.len() as f64),
        n_mod,
        pct,
        n_valid,
        filtered_pct: (valid + fail > 0).then(|| 100.0 * fail as f64 / (valid + fail) as f64),
    }
}

fn round_to(v: f64, decimals: u8) -> f64 {
    let f = 10f64.powi(decimals as i32);
    (v * f).round() / f
}

/// Names of the reported modifications, in output order (`5mC`, `5hmC`, or `modC`).
pub fn mod_names(opts: &Options) -> Vec<String> {
    if opts.combine_mods {
        let mut bases: Vec<u8> = opts.mods.iter().map(|m| m.base).collect();
        bases.sort_unstable();
        bases.dedup();
        bases.iter().map(|b| format!("mod{}", *b as char)).collect()
    } else {
        opts.mods.iter().map(|m| m.code.long_name(m.base)).collect()
    }
}

/// `n_cpg` for the CpG motif, else `n_sites`.
fn site_word(opts: &Options) -> &'static str {
    // Without combined strands each strand of a CpG is its own site.
    if opts.combine_strands && opts.motifs.len() == 1 && opts.motifs[0].seq == b"CG" {
        "cpg"
    } else {
        "sites"
    }
}

/// The `modkit pileup` command that gives the same counts for one file, region, and setting.
pub fn modkit_command(job: &Job, phased: bool, t: &Target, contig: &str, mode: usize) -> String {
    let o = &job.opts;
    let mut c = format!(
        "modkit pileup <file> <out> --region {}:{}-{} -r {} --modified-bases {}",
        contig,
        t.start,
        t.end,
        job.reference.display(),
        o.mods
            .iter()
            .map(|m| m.code.long_name(m.base))
            .collect::<Vec<_>>()
            .join(" ")
    );
    match o.motifs.as_slice() {
        [] => {}
        [m] if m.seq == b"CG" && m.offset == 0 => c.push_str(" --cpg"),
        ms => {
            for m in ms {
                c.push_str(&format!(
                    " --motif {} {}",
                    String::from_utf8_lossy(&m.seq),
                    m.offset
                ));
            }
        }
    }
    let flags = [
        (o.combine_strands, " --combine-strands"),
        (o.combine_mods, " --combine-mods"),
        (phased, " --phased"),
        (o.allow_non_primary, " --allow-non-primary"),
        (o.mask, " --mask"),
    ];
    for (on, f) in flags {
        if on {
            c.push_str(f);
        }
    }
    if o.edge_filter != (0, 0) {
        c.push_str(&format!(
            " --edge-filter {},{}",
            o.edge_filter.0, o.edge_filter.1
        ));
    }
    let f = &o.filters[mode];
    match f.threshold {
        BaseThreshold::None => c.push_str(" --no-filtering"),
        BaseThreshold::Fixed(v) => c.push_str(&format!(" --filter-threshold {v}")),
        BaseThreshold::Percentile { p, max } => {
            c.push_str(&format!(" --filter-percentile {p}"));
            if let Some(m) = max {
                c.push_str(&format!(" --max-filter-threshold {m}"));
            }
        }
    }
    for (code, v) in &f.mod_thresholds {
        c.push_str(&format!(" --mod-threshold {code}:{v}"));
    }
    c
}

struct Formats {
    head: Format,
    body: Format,
    wrap: Format,
}

fn formats() -> Formats {
    let base = Format::new().set_font_name("Arial").set_font_size(10);
    Formats {
        head: base
            .clone()
            .set_bold()
            .set_background_color(Color::RGB(0xE6E6E6))
            .set_text_wrap()
            .set_align(FormatAlign::Top),
        wrap: base.clone().set_text_wrap().set_align(FormatAlign::Top),
        body: base,
    }
}

/// A cell value.
enum V {
    S(String),
    N(f64),
    Empty,
}

fn num(v: Option<f64>, decimals: u8) -> V {
    v.map_or(V::Empty, |x| V::N(round_to(x, decimals)))
}

/// Looks of an Excel sheet; a CSV file ignores them.
#[derive(Default)]
struct Look {
    /// Column widths (column, width), applied after the header's defaults.
    widths: Vec<(u16, f64)>,
    freeze_and_filter: bool,
    /// Heat map over (first row, last row, first column, last column), 0 to 100.
    heat: Option<(u32, u32, u16, u16)>,
}

/// A chart of the `matrix` sheet: one series per sample column, over `first_row..=last_row`.
struct ChartSpec {
    title: String,
    first_row: u32,
    last_row: u32,
    /// (sample name, column of the matrix sheet)
    series: Vec<(String, u16)>,
}

/// One sheet being written row by row. Excel and CSV get the same values.
trait Sheet {
    fn header(&mut self, cols: &[String]) -> Result<(), String>;
    fn row(&mut self, vals: &[V]) -> Result<(), String>;
    /// Rows written so far, header included.
    fn rows(&self) -> u32;
    /// Most rows the format holds.
    fn max_rows(&self) -> u32;
    fn done(self: Box<Self>, look: &Look) -> Result<(), String>;
}

trait Book {
    /// `wrap`: wrap text in the body cells (Excel only).
    fn sheet<'s>(&'s mut self, name: &str, wrap: bool) -> Result<Box<dyn Sheet + 's>, String>;
    /// Writes the parts into place; returns the final files.
    fn save(self: Box<Self>) -> Result<Vec<PathBuf>, String>;
    /// Charts of the matrix sheet; only Excel has them.
    fn charts(&mut self, _: &[ChartSpec]) -> Result<(), String> {
        Ok(())
    }
}

fn xe(e: XlsxError) -> String {
    e.to_string()
}

struct XBook {
    wb: Workbook,
    f: Formats,
    path: PathBuf,
}

struct XSheet<'a> {
    ws: &'a mut Worksheet,
    f: &'a Formats,
    r: u32,
    cols: u16,
    wrap: bool,
}

impl Book for XBook {
    fn sheet<'s>(&'s mut self, name: &str, wrap: bool) -> Result<Box<dyn Sheet + 's>, String> {
        let XBook { wb, f, .. } = self;
        let ws = wb.add_worksheet();
        ws.set_name(name).map_err(xe)?;
        Ok(Box::new(XSheet {
            ws,
            f,
            r: 0,
            cols: 0,
            wrap,
        }))
    }

    fn charts(&mut self, specs: &[ChartSpec]) -> Result<(), String> {
        use rust_xlsxwriter::{Chart, ChartLine, ChartType};
        if specs.is_empty() {
            return Ok(());
        }
        // Okabe-Ito colors, then grays, repeated.
        const COLORS: [u32; 10] = [
            0x0072B2, 0xD55E00, 0x009E73, 0xE69F00, 0xCC79A7, 0x56B4E9, 0xF0E442, 0x000000,
            0x7F7F7F, 0xBFBFBF,
        ];
        let ws = self.wb.add_worksheet();
        ws.set_name("charts").map_err(xe)?;
        for (i, c) in specs.iter().enumerate() {
            let mut chart = Chart::new(ChartType::ScatterStraightWithMarkers);
            for (k, (name, col)) in c.series.iter().enumerate() {
                let color = rust_xlsxwriter::Color::RGB(COLORS[k % COLORS.len()]);
                chart
                    .add_series()
                    .set_categories(("matrix", c.first_row, 4, c.last_row, 4))
                    .set_values(("matrix", c.first_row, *col, c.last_row, *col))
                    .set_name(name.as_str())
                    .set_format(ChartLine::new().set_color(color).set_width(1.25))
                    .set_marker(
                        rust_xlsxwriter::ChartMarker::new()
                            .set_type(rust_xlsxwriter::ChartMarkerType::Circle)
                            .set_size(4)
                            .set_format(rust_xlsxwriter::ChartFormat::new().set_solid_fill(
                                rust_xlsxwriter::ChartSolidFill::new().set_color(color),
                            )),
                    );
            }
            chart.title().set_name(&c.title);
            chart.x_axis().set_name("position (1-based)");
            chart
                .y_axis()
                .set_name("% modified")
                .set_min(0)
                .set_max(100);
            chart
                .legend()
                .set_position(rust_xlsxwriter::ChartLegendPosition::Bottom);
            chart.set_width(900).set_height(420);
            ws.insert_chart(i as u32 * 20, 0, &chart).map_err(xe)?;
        }
        Ok(())
    }

    fn save(mut self: Box<Self>) -> Result<Vec<PathBuf>, String> {
        let tmp = self.path.with_extension("xlsx.part");
        self.wb.save(&tmp).map_err(xe)?;
        std::fs::rename(&tmp, &self.path).map_err(|e| {
            let _ = std::fs::remove_file(&tmp);
            format!("Cannot save {}: {e}", self.path.display())
        })?;
        Ok(vec![self.path])
    }
}

impl Sheet for XSheet<'_> {
    fn header(&mut self, cols: &[String]) -> Result<(), String> {
        for (i, h) in cols.iter().enumerate() {
            self.ws
                .write_string_with_format(0, i as u16, h, &self.f.head)
                .map_err(xe)?;
            let w = (h.len() as f64 * 0.8).clamp(10.0, 32.0);
            self.ws.set_column_width(i as u16, w).map_err(xe)?;
        }
        self.cols = cols.len() as u16;
        self.r = 1;
        Ok(())
    }

    fn row(&mut self, vals: &[V]) -> Result<(), String> {
        let f = if self.wrap {
            &self.f.wrap
        } else {
            &self.f.body
        };
        for (c, v) in vals.iter().enumerate() {
            let c = c as u16;
            match v {
                V::S(s) => self.ws.write_string_with_format(self.r, c, s, f),
                V::N(x) => self.ws.write_number_with_format(self.r, c, *x, f),
                V::Empty => self.ws.write_blank(self.r, c, f),
            }
            .map_err(xe)?;
        }
        self.r += 1;
        Ok(())
    }

    fn rows(&self) -> u32 {
        self.r
    }

    fn max_rows(&self) -> u32 {
        MAX_ROWS
    }

    fn done(self: Box<Self>, look: &Look) -> Result<(), String> {
        for &(c, w) in &look.widths {
            self.ws.set_column_width(c, w).map_err(xe)?;
        }
        if let Some((r1, r2, c1, c2)) = look.heat {
            use rust_xlsxwriter::{ConditionalFormat2ColorScale, ConditionalFormatType};
            let scale = ConditionalFormat2ColorScale::new()
                .set_minimum_color(Color::White)
                .set_maximum_color(Color::RGB(0x0072B2))
                .set_minimum(ConditionalFormatType::Number, 0)
                .set_maximum(ConditionalFormatType::Number, 100);
            self.ws
                .add_conditional_format(r1, c1, r2, c2, &scale)
                .map_err(xe)?;
        }
        if look.freeze_and_filter {
            self.ws.set_freeze_panes(1, 1).map_err(xe)?;
            self.ws
                .autofilter(0, 0, self.r.saturating_sub(1).max(1), self.cols - 1)
                .map_err(xe)?;
        }
        Ok(())
    }
}

struct CBook {
    stem: PathBuf,
    /// (temporary file, final file) of every sheet started.
    parts: Vec<(PathBuf, PathBuf)>,
}

struct CSheet {
    out: std::io::BufWriter<std::fs::File>,
    r: u32,
    line: String,
}

impl Book for CBook {
    fn sheet<'s>(&'s mut self, name: &str, _wrap: bool) -> Result<Box<dyn Sheet + 's>, String> {
        let base = self.stem.to_string_lossy().into_owned();
        let fin = PathBuf::from(format!("{base}.{name}.csv"));
        let tmp = PathBuf::from(format!("{base}.{name}.csv.part"));
        let file = std::fs::File::create(&tmp)
            .map_err(|e| format!("Cannot write {}: {e}", tmp.display()))?;
        self.parts.push((tmp, fin));
        Ok(Box::new(CSheet {
            out: std::io::BufWriter::with_capacity(1 << 16, file),
            r: 0,
            line: String::new(),
        }))
    }

    fn save(self: Box<Self>) -> Result<Vec<PathBuf>, String> {
        let mut done = Vec::new();
        for (tmp, fin) in &self.parts {
            if let Err(e) = std::fs::rename(tmp, fin) {
                for (t, _) in &self.parts {
                    let _ = std::fs::remove_file(t);
                }
                for f in &done {
                    let _ = std::fs::remove_file(f);
                }
                return Err(format!("Cannot save {}: {e}", fin.display()));
            }
            done.push(fin.clone());
        }
        Ok(done)
    }
}

/// Appends one CSV field (RFC 4180: quote when it holds a comma, quote, or line break).
fn csv_field(out: &mut String, t: &str) {
    if t.contains([',', '"', '\n', '\r']) {
        out.push('"');
        out.push_str(&t.replace('"', "\"\""));
        out.push('"');
    } else {
        out.push_str(t);
    }
}

impl CSheet {
    fn put_line(&mut self) -> Result<(), String> {
        use std::io::Write;
        self.line.push('\n');
        self.out
            .write_all(self.line.as_bytes())
            .map_err(|e| format!("Cannot write the CSV file: {e}"))?;
        self.line.clear();
        self.r += 1;
        Ok(())
    }
}

impl Sheet for CSheet {
    fn header(&mut self, cols: &[String]) -> Result<(), String> {
        for (i, h) in cols.iter().enumerate() {
            if i > 0 {
                self.line.push(',');
            }
            csv_field(&mut self.line, h);
        }
        self.put_line()
    }

    fn row(&mut self, vals: &[V]) -> Result<(), String> {
        for (i, v) in vals.iter().enumerate() {
            if i > 0 {
                self.line.push(',');
            }
            match v {
                V::S(t) => csv_field(&mut self.line, t),
                // Shortest text that reads back as the same number.
                V::N(x) => self.line.push_str(&x.to_string()),
                V::Empty => {}
            }
        }
        self.put_line()
    }

    fn rows(&self) -> u32 {
        self.r
    }

    fn max_rows(&self) -> u32 {
        u32::MAX
    }

    fn done(mut self: Box<Self>, _: &Look) -> Result<(), String> {
        use std::io::Write;
        self.out
            .flush()
            .map_err(|e| format!("Cannot write the CSV file: {e}"))
    }
}

/// Writes the report to `path` (through temporary files, so a failed write leaves no partial
/// report). Returns the files written: one `.xlsx`, or three `.csv` files.
pub fn write(
    path: &Path,
    info: &ReportInfo,
    results: &[SampleResult],
) -> Result<Vec<PathBuf>, String> {
    let mut book: Box<dyn Book> = match info.layout.format {
        OutFormat::Xlsx => Box::new(XBook {
            wb: Workbook::new(),
            f: formats(),
            path: path.to_path_buf(),
        }),
        OutFormat::Csv => Box::new(CBook {
            stem: path.with_extension(""),
            parts: Vec::new(),
        }),
    };
    if let Err(e) = build(book.as_mut(), info, results) {
        if let Some(parts) = clean_parts(path, info.layout.format) {
            parts.iter().for_each(|p| {
                let _ = std::fs::remove_file(p);
            });
        }
        return Err(e);
    }
    book.save()
}

/// Temporary files a failed write may have left.
fn clean_parts(path: &Path, format: OutFormat) -> Option<Vec<PathBuf>> {
    match format {
        OutFormat::Xlsx => Some(vec![path.with_extension("xlsx.part")]),
        OutFormat::Csv => {
            let base = path.with_extension("").to_string_lossy().into_owned();
            Some(
                SHEETS
                    .iter()
                    .map(|n| PathBuf::from(format!("{base}.{n}.csv.part")))
                    .collect(),
            )
        }
    }
}

fn build(book: &mut dyn Book, info: &ReportInfo, results: &[SampleResult]) -> Result<(), String> {
    let job = info.job;
    let opts = &job.opts;
    let lay = &info.layout;
    let dec = lay.decimals;
    let names = mod_names(opts);
    let word = site_word(opts);
    let haps: Vec<usize> = (0..3).filter(|&h| lay.haps[h]).collect();

    // ---- summary
    let mut ws = book.sheet(SHEETS[0], false)?;
    let mut cols: Vec<String> = vec![
        "sample".into(),
        "region".into(),
        "CHR".into(),
        "START".into(),
        "END".into(),
    ];
    if lay.region_stats {
        cols.extend(["region_length", "gc_pct", "cpg_n", "cpg_oe"].map(String::from));
    }
    if lay.depth {
        cols.push("mean_depth".into());
    }
    if lay.reads {
        cols.push("reads_total".into());
        if lay.phased() {
            cols.extend(["reads_hap1", "reads_hap2", "reads_unphased"].map(String::from));
        }
    }
    let estimated =
        |mi: usize| matches!(opts.filters[mi].threshold, BaseThreshold::Percentile { .. });
    let filtered = |mi: usize| opts.filters[mi].threshold != BaseThreshold::None;
    for (mi, m) in opts.filters.iter().enumerate() {
        if estimated(mi) {
            cols.push(format!("{}_threshold", m.label));
        }
        for &h in &haps {
            let key = format!("{}_{}", HAPS[h], m.label);
            if lay.n_sites {
                cols.push(format!("{key}_n_{word}"));
            }
            if lay.mean_cov {
                cols.push(format!("{key}_mean_{word}_cov"));
            }
            if lay.counts {
                cols.push(format!("{key}_valid_calls"));
                for n in &names {
                    cols.push(format!("{key}_{n}_calls"));
                }
            }
            if lay.mod_pct {
                for n in &names {
                    cols.push(format!("{key}_{n}_pct"));
                }
                if lay.ci {
                    for n in &names {
                        cols.push(format!("{key}_{n}_pct_ci_low"));
                        cols.push(format!("{key}_{n}_pct_ci_high"));
                    }
                }
            }
            if lay.filtered_pct && filtered(mi) {
                cols.push(format!("{key}_filtered_pct"));
            }
        }
    }
    if lay.file_path {
        cols.push("file".into());
    }
    cols.push("note".into());
    ws.header(&cols)?;
    for s in results {
        if let Some(e) = &s.error {
            let mut vals: Vec<V> = (0..cols.len()).map(|_| V::Empty).collect();
            vals[0] = V::S(s.name.clone());
            if lay.file_path {
                vals[cols.len() - 2] = V::S(s.path.display().to_string());
            }
            vals[cols.len() - 1] = V::S(e.clone());
            ws.row(&vals)?;
            continue;
        }
        for t in &s.targets {
            let cov = &t.cov;
            let mut vals: Vec<V> = vec![
                V::S(s.name.clone()),
                V::S(t.target.label.clone()),
                V::S(t.contig.clone()),
                V::N((t.target.start + 1) as f64),
                V::N(t.target.end as f64),
            ];
            if lay.region_stats {
                let c = &t.composition;
                vals.push(V::N(c.length as f64));
                vals.push(num(c.gc_pct, dec));
                vals.push(V::N(c.cpg as f64));
                vals.push(num(c.cpg_oe, dec));
            }
            if lay.depth {
                vals.push(num(Some(cov.mean_depth), dec));
            }
            if lay.reads {
                vals.push(V::N(cov.reads_total as f64));
                if lay.phased() {
                    for n in [cov.reads_hap1, cov.reads_hap2, cov.reads_unphased] {
                        vals.push(V::N(n as f64));
                    }
                }
            }
            for (mi, m) in t.modes.iter().enumerate() {
                if estimated(mi) {
                    let txt = m
                        .thresholds
                        .iter()
                        .map(|(b, v)| format!("{}:{:.4}", *b as char, v.unwrap_or(0.0)))
                        .collect::<Vec<_>>()
                        .join(" ");
                    vals.push(V::S(txt));
                }
                for &h in &haps {
                    let p = pool(&m.rows[h], &names, lay.min_cov, m.failed_only[h]);
                    let empty = p.n_sites == 0;
                    if lay.n_sites {
                        vals.push(V::N(p.n_sites as f64));
                    }
                    if lay.mean_cov {
                        vals.push(num(p.mean_cov, dec));
                    }
                    if lay.counts {
                        vals.push(V::N(p.valid as f64));
                        for &k in &p.n_mod {
                            vals.push(V::N(k as f64));
                        }
                    }
                    if lay.mod_pct {
                        for x in &p.pct {
                            vals.push(num(*x, dec));
                        }
                        if lay.ci {
                            for (k, _) in names.iter().enumerate() {
                                let ci = crate::stats::wilson_95(p.n_mod[k], p.n_valid[k]);
                                vals.push(num(ci.map(|c| c.0), dec));
                                vals.push(num(ci.map(|c| c.1), dec));
                            }
                        }
                    }
                    if lay.filtered_pct && filtered(mi) {
                        vals.push(if empty {
                            V::Empty
                        } else {
                            num(p.filtered_pct, dec)
                        });
                    }
                }
            }
            if lay.file_path {
                vals.push(V::S(s.path.display().to_string()));
            }
            let mut notes = Vec::new();
            if cov.reads_total == 0 {
                notes.push("no reads in the region".to_string());
            }
            if cov.reads_bad_tags > 0 {
                notes.push(format!(
                    "{} reads with unusable MM/ML tags skipped",
                    cov.reads_bad_tags
                ));
            }
            vals.push(V::S(notes.join("; ")));
            ws.row(&vals)?;
        }
    }
    let mut widths = vec![(0, 28.0), ((cols.len() - 1) as u16, 40.0)];
    if lay.file_path {
        widths.push(((cols.len() - 2) as u16, 60.0));
    }
    ws.done(&Look {
        widths,
        freeze_and_filter: true,
        heat: None,
    })?;

    // ---- sites
    let mut truncated = false;
    if lay.sites_sheet {
        let mut ws = book.sheet(SHEETS[1], false)?;
        let cols: Vec<String> = [
            "sample",
            "region",
            "CHR",
            "START",
            "END",
            "haplotype",
            "filter",
            "chrom",
            "position",
            "start_0based",
            "strand",
            "modification",
            "code",
            "motif",
            "valid_cov",
            "percent_modified",
            "n_mod",
            "n_canonical",
            "n_other_mod",
            "n_delete",
            "n_fail",
            "n_diff",
            "n_nocall",
        ]
        .map(String::from)
        .to_vec();
        ws.header(&cols)?;
        'out: for s in results {
            for t in &s.targets {
                for m in &t.modes {
                    for &h in &haps {
                        for row in &m.rows[h] {
                            if ws.rows() >= ws.max_rows() {
                                truncated = true;
                                break 'out;
                            }
                            let vals = [
                                V::S(s.name.clone()),
                                V::S(t.target.label.clone()),
                                V::S(t.contig.clone()),
                                V::N((t.target.start + 1) as f64),
                                V::N(t.target.end as f64),
                                V::S(HAPS[h].into()),
                                V::S(m.label.clone()),
                                V::S(t.contig.clone()),
                                V::N((row.pos + 1) as f64),
                                V::N(row.pos as f64),
                                V::S(row.strand.to_string()),
                                V::S(row.name.clone()),
                                V::S(row.code.clone()),
                                V::S(row.motif.clone().unwrap_or_default()),
                                V::N(row.valid as f64),
                                num(row.percent(), dec),
                                V::N(row.n_mod as f64),
                                V::N(row.n_canonical as f64),
                                V::N(row.n_other as f64),
                                V::N(row.n_delete as f64),
                                V::N(row.n_fail as f64),
                                V::N(row.n_diff as f64),
                                V::N(row.n_nocall as f64),
                            ];
                            ws.row(&vals)?;
                        }
                    }
                }
            }
        }
        ws.done(&Look {
            widths: vec![(0, 28.0)],
            freeze_and_filter: true,
            heat: None,
        })?;
    }

    // ---- extra sheets
    extras::matrix(book, info, results)?;
    extras::allele(book, info, results)?;
    extras::compare(book, info, results)?;
    extras::bins(book, info, results)?;

    // ---- notes
    if !lay.notes_sheet {
        return Ok(());
    }
    let mut ws = book.sheet(SHEETS[2], true)?;
    ws.header(&["Item".to_string(), "Description".to_string()])?;
    let (date, time) = now_utc();
    let mut items: Vec<(String, String)> =
        vec![
        ("Generated".into(), format!("{date} {time} UTC, ModSummarizer {}", info.app_version)),
        ("Reference".into(), job.reference.display().to_string()),
        (
            "Coordinates".into(),
            "region: as typed, 1-based and inclusive (samtools, IGV). sites sheet: position is \
             1-based; start_0based is the bedMethyl start (0-based)."
                .into(),
        ),
        (
            "Modifications".into(),
            opts.mods
                .iter()
                .map(|m| format!("{} ({}:{})", m.code.long_name(m.base), m.base as char, m.code))
                .collect::<Vec<_>>()
                .join(", "),
        ),
        (
            "Motif".into(),
            if opts.motifs.is_empty() {
                "none: every position of the modified base".into()
            } else {
                opts.motifs.iter().map(|m| m.name()).collect::<Vec<_>>().join("; ")
            },
        ),
        ("Strands combined".into(), yes_no(opts.combine_strands)),
        ("Modifications combined".into(), yes_no(opts.combine_mods)),
        (
            "Haplotype tracks".into(),
            haps.iter().map(|&h| HAPS[h]).collect::<Vec<_>>().join(", "),
        ),
        (
            "Summary minimum coverage".into(),
            format!(
                "positions with fewer than {} valid calls are left out of the summary (all \
                 positions stay in the sites sheet)",
                lay.min_cov
            ),
        ),
        ("Non-primary alignments used".into(), yes_no(opts.allow_non_primary)),
        ("Soft-masked reference skipped".into(), yes_no(opts.mask)),
        (
            "Edge filter".into(),
            format!(
                "calls within {} bases of the read start and {} of the read end dropped",
                opts.edge_filter.0, opts.edge_filter.1
            ),
        ),
    ];
    for (mi, m) in opts.filters.iter().enumerate() {
        let what = match m.threshold {
            BaseThreshold::None => {
                "no filtering: every call kept and assigned to its most likely state".into()
            }
            BaseThreshold::Fixed(v) => format!(
                "calls whose most likely state has probability below {v} are counted as fail"
            ),
            BaseThreshold::Percentile { p, max } => format!(
                "threshold estimated per sample and region: the {}th percentile of the \
                 confidence of all calls at the reported positions{}. modkit takes it from a \
                 sample of reads, so on large regions its value can differ slightly.",
                (p * 10_000.0).round() / 100.0,
                max.map_or(String::new(), |m| format!(", at most {m}"))
            ),
        };
        let mods: String = m
            .mod_thresholds
            .iter()
            .map(|(c, v)| format!("; {c} calls need at least {v}"))
            .collect();
        items.push((format!("Filter '{}'", m.label), format!("{what}{mods}")));
        if let Some(t) = results.iter().find_map(|s| s.targets.first()) {
            items.push((
                format!("modkit equivalent '{}'", m.label),
                modkit_command(job, lay.phased(), &t.target, &t.contig, mi),
            ));
        }
    }
    let defs: [(&str, String); 10] = [
        (
            "Columns <haplotype>_<filter>_<metric>",
            "haplotype: combined (all reads), hap1, hap2 \
             (HP tag 1 or 2); filter: one per filter setting"
                .into(),
        ),
        (
            "mean_depth",
            "mean base depth over the region (as samtools depth -a: no unmapped, \
             secondary, QC-fail, or duplicate reads; deletions not counted)"
                .into(),
        ),
        (
            "reads_total / hap1 / hap2 / unphased",
            "primary mapped reads overlapping the region, \
             by HP tag"
                .into(),
        ),
        (
            if word == "cpg" { "n_cpg" } else { "n_sites" },
            "positions with at least one valid call".into(),
        ),
        (
            if word == "cpg" {
                "mean_cpg_cov"
            } else {
                "mean_sites_cov"
            },
            "mean valid calls per \
             position (strands summed when combined)"
                .into(),
        ),
        (
            "<modification>_pct",
            "sum of calls of this modification / sum of valid calls over the \
             positions of its base, x 100; _calls columns give calls per modification and all \
             valid calls"
                .into(),
        ),
        (
            "filtered_pct",
            "calls that failed the threshold / all calls, x 100".into(),
        ),
        (
            "sites: n_* columns",
            "as in modkit bedMethyl: valid_cov = n_mod + n_canonical + \
             n_other_mod; n_fail below threshold; n_diff other base; n_delete deletion; n_nocall \
             right base without a call"
                .into(),
        ),
        (
            "Region edges",
            "a strand counts only where its own position is inside the region, \
             so a CpG cut by the region edge keeps only the strand inside (as modkit)"
                .into(),
        ),
        (
            "Caveat",
            "hap1/hap2 labels are arbitrary per phase block and are not parent of \
             origin; empty cells mean no reads or no valid calls"
                .into(),
        ),
    ];
    items.extend(defs.into_iter().map(|(a, b)| (a.to_string(), b)));
    items.extend(extras::notes(info));
    if truncated {
        items.push((
            "Warning".into(),
            "the sites sheet reached Excel's row limit and was cut; use fewer samples, regions, \
             or filter settings per file"
                .into(),
        ));
    }
    for (a, b) in &items {
        ws.row(&[V::S(a.clone()), V::S(b.clone())])?;
    }
    ws.done(&Look {
        widths: vec![(0, 40.0), (1, 110.0)],
        freeze_and_filter: false,
        heat: None,
    })
}

fn yes_no(b: bool) -> String {
    if b { "yes" } else { "no" }.into()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::region::parse_targets;

    #[test]
    fn file_names() {
        let one = parse_targets("OCT4 chr6:31,180,692-31,180,800").unwrap();
        assert_eq!(
            default_file_name(&one),
            "meth-OCT4-chr6_31180692_31180800.xlsx"
        );
        let bare = parse_targets("6:100-200").unwrap();
        assert_eq!(default_file_name(&bare), "meth-6_100_200.xlsx");
        let two = parse_targets("chr1:1-2\nchr2:3-4").unwrap();
        assert!(default_file_name(&two).starts_with("meth-regions-2_regions-20"));
    }

    #[test]
    fn pooled_denominators_per_modification() {
        let row = |pos, name: &str, valid, n_mod| Row {
            pos,
            strand: '+',
            code: "x".into(),
            name: name.into(),
            motif: None,
            valid,
            n_mod,
            n_canonical: valid - n_mod,
            n_other: 0,
            n_delete: 0,
            n_fail: 1,
            n_diff: 0,
            n_nocall: 0,
        };
        let rows = [
            row(1, "5mC", 10, 5),
            row(2, "6mA", 40, 4),
            row(2, "6mA", 40, 4),
        ];
        let names = ["5mC".to_string(), "6mA".to_string()];
        let p = pool(&rows, &names, 1, 6);
        assert_eq!(p.filtered_pct, Some(100.0 * 8.0 / 58.0));
        assert_eq!(p.pct, vec![Some(50.0), Some(10.0)]);
        assert_eq!((p.n_sites, p.valid), (2, 50));
        assert_eq!(pool(&rows, &names, 20, 6).pct, vec![None, Some(10.0)]);
    }

    #[test]
    fn utc_date_format() {
        let (d, t) = now_utc();
        assert_eq!((d.len(), t.len()), (10, 5));
    }
}
