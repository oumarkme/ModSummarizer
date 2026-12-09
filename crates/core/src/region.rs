// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Target regions typed by the user.
//!
//! Accepted per line: `chr6:31180692-31180800`, `6:31180692-31180800`,
//! `chr6:31,180,692-31,180,800`, an optional label before or after (`OCT4 chr6:...`), and a single
//! position (`chr6:31180700`). Coordinates are 1-based and inclusive (samtools, IGV, UCSC
//! browser); internally regions are 0-based half-open.

/// One target region, 0-based half-open `[start, end)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Target {
    pub label: String,
    /// Chromosome as typed; see [`resolve_contig`] for the name in the file.
    pub chrom: String,
    pub start: u64,
    pub end: u64,
}

impl Target {
    /// The region as typed back to the user: 1-based inclusive, with thousands separators off.
    /// The region as typed back to the user: 1-based inclusive, with thousands separators off.
    /// The name for the region column: the label, or the coordinates when there is none.
    pub fn name(&self) -> String {
        if self.label.is_empty() {
            self.display()
        } else {
            self.label.clone()
        }
    }

    pub fn display(&self) -> String {
        format!("{}:{}-{}", self.chrom, self.start + 1, self.end)
    }
}

/// Parses one target per non-empty line. Errors name the line.
pub fn parse_targets(text: &str) -> Result<Vec<Target>, String> {
    let mut out = Vec::new();
    for (i, line) in text.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        out.push(parse_line(line).map_err(|e| format!("Line {}: {e}", i + 1))?);
    }
    if out.is_empty() {
        return Err("Type at least one region, for example chr6:31180692-31180800.".into());
    }
    Ok(out)
}

fn parse_line(line: &str) -> Result<Target, String> {
    let words: Vec<&str> = line.split_whitespace().collect();
    let at = words
        .iter()
        .position(|w| w.contains(':'))
        .ok_or_else(|| format!("'{line}' has no region; use chrom:start-end"))?;
    let label = words
        .iter()
        .enumerate()
        .filter(|&(i, _)| i != at)
        .map(|(_, w)| *w)
        .collect::<Vec<_>>()
        .join(" ");
    let region = words[at];
    let (chrom, range) = region.rsplit_once(':').unwrap();
    if chrom.is_empty() {
        return Err(format!("'{region}' has no chromosome"));
    }
    let num = |s: &str| -> Result<u64, String> {
        let digits: String = s.chars().filter(|c| *c != ',' && *c != '_').collect();
        digits
            .parse::<u64>()
            .map_err(|_| format!("'{s}' in '{region}' is not a position"))
    };
    // Accept the hyphen and the en dash some browsers and documents produce.
    let range = range.replace('\u{2013}', "-");
    let (start, end) = match range.split_once('-') {
        Some((a, b)) => (num(a)?, num(b)?),
        None => {
            let p = num(&range)?;
            (p, p)
        }
    };
    if start == 0 {
        return Err(format!("'{region}': positions start at 1"));
    }
    if end < start {
        return Err(format!("'{region}': the end is before the start"));
    }
    Ok(Target {
        label,
        chrom: chrom.to_string(),
        start: start - 1,
        end,
    })
}

/// Finds the contig name used in a file for a typed chromosome: exact, then with or without
/// the `chr` prefix, then `M` and `MT` as the same mitochondrial contig.
pub fn resolve_contig<'a>(
    typed: &str,
    names: impl Iterator<Item = &'a str> + Clone,
) -> Option<&'a str> {
    let bare = typed.strip_prefix("chr").unwrap_or(typed);
    let mut wanted = vec![typed.to_string(), bare.to_string(), format!("chr{bare}")];
    if bare == "M" || bare == "MT" {
        wanted.extend(["chrM", "MT", "M", "chrMT"].map(String::from));
    }
    wanted
        .iter()
        .find_map(|w| names.clone().find(|n| n == w))
        .or_else(|| {
            let lower = typed.to_ascii_lowercase();
            names.clone().find(|n| n.to_ascii_lowercase() == lower)
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn formats() {
        let t = parse_targets(
            "chr6:31180692-31180800\n6:31180692-31180800\n\
             chr6:31,180,692-31,180,800 OCT4\nOCT4 chr6:31180700",
        )
        .unwrap();
        assert_eq!(
            t[0],
            Target {
                label: String::new(),
                chrom: "chr6".into(),
                start: 31180691,
                end: 31180800
            }
        );
        assert_eq!((t[1].chrom.as_str(), t[1].start), ("6", 31180691));
        assert_eq!(
            (t[2].label.as_str(), t[2].start, t[2].end),
            ("OCT4", 31180691, 31180800)
        );
        assert_eq!(
            (t[3].label.as_str(), t[3].start, t[3].end),
            ("OCT4", 31180699, 31180700)
        );
        assert_eq!(t[0].display(), "chr6:31180692-31180800");
    }

    #[test]
    fn bad_input() {
        assert!(parse_targets("").is_err());
        assert!(parse_targets("OCT4").unwrap_err().contains("no region"));
        assert!(parse_targets("chr6:200-100")
            .unwrap_err()
            .contains("before"));
        assert!(parse_targets("chr6:0-100").is_err());
    }

    #[test]
    fn contig_names() {
        let names = ["chr1", "chr6", "chrM"];
        assert_eq!(resolve_contig("6", names.iter().copied()), Some("chr6"));
        assert_eq!(resolve_contig("chr6", ["6"].iter().copied()), Some("6"));
        assert_eq!(resolve_contig("MT", names.iter().copied()), Some("chrM"));
        assert_eq!(resolve_contig("7", names.iter().copied()), None);
    }
}
