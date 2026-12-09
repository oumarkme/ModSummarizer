// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Parsing of the MM and ML base-modification tags (SAM optional fields specification,
//! section 1.7) into per-read calls.
//!
//! Positions in MM count bases of the read as it came off the sequencer. For a read mapped to
//! the reverse strand, SEQ holds the reverse complement, so the n-th C of the original read is
//! a G counted from the end of SEQ. All positions returned here are SEQ indices (0-based, in
//! the stored orientation) so they can be matched directly while walking the CIGAR.

use std::fmt;

/// A modification code: a single letter (`m`, `h`, `a`, ...) or a ChEBI number.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ModCode {
    Char(u8),
    Chebi(u32),
}

impl ModCode {
    /// Parses a code as written in MM (`m`) or by the user (`5mC`, `C:m`, `m`, `17596`).
    pub fn parse(text: &str) -> Option<(Option<u8>, ModCode)> {
        let t = text.trim();
        let named = [
            ("5mC", b'C', b'm'),
            ("5hmC", b'C', b'h'),
            ("5fC", b'C', b'f'),
            ("5caC", b'C', b'c'),
            ("6mA", b'A', b'a'),
            ("m6A", b'A', b'a'),
            ("5hmU", b'T', b'g'),
            ("5fU", b'T', b'e'),
            ("5caU", b'T', b'b'),
            ("8oxoG", b'G', b'o'),
        ];
        if let Some(&(_, base, code)) = named.iter().find(|(n, _, _)| n.eq_ignore_ascii_case(t)) {
            return Some((Some(base), ModCode::Char(code)));
        }
        if t.eq_ignore_ascii_case("4mC") {
            return Some((Some(b'C'), ModCode::Chebi(21839)));
        }
        if t.eq_ignore_ascii_case("inosine") {
            return Some((Some(b'A'), ModCode::Chebi(17596)));
        }
        let (base, code) = match t.split_once(':') {
            Some((b, c)) if b.len() == 1 => (Some(b.as_bytes()[0].to_ascii_uppercase()), c),
            Some(_) => return None,
            None => (None, t),
        };
        if let Ok(n) = code.parse::<u32>() {
            return Some((base, ModCode::Chebi(n)));
        }
        if code.len() == 1 && code.as_bytes()[0].is_ascii_alphabetic() {
            return Some((base, ModCode::Char(code.as_bytes()[0])));
        }
        None
    }

    /// Common name for reports (`5mC`), or the code itself when it has none.
    pub fn long_name(&self, base: u8) -> String {
        let name = match (base, self) {
            (b'C', ModCode::Char(b'm')) => "5mC",
            (b'C', ModCode::Char(b'h')) => "5hmC",
            (b'C', ModCode::Char(b'f')) => "5fC",
            (b'C', ModCode::Char(b'c')) => "5caC",
            (b'C', ModCode::Chebi(21839)) => "4mC",
            (b'A', ModCode::Char(b'a')) => "6mA",
            (b'A', ModCode::Chebi(17596)) => "inosine",
            (b'T', ModCode::Char(b'g')) => "5hmU",
            (b'T', ModCode::Char(b'e')) => "5fU",
            (b'T', ModCode::Char(b'b')) => "5caU",
            (b'G', ModCode::Char(b'o')) => "8oxoG",
            _ => return format!("{}:{}", base as char, self),
        };
        name.to_string()
    }
}

impl fmt::Display for ModCode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ModCode::Char(c) => write!(f, "{}", *c as char),
            ModCode::Chebi(n) => write!(f, "{n}"),
        }
    }
}

/// Calls for one canonical base of one read.
#[derive(Debug, Default)]
pub struct BaseCalls {
    /// Canonical base in the original read orientation (`C` for 5mC).
    pub base: u8,
    /// Codes in the order of the columns of `ml`.
    pub codes: Vec<ModCode>,
    /// True when every MM group for this base uses the `.` mode (or no mode): a base without a
    /// listed call is then known to be canonical. With `?`, such a base has no call.
    pub implicit: bool,
    /// SEQ indices with a call, ascending.
    pub seq_idx: Vec<u32>,
    /// ML values, `codes.len()` per call; a code a group did not list at that position is 0.
    pub ml: Vec<u8>,
}

/// Why the tags of a read were not used.
#[derive(Debug, PartialEq, Eq)]
pub enum TagError {
    Malformed,
    /// MM lists more bases than the read has (often a hard-clipped or trimmed SEQ).
    TooFewBases,
    /// ML has fewer or more values than MM lists.
    MlLength,
    /// MN differs from the SEQ length: SEQ was changed after the calls were made.
    MnMismatch,
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'U' => b'A',
        _ => b'N',
    }
}

/// One listed call before merging: original position, code column, ML value.
type Entry = (u32, u8, u8);

/// Parses MM and ML for the canonical bases in `wanted` (uppercase).
///
/// `seq` is SEQ as stored (uppercase), `reverse` is the 0x10 flag, `mn` is the MN tag value if
/// present. Groups on the opposite strand (`C-m`, duplex calls) are skipped.
pub fn parse(
    mm: &[u8],
    ml: &[u8],
    seq: &[u8],
    reverse: bool,
    mn: Option<usize>,
    wanted: &[u8],
) -> Result<Vec<BaseCalls>, TagError> {
    if mn.is_some_and(|n| n != seq.len()) {
        return Err(TagError::MnMismatch);
    }
    let len = seq.len();
    // Base of the original read at original position i.
    let orig = |i: usize| -> u8 {
        if reverse {
            complement(seq[len - 1 - i].to_ascii_uppercase())
        } else {
            seq[i].to_ascii_uppercase()
        }
    };
    // (base, codes, implicit, entries (orig_pos, code column, ml))
    let mut out: Vec<(BaseCalls, Vec<Entry>)> = Vec::new();
    let mut ml_at = 0usize;
    for group in mm.split(|&c| c == b';') {
        let group = trim(group);
        if group.is_empty() {
            continue;
        }
        let mut fields = group.split(|&c| c == b',');
        let head = fields.next().ok_or(TagError::Malformed)?;
        if head.len() < 3 {
            return Err(TagError::Malformed);
        }
        let base = head[0].to_ascii_uppercase();
        let strand = head[1];
        if strand != b'+' && strand != b'-' {
            return Err(TagError::Malformed);
        }
        let mut code_part = &head[2..];
        let mut implicit = true;
        if let Some(&last) = code_part.last() {
            if last == b'?' || last == b'.' {
                implicit = last == b'.';
                code_part = &code_part[..code_part.len() - 1];
            }
        }
        let codes = parse_codes(code_part)?;
        let deltas: Vec<usize> = fields
            .map(|f| {
                std::str::from_utf8(trim(f))
                    .ok()
                    .and_then(|s| s.parse().ok())
                    .ok_or(TagError::Malformed)
            })
            .collect::<Result<_, _>>()?;
        let n_ml = deltas.len() * codes.len();
        if ml_at + n_ml > ml.len() {
            return Err(TagError::MlLength);
        }
        let group_ml = &ml[ml_at..ml_at + n_ml];
        ml_at += n_ml;
        if strand == b'-' || !wanted.contains(&base) {
            continue;
        }
        let slot = match out.iter().position(|(b, _)| b.base == base) {
            Some(i) => i,
            None => {
                out.push((
                    BaseCalls {
                        base,
                        implicit: true,
                        ..Default::default()
                    },
                    Vec::new(),
                ));
                out.len() - 1
            }
        };
        let (calls, entries) = &mut out[slot];
        calls.implicit &= implicit;
        let cols: Vec<u8> = codes
            .iter()
            .map(|c| match calls.codes.iter().position(|x| x == c) {
                Some(i) => i as u8,
                None => {
                    calls.codes.push(c.clone());
                    (calls.codes.len() - 1) as u8
                }
            })
            .collect();
        let mut pos = 0usize; // next original position to examine
        for (k, &skip) in deltas.iter().enumerate() {
            let mut left = skip;
            loop {
                if pos >= len {
                    return Err(TagError::TooFewBases);
                }
                let b = orig(pos);
                pos += 1;
                if base == b'N' || b == base {
                    if left == 0 {
                        break;
                    }
                    left -= 1;
                }
            }
            for (j, &col) in cols.iter().enumerate() {
                entries.push(((pos - 1) as u32, col, group_ml[k * codes.len() + j]));
            }
        }
    }
    if ml_at != ml.len() {
        return Err(TagError::MlLength);
    }
    Ok(out
        .into_iter()
        .map(|(mut calls, mut entries)| {
            let width = calls.codes.len();
            entries.sort_unstable_by_key(|e| (e.0, e.1));
            let mut last = u32::MAX;
            for (p, col, v) in entries {
                if p != last {
                    calls.seq_idx.push(p);
                    calls.ml.extend(std::iter::repeat_n(0, width));
                    last = p;
                }
                let at = calls.ml.len() - width + col as usize;
                calls.ml[at] = v;
            }
            if reverse {
                // Original position i is SEQ index len-1-i; reverse to keep SEQ order ascending.
                let n = calls.seq_idx.len();
                for p in calls.seq_idx.iter_mut() {
                    *p = (len - 1) as u32 - *p;
                }
                calls.seq_idx.reverse();
                let mut flipped = Vec::with_capacity(calls.ml.len());
                for i in (0..n).rev() {
                    flipped.extend_from_slice(&calls.ml[i * width..(i + 1) * width]);
                }
                calls.ml = flipped;
            }
            calls
        })
        .collect())
}

fn trim(s: &[u8]) -> &[u8] {
    let start = s
        .iter()
        .position(|c| !c.is_ascii_whitespace())
        .unwrap_or(s.len());
    let end = s
        .iter()
        .rposition(|c| !c.is_ascii_whitespace())
        .map_or(start, |e| e + 1);
    &s[start..end]
}

fn parse_codes(part: &[u8]) -> Result<Vec<ModCode>, TagError> {
    if part.is_empty() {
        return Err(TagError::Malformed);
    }
    if part.iter().all(u8::is_ascii_digit) {
        let n = std::str::from_utf8(part)
            .ok()
            .and_then(|s| s.parse().ok())
            .ok_or(TagError::Malformed)?;
        return Ok(vec![ModCode::Chebi(n)]);
    }
    if part.iter().all(u8::is_ascii_alphabetic) {
        return Ok(part.iter().map(|&c| ModCode::Char(c)).collect());
    }
    Err(TagError::Malformed)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_two_groups_merge_by_position() {
        // Original read ACGCCG: Cs at 1, 3, 4. C+h? lists the 1st and 3rd C; C+m? the same.
        let calls = parse(
            b"C+h?,0,1;C+m?,0,1;",
            &[10, 20, 200, 30],
            b"ACGCCG",
            false,
            Some(6),
            b"C",
        )
        .unwrap();
        assert_eq!(calls.len(), 1);
        let c = &calls[0];
        assert_eq!(c.codes, vec![ModCode::Char(b'h'), ModCode::Char(b'm')]);
        assert!(!c.implicit);
        assert_eq!(c.seq_idx, vec![1, 4]);
        assert_eq!(c.ml, vec![10, 200, 20, 30]);
    }

    #[test]
    fn reverse_read_positions_are_seq_indices() {
        // SEQ CGGA reverse-complements to TCCG: Cs at original 1 and 2 = SEQ 2 and 1.
        let calls = parse(b"C+m.,1;", &[77], b"CGGA", true, None, b"C").unwrap();
        assert_eq!(calls[0].seq_idx, vec![1]);
        assert!(calls[0].implicit);
    }

    #[test]
    fn errors() {
        assert_eq!(
            parse(b"C+m?,5;", &[1], b"ACG", false, None, b"C").unwrap_err(),
            TagError::TooFewBases
        );
        assert_eq!(
            parse(b"C+m?,0;", &[1, 2], b"ACG", false, None, b"C").unwrap_err(),
            TagError::MlLength
        );
        assert_eq!(
            parse(b"C+m?,0;", &[1], b"ACG", false, Some(9), b"C").unwrap_err(),
            TagError::MnMismatch
        );
    }

    #[test]
    fn code_names() {
        assert_eq!(
            ModCode::parse("5hmC"),
            Some((Some(b'C'), ModCode::Char(b'h')))
        );
        assert_eq!(
            ModCode::parse("C:m"),
            Some((Some(b'C'), ModCode::Char(b'm')))
        );
        assert_eq!(
            ModCode::parse("A:17596"),
            Some((Some(b'A'), ModCode::Chebi(17596)))
        );
        assert_eq!(ModCode::Char(b'm').long_name(b'C'), "5mC");
    }
}
