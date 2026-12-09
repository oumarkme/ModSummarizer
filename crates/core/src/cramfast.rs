// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Faster CRAM reading: skip what the tally never uses.
//!
//! Decompressing the block of quality scores is the largest cost of reading a CRAM, and this
//! app does not use quality scores. A CRAM container stores each data series in its own block, so
//! the block of quality scores can be replaced by a raw block of zeros of the same decoded size
//! before the container goes to the normal decoder. The decoder then reads zeros as quality
//! scores and everything else is decoded as usual.
//!
//! The replacement is made only when the compression header shows that the quality scores are
//! one external block that nothing else reads. Any doubt (an unexpected layout, a compressed
//! compression header, a parse error) leaves the container as it is.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};

/// Length in bytes of an ITF8 number that starts with `b0`.
fn itf8_len(b0: u8) -> usize {
    match b0 {
        0..=0x7f => 1,
        0x80..=0xbf => 2,
        0xc0..=0xdf => 3,
        0xe0..=0xef => 4,
        _ => 5,
    }
}

/// Length in bytes of an LTF8 number that starts with `b0`.
fn ltf8_len(b0: u8) -> usize {
    (b0.leading_ones() as usize + 1).min(9)
}

/// Reads an ITF8 number; returns it and its length.
fn itf8(s: &[u8]) -> Option<(i32, usize)> {
    let b = |i: usize| s.get(i).map(|&x| x as i32);
    let n = itf8_len(*s.first()?);
    let v = match n {
        1 => b(0)?,
        2 => ((b(0)? & 0x3f) << 8) | b(1)?,
        3 => ((b(0)? & 0x1f) << 16) | (b(1)? << 8) | b(2)?,
        4 => ((b(0)? & 0x0f) << 24) | (b(1)? << 16) | (b(2)? << 8) | b(3)?,
        _ => ((b(0)? & 0x0f) << 28) | (b(1)? << 20) | (b(2)? << 12) | (b(3)? << 4) | (b(4)? & 0x0f),
    };
    Some((v, n))
}

fn put_itf8(out: &mut Vec<u8>, v: i32) {
    let v = v as u32;
    if v < 0x80 {
        out.push(v as u8);
    } else if v < 0x4000 {
        out.extend([(0x80 | (v >> 8)) as u8, v as u8]);
    } else if v < 0x20_0000 {
        out.extend([(0xc0 | (v >> 16)) as u8, (v >> 8) as u8, v as u8]);
    } else if v < 0x1000_0000 {
        out.extend([
            (0xe0 | (v >> 24)) as u8,
            (v >> 16) as u8,
            (v >> 8) as u8,
            v as u8,
        ]);
    } else {
        out.extend([
            (0xf0 | (v >> 28)) as u8,
            (v >> 20) as u8,
            (v >> 12) as u8,
            (v >> 4) as u8,
            (v & 0x0f) as u8,
        ]);
    }
}

fn crc32(b: &[u8]) -> u32 {
    let mut c = flate2::Crc::new();
    c.update(b);
    c.sum()
}

/// Reads the whole container that starts at `offset`: its header and its data.
pub fn read_raw_container(file: &mut File, offset: u64) -> io::Result<Vec<u8>> {
    let bad = || io::Error::new(io::ErrorKind::InvalidData, "invalid CRAM container header");
    // The header grows with the number of slices (one landmark each): read more until it fits.
    let mut want = 256usize;
    let (head, header_len) = loop {
        file.seek(SeekFrom::Start(offset))?;
        let mut head = vec![0u8; want];
        let got = read_up_to(file, &mut head)?;
        head.truncate(got);
        match container_header_len(&head) {
            Some(n) => break (head, n),
            None if got == want && want < (1 << 20) => want *= 8,
            None => return Err(bad()),
        }
    };
    // The header CRC is checked before its length field is trusted for an allocation.
    let stored = u32::from_le_bytes(head[header_len - 4..header_len].try_into().unwrap());
    if crc32(&head[..header_len - 4]) != stored {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CRAM container header checksum mismatch",
        ));
    }
    let len = i32::from_le_bytes(head[..4].try_into().unwrap());
    let len = usize::try_from(len).map_err(|_| bad())?;
    file.seek(SeekFrom::Start(offset))?;
    let mut raw = vec![0u8; header_len + len];
    file.read_exact(&mut raw)?;
    Ok(raw)
}

fn read_up_to(f: &mut File, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

/// Parsed container header: byte ranges of the fields, the landmarks, and the header size.
struct Header {
    /// Bytes after the length field up to the landmarks: reference id ... number of blocks.
    fields: Vec<u8>,
    landmarks: Vec<usize>,
    /// Size of the whole header including the length field and the CRC.
    size: usize,
    /// Size of the data that follows.
    len: usize,
}

fn parse_header(raw: &[u8]) -> Option<Header> {
    let len = usize::try_from(i32::from_le_bytes(raw.get(..4)?.try_into().ok()?)).ok()?;
    let mut p = 4;
    let start = p;
    for _ in 0..4 {
        p += itf8_len(*raw.get(p)?);
    }
    for _ in 0..2 {
        p += ltf8_len(*raw.get(p)?);
    }
    p += itf8_len(*raw.get(p)?);
    let fields = raw.get(start..p)?.to_vec();
    let (n, k) = itf8(raw.get(p..)?)?;
    p += k;
    let mut landmarks = Vec::new();
    for _ in 0..n {
        let (v, k) = itf8(raw.get(p..)?)?;
        p += k;
        landmarks.push(usize::try_from(v).ok()?);
    }
    p += 4;
    (p + len <= raw.len()).then_some(Header {
        fields,
        landmarks,
        size: p,
        len,
    })
}

fn container_header_len(head: &[u8]) -> Option<usize> {
    let mut p = 4;
    head.get(..4)?;
    for _ in 0..4 {
        p += itf8_len(*head.get(p)?);
    }
    for _ in 0..2 {
        p += ltf8_len(*head.get(p)?);
    }
    p += itf8_len(*head.get(p)?);
    let (n, k) = itf8(head.get(p..)?)?;
    p += k;
    for _ in 0..n {
        let (_, k) = itf8(head.get(p..)?)?;
        p += k;
    }
    Some(p + 4)
}

/// One block of a container.
struct Block<'a> {
    method: u8,
    ctype: u8,
    id: i32,
    raw_size: i32,
    /// The whole block as stored, CRC included.
    bytes: &'a [u8],
    data: &'a [u8],
}

fn parse_block(src: &[u8]) -> Option<Block<'_>> {
    let method = *src.first()?;
    let ctype = *src.get(1)?;
    let mut p = 2;
    let (id, k) = itf8(src.get(p..)?)?;
    p += k;
    let (csize, k) = itf8(src.get(p..)?)?;
    p += k;
    let (raw_size, k) = itf8(src.get(p..)?)?;
    p += k;
    let csize = usize::try_from(csize).ok()?;
    let data = src.get(p..p.checked_add(csize)?)?;
    let end = p + csize + 4;
    let bytes = src.get(..end)?;
    Some(Block {
        method,
        ctype,
        id,
        raw_size,
        bytes,
        data,
    })
}

/// External block ids a data series encoding reads. `None` when the codec is not understood.
fn encoding_refs(codec: i32, params: &[u8], out: &mut Vec<i32>) -> Option<()> {
    match codec {
        // null, golomb, huffman, beta, subexponential, golomb-rice, gamma: no external block
        0 | 2 | 3 | 6 | 7 | 8 | 9 => Some(()),
        1 => {
            out.push(itf8(params)?.0);
            Some(())
        }
        // byte array stop: stop byte, then the external block
        5 => {
            out.push(itf8(params.get(1..)?)?.0);
            Some(())
        }
        // byte array length: a length encoding, then a value encoding
        4 => {
            let mut p = 0;
            for _ in 0..2 {
                let (c, k) = itf8(params.get(p..)?)?;
                p += k;
                let (n, k) = itf8(params.get(p..)?)?;
                p += k;
                let n = usize::try_from(n).ok()?;
                encoding_refs(c, params.get(p..p.checked_add(n)?)?, out)?;
                p += n;
            }
            Some(())
        }
        _ => None,
    }
}

/// The id of the external block that holds the quality scores, if it is read by that series
/// alone. `data` is the decoded data of the compression header block.
fn quality_block_id(data: &[u8]) -> Option<i32> {
    let mut p = 0;
    // preservation map: skip by its size
    let (size, k) = itf8(data.get(p..)?)?;
    p += k + usize::try_from(size).ok()?;
    // data series encodings: size, count, then key (2 bytes) and encoding
    let (_, k) = itf8(data.get(p..)?)?;
    p += k;
    let (n, k) = itf8(data.get(p..)?)?;
    p += k;
    let mut refs = Vec::new();
    let mut qs = None;
    for _ in 0..n {
        let key = data.get(p..p + 2)?;
        p += 2;
        let (codec, k) = itf8(data.get(p..)?)?;
        p += k;
        let (plen, k) = itf8(data.get(p..)?)?;
        p += k;
        let params = data.get(p..p.checked_add(usize::try_from(plen).ok()?)?)?;
        p += params.len();
        if key == b"QS" {
            if codec != 1 {
                return None;
            }
            qs = Some(itf8(params)?.0);
        }
        encoding_refs(codec, params, &mut refs)?;
    }
    // tag encodings: size, count, then key (an ITF8) and encoding
    let (_, k) = itf8(data.get(p..)?)?;
    p += k;
    let (n, k) = itf8(data.get(p..)?)?;
    p += k;
    for _ in 0..n {
        let (_, k) = itf8(data.get(p..)?)?;
        p += k;
        let (codec, k) = itf8(data.get(p..)?)?;
        p += k;
        let (plen, k) = itf8(data.get(p..)?)?;
        p += k;
        let params = data.get(p..p.checked_add(usize::try_from(plen).ok()?)?)?;
        p += params.len();
        encoding_refs(codec, params, &mut refs)?;
    }
    let id = qs?;
    (refs.iter().filter(|&&r| r == id).count() == 1).then_some(id)
}

/// Returns the container with its quality-score block replaced by zeros, or `None` when the
/// container should be used as it is.
pub fn without_quality_scores(raw: &[u8]) -> Option<Vec<u8>> {
    let h = parse_header(raw)?;
    let data = raw.get(h.size..h.size + h.len)?;
    let first = *h.landmarks.first()?;
    // The compression header is the first block; it must be stored raw to be read here.
    let ch = parse_block(data.get(..first)?)?;
    if ch.ctype != 1 || ch.method != 0 {
        return None;
    }
    let qs = quality_block_id(ch.data)?;
    let mut out: Vec<u8> = Vec::with_capacity(data.len());
    let mut landmarks = Vec::with_capacity(h.landmarks.len());
    let mut bounds = h.landmarks.clone();
    bounds.push(data.len());
    out.extend_from_slice(data.get(..first)?);
    let mut replaced = false;
    for w in bounds.windows(2) {
        landmarks.push(out.len());
        let mut at = w[0];
        while at < w[1] {
            let b = parse_block(data.get(at..w[1])?)?;
            at += b.bytes.len();
            // A block this large is left alone: it is not worth the memory, and it is suspect.
            if b.ctype == 4
                && b.id == qs
                && b.method != 0
                && b.raw_size > 0
                && b.raw_size < (1 << 28)
            {
                let mut blk = vec![0u8, b.ctype];
                put_itf8(&mut blk, b.id);
                put_itf8(&mut blk, b.raw_size);
                put_itf8(&mut blk, b.raw_size);
                blk.resize(blk.len() + b.raw_size as usize, 0);
                let c = crc32(&blk);
                blk.extend(c.to_le_bytes());
                out.extend(blk);
                replaced = true;
            } else {
                out.extend_from_slice(b.bytes);
            }
        }
    }
    if !replaced {
        return None;
    }
    let mut head = Vec::new();
    head.extend(i32::try_from(out.len()).ok()?.to_le_bytes());
    head.extend_from_slice(&h.fields);
    put_itf8(&mut head, i32::try_from(landmarks.len()).ok()?);
    for l in landmarks {
        put_itf8(&mut head, i32::try_from(l).ok()?);
    }
    let c = crc32(&head);
    head.extend(c.to_le_bytes());
    head.extend(out);
    Some(head)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_round_trip() {
        for v in [
            0,
            1,
            127,
            128,
            16_383,
            16_384,
            2_097_151,
            2_097_152,
            268_435_455,
            268_435_456,
            i32::MAX,
        ] {
            let mut b = Vec::new();
            put_itf8(&mut b, v);
            assert_eq!(b.len(), itf8_len(b[0]), "{v}");
            assert_eq!(itf8(&b), Some((v, b.len())), "{v}");
        }
    }

    #[test]
    fn short_input_is_left_alone() {
        assert!(without_quality_scores(&[]).is_none());
        assert!(without_quality_scores(&[1, 0, 0, 0, 0]).is_none());
    }
}
