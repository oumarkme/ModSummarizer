// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! Small statistics for the extra sheets: Fisher's exact test, the Wilson interval, and the
//! sequence composition of a region. These add to the counts; they never change them.

/// Two-sided Fisher's exact test of the 2 x 2 table `[[a, b], [c, d]]`: the sum of the
/// probabilities of all tables with the same margins that are no more likely than the observed
/// one (the rule of R's `fisher.test`, with a relative tolerance of 1e-7).
///
/// Probabilities are weighted against the most likely table by the ratio of neighbors, so no
/// factorials are formed: memory is constant and the work is the number of tables near the mode.
pub fn fisher_exact(a: u64, b: u64, c: u64, d: u64) -> f64 {
    let (r1, r2, c1) = (a + b, c + d, a + c);
    let n = r1 + r2;
    if n == 0 || r1 == 0 || r2 == 0 || c1 == 0 || c1 == n {
        return 1.0;
    }
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    // w(x + 1) / w(x) for the table with top-left cell x.
    let up = |x: u64| {
        (r1 - x) as f64 * (c1 - x) as f64 / ((x + 1) as f64 * (n - c1 - r1 + x + 1) as f64)
    };
    let mode = (((r1 + 1) as f64 * (c1 + 1) as f64 / (n + 2) as f64).floor() as u64).clamp(lo, hi);
    // Weight of the observed table relative to the mode.
    let mut w_obs = 1.0f64;
    if a > mode {
        for x in mode..a {
            w_obs *= up(x);
        }
    } else {
        for x in a..mode {
            w_obs /= up(x);
        }
    }
    let limit = w_obs * (1.0 + 1e-7);
    let (mut all, mut le) = (1.0f64, if 1.0 <= limit { 1.0f64 } else { 0.0 });
    // Walk away from the mode in both directions; weights only fall, so stop once they no
    // longer matter.
    let mut w = 1.0f64;
    for x in mode..hi {
        w *= up(x);
        all += w;
        if w <= limit {
            le += w;
        }
        if w < 1e-30 * all {
            break;
        }
    }
    let mut w = 1.0f64;
    for x in (lo + 1..=mode).rev() {
        w /= up(x - 1);
        all += w;
        if w <= limit {
            le += w;
        }
        if w < 1e-30 * all {
            break;
        }
    }
    (le / all).min(1.0)
}

/// Wilson score interval (95%) for `k` successes in `n` trials, as percentages.
pub fn wilson_95(k: u64, n: u64) -> Option<(f64, f64)> {
    if n == 0 {
        return None;
    }
    let z = 1.959_963_984_540_054_f64;
    let (k, n) = (k as f64, n as f64);
    let p = k / n;
    let z2 = z * z;
    let denom = 1.0 + z2 / n;
    let centre = (p + z2 / (2.0 * n)) / denom;
    let half = z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt() / denom;
    Some((
        100.0 * (centre - half).max(0.0),
        100.0 * (centre + half).min(1.0),
    ))
}

/// Mean and sample standard deviation (n - 1); `None` for fewer than two values.
pub fn mean_sd(v: &[f64]) -> Option<(f64, f64)> {
    if v.len() < 2 {
        return None;
    }
    let n = v.len() as f64;
    let mean = v.iter().sum::<f64>() / n;
    let var = v.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0);
    Some((mean, var.sqrt()))
}

/// Sequence composition of a region.
#[derive(Clone, Debug, PartialEq)]
pub struct Composition {
    /// Length in bases, as typed.
    pub length: u64,
    /// G + C as a percentage of A, C, G, and T (N and others left out).
    pub gc_pct: Option<f64>,
    /// CG dinucleotides inside the region.
    pub cpg: u64,
    /// Observed / expected CpG: CpG x length / (C x G), with the length counting A, C, G, T.
    pub cpg_oe: Option<f64>,
}

/// Composition of `seq` (the region only, any case).
pub fn composition(seq: &[u8]) -> Composition {
    let (mut a, mut c, mut g, mut t, mut cpg) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let mut prev = 0u8;
    for &b in seq {
        let u = b.to_ascii_uppercase();
        match u {
            b'A' => a += 1,
            b'C' => c += 1,
            b'G' => {
                g += 1;
                if prev == b'C' {
                    cpg += 1;
                }
            }
            b'T' => t += 1,
            _ => {}
        }
        prev = u;
    }
    let acgt = a + c + g + t;
    Composition {
        length: seq.len() as u64,
        gc_pct: (acgt > 0).then(|| 100.0 * (c + g) as f64 / acgt as f64),
        cpg,
        cpg_oe: (c > 0 && g > 0).then(|| cpg as f64 * acgt as f64 / (c as f64 * g as f64)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fisher_matches_scipy() {
        // scipy.stats.fisher_exact([[1, 9], [11, 3]]) -> p = 0.002759456...
        assert!((fisher_exact(1, 9, 11, 3) - 0.002_759_456).abs() < 1e-8);
        let rel = |x: f64, y: f64| ((x - y) / y).abs() < 1e-6;
        assert!(rel(
            fisher_exact(120, 380, 200, 300),
            7.632_748_578_252_527e-8
        ));
        assert!(rel(fisher_exact(0, 50, 3, 47), 0.242_424_242_424_242_43));
        assert!(rel(
            fisher_exact(5000, 3000, 5200, 2900),
            0.026_112_757_215_854_147
        ));
        // Large counts: constant memory and a fast answer.
        let p = fisher_exact(30_000_000, 70_000_000, 30_000_500, 69_999_500);
        assert!(p > 0.0 && p <= 1.0);
        assert!(fisher_exact(60_000_000, 40_000_000, 30_000_000, 70_000_000) < 1e-300);
        // Equal groups give 1.
        assert!((fisher_exact(5, 5, 5, 5) - 1.0).abs() < 1e-12);
        // An empty margin gives 1.
        assert_eq!(fisher_exact(0, 0, 3, 4), 1.0);
        assert_eq!(fisher_exact(3, 4, 0, 0), 1.0);
    }

    #[test]
    fn wilson_known_values() {
        let (lo, hi) = wilson_95(0, 10).unwrap();
        assert!(lo.abs() < 1e-9 && (hi - 27.753_7).abs() < 1e-3, "{lo} {hi}");
        let (lo, hi) = wilson_95(50, 100).unwrap();
        assert!(
            (lo - 40.383).abs() < 1e-2 && (hi - 59.617).abs() < 1e-2,
            "{lo} {hi}"
        );
        assert!(wilson_95(0, 0).is_none());
    }

    #[test]
    fn composition_of_a_short_sequence() {
        let c = composition(b"ACGCGtN");
        assert_eq!(c.length, 7);
        assert_eq!(c.cpg, 2);
        // A=1 C=2 G=2 T=1 -> GC 4/6
        assert!((c.gc_pct.unwrap() - 66.666_666).abs() < 1e-4);
        // 2 * 6 / (2 * 2) = 3
        assert!((c.cpg_oe.unwrap() - 3.0).abs() < 1e-12);
        assert!(composition(b"AAAA").cpg_oe.is_none());
    }

    #[test]
    fn mean_and_sd() {
        let (m, s) = mean_sd(&[1.0, 2.0, 3.0, 4.0]).unwrap();
        assert!((m - 2.5).abs() < 1e-12 && (s - 1.290_994).abs() < 1e-6);
        assert!(mean_sd(&[1.0]).is_none());
    }
}
