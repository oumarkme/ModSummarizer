// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! ModSummarizer core: base-modification pileup over target regions of CRAM or BAM files
//! (MM/ML tags), without external programs, and the Excel report.

mod cramfast;
pub mod io;
pub mod modtags;
pub mod pileup;
pub mod region;
pub mod report;
pub mod run;
pub mod stats;
