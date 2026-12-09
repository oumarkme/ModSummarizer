//! ModSummarizer core: base-modification pileup over target regions of CRAM or BAM files
//! (MM/ML tags), without external programs, and the Excel report.

pub mod io;
pub mod modtags;
pub mod pileup;
pub mod region;
pub mod report;
pub mod run;
