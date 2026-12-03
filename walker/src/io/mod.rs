//! The boundary of the Rust pipeline.
//!
//! ```text
//!  INTO the pipeline (io::input)          OUT of the pipeline (io::output)
//!  ────────────────────────────           ────────────────────────────────
//!  --input      accession list FILE       -o FILE      the collapsed alignment
//!  --accession  ACC                       <stem>.summary.json
//!  --ref        reference CDS FASTA       on request: per-accession and flagged FASTAs,
//!                                         the accession table, the reconstructed primaries,
//!                                         alternatives, bubbles, the SNV table and VCFs
//! ```
//!
//! Recognising a discovery output (a kmindex JSON, a LexicMap table) is done upstream, by
//! `disassembler walk` in the Python package, which hands this binary a bare list. The
//! alignment's header conventions are shared with `disassembler tile` and must not drift.

pub mod input;
pub mod msa;
pub mod output;
pub mod table;
