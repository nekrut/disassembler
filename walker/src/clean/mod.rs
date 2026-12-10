//! The clean rules both engines apply to a reference-grid row: the frame rule and the stop
//! rule, plus the codon QC reported beside them.
//!
//! The tiler (`src/disassembler/cmd/tiler.py`) is the other implementation. The two are held
//! to the same answers by `tests/fixtures/clean_rules.tsv` and `genetic_codes.tsv`.

pub mod codon;
pub mod frame;
pub mod qc;
#[rustfmt::skip]
pub mod tables_generated;
#[cfg(test)]
mod tests;

pub use codon::GeneticCode;
pub use frame::{covers_reference, judge, ref_frame, Rules, Verdict, FRAMESHIFT_MIN_SPAN};
pub use qc::{codon_qc, CodonQc};

use crate::types::{Indel, IndelKind};

/// An indel closer than this to either end of the row's covered span is reported but not
/// trusted: there is too little sequence beyond it to tell an indel from a ragged end.
pub const INDEL_EDGE_WINDOW: u32 = 10;

/// Set `edge` on each indel from the covered span `[first, end)` of the row it belongs to.
/// The walker's one "HSP" is the whole row, so this is the tiler's margin rule with a single
/// span. An insertion outside the span (before the first base or after the last) is an edge.
pub fn mark_edges(indels: &mut [Indel], span: (u32, u32)) {
    let (first, end) = (span.0 as i64, span.1 as i64);
    for e in indels.iter_mut() {
        let pos = e.pos as i64;
        let right = match e.kind {
            IndelKind::Ins => end - pos,
            IndelKind::Del => end - (pos + e.len as i64),
        };
        e.edge = (pos - first).min(right) < INDEL_EDGE_WINDOW as i64;
    }
}
