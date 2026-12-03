//! What the row looks like codon by codon. Reported in the accession table; never a gate.

use crate::types::{Indel, IndelKind};

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CodonQc {
    /// Bases the sample has that the grid has no column for.
    pub ins_bases: u32,
    /// Length of each run of `-` with a base on both sides, left to right.
    pub internal_gap_runs: Vec<u32>,
    /// 1-based codons holding one or two `-`.
    pub split_codons: Vec<u32>,
}

pub fn codon_qc(row: &[u8], indels: &[Indel]) -> CodonQc {
    let ins_bases = indels.iter().filter(|e| e.kind == IndelKind::Ins).map(|e| e.len).sum();

    let mut internal_gap_runs = Vec::new();
    let mut i = 0;
    while i < row.len() {
        if row[i] != b'-' {
            i += 1;
            continue;
        }
        let start = i;
        while i < row.len() && row[i] == b'-' {
            i += 1;
        }
        if start > 0 && i < row.len() {
            internal_gap_runs.push((i - start) as u32);
        }
    }

    let split_codons = row
        .chunks(3)
        .enumerate()
        .filter(|(_, c)| {
            let gaps = c.iter().filter(|b| **b == b'-').count();
            gaps > 0 && gaps < 3
        })
        .map(|(n, _)| n as u32 + 1)
        .collect();

    CodonQc { ins_bases, internal_gap_runs, split_codons }
}
