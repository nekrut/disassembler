//! Genetic codes. The tables are generated from Biopython, which is what the tiler reads.

use super::tables_generated::GENETIC_CODES;

pub struct GeneticCode {
    pub id: u8,
    aa: &'static [u8; 64],
}

/// T, C, A, G as 0..=3 (NCBI's codon order); anything else is `None`. Upper case only, as
/// the tiler's table lookup is.
fn base_index(b: u8) -> Option<usize> {
    match b {
        b'T' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

impl GeneticCode {
    pub fn by_id(id: u32) -> Option<GeneticCode> {
        GENETIC_CODES
            .iter()
            .find(|(i, _)| *i as u32 == id)
            .map(|(i, aa)| GeneticCode { id: *i, aa })
    }

    pub fn ids() -> Vec<u8> {
        GENETIC_CODES.iter().map(|(i, _)| *i).collect()
    }

    /// The residue of a codon, `*` for a stop, `X` for anything that is not three of ACGT.
    pub fn residue(&self, codon: &[u8]) -> u8 {
        if codon.len() != 3 {
            return b'X';
        }
        match (base_index(codon[0]), base_index(codon[1]), base_index(codon[2])) {
            (Some(a), Some(b), Some(c)) => self.aa[16 * a + 4 * b + c],
            _ => b'X',
        }
    }

    pub fn is_stop(&self, codon: &[u8]) -> bool {
        self.residue(codon) == b'*'
    }

    /// Translate in frame 0. A codon holding a gap is `-`; a trailing partial codon is
    /// dropped. Lower case is folded first, as the tiler's `translate_nt` does.
    pub fn translate(&self, seq: &[u8]) -> Vec<u8> {
        let mut out = Vec::with_capacity(seq.len() / 3);
        let mut i = 0;
        while i + 3 <= seq.len() {
            let c = [
                seq[i].to_ascii_uppercase(),
                seq[i + 1].to_ascii_uppercase(),
                seq[i + 2].to_ascii_uppercase(),
            ];
            out.push(if c.contains(&b'-') { b'-' } else { self.residue(&c) });
            i += 3;
        }
        out
    }
}
