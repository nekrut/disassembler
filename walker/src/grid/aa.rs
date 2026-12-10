//! Amino-acid mode: the same placement, with its gaps decided by aligning the translations.
//!
//! Nucleotide scoring puts a gap where it costs least, which is beside a substitution as
//! readily as on a codon boundary. Aligning residues makes every gap whole codons. It needs
//! the reading frame, which comes from the nucleotide placement, so that always runs first.

use super::gotoh::{self, Ends, Op, Path, Protein, Ties};
use super::{thread, AlnMode, GridRef, Placement, ALIGN_BUDGET, MIN_PLACED_IDENTITY};

/// Codons the residue alignment may start or stop from where the nucleotide one did.
const CODON_SLACK: usize = 4;

fn fallback(nt: Placement) -> Placement {
    Placement { mode: AlnMode::AaFallbackNt, ..nt }
}

/// Redo `nt` by residues. Returns `nt` itself, marked as a fallback, when the primary cannot
/// be read in one frame (an indel that is not whole codons) or the residues do not align.
pub fn realign(primary: &[u8], grid: &GridRef, nt: Placement) -> Placement {
    if nt.indels.iter().any(|e| e.len % 3 != 0) {
        return fallback(nt);
    }
    // The frame, from the first base that sits in a column.
    let Some((p0, a0)) = nt.map.iter().enumerate().find_map(|(i, c)| c.map(|c| (i, c as usize))) else {
        return fallback(nt);
    };
    let lead = (p0 as i64 - a0 as i64).rem_euclid(3) as usize;
    if lead >= primary.len() {
        return fallback(nt);
    }
    let codons = (primary.len() - lead) / 3;
    let tail = primary.len() - lead - 3 * codons;
    let residues = grid.code.translate(&primary[lead..lead + 3 * codons]);
    if residues.is_empty() {
        return fallback(nt);
    }

    let first = ((a0 + lead) as i64 - p0 as i64).max(0) as usize / 3;
    let last = (nt.span.1 as usize / 3).max(first);
    let ends = Ends::anchored(first, last, CODON_SLACK, grid.aa.len());
    let ties = Ties { codon: false, gap_first: true };
    let Ok(Some(path)) = gotoh::fit(&residues, &grid.aa, &Protein, ends, ties, ALIGN_BUDGET) else {
        return fallback(nt);
    };

    // Residues back to bases: every op is three columns wide.
    let mut ops: Vec<(Op, u32)> = Vec::with_capacity(path.ops.len() + 2);
    let mut push = |op: Op, n: u32| match ops.last_mut() {
        Some((last, count)) if *last == op => *count += n,
        _ if n > 0 => ops.push((op, n)),
        _ => {}
    };
    let (mut ref_start, mut ref_end) = (3 * path.ref_start, 3 * path.ref_end);
    // A partial codon at either end takes the columns beside it, or has none.
    if lead > 0 && ref_start >= lead {
        ref_start -= lead;
        push(Op::Pair, lead as u32);
    } else {
        push(Op::Ins, lead as u32);
    }
    for (op, n) in &path.ops {
        push(*op, 3 * n);
    }
    if tail > 0 && ref_end + tail <= grid.seq.len() {
        ref_end += tail;
        push(Op::Pair, tail as u32);
    } else {
        push(Op::Ins, tail as u32);
    }
    let by_codon = Path { score: path.score, ref_start, ref_end, ops, band: path.band };
    let placed = thread(primary, &grid.seq, &by_codon, AlnMode::Aa);
    if placed.matched_fraction() < MIN_PLACED_IDENTITY {
        return fallback(nt);
    }
    placed
}
