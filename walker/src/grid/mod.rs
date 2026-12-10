//! The reference grid: every reconstructed primary is placed on one reference's coordinates,
//! so the walker's output is an alignment in the tiler's conventions.
//!
//! A row is reference-length. An insertion has no column and is carried beside the row; a
//! deletion is `-`; so is a position the primary does not reach. The row, its indels and its
//! span reproduce the primary exactly (`reconstruct`).

pub mod aa;
pub mod gotoh;

use crate::clean::{self, GeneticCode};
use crate::error::{Error, Result};
use crate::types::{Indel, IndelKind, Query};
use gotoh::{Ends, Nucleotide, Op, Path, Ties};

/// Most memory one alignment's traceback may take. Past it the accession is unplaced.
pub const ALIGN_BUDGET: usize = 256 << 20;
/// How far the alignment may start or stop from where the graph aligner said it did.
const SPAN_SLACK: usize = 10;
/// A placement is believed only if at least this share of the primary's bases sit in a
/// column and match it (the tiler's `--min-pident` default). Of the whole primary, not of
/// the aligned pairs: anything can be "aligned" at 100% by leaving nearly all of it out.
pub const MIN_PLACED_IDENTITY: f64 = 0.60;

/// How one pool reference's coordinates map onto the grid reference's.
#[derive(Debug, Clone, PartialEq)]
pub enum Lift {
    /// It is the grid reference.
    Identity,
    /// `map[p]` is the grid position of position `p`, for `p` in `0..=len`.
    Map(Vec<u32>),
    /// Too unlike the grid reference to place anything reconstructed against it.
    OffGrid(String),
}

impl Lift {
    fn at(&self, p: usize) -> Option<usize> {
        match self {
            Lift::Identity => Some(p),
            Lift::Map(m) => m.get(p).or(m.last()).map(|g| *g as usize),
            Lift::OffGrid(_) => None,
        }
    }
}

pub struct GridRef {
    pub id: String,
    /// Upper case.
    pub seq: Vec<u8>,
    pub pool_index: usize,
    pub is_cds: bool,
    pub has_term_stop: bool,
    pub code: GeneticCode,
    /// The reference's own translation, empty when it is not a CDS.
    pub aa: Vec<u8>,
    /// One per pool reference, in pool order.
    pub lifts: Vec<Lift>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlnMode {
    Nt,
    Aa,
    /// Amino-acid mode was asked for and this row could not use it.
    AaFallbackNt,
}

impl AlnMode {
    pub fn as_str(self) -> &'static str {
        match self {
            AlnMode::Nt => "nt",
            AlnMode::Aa => "aa",
            AlnMode::AaFallbackNt => "aa_fallback_nt",
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Placement {
    /// Reference-length, upper case, `-` where the primary has no base.
    pub row: Vec<u8>,
    pub indels: Vec<Indel>,
    /// For each primary base, its grid column, or `None` inside an insertion.
    pub map: Vec<Option<u32>>,
    /// Columns `[first, end)` the row reaches, deletions inside it included.
    pub span: (u32, u32),
    pub matches: u32,
    pub mismatches: u32,
    pub mode: AlnMode,
}

impl Placement {
    /// Share of the primary's bases that sit in a column and match the reference there.
    pub fn matched_fraction(&self) -> f64 {
        self.matches as f64 / self.map.len().max(1) as f64
    }

    /// Identity over the columns holding a base, in percent.
    pub fn pident(&self) -> f64 {
        let n = self.matches + self.mismatches;
        if n == 0 {
            0.0
        } else {
            100.0 * self.matches as f64 / n as f64
        }
    }

    /// Fraction of the reference the row covers: bases, plus the columns of trusted
    /// deletions. The tiler's `coverage`.
    pub fn coverage(&self) -> f64 {
        let bases = self.row.iter().filter(|b| **b != b'-').count() as u32;
        let deleted: u32 = self
            .indels
            .iter()
            .filter(|e| e.kind == IndelKind::Del && !e.edge)
            .map(|e| e.len)
            .sum();
        (bases + deleted) as f64 / self.row.len().max(1) as f64
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Unplaced {
    /// The alignment would need more memory than `ALIGN_BUDGET`.
    Budget(usize),
    /// Share of the primary's bases that match the grid reference.
    LowIdentity(f64),
    /// The reference it was reconstructed against is not on the grid.
    OffGrid(String),
}

impl Unplaced {
    pub fn detail(&self) -> String {
        match self {
            Unplaced::Budget(bytes) => format!(
                "the alignment to the grid reference needs {} MiB, over the {} MiB budget",
                bytes >> 20,
                ALIGN_BUDGET >> 20
            ),
            Unplaced::LowIdentity(f) => format!(
                "only {:.1}% of its bases match the grid reference, under {:.0}%",
                f * 100.0,
                MIN_PLACED_IDENTITY * 100.0
            ),
            Unplaced::OffGrid(why) => why.clone(),
        }
    }
}

/// Row, indels, map and counts from an alignment path of `primary` on `reference`.
pub(crate) fn thread(primary: &[u8], reference: &[u8], path: &Path, mode: AlnMode) -> Placement {
    let mut row = vec![b'-'; reference.len()];
    let mut map = Vec::with_capacity(primary.len());
    let mut indels = Vec::new();
    let (mut i, mut j) = (0usize, path.ref_start);
    let (mut matches, mut mismatches) = (0u32, 0u32);
    for (op, count) in &path.ops {
        let count = *count as usize;
        match op {
            Op::Pair => {
                for _ in 0..count {
                    let b = primary[i].to_ascii_uppercase();
                    row[j] = b;
                    map.push(Some(j as u32));
                    if matches!(b, b'A' | b'C' | b'G' | b'T') && matches!(reference[j], b'A' | b'C' | b'G' | b'T') {
                        if b == reference[j] {
                            matches += 1;
                        } else {
                            mismatches += 1;
                        }
                    }
                    i += 1;
                    j += 1;
                }
            }
            Op::Ins => {
                indels.push(Indel {
                    kind: IndelKind::Ins,
                    pos: j as u32,
                    len: count as u32,
                    bases: primary[i..i + count].to_ascii_uppercase(),
                    edge: false,
                });
                map.extend(std::iter::repeat_n(None, count));
                i += count;
            }
            Op::Del => {
                indels.push(Indel {
                    kind: IndelKind::Del,
                    pos: j as u32,
                    len: count as u32,
                    bases: reference[j..j + count].to_vec(),
                    edge: false,
                });
                j += count;
            }
        }
    }
    let span = (path.ref_start as u32, path.ref_end as u32);
    clean::mark_edges(&mut indels, span);
    Placement { row, indels, map, span, matches, mismatches, mode }
}

/// The primary, rebuilt from its row. The inverse of placement, and its test.
pub fn reconstruct(row: &[u8], indels: &[Indel], span: (u32, u32)) -> Vec<u8> {
    let mut ins: Vec<&Indel> = indels.iter().filter(|e| e.kind == IndelKind::Ins).collect();
    ins.sort_by_key(|e| e.pos);
    let mut out = Vec::with_capacity(row.len());
    let mut next = 0;
    for p in span.0..=span.1 {
        while next < ins.len() && ins[next].pos <= p {
            out.extend_from_slice(&ins[next].bases);
            next += 1;
        }
        if p < span.1 && row[p as usize] != b'-' {
            out.push(row[p as usize]);
        }
    }
    out
}

/// Choose the grid reference and work out how every other pool reference maps onto it.
pub fn build_grid(
    queries: &[Query],
    grid_ref: Option<&str>,
    genetic_code: u32,
    non_coding: bool,
) -> Result<GridRef> {
    let id_of = |q: &Query| if q.record_id.is_empty() { q.name.clone() } else { q.record_id.clone() };
    let pool_index = match grid_ref {
        None => 0,
        Some(want) => queries.iter().position(|q| id_of(q) == want).ok_or_else(|| {
            let ids: Vec<String> = queries.iter().map(id_of).collect();
            Error::Usage(format!(
                "--grid-ref {want:?} is not one of the references: {}",
                ids.join(", ")
            ))
        })?,
    };
    let code = GeneticCode::by_id(genetic_code).ok_or_else(|| {
        let ids: Vec<String> = GeneticCode::ids().iter().map(|i| i.to_string()).collect();
        Error::Usage(format!(
            "unknown genetic code {genetic_code}; NCBI ids are {}",
            ids.join(", ")
        ))
    })?;
    let grid = &queries[pool_index];
    let seq = grid.seq.to_ascii_uppercase();
    let id = id_of(grid);
    let (is_cds, has_term_stop) = clean::ref_frame(&seq, &code, non_coding).map_err(|stops| {
        let shown: Vec<String> = stops.iter().take(10).map(|s| s.to_string()).collect();
        Error::Input(format!(
            "the grid reference {id} has {} in-frame stop codon(s) under genetic code \
             {genetic_code} (codon(s) {}{}). Every sample would be flagged for the reference's \
             own stops. Give an in-frame CDS, select the right code with --genetic-code, or \
             pass --non-coding.",
            stops.len(),
            shown.join(","),
            if stops.len() > 10 { ",..." } else { "" }
        ))
    })?;
    if !non_coding && !seq.len().is_multiple_of(3) {
        eprintln!(
            "[warn] {id} is {} nt, not a multiple of 3, so it is treated as non-coding: the stop \
             and frame rules are off. Pass --non-coding to say so deliberately, or give an \
             in-frame CDS.",
            seq.len()
        );
    }
    let aa = if is_cds { code.translate(&seq) } else { Vec::new() };

    let lifts = queries
        .iter()
        .enumerate()
        .map(|(k, q)| if k == pool_index { Lift::Identity } else { lift(&q.seq.to_ascii_uppercase(), &seq) })
        .collect();
    Ok(GridRef { id, seq, pool_index, is_cds, has_term_stop, code, aa, lifts })
}

/// Align another reference to the grid reference end to end, and read off where each of its
/// positions falls.
fn lift(other: &[u8], grid: &[u8]) -> Lift {
    let slack = other.len().abs_diff(grid.len()) + 64;
    let ends = Ends {
        start: (0, slack.min(grid.len())),
        end: (grid.len().saturating_sub(slack), grid.len()),
        anchor: None,
    };
    let path = match gotoh::fit(other, grid, &Nucleotide, ends, Ties::default(), ALIGN_BUDGET) {
        Ok(Some(p)) => p,
        Ok(None) => return Lift::OffGrid("it cannot be aligned to the grid reference".into()),
        Err(r) => {
            return Lift::OffGrid(format!(
                "aligning it to the grid reference needs {} MiB",
                r.needed_bytes >> 20
            ))
        }
    };
    let placed = thread(other, grid, &path, AlnMode::Nt);
    if placed.matched_fraction() < MIN_PLACED_IDENTITY {
        return Lift::OffGrid(format!(
            "only {:.1}% of its bases match the grid reference, under {:.0}%",
            placed.matched_fraction() * 100.0,
            MIN_PLACED_IDENTITY * 100.0
        ));
    }
    // Position p maps to the column of base p; inside an insertion, to the column after it.
    let mut map = Vec::with_capacity(other.len() + 1);
    let mut next = path.ref_end as u32;
    for col in placed.map.iter().rev() {
        if let Some(c) = col {
            next = *c;
        }
        map.push(next);
    }
    map.reverse();
    map.push(path.ref_end as u32);
    Lift::Map(map)
}

/// The lines to print once at startup about references that are off the grid.
pub fn off_grid_warnings(grid: &GridRef, queries: &[Query]) -> Vec<String> {
    grid.lifts
        .iter()
        .zip(queries)
        .filter_map(|(l, q)| match l {
            Lift::OffGrid(why) => Some(format!(
                "[warn] reference {} is off the grid of {}: {why}. A primary reconstructed \
                 against it is reported as unplaced and left out of the alignment.",
                if q.record_id.is_empty() { &q.name } else { &q.record_id },
                grid.id
            )),
            _ => None,
        })
        .collect()
}

/// Place a primary on the grid. `winner` is the pool index of the reference it was
/// reconstructed against, `ref_span` the part of that reference its graph alignment covered.
pub fn place(
    primary: &[u8],
    grid: &GridRef,
    winner: usize,
    ref_span: (usize, usize),
    want_aa: bool,
) -> std::result::Result<Placement, Unplaced> {
    let lift = &grid.lifts[winner];
    if let Lift::OffGrid(why) = lift {
        return Err(Unplaced::OffGrid(format!("its reference is off the grid: {why}")));
    }
    let m = grid.seq.len();
    let (from, to) = (lift.at(ref_span.0).unwrap_or(0), lift.at(ref_span.1).unwrap_or(m));
    let ties = Ties { codon: grid.is_cds, gap_first: false };
    let upper = primary.to_ascii_uppercase();

    let run = |ends: Ends| -> std::result::Result<Option<Placement>, Unplaced> {
        match gotoh::fit(&upper, &grid.seq, &Nucleotide, ends, ties, ALIGN_BUDGET) {
            Ok(Some(path)) => Ok(Some(thread(&upper, &grid.seq, &path, AlnMode::Nt))),
            Ok(None) => Ok(None),
            Err(r) => Err(Unplaced::Budget(r.needed_bytes)),
        }
    };
    let believable = |p: &Placement| p.matched_fraction() >= MIN_PLACED_IDENTITY;

    // Anchored on the span the graph aligner gave: its ends are evidence, not a hint.
    let mut placed = if from < to { run(Ends::anchored(from, to, SPAN_SLACK, m))? } else { None };
    if !placed.as_ref().is_some_and(believable) {
        // The span was wrong, or the primary is not what it said. Look everywhere once.
        let anywhere = run(Ends::free(m))?;
        if anywhere.as_ref().is_some_and(believable) || placed.is_none() {
            placed = anywhere;
        }
    }
    let mut placed = match placed {
        Some(p) if believable(&p) => p,
        Some(p) => return Err(Unplaced::LowIdentity(p.matched_fraction())),
        None => return Err(Unplaced::LowIdentity(0.0)),
    };
    if want_aa && grid.is_cds {
        placed = aa::realign(&upper, grid, placed);
    }
    Ok(placed)
}

#[cfg(test)]
mod tests;
