//! Exact affine-gap alignment of a query onto part of a reference.
//!
//! The query is consumed whole; the reference is entered and left where the caller allows
//! (`Ends`), and what lies outside is uncovered, not deleted, so it is never charged. Three
//! states (Gotoh): `M` an aligned pair, `I` a query base with no column, `D` a reference
//! column with no base. A gap of `k` costs `open + k * extend`.
//!
//! The fill is banded on diagonals. A band is accepted only with a certificate that no
//! alignment outside it can score as high, so the result is the full matrix's, ties included.

use crate::clean::tables_generated::{BLOSUM62, BLOSUM62_ORDER};

pub trait Scoring {
    fn sub(&self, q: u8, r: u8) -> i32;
    /// The most `q` can score against anything.
    fn best(&self, q: u8) -> i32;
    fn open(&self) -> i32;
    fn extend(&self) -> i32;
}

/// Nucleotides: match 1, mismatch -2, anything that is not ACGT 0; open 12, extend 1.
///
/// A mismatch costs twice an extension, so a run of mismatches is never rewritten as a
/// deletion beside an insertion, and a compensating pair of indels beats the mismatches
/// between them only across a dozen columns or more.
pub struct Nucleotide;

fn acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

impl Scoring for Nucleotide {
    fn sub(&self, q: u8, r: u8) -> i32 {
        if !acgt(q) || !acgt(r) {
            0
        } else if q == r {
            1
        } else {
            -2
        }
    }
    fn best(&self, q: u8) -> i32 {
        acgt(q) as i32
    }
    fn open(&self) -> i32 {
        12
    }
    fn extend(&self) -> i32 {
        1
    }
}

/// Residues: BLOSUM62, open 11, extend 1. An unknown symbol scores as `X`.
pub struct Protein;

fn residue_index(b: u8) -> usize {
    BLOSUM62_ORDER.iter().position(|x| *x == b).unwrap_or(22)
}

impl Scoring for Protein {
    fn sub(&self, q: u8, r: u8) -> i32 {
        BLOSUM62[residue_index(q)][residue_index(r)] as i32
    }
    fn best(&self, q: u8) -> i32 {
        *BLOSUM62[residue_index(q)].iter().max().unwrap() as i32
    }
    fn open(&self) -> i32 {
        11
    }
    fn extend(&self) -> i32 {
        1
    }
}

/// Where the alignment may enter and leave the reference: inclusive ranges of the number of
/// reference symbols before its first column and before its end, each within `0..=len`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Ends {
    pub start: (usize, usize),
    pub end: (usize, usize),
    /// Where the alignment is already known to start and stop. Entering or leaving any other
    /// column in range costs a gap of the columns between: an end is free to move only at
    /// the price of the indel it would otherwise stand in for.
    pub anchor: Option<(usize, usize)>,
}

impl Ends {
    /// Anywhere.
    pub fn free(ref_len: usize) -> Self {
        Ends { start: (0, ref_len), end: (0, ref_len), anchor: None }
    }

    /// Within `slack` of `[from, to)`, at no cost.
    pub fn near(from: usize, to: usize, slack: usize, ref_len: usize) -> Self {
        let lo = |x: usize| x.saturating_sub(slack).min(ref_len);
        let hi = |x: usize| (x + slack).min(ref_len);
        Ends { start: (lo(from), hi(from)), end: (lo(to), hi(to)), anchor: None }
    }

    /// Within `slack` of `[from, to)`, anchored there.
    ///
    /// With free ends a gap `d` columns from an end competes with moving that end and
    /// mismatching the `d` bases instead, which costs nothing for the columns given up. Near
    /// an end the mismatches win, and an indel is published as substitutions.
    pub fn anchored(from: usize, to: usize, slack: usize, ref_len: usize) -> Self {
        Ends { anchor: Some((from.min(ref_len), to.min(ref_len))), ..Self::near(from, to, slack, ref_len) }
    }
}

/// How equal scores are settled, at fill time.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Ties {
    /// Prefer a gap that begins or ends on a codon boundary of the reference. Among
    /// placements that score the same, the result is the rightmost codon-aligned one, else
    /// the leftmost.
    pub codon: bool,
    /// Prefer a gap to a pair: the rightmost placement. For residues.
    pub gap_first: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    /// A query symbol in a reference column.
    Pair,
    /// A query symbol with no column.
    Ins,
    /// A reference column with no query symbol.
    Del,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Path {
    pub score: i32,
    /// The alignment covers `reference[ref_start..ref_end]`.
    pub ref_start: usize,
    pub ref_end: usize,
    /// Run-length encoded, left to right.
    pub ops: Vec<(Op, u32)>,
    /// Diagonals either side of the ends that were searched; 0 for the full matrix.
    pub band: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Refused {
    pub needed_bytes: usize,
}

const NEG: i32 = i32::MIN / 4;
const FIRST_BAND: usize = 32;
// Predecessor states, two bits each in a traceback byte.
const FROM_M: u8 = 0;
const FROM_I: u8 = 1;
const FROM_D: u8 = 2;

/// Which cells a fill visits. `Band`: diagonals `dlo..=dhi` (`j - i`). `Full`: all of them.
#[derive(Clone, Copy)]
enum Shape {
    Band { dlo: i64, width: usize },
    Full,
}

struct Filled {
    path: Option<Path>,
    bytes: usize,
}

fn bytes_for(n: usize, width: usize) -> usize {
    (n + 1).saturating_mul(width).saturating_add(6 * 4 * width)
}

/// The highest score any alignment that leaves a band of `b` diagonals can have: it holds at
/// least `b + 1` query symbols without a column, in a gap opened at least once.
fn outside_bound<S: Scoring>(sorted_best: &[i64], total: i64, s: &S, b: usize) -> i64 {
    let k = (b + 1).min(sorted_best.len());
    let lost: i64 = sorted_best[..k].iter().sum();
    total - lost - s.open() as i64 - (b as i64 + 1) * s.extend() as i64
}

fn fill<S: Scoring>(q: &[u8], r: &[u8], s: &S, ends: Ends, ties: Ties, shape: Shape, budget: usize) -> Result<Filled, Refused> {
    let (n, m) = (q.len(), r.len());
    let (open, ext) = (s.open(), s.extend());
    // What an end at column `j` costs when it is anchored at `at`.
    let moved = |j: usize, at: Option<usize>| -> i32 {
        match at {
            Some(a) if a != j => open + a.abs_diff(j) as i32 * ext,
            _ => 0,
        }
    };
    let width = match shape {
        Shape::Band { width, .. } => width,
        Shape::Full => m + 1,
    };
    let bytes = bytes_for(n, width);
    if bytes > budget {
        return Err(Refused { needed_bytes: bytes });
    }
    // Column range of row i, and the slot of column j in that row.
    let cols = |i: usize| -> (usize, usize) {
        match shape {
            Shape::Full => (0, m),
            Shape::Band { dlo, width } => {
                let lo = (i as i64 + dlo).max(0) as usize;
                let hi = (i as i64 + dlo + width as i64 - 1).min(m as i64);
                (lo, if hi < 0 { 0 } else { hi as usize })
            }
        }
    };
    let slot = |i: usize, j: usize| -> usize {
        match shape {
            Shape::Full => j,
            Shape::Band { dlo, .. } => (j as i64 - i as i64 - dlo) as usize,
        }
    };
    let inside = |i: usize, j: usize| -> bool {
        match shape {
            Shape::Full => j <= m,
            Shape::Band { dlo, width } => {
                let k = j as i64 - i as i64 - dlo;
                j <= m && k >= 0 && (k as usize) < width
            }
        }
    };

    let mut tb = vec![0u8; (n + 1) * width];
    let mut prev = [vec![NEG; width], vec![NEG; width], vec![NEG; width]];
    let mut cur = [vec![NEG; width], vec![NEG; width], vec![NEG; width]];

    let (lo0, hi0) = cols(0);
    if lo0 <= hi0 {
        for j in lo0..=hi0 {
            if inside(0, j) && j >= ends.start.0 && j <= ends.start.1 {
                prev[0][slot(0, j)] = -moved(j, ends.anchor.map(|a| a.0));
            }
        }
    }

    for i in 1..=n {
        for v in cur.iter_mut() {
            v.iter_mut().for_each(|x| *x = NEG);
        }
        let (lo, hi) = cols(i);
        if lo > hi {
            std::mem::swap(&mut prev, &mut cur);
            continue;
        }
        let qc = q[i - 1];
        for j in lo..=hi {
            if !inside(i, j) {
                continue;
            }
            let k = slot(i, j);
            // M: a pair, from any state on the diagonal.
            let (mut m_score, mut m_from) = (NEG, FROM_M);
            if j >= 1 && inside(i - 1, j - 1) {
                let p = slot(i - 1, j - 1);
                let (pm, pi, pd) = (prev[0][p], prev[1][p], prev[2][p]);
                let gap_first = ties.gap_first || (ties.codon && (j - 1) % 3 == 0);
                let order: [(i32, u8); 3] = if gap_first {
                    [(pd, FROM_D), (pi, FROM_I), (pm, FROM_M)]
                } else {
                    [(pm, FROM_M), (pd, FROM_D), (pi, FROM_I)]
                };
                let (mut best, mut from) = order[0];
                for (v, f) in &order[1..] {
                    if *v > best {
                        best = *v;
                        from = *f;
                    }
                }
                if best > NEG / 2 {
                    m_score = best + s.sub(qc, r[j - 1]);
                    m_from = from;
                }
            }
            // I: the query symbol has no column; from the row above.
            let (mut i_score, mut i_from) = (NEG, FROM_I);
            if inside(i - 1, j) {
                let p = slot(i - 1, j);
                for (v, f) in [(prev[1][p] - ext, FROM_I), (prev[0][p] - open - ext, FROM_M), (prev[2][p] - open - ext, FROM_D)] {
                    if v > i_score {
                        i_score = v;
                        i_from = f;
                    }
                }
                if i_score < NEG / 2 {
                    i_score = NEG;
                }
            }
            // D: the column has no query symbol; from the left, in this row.
            let (mut d_score, mut d_from) = (NEG, FROM_D);
            if j >= 1 && inside(i, j - 1) && i < n {
                let p = slot(i, j - 1);
                let open_first = ties.gap_first || (ties.codon && (j - 1) % 3 == 0);
                let order: [(i32, u8); 3] = if open_first {
                    [(cur[0][p] - open - ext, FROM_M), (cur[2][p] - ext, FROM_D), (cur[1][p] - open - ext, FROM_I)]
                } else {
                    [(cur[2][p] - ext, FROM_D), (cur[0][p] - open - ext, FROM_M), (cur[1][p] - open - ext, FROM_I)]
                };
                for (v, f) in order {
                    if v > d_score {
                        d_score = v;
                        d_from = f;
                    }
                }
                if d_score < NEG / 2 {
                    d_score = NEG;
                }
            }
            cur[0][k] = m_score;
            cur[1][k] = i_score;
            cur[2][k] = d_score;
            tb[i * width + k] = m_from | (i_from << 2) | (d_from << 4);
        }
        std::mem::swap(&mut prev, &mut cur);
    }

    // The end: the best of M and I on the last row; ties go to the smallest column, then M.
    let (lo, hi) = cols(n);
    let mut best: Option<(i32, usize, u8)> = None;
    if lo <= hi {
        for j in lo.max(ends.end.0)..=hi.min(ends.end.1) {
            if !inside(n, j) {
                continue;
            }
            let k = slot(n, j);
            let cost = moved(j, ends.anchor.map(|a| a.1));
            for (v, state) in [(prev[0][k], FROM_M), (prev[1][k], FROM_I)] {
                if v > NEG / 2 && best.is_none_or(|(b, _, _)| v - cost > b) {
                    best = Some((v - cost, j, state));
                }
            }
        }
    }
    let Some((score, end_col, mut state)) = best else {
        return Ok(Filled { path: None, bytes });
    };

    let mut ops: Vec<(Op, u32)> = Vec::new();
    let mut push = |op: Op| match ops.last_mut() {
        Some((last, count)) if *last == op => *count += 1,
        _ => ops.push((op, 1)),
    };
    let (mut i, mut j) = (n, end_col);
    while i > 0 {
        let cell = tb[i * width + slot(i, j)];
        match state {
            FROM_M => {
                push(Op::Pair);
                state = cell & 3;
                i -= 1;
                j -= 1;
            }
            FROM_I => {
                push(Op::Ins);
                state = (cell >> 2) & 3;
                i -= 1;
            }
            _ => {
                push(Op::Del);
                state = (cell >> 4) & 3;
                j -= 1;
            }
        }
    }
    ops.reverse();
    Ok(Filled { path: Some(Path { score, ref_start: j, ref_end: end_col, ops, band: 0 }), bytes })
}

/// The full matrix. The reference implementation the band is tested against.
pub fn fit_full<S: Scoring>(q: &[u8], r: &[u8], s: &S, ends: Ends, ties: Ties, budget: usize) -> Result<Option<Path>, Refused> {
    Ok(fill(q, r, s, ends, ties, Shape::Full, budget)?.path)
}

/// Align `q` onto `r`. `None` when the ends admit no alignment at all; `Refused` when the
/// matrix that would be needed is larger than `budget` bytes.
pub fn fit<S: Scoring>(q: &[u8], r: &[u8], s: &S, ends: Ends, ties: Ties, budget: usize) -> Result<Option<Path>, Refused> {
    let (n, m) = (q.len() as i64, r.len() as i64);
    if ends.start.0 > ends.start.1 || ends.end.0 > ends.end.1 {
        return Ok(None);
    }
    // Diagonals the ends themselves span, before any slack.
    let d_min = (ends.start.0 as i64).min(ends.end.0 as i64 - n);
    let d_max = (ends.start.1 as i64).max(ends.end.1 as i64 - n);
    let banded = |b: usize| -> Shape {
        let width = (d_max - d_min) as usize + 2 * b + 1;
        if width as i64 > m {
            Shape::Full
        } else {
            Shape::Band { dlo: d_min - b as i64, width }
        }
    };

    let mut sorted_best: Vec<i64> = q.iter().map(|c| s.best(*c).max(0) as i64).collect();
    sorted_best.sort_unstable();
    let total: i64 = sorted_best.iter().sum();

    let shape = banded(FIRST_BAND);
    let first = fill(q, r, s, ends, ties, shape, budget)?;
    if matches!(shape, Shape::Full) {
        return Ok(first.path);
    }
    let lower = first.path.as_ref().map(|p| p.score as i64);
    if let (Some(score), Some(mut path)) = (lower, first.path) {
        if score > outside_bound(&sorted_best, total, s, FIRST_BAND) {
            path.band = FIRST_BAND;
            return Ok(Some(path));
        }
    }
    // The first pass's score is a floor on the optimum, which says how wide a band has to be
    // before nothing outside it can reach that floor.
    let mut b = FIRST_BAND + 1;
    let limit = (n + m) as usize;
    while b < limit && lower.is_none_or(|score| score <= outside_bound(&sorted_best, total, s, b)) {
        b += (b / 8).max(1);
    }
    let shape = if b >= limit { Shape::Full } else { banded(b) };
    let mut second = fill(q, r, s, ends, ties, shape, budget)?;
    if let Some(p) = second.path.as_mut() {
        p.band = if matches!(shape, Shape::Full) { 0 } else { b };
    }
    Ok(second.path)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    const BUDGET: usize = 256 << 20;

    /// xorshift: deterministic, and no dependency.
    pub(crate) struct Rng(pub u64);
    impl Rng {
        pub fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        pub fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }
        pub fn dna(&mut self, len: usize) -> Vec<u8> {
            (0..len).map(|_| b"ACGT"[self.below(4)]).collect()
        }
    }

    /// `seq` with `subs` substitutions, then the indels given as `(position, +inserted |
    /// -deleted)`, applied right to left so positions stay those of `seq`.
    pub(crate) fn mutate(rng: &mut Rng, seq: &[u8], subs: usize, indels: &[(usize, i64)]) -> Vec<u8> {
        let mut out = seq.to_vec();
        for _ in 0..subs {
            let p = rng.below(out.len());
            out[p] = match out[p] {
                b'A' => b'C',
                b'C' => b'G',
                b'G' => b'T',
                _ => b'A',
            };
        }
        let mut sorted = indels.to_vec();
        sorted.sort_by_key(|a| std::cmp::Reverse(a.0));
        for (pos, change) in sorted {
            if change > 0 {
                let ins = rng.dna(change as usize);
                out.splice(pos..pos, ins);
            } else {
                out.drain(pos..pos + (-change) as usize);
            }
        }
        out
    }

    /// The first position at or after `from` where deleting `len` bases of `r` can be placed
    /// only one way: no shift left or right leaves the same sequence.
    pub(crate) fn unshiftable(r: &[u8], from: usize, len: usize) -> usize {
        (from..r.len() - len - 1)
            .find(|p| r[p - 1] != r[p + len - 1] && r[*p] != r[p + len])
            .expect("somewhere to put it")
    }

    /// `len` bases that can be inserted before `r[at]` only there.
    pub(crate) fn unshiftable_insert(rng: &mut Rng, r: &[u8], at: usize, len: usize) -> Vec<u8> {
        loop {
            let ins = rng.dna(len);
            if ins[0] != r[at] && ins[len - 1] != r[at - 1] {
                return ins;
            }
        }
    }

    fn ops(p: &Path) -> String {
        p.ops
            .iter()
            .map(|(op, n)| format!("{n}{}", match op { Op::Pair => "=", Op::Ins => "I", Op::Del => "D" }))
            .collect()
    }

    fn nt(q: &[u8], r: &[u8], ends: Ends, ties: Ties) -> Path {
        fit(q, r, &Nucleotide, ends, ties, BUDGET).unwrap().expect("an alignment")
    }

    #[test]
    fn identical_sequences_pair_end_to_end() {
        let r = Rng(1).dna(300);
        let p = nt(&r, &r, Ends::free(300), Ties::default());
        assert_eq!((ops(&p), p.score, p.ref_start, p.ref_end), ("300=".to_string(), 300, 0, 300));
    }

    #[test]
    fn a_query_that_is_part_of_the_reference_is_not_charged_for_the_rest() {
        let r = Rng(2).dna(900);
        let p = nt(&r[100..700], &r, Ends::free(900), Ties::default());
        assert_eq!((ops(&p), p.score, p.ref_start, p.ref_end), ("600=".to_string(), 600, 100, 700));
    }

    #[test]
    fn one_deletion_is_one_gap_however_long() {
        let r = Rng(3).dna(600);
        let at = unshiftable(&r, 200, 39);
        let mut q = r.clone();
        q.drain(at..at + 39);
        let p = nt(&q, &r, Ends::free(600), Ties::default());
        assert_eq!(ops(&p), format!("{at}=39D{}=", 561 - at));
        assert_eq!(p.score, 561 - 12 - 39);
    }

    #[test]
    fn an_insertion_has_no_column() {
        let mut rng = Rng(4);
        let r = rng.dna(600);
        let ins = unshiftable_insert(&mut rng, &r, 300, 10);
        let mut q = r.clone();
        q.splice(300..300, ins);
        let p = nt(&q, &r, Ends::free(600), Ties::default());
        assert_eq!(ops(&p), "300=10I300=");
    }

    #[test]
    fn a_run_of_mismatches_is_not_rewritten_as_two_gaps() {
        let r = Rng(5).dna(300);
        let mut q = r.clone();
        for p in 150..156 {
            q[p] = if r[p] == b'A' { b'C' } else { b'A' };
        }
        let p = nt(&q, &r, Ends::free(300), Ties::default());
        assert_eq!(ops(&p), "300=");
        assert_eq!(p.score, 294 - 12);
    }

    #[test]
    fn a_shiftable_deletion_lands_on_a_codon_boundary_when_asked() {
        // ...GCT [AAA AAA] AAA GCC...: deleting any three of the nine As scores the same.
        let r = b"ATGGCTGGTACCGCTAAAAAAAAAGCCGGTACCGATTAA".to_vec();
        let mut q = r.clone();
        q.drain(15..18);
        let plain = nt(&q, &r, Ends::free(r.len()), Ties::default());
        let codon = nt(&q, &r, Ends::free(r.len()), Ties { codon: true, ..Ties::default() });
        assert_eq!(plain.score, codon.score);
        assert_eq!(ops(&plain), "15=3D21=", "leftmost without the preference");
        assert_eq!(ops(&codon), "21=3D15=", "the rightmost placement on a boundary with it");
        // Off the frame: the reference shifted one base, so only one placement is in frame.
        let mut r2 = b"C".to_vec();
        r2.extend_from_slice(&r);
        let mut q2 = r2.clone();
        q2.drain(17..20);
        let shifted = nt(&q2, &r2, Ends::free(r2.len()), Ties { codon: true, ..Ties::default() });
        let (first, _) = shifted.ops[0];
        assert_eq!(first, Op::Pair);
        assert_eq!(shifted.ops[0].1 % 3, 0, "{}", ops(&shifted));
    }

    #[test]
    fn the_ends_pin_a_deletion_that_free_ends_would_leave_uncovered() {
        // A 300-base deletion 100 bases before the 3' end. With free ends the cheapest answer
        // is to stop early and call the tail extra bases; pinned to the known span it is one
        // deletion.
        let mut rng = Rng(6);
        let r = rng.dna(3800);
        let at = unshiftable(&r, 3400, 300);
        let mut q = r.clone();
        q.drain(at..at + 300);
        let pinned = nt(&q, &r, Ends::near(0, 3800, 10, 3800), Ties::default());
        assert_eq!(ops(&pinned), format!("{at}=300D{}=", 3500 - at));
        assert_eq!((pinned.ref_start, pinned.ref_end), (0, 3800));
        let free = nt(&q, &r, Ends::free(3800), Ties::default());
        assert_ne!(ops(&free), ops(&pinned));
    }

    #[test]
    fn an_anchored_end_moves_for_the_price_of_a_gap() {
        // GGGGGTGGAA[C]AGG: with the C gone, starting one column late mismatches 4 bases
        // (-12) where the gap costs 13.
        let mut rng = Rng(16);
        let mut r = b"GGGGGTGGAACAGGA".to_vec();
        r.extend(rng.dna(285));
        let mut q = r.clone();
        q.remove(10);
        let free = nt(&q, &r, Ends::near(0, 300, 10, 300), Ties::default());
        assert_eq!((ops(&free), free.ref_start, free.score), ("299=".to_string(), 1, 299 - 4 * 3));
        let held = nt(&q, &r, Ends::anchored(0, 300, 10, 300), Ties::default());
        assert_eq!((ops(&held), held.ref_start, held.score), ("10=1D289=".to_string(), 0, 299 - 13));
        // A query that does start late pays once and is not given a deletion for it.
        let late = nt(&r[7..295], &r, Ends::anchored(0, 300, 10, 300), Ties::default());
        assert_eq!((ops(&late), late.ref_start, late.ref_end), ("288=".to_string(), 7, 295));
        assert_eq!(late.score, 288 - (12 + 7) - (12 + 5));
        // And one that reaches further than the anchor, the same.
        let early = nt(&r[..300], &r, Ends::anchored(4, 300, 10, 300), Ties::default());
        assert_eq!((ops(&early), early.ref_start, early.score), ("300=".to_string(), 0, 300 - 16));
    }

    #[test]
    fn the_band_gives_the_full_matrix_answer_on_random_pairs() {
        let mut rng = Rng(7);
        for case in 0..300 {
            let m = 150 + rng.below(450);
            let r = rng.dna(m);
            let (a, b) = (rng.below(m / 4), m - rng.below(m / 4));
            let n_indels = rng.below(4);
            let indels: Vec<(usize, i64)> = (0..n_indels)
                .map(|_| {
                    let len = 1 + rng.below(40) as i64;
                    (rng.below(b - a - 60) + 5, if rng.below(2) == 0 { len } else { -len })
                })
                .collect();
            let subs = rng.below(40);
            let q = mutate(&mut rng, &r[a..b], subs, &indels);
            let ties = Ties { codon: case % 2 == 0, gap_first: false };
            for ends in [Ends::free(m), Ends::near(a, b, 10, m), Ends::anchored(a, b, 10, m)] {
                let full = fit_full(&q, &r, &Nucleotide, ends, ties, BUDGET).unwrap();
                let band = fit(&q, &r, &Nucleotide, ends, ties, BUDGET).unwrap();
                match (full, band) {
                    (Some(f), Some(mut g)) => {
                        g.band = 0;
                        assert_eq!(f, g, "case {case} ends {ends:?}");
                    }
                    (None, None) => {}
                    (f, g) => panic!("case {case}: full {f:?} band {g:?}"),
                }
            }
        }
    }

    #[test]
    fn a_drift_wider_than_the_first_band_is_found_by_the_second() {
        let mut rng = Rng(8);
        let r = rng.dna(4000);
        // +90 then -90, 1,500 bases apart: the path leaves a 32-diagonal band and comes back.
        let at = unshiftable(&r, 2500, 90);
        let ins = unshiftable_insert(&mut rng, &r, 1000, 90);
        let mut q = r.clone();
        q.drain(at..at + 90);
        q.splice(1000..1000, ins);
        let ends = Ends::near(0, 4000, 10, 4000);
        let p = nt(&q, &r, ends, Ties::default());
        assert_eq!(ops(&p), format!("1000=90I{}=90D{}=", at - 1000, 3910 - at));
        assert!(p.band > 32, "band {}", p.band);
        let full = fit_full(&q, &r, &Nucleotide, ends, Ties::default(), BUDGET).unwrap().unwrap();
        assert_eq!(full.ops, p.ops);
    }

    #[test]
    fn divergence_alone_can_need_the_second_band_and_still_be_exact() {
        // No indel at all, but enough substitutions that a narrow band cannot rule out a
        // gapped detour. The answer is still all pairs.
        let mut rng = Rng(9);
        let r = rng.dna(3000);
        let q = mutate(&mut rng, &r, 120, &[]);
        let p = nt(&q, &r, Ends::near(0, 3000, 10, 3000), Ties::default());
        assert_eq!(ops(&p), "3000=");
        assert!(p.band > FIRST_BAND);
    }

    #[test]
    fn a_matrix_over_budget_is_refused_with_its_size() {
        let mut rng = Rng(10);
        let r = rng.dna(4000);
        let q = mutate(&mut rng, &r, 0, &[]);
        let err = fit(&q, &r, &Nucleotide, Ends::near(0, 4000, 10, 4000), Ties::default(), 100_000).unwrap_err();
        assert!(err.needed_bytes > 100_000);
        assert!(fit(&q, &r, &Nucleotide, Ends::near(0, 4000, 10, 4000), Ties::default(), err.needed_bytes).is_ok());
    }

    #[test]
    fn ends_that_admit_nothing_give_none() {
        let r = Rng(11).dna(100);
        let ends = Ends { start: (90, 100), end: (0, 10), anchor: None };
        assert_eq!(fit(&r[..50], &r, &Nucleotide, ends, Ties::default(), BUDGET).unwrap(), None);
    }

    #[test]
    fn a_long_pair_stays_cheap() {
        // 21 kb against 21 kb with a few indels: a band, not 441 million cells.
        let mut rng = Rng(12);
        let r = rng.dna(21_000);
        let q = mutate(&mut rng, &r, 0, &[(5_000, -12), (11_000, 9), (17_000, -3)]);
        let p = fit(&q, &r, &Nucleotide, Ends::near(0, 21_000, 10, 21_000), Ties::default(), 64 << 20)
            .unwrap()
            .unwrap();
        let gaps: Vec<&(Op, u32)> = p.ops.iter().filter(|(op, _)| *op != Op::Pair).collect();
        assert_eq!(gaps, [&(Op::Del, 12), &(Op::Ins, 9), &(Op::Del, 3)]);
    }

    #[test]
    fn residues_align_with_whole_gaps_placed_rightmost() {
        let r = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ";
        let mut q = r.to_vec();
        q.drain(10..12);
        let p = fit(&q, r, &Protein, Ends::free(r.len()), Ties { gap_first: true, ..Ties::default() }, BUDGET)
            .unwrap()
            .unwrap();
        let gaps: Vec<&(Op, u32)> = p.ops.iter().filter(|(op, _)| *op != Op::Pair).collect();
        assert_eq!(gaps, [&(Op::Del, 2)]);
    }

    #[test]
    fn the_scores_are_the_documented_ones() {
        let s = Nucleotide;
        assert_eq!((s.sub(b'A', b'A'), s.sub(b'A', b'C'), s.sub(b'N', b'A'), s.sub(b'A', b'-')), (1, -2, 0, 0));
        assert_eq!((s.open(), s.extend(), s.best(b'G'), s.best(b'N')), (12, 1, 1, 0));
        let p = Protein;
        assert_eq!((p.sub(b'W', b'W'), p.sub(b'A', b'R'), p.sub(b'*', b'*'), p.sub(b'?', b'A')), (11, -1, 1, 0));
        assert_eq!((p.open(), p.extend(), p.best(b'W'), p.best(b'X')), (11, 1, 11, 0));
    }
}
