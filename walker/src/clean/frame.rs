//! The frame rule and the stop rule, ported from `src/disassembler/cmd/tiler.py`
//! (`split_by_frame`, `apply_indels`, `find_internal_stops`, `find_internal_stops_with_indels`,
//! `reference_frame`, `clean_verdict`). `tests/fixtures/clean_rules.tsv` holds both to the
//! same answers.

use super::codon::GeneticCode;
use crate::types::{Indel, IndelKind};

/// A frame shift counts only if it lasts this many reference bases, or never ends.
pub const FRAMESHIFT_MIN_SPAN: i64 = 30;

/// `(in_frame, shifted)`: the trusted indels that leave the frame intact, alone or as part
/// of a cluster that restores it within `FRAMESHIFT_MIN_SPAN`, and those of every stretch
/// that stays shifted longer. Edge indels are in neither.
pub fn split_by_frame(indels: &[Indel]) -> (Vec<Indel>, Vec<Indel>) {
    let mut trusted: Vec<&Indel> = indels.iter().filter(|e| !e.edge).collect();
    trusted.sort_by_key(|e| e.pos); // stable, as Python's sorted
    let (mut in_frame, mut shifted, mut cluster) = (Vec::new(), Vec::new(), Vec::new());
    let (mut offset, mut start, mut skipped) = (0i64, 0i64, 0i64);
    for e in trusted {
        let new = (offset + e.delta()).rem_euclid(3);
        if offset == 0 && new == 0 {
            in_frame.push(e.clone());
            continue;
        }
        let opening = offset == 0;
        if opening {
            // The frame shifts only after a deletion's own bases.
            start = e.pos as i64 + if e.kind == IndelKind::Del { e.len as i64 } else { 0 };
            cluster.clear();
            skipped = 0;
        }
        cluster.push(e.clone());
        offset = new;
        if offset == 0 {
            let span = e.pos as i64 - start - skipped;
            if span < FRAMESHIFT_MIN_SPAN {
                in_frame.append(&mut cluster);
            } else {
                shifted.append(&mut cluster);
            }
        } else if !opening && e.kind == IndelKind::Del {
            skipped += e.len as i64;
        }
    }
    shifted.append(&mut cluster);
    (in_frame, shifted)
}

/// The sample's own sequence: `applied` spliced into the reference-grid row.
///
/// Returns `(sample, starts, pieces)`: `starts[j]` is where piece `j` begins in the sample,
/// `pieces[j]` is `(reference position it begins at, is it an insertion)`. A `-` left in the
/// row becomes `N`, which never translates to a stop.
pub fn apply_indels(
    row: &[u8],
    ref_len: usize,
    applied: &[Indel],
) -> (Vec<u8>, Vec<usize>, Vec<(usize, bool)>) {
    let slice = |a: usize, b: usize| -> &[u8] {
        let (a, b) = (a.min(row.len()), b.min(row.len()));
        if a < b {
            &row[a..b]
        } else {
            &[]
        }
    };
    let (mut sample, mut starts, mut pieces) = (Vec::new(), Vec::new(), Vec::new());
    let (mut sample_len, mut cur) = (0usize, 0usize);
    for e in applied {
        let pos = e.pos as usize;
        if pos > cur {
            sample.extend_from_slice(slice(cur, pos));
            starts.push(sample_len);
            pieces.push((cur, false));
            sample_len += pos - cur;
            cur = pos;
        }
        match e.kind {
            IndelKind::Ins => {
                sample.extend_from_slice(&e.bases);
                starts.push(sample_len);
                pieces.push((pos, true));
                sample_len += e.len as usize;
            }
            IndelKind::Del => cur = cur.max(pos + e.len as usize),
        }
    }
    sample.extend_from_slice(slice(cur, ref_len));
    starts.push(sample_len);
    pieces.push((cur, false));
    for b in sample.iter_mut() {
        if *b == b'-' {
            *b = b'N';
        }
    }
    (sample, starts, pieces)
}

/// 1-based codon numbers of stops in the row as it sits on the grid. `skip_last` leaves out
/// the final codon, which is right only when the reference ends in its own stop.
pub fn find_internal_stops(row: &[u8], ref_len: usize, code: &GeneticCode, skip_last: bool) -> Vec<u32> {
    let end = if skip_last { ref_len.saturating_sub(3) } else { ref_len.saturating_sub(2) };
    let mut stops = Vec::new();
    let mut i = 0;
    while i < end {
        if i + 3 <= row.len() && code.is_stop(&row[i..i + 3]) {
            stops.push((i / 3 + 1) as u32);
        }
        i += 3;
    }
    stops
}

/// The same scan on the sample's own coding sequence, so a stop formed across an in-frame
/// indel is found. Positions stay 1-based reference codon numbers.
pub fn find_internal_stops_with_indels(
    row: &[u8],
    ref_len: usize,
    indels: &[Indel],
    code: &GeneticCode,
    skip_last: bool,
) -> Vec<u32> {
    let (applied, _shifted) = split_by_frame(indels);
    if applied.is_empty() {
        return find_internal_stops(row, ref_len, code, skip_last);
    }
    let (sample, starts, pieces) = apply_indels(row, ref_len, &applied);
    let end = if skip_last { sample.len().saturating_sub(3) } else { sample.len().saturating_sub(2) };
    let mut stops = Vec::new();
    let mut i = 0;
    while i < end {
        if i + 3 <= sample.len() && code.is_stop(&sample[i..i + 3]) {
            // The last piece starting at or before i.
            let j = starts.partition_point(|s| *s <= i) - 1;
            let (ref_start, is_insertion) = pieces[j];
            let ref_pos = if is_insertion { ref_start } else { ref_start + (i - starts[j]) };
            stops.push((ref_pos / 3 + 1) as u32);
        }
        i += 3;
    }
    stops
}

/// What a reference is: `(is a CDS, ends in its own stop)`, or the codon numbers of its
/// in-frame stops, which make it unusable as a coding reference.
///
/// A length that is not a multiple of 3 is non-coding whatever was asked.
pub fn ref_frame(seq: &[u8], code: &GeneticCode, non_coding: bool) -> Result<(bool, bool), Vec<u32>> {
    if non_coding || !seq.len().is_multiple_of(3) {
        return Ok((false, false));
    }
    let upper = seq.to_ascii_uppercase();
    let stops = find_internal_stops(&upper, upper.len(), code, true);
    if !stops.is_empty() {
        return Err(stops);
    }
    Ok((true, code.translate(&upper).last() == Some(&b'*')))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Verdict {
    Clean,
    /// Clean by the frame and stop rules, but short of the reference (`--require-full-length`).
    Partial,
    Frameshift,
    PrematureStops,
}

impl Verdict {
    /// The tiler's status word.
    pub fn as_str(self) -> &'static str {
        match self {
            Verdict::Clean => "CLEAN_FULL_LENGTH",
            Verdict::Partial => "CLEAN_PARTIAL",
            Verdict::Frameshift => "FLAGGED_FRAMESHIFT",
            Verdict::PrematureStops => "FLAGGED_PREMATURE_STOPS",
        }
    }
}

pub struct Judgement {
    pub in_frame: Vec<Indel>,
    pub shifted: Vec<Indel>,
    pub stop_codons: Vec<u32>,
    pub verdict: Verdict,
}

/// What the rules are judged against: the reference's frame, and how strict to be.
pub struct Rules<'a> {
    pub code: &'a GeneticCode,
    pub is_cds: bool,
    pub has_term_stop: bool,
    pub max_internal_stops: usize,
    pub allow_frameshifts: bool,
    pub require_full_length: bool,
}

/// Whether a row covers every reference position with a base or a trusted deletion: the
/// tiler's 100% coverage.
pub fn covers_reference(row: &[u8], indels: &[Indel]) -> bool {
    let bases = row.iter().filter(|b| **b != b'-').count();
    let deleted: usize =
        indels.iter().filter(|e| e.kind == IndelKind::Del && !e.edge).map(|e| e.len as usize).sum();
    bases + deleted >= row.len()
}

/// The two rules for one reference-grid row and its indels. Frame is judged before stops.
pub fn judge(row: &[u8], indels: &[Indel], ref_len: usize, rules: &Rules) -> Judgement {
    let (in_frame, shifted) = split_by_frame(indels);
    let stop_codons = if rules.is_cds {
        find_internal_stops_with_indels(row, ref_len, indels, rules.code, rules.has_term_stop)
    } else {
        Vec::new()
    };
    let frame_ok = !rules.is_cds || shifted.is_empty() || rules.allow_frameshifts;
    // Length is judged last, as the tiler does: a short row that also breaks a rule is flagged.
    let verdict = if !frame_ok {
        Verdict::Frameshift
    } else if stop_codons.len() > rules.max_internal_stops {
        Verdict::PrematureStops
    } else if rules.require_full_length && !covers_reference(row, indels) {
        Verdict::Partial
    } else {
        Verdict::Clean
    };
    Judgement { in_frame, shifted, stop_codons, verdict }
}
