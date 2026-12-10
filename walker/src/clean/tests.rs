use super::*;
use crate::types::{Indel, IndelKind};
use std::path::PathBuf;

/// `tests/fixtures/<name>` at the repo root. Panics if the directory is there and the file is
/// not: only a source tree without the Python side (the crate packaged alone) may skip.
fn fixture(name: &str) -> Option<String> {
    let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("tests").join("fixtures");
    if !dir.is_dir() {
        eprintln!("SKIP: {} is absent, so the shared fixtures cannot be read", dir.display());
        return None;
    }
    let path = dir.join(name);
    Some(std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())))
}

/// Data rows as `column name -> cell`, using the last `#` line as the header.
fn rows(text: &str) -> Vec<std::collections::HashMap<String, String>> {
    let header: Vec<&str> = text
        .lines()
        .rfind(|l| l.starts_with('#'))
        .expect("a header line")
        .trim_start_matches('#')
        .split('\t')
        .collect();
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let cells: Vec<&str> = l.split('\t').collect();
            assert_eq!(cells.len(), header.len(), "{l}");
            header.iter().zip(cells).map(|(h, c)| (h.to_string(), c.to_string())).collect()
        })
        .collect()
}

fn listed(cell: &str) -> Vec<String> {
    if cell == "." {
        Vec::new()
    } else {
        cell.split(',').map(str::to_string).collect()
    }
}

fn parse_indels(cell: &str) -> Vec<Indel> {
    listed(cell)
        .iter()
        .map(|spec| {
            let f: Vec<&str> = spec.split(':').collect();
            assert_eq!(f.len(), 5, "{spec}");
            Indel {
                kind: if f[0] == "ins" { IndelKind::Ins } else { IndelKind::Del },
                pos: f[1].parse().unwrap(),
                len: f[2].parse().unwrap(),
                bases: f[3].as_bytes().to_vec(),
                edge: f[4] == "1",
            }
        })
        .collect()
}

fn notations(v: &[Indel]) -> Vec<String> {
    v.iter().map(Indel::notation).collect()
}

#[test]
fn the_tables_are_the_ones_the_tiler_reads() {
    let Some(text) = fixture("genetic_codes.tsv") else { return };
    let cases = rows(&text);
    assert_eq!(cases.len(), GeneticCode::ids().len());
    let codons: Vec<[u8; 3]> = b"TCAG"
        .iter()
        .flat_map(|a| b"TCAG".iter().flat_map(move |b| b"TCAG".iter().map(move |c| [*a, *b, *c])))
        .collect();
    for c in &cases {
        let id: u32 = c["id"].parse().unwrap();
        let code = GeneticCode::by_id(id).unwrap_or_else(|| panic!("code {id} is missing"));
        let got: String = codons.iter().map(|k| code.residue(k) as char).collect();
        assert_eq!(got, c["residues"], "code {id}");
    }
}

#[test]
fn the_differences_the_cases_rely_on() {
    let code = |id| GeneticCode::by_id(id).unwrap();
    assert_eq!((code(11).residue(b"TGA"), code(4).residue(b"TGA")), (b'*', b'W'));
    assert_eq!((code(11).residue(b"TAA"), code(6).residue(b"TAA")), (b'*', b'Q'));
    assert_eq!((code(11).residue(b"CTG"), code(12).residue(b"CTG")), (b'L', b'S'));
    assert_eq!((code(11).residue(b"AGA"), code(2).residue(b"AGA")), (b'R', b'*'));
    assert!(GeneticCode::by_id(7).is_none() && GeneticCode::by_id(0).is_none());
    // Not three of ACGT: never a residue, never a stop.
    assert_eq!(code(11).residue(b"TA-"), b'X');
    assert_eq!(code(11).residue(b"taa"), b'X');
    assert_eq!(code(11).residue(b"TANN"), b'X');
    assert_eq!(code(11).translate(b"ATGTAA---GCnAC"), b"M*-X".to_vec());
    assert_eq!(code(11).translate(b"atggct"), b"MA".to_vec());
}

#[test]
fn every_shared_case() {
    let Some(text) = fixture("clean_rules.tsv") else { return };
    let cases = rows(&text);
    assert!(cases.len() >= 40, "only {} cases", cases.len());
    for c in &cases {
        let id = &c["id"];
        let code = GeneticCode::by_id(c["genetic_code"].parse().unwrap()).unwrap();
        let (reference, row) = (c["reference"].as_bytes(), c["row"].as_bytes());
        let indels = parse_indels(&c["indels"]);
        assert_eq!(notations(&indels), listed(&c["exp_notation"]), "{id}: notation");

        let frame = ref_frame(reference, &code, c["non_coding"] == "1");
        if c["exp_verdict"] == "ERROR_REFERENCE_STOPS" {
            assert!(frame.is_err(), "{id}: the reference should have been refused");
            continue;
        }
        let (is_cds, has_term) = frame.unwrap_or_else(|s| panic!("{id}: refused, stops {s:?}"));
        assert_eq!(is_cds as u8, c["exp_ref_is_cds"].parse::<u8>().unwrap(), "{id}: is_cds");
        assert_eq!(has_term as u8, c["exp_has_term_stop"].parse::<u8>().unwrap(), "{id}: term");
        assert_eq!(row.len(), reference.len(), "{id}: the row is on the grid");

        let rules = Rules {
            code: &code,
            is_cds,
            has_term_stop: has_term,
            max_internal_stops: c["max_internal_stops"].parse().unwrap(),
            allow_frameshifts: c["allow_frameshifts"] == "1",
            require_full_length: false,
        };
        let j = judge(row, &indels, reference.len(), &rules);
        assert_eq!(notations(&j.in_frame), listed(&c["exp_in_frame"]), "{id}: in frame");
        assert_eq!(notations(&j.shifted), listed(&c["exp_shifted"]), "{id}: shifted");
        let stops: Vec<String> = j.stop_codons.iter().map(|s| s.to_string()).collect();
        assert_eq!(stops, listed(&c["exp_stop_codons"]), "{id}: stops");
        assert_eq!(j.verdict.as_str(), c["exp_verdict"], "{id}: verdict");
    }
}

/// `--require-full-length`: covered means a base or a trusted deletion at every position,
/// and it is judged after the frame and the stops.
#[test]
fn a_row_short_of_the_reference_is_partial_only_when_full_length_is_required() {
    let code = GeneticCode::by_id(11).unwrap();
    let reference = b"ATGGCTGAAAAACTGGGTACCTTCCAGGATATCCGTGTGGCTGAAAAACTGGGTACCTTCTAA";
    let verdict = |row: &[u8], indels: &[Indel], is_cds: bool, strict: bool| {
        let rules = Rules {
            code: &code,
            is_cds,
            has_term_stop: is_cds,
            max_internal_stops: 0,
            allow_frameshifts: false,
            require_full_length: strict,
        };
        judge(row, indels, reference.len(), &rules).verdict
    };
    let both = |row: &[u8], indels: &[Indel]| (verdict(row, indels, true, false), verdict(row, indels, true, true));
    let cut = |from: usize, to: usize| -> Vec<u8> {
        let mut row = reference.to_vec();
        row[from..to].fill(b'-');
        row
    };
    use Verdict::{Clean, Frameshift, Partial, PrematureStops};

    assert_eq!(both(reference, &[]), (Clean, Clean));
    assert_eq!(both(&cut(0, 6), &[]), (Clean, Partial), "the head is missing");
    assert_eq!(both(&cut(57, 63), &[]), (Clean, Partial), "the tail is missing");
    assert_eq!(both(&cut(62, 63), &[]), (Clean, Partial), "one base is enough");

    // A trusted deletion is the sample's own sequence; an edge one is not known to be.
    let mut del = indel(IndelKind::Del, 30, 3);
    assert_eq!(both(&cut(30, 33), std::slice::from_ref(&del)), (Clean, Clean));
    del.edge = true;
    assert_eq!(both(&cut(30, 33), std::slice::from_ref(&del)), (Clean, Partial));
    assert!(covers_reference(&cut(30, 36), &[indel(IndelKind::Del, 30, 6)]));
    assert!(!covers_reference(&cut(30, 36), &[indel(IndelKind::Del, 30, 3)]), "three dashes are unexplained");
    // An insertion covers nothing.
    assert!(!covers_reference(&cut(0, 3), &[indel(IndelKind::Ins, 30, 3)]));

    // A short row that breaks a rule is flagged for the rule.
    let mut shifted = cut(57, 63);
    shifted[12] = b'-';
    assert_eq!(both(&shifted, &[indel(IndelKind::Del, 12, 1)]), (Frameshift, Frameshift));
    let mut stopped = cut(57, 63);
    stopped[3..6].copy_from_slice(b"TAA");
    assert_eq!(both(&stopped, &[]), (PrematureStops, PrematureStops));

    // Length is not a coding rule.
    assert_eq!(verdict(&cut(0, 6), &[], false, true), Partial);
    assert_eq!(verdict(reference, &[], false, true), Clean);
    assert_eq!(Partial.as_str(), "CLEAN_PARTIAL");
}

fn indel(kind: IndelKind, pos: u32, len: u32) -> Indel {
    Indel { kind, pos, len, bases: vec![b'A'; len as usize], edge: false }
}

#[test]
fn an_indel_near_either_end_of_the_covered_span_is_an_edge() {
    let mut v = vec![
        indel(IndelKind::Del, 9, 3),   // 9 from the start
        indel(IndelKind::Del, 10, 3),  // 10 from the start
        indel(IndelKind::Del, 87, 3),  // ends at 90: 10 before the end
        indel(IndelKind::Del, 88, 3),  // ends at 91: 9 before the end
        indel(IndelKind::Ins, 90, 3),  // 10 before the end
        indel(IndelKind::Ins, 91, 3),
        indel(IndelKind::Ins, 100, 3), // after the last base
        indel(IndelKind::Ins, 0, 3),   // before the first
    ];
    mark_edges(&mut v, (0, 100));
    let edges: Vec<bool> = v.iter().map(|e| e.edge).collect();
    assert_eq!(edges, [true, false, false, true, false, true, true, true]);
    // The span is what counts, not the reference's ends.
    let mut w = vec![indel(IndelKind::Del, 25, 3)];
    mark_edges(&mut w, (20, 100));
    assert!(w[0].edge);
}

#[test]
fn codon_qc_reads_the_row() {
    let q = codon_qc(b"ATG---GC-TAA", &[]);
    assert_eq!(q.internal_gap_runs, vec![3, 1]);
    assert_eq!(q.split_codons, vec![3]);
    // Uncovered ends are not internal, but a ragged end does split its codon.
    let q = codon_qc(b"----GCTGAA--", &[indel(IndelKind::Ins, 6, 4), indel(IndelKind::Del, 2, 2)]);
    assert_eq!(q.internal_gap_runs, Vec::<u32>::new());
    assert_eq!(q.split_codons, vec![2, 4]);
    assert_eq!(q.ins_bases, 4);
}

#[test]
fn notation_is_the_tilers() {
    let mut e = Indel { kind: IndelKind::Ins, pos: 685, len: 1, bases: b"T".to_vec(), edge: false };
    assert_eq!(e.notation(), "685_686insT");
    e = Indel { kind: IndelKind::Del, pos: 2315, len: 6, bases: b"ACGTAC".to_vec(), edge: false };
    assert_eq!(e.notation(), "2316_2321del");
    e = Indel { kind: IndelKind::Del, pos: 708, len: 1, bases: b"C".to_vec(), edge: true };
    assert_eq!(e.notation(), "709del(edge)");
}
