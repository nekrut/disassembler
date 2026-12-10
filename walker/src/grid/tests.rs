use super::gotoh::tests::{mutate, unshiftable, Rng};
use super::*;
use crate::clean::codon_qc;
use std::path::PathBuf;

fn query(id: &str, seq: &[u8]) -> Query {
    Query { name: id.into(), record_id: id.into(), seq: seq.to_vec(), path: PathBuf::from("ref.fa"), n_records: 1 }
}

/// A stop-free CDS: ATG, sense codons, TAA.
fn cds(rng: &mut Rng, codons: usize) -> Vec<u8> {
    const SENSE: [&[u8; 3]; 12] = [
        b"GCT", b"GAA", b"AAA", b"CTG", b"GGT", b"ACC", b"TTC", b"CAG", b"GAT", b"ATC", b"CGT", b"GTG",
    ];
    let mut s = b"ATG".to_vec();
    for _ in 0..codons - 2 {
        s.extend_from_slice(SENSE[rng.below(SENSE.len())]);
    }
    s.extend_from_slice(b"TAA");
    s
}

fn grid_of(seqs: &[(&str, &[u8])]) -> (GridRef, Vec<Query>) {
    let queries: Vec<Query> = seqs.iter().map(|(id, s)| query(id, s)).collect();
    (build_grid(&queries, None, 11, false).unwrap(), queries)
}

fn notations(p: &Placement) -> Vec<String> {
    p.indels.iter().map(|e| e.notation()).collect()
}

fn check_inverse(p: &Placement, primary: &[u8]) {
    assert_eq!(reconstruct(&p.row, &p.indels, p.span), primary.to_ascii_uppercase(), "{:?}", notations(p));
    assert_eq!(p.map.len(), primary.len());
    for (i, col) in p.map.iter().enumerate() {
        if let Some(c) = col {
            assert_eq!(p.row[*c as usize], primary[i].to_ascii_uppercase());
        }
    }
}

#[test]
fn the_reference_itself_is_a_full_row_with_no_indels() {
    let r = cds(&mut Rng(1), 120);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&r, &grid, 0, (0, r.len()), false).unwrap();
    assert_eq!((p.row.as_slice(), p.indels.len(), p.span), (r.as_slice(), 0, (0, r.len() as u32)));
    assert_eq!((p.matches, p.mismatches, p.mode), (r.len() as u32, 0, AlnMode::Nt));
    assert_eq!((p.pident(), p.coverage()), (100.0, 1.0));
}

#[test]
fn a_deletion_is_dashes_and_an_insertion_is_beside_the_row() {
    let mut rng = Rng(2);
    let r = cds(&mut rng, 200);
    let mut q = r.clone();
    q.splice(300..300, b"GCAGCA".iter().copied());
    q.drain(150..159);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&q, &grid, 0, (0, r.len()), false).unwrap();
    assert_eq!(p.row.len(), r.len());
    assert_eq!(&p.row[150..159], b"---------");
    assert_eq!(p.indels.iter().map(|e| e.len).collect::<Vec<_>>(), [9, 6]);
    assert!(p.indels.iter().all(|e| !e.edge));
    assert_eq!(p.indels[1].bases, b"GCAGCA");
    check_inverse(&p, &q);
    assert_eq!(p.coverage(), 1.0, "a trusted deletion counts as covered");
}

#[test]
fn a_primary_short_of_the_ends_leaves_them_uncovered_not_deleted() {
    let r = cds(&mut Rng(3), 200);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&r[30..570], &grid, 0, (30, 570), false).unwrap();
    assert_eq!(p.span, (30, 570));
    assert!(p.indels.is_empty());
    assert!(p.row[..30].iter().chain(&p.row[570..]).all(|b| *b == b'-'));
    assert_eq!(p.coverage(), 540.0 / 600.0);
    check_inverse(&p, &r[30..570]);
}

#[test]
fn an_indel_near_an_end_of_the_row_is_an_edge() {
    let r = cds(&mut Rng(4), 200);
    let mut q = r.clone();
    q.drain(4..7);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&q, &grid, 0, (0, r.len()), false).unwrap();
    check_inverse(&p, &q);
    // Three bases from the start there is nothing to anchor a gap: it comes out as a
    // shorter span or as an edge indel, never as a trusted one.
    assert!(p.indels.iter().all(|e| e.edge), "{:?}", notations(&p));
}

/// The first bases of Zika NS5, where a shift of one leaves 6 of 10 bases matching: with
/// free ends, dropping column 1 and mismatching four bases scored one better than the gap.
const LOW_COMPLEXITY_HEAD: &[u8] = b"GGGGGTGGAACAGGA";

fn low_complexity_cds(rng: &mut Rng, codons: usize) -> Vec<u8> {
    let mut r = LOW_COMPLEXITY_HEAD.to_vec();
    r.extend_from_slice(&cds(rng, codons)[3..]);
    r
}

#[test]
fn an_indel_ten_bases_from_an_end_is_that_indel_not_substitutions() {
    let r = low_complexity_cds(&mut Rng(21), 120);
    let m = r.len();
    let (grid, _) = grid_of(&[("g", &r)]);
    for want_aa in [false, true] {
        // Base 11 deleted: a frameshift, and trusted, since ten bases lie before it.
        let mut q = r.clone();
        q.remove(10);
        let p = place(&q, &grid, 0, (0, m), want_aa).unwrap();
        assert_eq!((notations(&p), p.span, p.mismatches), (vec!["11del".to_string()], (0, m as u32), 0));
        assert!(!p.indels[0].edge);
        assert_eq!(&p.row[..14], b"GGGGGTGGAA-AGG");
        check_inverse(&p, &q);

        // A base inserted ten bases in, and one ten bases before the end.
        let mut q = r.clone();
        q.insert(10, b'T');
        q.insert(m + 1 - 10, b'T');
        let p = place(&q, &grid, 0, (0, m), want_aa).unwrap();
        assert_eq!((p.span, p.mismatches, p.indels.len()), ((0, m as u32), 0, 2), "{:?}", notations(&p));
        assert!(p.indels.iter().all(|e| e.kind == IndelKind::Ins && e.len == 1 && !e.edge), "{:?}", notations(&p));
        assert_eq!(p.row, r);
        check_inverse(&p, &q);
    }
}

#[test]
fn a_codon_deleted_near_the_end_leaves_the_stop_where_it_is() {
    // ATT deleted 12 bases before the end: the sample's own TAA was read one codon to the
    // left, as a premature stop, and the last codon left uncovered.
    let mut r = cds(&mut Rng(22), 100);
    let m = r.len();
    r[m - 15..m - 3].copy_from_slice(b"ATTATTAATAAT");
    let (grid, _) = grid_of(&[("g", &r)]);
    let mut q = r.clone();
    q.drain(m - 15..m - 12);
    for want_aa in [false, true] {
        let p = place(&q, &grid, 0, (0, m), want_aa).unwrap();
        assert_eq!((p.span, p.mismatches), ((0, m as u32), 0), "{:?}", notations(&p));
        assert_eq!(p.indels.len(), 1, "{:?}", notations(&p));
        assert_eq!((p.indels[0].kind, p.indels[0].len), (IndelKind::Del, 3));
        assert_eq!(&p.row[m - 3..], b"TAA");
        check_inverse(&p, &q);
    }
}

#[test]
fn an_end_moves_only_for_what_an_indel_there_would_cost() {
    let mut rng = Rng(23);
    for case in 0..300 {
        // Two letters, so a shifted flank matches about half the time.
        let m = 3 * (40 + rng.below(60));
        let r: Vec<u8> = (0..m).map(|_| b"GA"[rng.below(2)]).collect();
        let queries = [query("g", &r)];
        let grid = build_grid(&queries, None, 11, true).unwrap();
        let (a, b) = (rng.below(20), m - rng.below(20));
        let d = 10 + rng.below(12);
        let len = 1 + rng.below(3);
        let at_start = rng.below(2) == 0;
        let deletion = rng.below(2) == 0;
        let mut q = r[a..b].to_vec();
        let at = if at_start { d } else { q.len() - d - if deletion { len } else { 0 } };
        if deletion {
            q.drain(at..at + len);
        } else {
            let ins: Vec<u8> = (0..len).map(|_| b"CT"[rng.below(2)]).collect();
            q.splice(at..at, ins);
        }
        let p = place(&q, &grid, 0, (a, b), false).unwrap();
        check_inverse(&p, &q);
        let what = format!("case {case}: {:?}", notations(&p));
        assert_eq!(p.span, (a as u32, b as u32), "{what}");
        assert_eq!(p.mismatches, 0, "{what}");
        assert_eq!(p.indels.len(), 1, "{what}");
        assert_eq!((p.indels[0].kind == IndelKind::Del, p.indels[0].len as usize), (deletion, len), "{what}");
    }
}

#[test]
fn bases_past_the_gene_end_stay_an_untrusted_insertion() {
    // What the edge rule is for, as real walks show it: a path that runs on past the stop
    // codon, or round a circular genome into its own start. The row is the gene's.
    let mut rng = Rng(25);
    let r = cds(&mut rng, 150);
    let m = r.len();
    let (grid, _) = grid_of(&[("g", &r)]);
    let mut past = r.clone();
    past.extend(rng.dna(63));
    let mut round = r[40..].to_vec();
    round.extend_from_slice(&r[..29]);
    for (q, span) in [(&past, (0, m)), (&round, (40, m))] {
        for want_aa in [false, true] {
            let p = place(q, &grid, 0, span, want_aa).unwrap();
            assert_eq!(p.span, (span.0 as u32, m as u32), "{:?}", notations(&p));
            assert_eq!(p.indels.len(), 1, "{:?}", notations(&p));
            assert!(p.indels[0].edge && p.indels[0].kind == IndelKind::Ins, "{:?}", notations(&p));
            assert_eq!(&p.row[span.0..], &r[span.0..]);
            check_inverse(&p, q);
        }
    }
}

#[test]
fn a_primary_that_starts_later_than_its_span_says_is_still_uncovered_there() {
    // The span is a claim about the alignment that produced the primary, and can be off:
    // then the ends move, for the price of a gap, and nothing is called a deletion.
    let r = cds(&mut Rng(24), 200);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&r[5..594], &grid, 0, (0, 600), false).unwrap();
    assert_eq!((p.span, p.indels.len(), p.mismatches), ((5, 594), 0, 0));
    let p = place(&r[2..600], &grid, 0, (6, 600), false).unwrap();
    assert_eq!((p.span, p.indels.len(), p.mismatches), ((2, 600), 0, 0));
}

#[test]
fn a_wrong_span_is_survived_by_looking_everywhere() {
    let r = cds(&mut Rng(5), 300);
    let (grid, _) = grid_of(&[("g", &r)]);
    let part = &r[400..800];
    let p = place(part, &grid, 0, (0, 400), false).unwrap();
    assert_eq!(p.span, (400, 800));
    check_inverse(&p, part);
}

#[test]
fn something_unlike_the_reference_is_unplaced_not_forced_on() {
    let mut rng = Rng(6);
    let r = cds(&mut rng, 200);
    let (grid, _) = grid_of(&[("g", &r)]);
    let other = rng.dna(600);
    match place(&other, &grid, 0, (0, 600), false) {
        Err(Unplaced::LowIdentity(f)) => assert!(f < MIN_PLACED_IDENTITY),
        got => panic!("{got:?}"),
    }
    // Nor is a run of one base "aligned" by leaving nearly all of it out of the columns.
    match place(&[b'C'; 600], &grid, 0, (0, 600), false) {
        Err(Unplaced::LowIdentity(f)) => assert!(f < MIN_PLACED_IDENTITY),
        got => panic!("{got:?}"),
    }
}

#[test]
fn placement_inverts_on_random_primaries_in_both_modes() {
    let mut rng = Rng(7);
    for case in 0..200 {
        let codons = 60 + rng.below(200);
        let r = cds(&mut rng, codons);
        let m = r.len();
        let (a, b) = (rng.below(m / 8), m - rng.below(m / 8));
        let n_indels = rng.below(3);
        let indels: Vec<(usize, i64)> = (0..n_indels)
            .map(|_| {
                let len = 1 + rng.below(12) as i64;
                (20 + rng.below(b - a - 60), if rng.below(2) == 0 { len } else { -len })
            })
            .collect();
        let subs = rng.below(12);
        let q = mutate(&mut rng, &r[a..b], subs, &indels);
        let (grid, _) = grid_of(&[("g", &r)]);
        for want_aa in [false, true] {
            let p = place(&q, &grid, 0, (a, b), want_aa).unwrap_or_else(|e| panic!("case {case}: {e:?}"));
            check_inverse(&p, &q);
            assert_eq!(p.row.len(), m);
            if p.mode == AlnMode::Aa {
                assert!(p.indels.iter().all(|e| e.len % 3 == 0 && e.pos % 3 == 0), "case {case}: {:?}", notations(&p));
            }
        }
    }
}

#[test]
fn amino_acid_mode_moves_a_gap_off_the_middle_of_a_codon() {
    // GCT GAA [AAA] CTG, with the codon before the deletion changed so that nucleotide
    // scoring is free to slide the gap into it.
    let r = b"ATGGGTACCGCTGAAAAACTGTTCCAGGATATCCGTGTGGGTACCTTCCAGGATATCCGTGTGGCTGAACTGGGTTAA".to_vec();
    assert_eq!(r.len() % 3, 0);
    let mut q = r.clone();
    q.drain(15..18); // AAA, codon 6
    q[14] = b'C'; // GAA -> GAC beside it
    let (grid, _) = grid_of(&[("g", &r)]);
    let aa = place(&q, &grid, 0, (0, r.len()), true).unwrap();
    assert_eq!(aa.mode, AlnMode::Aa);
    assert!(aa.indels.iter().all(|e| e.pos % 3 == 0 && e.len % 3 == 0), "{:?}", notations(&aa));
    assert!(codon_qc(&aa.row, &aa.indels).split_codons.is_empty());
    check_inverse(&aa, &q);
}

#[test]
fn amino_acid_mode_falls_back_on_a_frameshift_and_says_so() {
    let r = cds(&mut Rng(8), 150);
    let mut q = r.clone();
    q.drain(200..201);
    let (grid, _) = grid_of(&[("g", &r)]);
    let p = place(&q, &grid, 0, (0, r.len()), true).unwrap();
    assert_eq!(p.mode, AlnMode::AaFallbackNt);
    assert_eq!(notations(&p), ["201del"]);
    check_inverse(&p, &q);
}

#[test]
fn amino_acid_mode_reads_a_primary_that_starts_mid_codon() {
    let r = cds(&mut Rng(9), 150);
    let (grid, _) = grid_of(&[("g", &r)]);
    for start in [31, 32, 33] {
        let mut q = r[start..400].to_vec();
        q.drain(100..106);
        let p = place(&q, &grid, 0, (start, 400), true).unwrap();
        assert_eq!(p.mode, AlnMode::Aa, "start {start}");
        assert_eq!(p.span.0 as usize, start);
        assert!(p.indels.iter().all(|e| e.pos % 3 == 0 && e.len == 6), "start {start}: {:?}", notations(&p));
        check_inverse(&p, &q);
    }
}

#[test]
fn a_non_coding_grid_ignores_amino_acid_mode() {
    let r = Rng(10).dna(301);
    let queries = [query("rna", &r)];
    let grid = build_grid(&queries, None, 11, false).unwrap();
    assert!(!grid.is_cds && grid.aa.is_empty());
    let p = place(&r, &grid, 0, (0, 301), true).unwrap();
    assert_eq!(p.mode, AlnMode::Nt);
}

#[test]
fn the_grid_is_the_first_reference_unless_one_is_named() {
    let mut rng = Rng(11);
    let a = cds(&mut rng, 100);
    let b = mutate(&mut rng, &a, 6, &[]);
    let queries = [query("a", &a), query("b", &b)];
    let first = build_grid(&queries, None, 11, false).unwrap();
    assert_eq!((first.id.as_str(), first.pool_index), ("a", 0));
    assert_eq!(first.lifts[0], Lift::Identity);
    let named = build_grid(&queries, Some("b"), 11, false).unwrap();
    assert_eq!((named.id.as_str(), named.pool_index), ("b", 1));
    assert_eq!(named.lifts[1], Lift::Identity);
    let err = build_grid(&queries, Some("c"), 11, false).err().unwrap().to_string();
    assert!(err.contains("--grid-ref") && err.contains("a, b"), "{err}");
}

#[test]
fn a_bad_code_or_a_reference_with_stops_is_a_usage_error() {
    let r = cds(&mut Rng(12), 60);
    let err = build_grid(&[query("g", &r)], None, 7, false).err().unwrap().to_string();
    assert!(err.contains("unknown genetic code 7"), "{err}");
    let mut stopped = r.clone();
    stopped[30..33].copy_from_slice(b"TAG");
    let err = build_grid(&[query("g", &stopped)], None, 11, false).err().unwrap().to_string();
    assert!(err.contains("in-frame stop codon") && err.contains("--non-coding"), "{err}");
    assert!(build_grid(&[query("g", &stopped)], None, 11, true).is_ok());
}

#[test]
fn another_strain_is_lifted_onto_the_grid_through_its_own_indels() {
    let mut rng = Rng(13);
    let wuhan = cds(&mut rng, 300);
    // A strain with a 9-base deletion near 300.
    let at = unshiftable(&wuhan, 300, 9);
    let mut strain = wuhan.clone();
    strain.drain(at..at + 9);
    let (grid, _) = grid_of(&[("wuhan", &wuhan), ("strain", &strain)]);
    let Lift::Map(map) = &grid.lifts[1] else { panic!("{:?}", grid.lifts[1]) };
    assert_eq!(map.len(), strain.len() + 1);
    assert_eq!((map[0], map[at - 1], map[at]), (0, at as u32 - 1, at as u32 + 9));
    assert_eq!(*map.last().unwrap() as usize, wuhan.len());

    // A primary reconstructed against the strain lands on Wuhan's columns, deletion and all,
    // although the span it reports is in the strain's coordinates.
    let part = &strain[at - 50..at + 200];
    let p = place(part, &grid, 1, (at - 50, at + 200), false).unwrap();
    assert_eq!(p.row.len(), wuhan.len());
    assert_eq!(p.span, (at as u32 - 50, at as u32 + 209));
    assert_eq!(notations(&p), [format!("{}_{}del", at + 1, at + 9)]);
    check_inverse(&p, part);
}

#[test]
fn a_reference_unlike_the_grid_is_off_it_and_its_primaries_unplaced() {
    let mut rng = Rng(14);
    let a = cds(&mut rng, 100);
    let other = rng.dna(300);
    let queries = [query("a", &a), query("other", &other)];
    let grid = build_grid(&queries, None, 11, false).unwrap();
    assert!(matches!(grid.lifts[1], Lift::OffGrid(_)));
    let lines = off_grid_warnings(&grid, &queries);
    assert_eq!(lines.len(), 1);
    assert!(lines[0].contains("other") && lines[0].contains("off the grid"));
    match place(&other, &grid, 1, (0, 300), false) {
        Err(Unplaced::OffGrid(why)) => assert!(why.contains("off the grid")),
        got => panic!("{got:?}"),
    }
}

/// The shipped spike panel: ten strains against Wuhan, which carry the deletions and the
/// insertion that made MAFFT's rows split codons.
#[test]
fn the_spike_panel_places_cleanly_and_by_codon_in_amino_acid_mode() {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../panels/sarscov2_spike_11strains.fa");
    let Ok(text) = std::fs::read_to_string(&path) else {
        eprintln!("SKIP: {} is absent", path.display());
        return;
    };
    let mut records: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            records.push((h.split_whitespace().next().unwrap().to_string(), Vec::new()));
        } else if let Some(last) = records.last_mut() {
            last.1.extend_from_slice(line.trim().as_bytes());
        }
    }
    assert_eq!(records.len(), 11);
    let queries: Vec<Query> = records.iter().map(|(id, s)| query(id, s)).collect();
    let grid = build_grid(&queries, None, 1, false).unwrap();
    assert_eq!(grid.id, "Wuhan_Hu1_ref");
    assert!(grid.is_cds && grid.has_term_stop);
    assert!(grid.lifts.iter().all(|l| !matches!(l, Lift::OffGrid(_))));

    for (k, (id, seq)) in records.iter().enumerate().skip(1) {
        let nt = place(seq, &grid, k, (0, seq.len()), false).unwrap();
        let aa = place(seq, &grid, k, (0, seq.len()), true).unwrap();
        for p in [&nt, &aa] {
            check_inverse(p, seq);
            assert_eq!(p.row.len(), grid.seq.len());
            assert!(p.pident() > 97.0, "{id}: {}", p.pident());
            let net: i64 = p.indels.iter().map(|e| e.delta()).sum();
            assert_eq!(net, seq.len() as i64 - grid.seq.len() as i64, "{id}");
        }
        assert_eq!(aa.mode, AlnMode::Aa, "{id}");
        assert!(codon_qc(&aa.row, &aa.indels).split_codons.is_empty(), "{id}: {:?}", notations(&aa));
        assert!(aa.indels.iter().all(|e| e.pos % 3 == 0 && e.len % 3 == 0), "{id}: {:?}", notations(&aa));
        // Residues cost a few bases of identity for whole-codon gaps, never many.
        assert!(aa.mismatches <= nt.mismatches + 6, "{id}: {} vs {}", aa.mismatches, nt.mismatches);
    }
    // Alpha's H69/V70 deletion, by codon and on the boundary.
    let alpha = place(&records[1].1, &grid, 1, (0, records[1].1.len()), true).unwrap();
    assert!(notations(&alpha).contains(&"205_210del".to_string()), "{:?}", notations(&alpha));
}
