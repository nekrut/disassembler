//! Stage 8: put the primary on the grid reference, judge it by the clean rules, and call
//! its SNV sites there.
//!
//! The row and the SNV positions come from one alignment, so a VCF position and an alignment
//! column cannot disagree about where a site is.

use crate::clean;
use crate::config::Config;
use crate::grid::{self, GridRef};
use crate::types::{AltHaplotype, GridPlacement, Haplotype, VcfRow};

/// An alternative allele differing from the primary at more sites than this is a rerouting,
/// not a set of linked SNVs, and is left to the alternatives file.
pub const MAX_LINKED_SNVS: usize = 8;

/// `Err` is why the primary could not be placed.
pub fn run(
    cfg: &Config,
    grid: &GridRef,
    winner: usize,
    hap: &Haplotype,
    alts: &[AltHaplotype],
    accession: &str,
) -> Result<GridPlacement, String> {
    let placed = grid::place(&hap.seq, grid, winner, hap.ref_span, cfg.align_aa).map_err(|u| u.detail())?;
    let rules = clean::Rules {
        code: &grid.code,
        is_cds: grid.is_cds,
        has_term_stop: grid.has_term_stop,
        max_internal_stops: cfg.max_internal_stops,
        allow_frameshifts: cfg.allow_frameshifts,
        require_full_length: cfg.require_full_length,
    };
    let judged = clean::judge(&placed.row, &placed.indels, grid.seq.len(), &rules);
    let qc = clean::codon_qc(&placed.row, &placed.indels);
    let (snv_rows, snv_off_grid) = snv_rows(&hap.seq, alts, &placed.map, &grid.seq, accession);
    Ok(GridPlacement {
        coverage: placed.coverage(),
        pident: placed.pident(),
        row: placed.row,
        indels: placed.indels,
        span: placed.span,
        mode: placed.mode,
        verdict: judged.verdict,
        frameshift: grid.is_cds && !judged.shifted.is_empty(),
        stop_codons: judged.stop_codons,
        qc,
        snv_rows,
        snv_off_grid,
    })
}

fn vcf_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        n @ (b'A' | b'C' | b'G' | b'T') => n,
        _ => b'N',
    }
}

/// The SNV sites of one accession on grid coordinates, and how many sat inside an insertion
/// and so have no coordinate.
///
/// Only an alternative of the primary's own length is read: an indel allele stays in the
/// alternatives file. Rows at one position are merged into one multi-allelic row.
pub fn snv_rows(
    primary: &[u8],
    alts: &[AltHaplotype],
    map: &[Option<u32>],
    grid_seq: &[u8],
    accession: &str,
) -> (Vec<VcfRow>, u32) {
    let mut rows: Vec<VcfRow> = Vec::new();
    let (mut block_id, mut skipped_blocks, mut off_grid) = (0usize, 0usize, 0u32);
    for a in alts {
        let alt_seq = &a.haplotype.seq;
        if alt_seq.len() != primary.len() {
            continue;
        }
        let diffs: Vec<usize> = (0..primary.len()).filter(|i| primary[*i] != alt_seq[*i]).collect();
        if diffs.is_empty() || diffs.len() > MAX_LINKED_SNVS {
            skipped_blocks += (diffs.len() > MAX_LINKED_SNVS) as usize;
            continue;
        }
        let block = (diffs.len() > 1).then(|| {
            block_id += 1;
            block_id
        });
        for &i in &diffs {
            let Some(col) = map.get(i).copied().flatten() else {
                off_grid += 1;
                continue;
            };
            let ref_base = vcf_base(grid_seq[col as usize]);
            // The primary carries the majority allele.
            let (major, minor) = (primary[i], alt_seq[i]);
            let (major_ka, minor_ka) = (a.taken_abundance, a.alt_abundance);
            let mut alleles: Vec<(u8, f64, f32)> = Vec::new();
            if minor != ref_base {
                alleles.push((minor, a.alt_vaf, minor_ka));
            }
            if major != ref_base {
                alleles.push((major, a.taken_vaf, major_ka));
            }
            if alleles.is_empty() {
                continue;
            }
            let ref_ka = if ref_base == major {
                major_ka
            } else if ref_base == minor {
                minor_ka
            } else {
                0.0
            };
            rows.push(VcfRow {
                pos: col as usize + 1,
                ref_base,
                ka_saturated: a.ka_saturated,
                block,
                alts: alleles,
                ref_ka,
                fork: a.fork,
            });
        }
    }
    if skipped_blocks > 0 {
        eprintln!(
            "[{accession}] {skipped_blocks} alternative allele(s) carry more than \
             {MAX_LINKED_SNVS} linked substitutions and are not called as SNVs; they remain \
             in the alternatives (--alts)"
        );
    }
    rows.sort_by_key(|r| (r.pos, r.fork));

    let mut merged: Vec<VcfRow> = Vec::with_capacity(rows.len());
    for row in rows {
        if let Some(last) = merged.last_mut() {
            if last.pos == row.pos {
                last.ref_ka = last.ref_ka.max(row.ref_ka);
                last.ka_saturated |= row.ka_saturated;
                last.block = last.block.or(row.block);
                for (base, af, ka) in row.alts {
                    if !last.alts.iter().any(|&(b, _, _)| b == base) {
                        last.alts.push((base, af, ka));
                    }
                }
                continue;
            }
        }
        merged.push(row);
    }
    (merged, off_grid)
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::types::{Query, Strand};
    use std::path::PathBuf;

    pub(crate) fn hap(seq: &[u8]) -> Haplotype {
        Haplotype {
            id: "ACC_primary".into(),
            seq: seq.to_vec(),
            cov: 1.0,
            ref_cov: 1.0,
            ref_span: (0, seq.len()),
            pident: 100.0,
            pident_inherited: false,
            nodes: 1,
            mean_ka: 0.0,
            vaf: 1.0,
            two_allele_sites: 0,
            min_site_vaf: 1.0,
            anchor_used: None,
        }
    }

    pub(crate) fn alt(seq: &[u8], alt_vaf: f64, alt_ka: f32) -> AltHaplotype {
        AltHaplotype {
            haplotype: hap(seq),
            fork: 7,
            ka_saturated: false,
            fork_strand: Strand::Forward,
            alt_node: 9,
            alt_strand: Strand::Forward,
            taken_abundance: 100.0,
            taken_vaf: 0.60,
            alt_abundance: alt_ka,
            alt_vaf,
            detour_nodes: 1,
            length_delta: 0,
            replaced_span: 1,
        }
    }

    /// Every primary base in its own column.
    fn straight(n: usize) -> Vec<Option<u32>> {
        (0..n as u32).map(Some).collect()
    }

    fn rows(primary: &[u8], alts: &[AltHaplotype], reference: &[u8]) -> Vec<VcfRow> {
        snv_rows(primary, alts, &straight(primary.len()), reference, "ACC").0
    }

    #[test]
    fn a_triallelic_site_is_one_multiallelic_row() {
        let alts = [alt(b"TTTCTTT", 0.25, 25.0), alt(b"TTTGTTT", 0.15, 15.0)];
        let r = rows(b"TTTATTT", &alts, b"TTTATTT");
        assert_eq!(r.len(), 1);
        assert_eq!((r[0].pos, r[0].ref_base, r[0].ref_ka), (4, b'A', 100.0));
        assert_eq!(r[0].alts.iter().map(|a| a.0).collect::<Vec<_>>(), b"CG");
    }

    #[test]
    fn linked_substitutions_share_a_block_and_a_lone_one_has_none() {
        let r = rows(b"TTTATTTATTT", &[alt(b"TTTCTTTGTTT", 0.25, 25.0)], b"TTTATTTATTT");
        assert_eq!(r.iter().map(|x| x.pos).collect::<Vec<_>>(), [4, 8]);
        assert!(r[0].block.is_some() && r[0].block == r[1].block);
        assert_eq!(rows(b"TTTATTT", &[alt(b"TTTCTTT", 0.25, 25.0)], b"TTTATTT")[0].block, None);
    }

    #[test]
    fn an_allele_past_the_linked_cap_is_not_called() {
        let primary = vec![b'T'; 40];
        let mut other = primary.clone();
        for i in 0..MAX_LINKED_SNVS + 1 {
            other[i * 2] = b'A';
        }
        assert!(rows(&primary, &[alt(&other, 0.25, 25.0)], &primary).is_empty());
    }

    #[test]
    fn the_majority_is_the_alt_when_the_primary_differs_from_the_reference() {
        let r = rows(b"TTTCTTT", &[alt(b"TTTATTT", 0.4, 40.0)], b"TTTATTT");
        assert_eq!(r[0].ref_base, b'A', "REF is the grid base");
        assert_eq!(r[0].alts, vec![(b'C', 0.60, 100.0)], "ALT is the sample majority");
        assert_eq!(r[0].ref_ka, 40.0, "RO is the reference base's own coverage");
    }

    #[test]
    fn an_ambiguous_reference_base_is_n_and_a_saturated_fork_is_kept_as_such() {
        let mut a = alt(b"TTTCTTT", 0.25, 25.0);
        a.ka_saturated = true;
        let r = rows(b"TTTATTT", &[a], b"TTTRTTT");
        assert_eq!(r[0].ref_base, b'N');
        assert_eq!(r[0].alts.len(), 2, "neither allele is the reference base");
        assert!(r[0].ka_saturated);
    }

    /// The position is the grid column the alignment put the base in, not its index in the
    /// primary; a site inside an insertion has no column and is counted, not misplaced.
    #[test]
    fn positions_come_from_the_placement_and_an_inserted_site_is_off_the_grid() {
        // The primary's bases 0..3 sit in columns 5..8; bases 3 and 4 are an insertion.
        let map = vec![Some(5), Some(6), Some(7), None, None, Some(8), Some(9)];
        let reference = b"GGGGGTTTTTGG";
        let primary = b"TTTAATT";
        let (r, off) = snv_rows(primary, &[alt(b"TCTAATT", 0.3, 30.0)], &map, reference, "ACC");
        assert_eq!((r.len(), r[0].pos, off), (1, 7, 0), "column 6, 1-based");
        let (r, off) = snv_rows(primary, &[alt(b"TTTCATT", 0.3, 30.0)], &map, reference, "ACC");
        assert!(r.is_empty());
        assert_eq!(off, 1);
    }

    /// An indel allele is a different length and stays in the alternatives.
    #[test]
    fn an_indel_allele_is_not_an_snv() {
        assert!(rows(b"TTTATTT", &[alt(b"TTTTTT", 0.3, 30.0)], b"TTTATTT").is_empty());
    }

    /// End to end through the stage: the row, the verdict and the site, from one alignment.
    #[test]
    fn the_stage_places_judges_and_calls_in_one_go() {
        let reference = b"ATGGCTGAAAAACTGGGTACCTTCCAGGATATCCGTGTGGCTGAAAAACTGGGTACCTTCTAA";
        let queries = [Query {
            name: "g".into(),
            record_id: "g".into(),
            seq: reference.to_vec(),
            path: PathBuf::from("g.fa"),
            n_records: 1,
        }];
        let grid = grid::build_grid(&queries, None, 11, false).unwrap();
        let cfg = Config::default();
        let mut primary = reference.to_vec();
        primary[30] = b'C';
        let mut minor = primary.clone();
        minor[30] = b'G';
        let placed = run(&cfg, &grid, 0, &hap(&primary), &[alt(&minor, 0.3, 30.0)], "ACC").unwrap();
        assert_eq!(placed.row, primary);
        assert_eq!(placed.verdict, clean::Verdict::Clean);
        assert_eq!((placed.span, placed.indels.len(), placed.frameshift), ((0, 63), 0, false));
        assert_eq!(placed.snv_rows.len(), 1);
        assert_eq!(placed.snv_rows[0].pos, 31);

        // A frameshift is flagged here and waived by the setting that says so.
        let mut shifted = reference.to_vec();
        shifted.remove(30);
        let flagged = run(&cfg, &grid, 0, &hap(&shifted), &[], "ACC").unwrap();
        assert_eq!((flagged.verdict, flagged.frameshift), (clean::Verdict::Frameshift, true));
        let waived = Config { allow_frameshifts: true, ..Config::default() };
        assert_eq!(run(&waived, &grid, 0, &hap(&shifted), &[], "ACC").unwrap().verdict, clean::Verdict::Clean);

        // Something else entirely is not placed, and says why.
        let junk = vec![b'C'; 63];
        let err = run(&cfg, &grid, 0, &hap(&junk), &[], "ACC").unwrap_err();
        assert!(err.contains("of its bases match the grid reference"), "{err}");
    }
}
