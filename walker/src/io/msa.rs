//! The walker's alignment, in the tiler's conventions (`src/disassembler/cmd/tiler.py`).
//!
//! The default output is the collapsed form: the reference row, then each distinct clean
//! row with the number of accessions that carry it. A haplotype is a row plus its trusted
//! indels, because an insertion has no column and two accessions that differ only by one
//! would otherwise collapse together. Headers are byte-for-byte what the tiler writes, so
//! one reader, and `sieve`, serve both.

use super::output::{atomic, CleanStats};
use crate::clean::Verdict;
use crate::error::Result;
use crate::grid::GridRef;
use crate::pipeline::Summary;
use crate::types::{AccessionResult, GridPlacement, Outcome};
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

pub struct Hap {
    /// Index of the first result carrying it, which holds the row.
    pub first: usize,
    /// Notation of its trusted indels, the ones that are part of what it is.
    pub indels: Vec<String>,
    pub count: usize,
}

pub struct Collapsed {
    /// Most common first; ties in the order first seen.
    pub haps: Vec<Hap>,
    /// For each result, the 1-based rank of the haplotype it joined.
    pub rank_of: Vec<Option<u32>>,
    pub n_clean: usize,
}

/// The placement of a result that is in the alignment.
pub fn clean_row(r: &AccessionResult) -> Option<&GridPlacement> {
    match (&r.outcome, &r.grid) {
        (Outcome::Success, Some(g)) if g.verdict == Verdict::Clean => Some(g),
        _ => None,
    }
}

/// A row `--require-full-length` kept out of the alignment for stopping short.
pub fn is_partial(r: &AccessionResult) -> bool {
    r.outcome == Outcome::Success && r.grid.as_ref().is_some_and(|g| g.verdict == Verdict::Partial)
}

fn trusted(g: &GridPlacement) -> Vec<String> {
    g.indels.iter().filter(|e| !e.edge).map(|e| e.notation()).collect()
}

fn indel_tag(g: &GridPlacement) -> String {
    if g.indels.is_empty() {
        String::new()
    } else {
        let all: Vec<String> = g.indels.iter().map(|e| e.notation()).collect();
        format!(" indels={}", all.join(","))
    }
}

pub fn haplotype_id(rank: u32) -> String {
    format!("haplotype_{rank:05}")
}

pub fn collapse(results: &[AccessionResult]) -> Collapsed {
    let mut index: HashMap<(&[u8], Vec<String>), usize> = HashMap::new();
    let mut haps: Vec<Hap> = Vec::new();
    let mut joined: Vec<Option<usize>> = vec![None; results.len()];
    for (i, r) in results.iter().enumerate() {
        let Some(g) = clean_row(r) else { continue };
        let indels = trusted(g);
        let k = *index.entry((g.row.as_slice(), indels.clone())).or_insert_with(|| {
            haps.push(Hap { first: i, indels, count: 0 });
            haps.len() - 1
        });
        haps[k].count += 1;
        joined[i] = Some(k);
    }
    // Stable, so equal counts keep first-seen order: Python's `Counter.most_common()`.
    let mut order: Vec<usize> = (0..haps.len()).collect();
    order.sort_by(|a, b| haps[*b].count.cmp(&haps[*a].count));
    let mut rank = vec![0u32; haps.len()];
    for (pos, k) in order.iter().enumerate() {
        rank[*k] = pos as u32 + 1;
    }
    let rank_of = joined.iter().map(|j| j.map(|k| rank[k])).collect();
    let n_clean = haps.iter().map(|h| h.count).sum();
    let mut slots: Vec<Option<Hap>> = haps.into_iter().map(Some).collect();
    let haps = order.iter().map(|k| slots[*k].take().unwrap()).collect();
    Collapsed { haps, rank_of, n_clean }
}

impl Collapsed {
    pub fn stats(&self, results: &[AccessionResult], grid: &GridRef) -> CleanStats {
        let is_wt = |h: &Hap| h.indels.is_empty() && results[h.first].grid.as_ref().unwrap().row == grid.seq;
        // A row that stops short of an end is a haplotype of its own, so the plain figures
        // rise with fragmentation. These count only the haplotypes that reach both ends.
        let full: Vec<usize> = self
            .haps
            .iter()
            .filter(|h| {
                let g = results[h.first].grid.as_ref().unwrap();
                crate::clean::covers_reference(&g.row, &g.indels)
            })
            .map(|h| h.count)
            .collect();
        CleanStats {
            clean: self.n_clean,
            unique_haplotypes: Some(self.haps.len()),
            wildtype: self.haps.iter().filter(|h| is_wt(h)).map(|h| h.count).sum(),
            with_indels: results
                .iter()
                .filter_map(clean_row)
                .filter(|g| g.indels.iter().any(|e| !e.edge))
                .count(),
            entropy_bits: Some(entropy(self.haps.iter().map(|h| h.count))),
            full_coverage_rows: Some(full.iter().sum()),
            unique_haplotypes_full_coverage: Some(full.len()),
            entropy_bits_full_coverage: Some(entropy(full.iter().copied())),
        }
    }
}

/// Shannon entropy, in bits, of a distribution given as counts. Nothing counted is 0.
fn entropy(counts: impl Iterator<Item = usize> + Clone) -> f64 {
    let total = counts.clone().sum::<usize>() as f64;
    if total == 0.0 {
        return 0.0;
    }
    counts
        .map(|c| c as f64 / total)
        .filter(|p| *p > 0.0)
        .map(|p| -p * p.log2())
        .sum::<f64>()
        .abs() // one haplotype sums to -0.0, which would be printed with its sign
}

/// What `Collapsed::stats` reports that needs no collapse, for `--no-merge`.
pub fn uncollapsed_stats(results: &[AccessionResult], grid: &GridRef) -> CleanStats {
    let trusted = |g: &GridPlacement| g.indels.iter().any(|e| !e.edge);
    let rows: Vec<&GridPlacement> = results.iter().filter_map(clean_row).collect();
    CleanStats {
        clean: rows.len(),
        unique_haplotypes: None,
        wildtype: rows.iter().filter(|g| !trusted(g) && g.row == grid.seq).count(),
        with_indels: rows.iter().filter(|g| trusted(g)).count(),
        entropy_bits: None,
        full_coverage_rows: None,
        unique_haplotypes_full_coverage: None,
        entropy_bits_full_coverage: None,
    }
}

/// The first record of every alignment the suite writes. `sieve` recognises it by
/// `type=reference`. The collapsed form says how many rows are behind it.
fn reference_row(w: &mut impl Write, grid: &GridRef, count: Option<usize>) -> Result<()> {
    let n = count.map_or(String::new(), |c| format!(" count={c}"));
    writeln!(w, ">REFERENCE_{} len={}{n} type=reference", grid.id, grid.seq.len())?;
    w.write_all(&grid.seq)?;
    w.write_all(b"\n")?;
    Ok(())
}

/// The collapsed alignment: the walker's one default output.
pub fn write_msa(summary: &Summary, c: &Collapsed, grid: &GridRef, path: &Path) -> Result<()> {
    atomic(path, |w| {
        reference_row(w, grid, Some(c.n_clean))?;
        for (i, h) in c.haps.iter().enumerate() {
            let rank = i as u32 + 1;
            let row = &summary.results[h.first].grid.as_ref().unwrap().row;
            let tag = if h.indels.is_empty() && *row == grid.seq {
                "WT".to_string()
            } else {
                format!("variant_rank_{rank}")
            };
            let indels = if h.indels.is_empty() {
                String::new()
            } else {
                format!(" indels={}", h.indels.join(","))
            };
            let freq = if c.n_clean > 0 { h.count as f64 / c.n_clean as f64 } else { 0.0 };
            writeln!(w, ">{} count={} freq={freq:.5} tag={tag}{indels}", haplotype_id(rank), h.count)?;
            w.write_all(row)?;
            w.write_all(b"\n")?;
        }
        Ok(())
    })
}

fn anchor_tag(r: &AccessionResult) -> String {
    r.anchor_used.as_ref().map_or(String::new(), |a| format!(" anchor={a}"))
}

/// The same alignment before collapsing: the reference row, then one row per clean
/// accession in input order.
pub fn write_per_accession(summary: &Summary, grid: &GridRef, path: &Path) -> Result<()> {
    atomic(path, |w| {
        reference_row(w, grid, None)?;
        for r in &summary.results {
            let Some(g) = clean_row(r) else { continue };
            writeln!(
                w,
                ">{} cov={:.4} pid={:.2} status=CLEAN_FULL_LENGTH{}{}",
                r.accession,
                g.coverage,
                g.pident,
                anchor_tag(r),
                indel_tag(g)
            )?;
            w.write_all(&g.row)?;
            w.write_all(b"\n")?;
        }
        Ok(())
    })
}

/// The rows the clean rules kept out of the alignment, each labelled with why.
pub fn write_flagged(summary: &Summary, path: &Path) -> Result<()> {
    atomic(path, |w| {
        for r in &summary.results {
            let (Outcome::Success, Some(g)) = (&r.outcome, &r.grid) else { continue };
            let flag = match g.verdict {
                // A partial row broke no rule; the accession table names it.
                Verdict::Clean | Verdict::Partial => continue,
                Verdict::Frameshift => "FRAMESHIFT".to_string(),
                Verdict::PrematureStops => {
                    let codons: Vec<String> = g.stop_codons.iter().map(|s| s.to_string()).collect();
                    format!("PREMATURE_STOPS stops={} codons={}", codons.len(), codons.join(","))
                }
            };
            writeln!(
                w,
                ">{} cov={:.4} pid={:.2} flag={flag}{}{}",
                r.accession,
                g.coverage,
                g.pident,
                anchor_tag(r),
                indel_tag(g)
            )?;
            w.write_all(&g.row)?;
            w.write_all(b"\n")?;
        }
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;
    use crate::stages::place;
    use crate::types::Query;
    use std::path::PathBuf;

    const REF: &[u8] = b"ATGGCTGAAAAACTGGGTACCTTCCAGGATATCCGTGTGGCTGAAAAACTGGGTACCTTCTAA";

    fn grid() -> GridRef {
        let q = [Query { name: "gene".into(), record_id: "gene".into(), seq: REF.to_vec(), path: PathBuf::from("r.fa"), n_records: 1 }];
        crate::grid::build_grid(&q, None, 11, false).unwrap()
    }

    fn result(i: usize, acc: &str, primary: &[u8], g: &GridRef) -> AccessionResult {
        result_under(&Config::default(), i, acc, primary, g)
    }

    fn result_under(cfg: &Config, i: usize, acc: &str, primary: &[u8], g: &GridRef) -> AccessionResult {
        let mut r = AccessionResult::empty(i, acc.into(), Outcome::Success, None);
        let h = place::tests::hap(primary);
        r.grid = Some(place::run(cfg, g, 0, &h, &[], acc).unwrap());
        r.haplotype = Some(h);
        r
    }

    fn sub(i: usize) -> Vec<u8> {
        let mut v = REF.to_vec();
        v[i] = if v[i] == b'C' { b'G' } else { b'C' };
        v
    }

    fn read(dir: &std::path::Path, name: &str) -> Vec<String> {
        std::fs::read_to_string(dir.join(name)).unwrap().lines().map(str::to_string).collect()
    }

    #[test]
    fn one_haplotype_has_zero_entropy_and_no_sign() {
        let g = grid();
        let results = vec![result(0, "SRRWT", REF, &g)];
        let bits = collapse(&results).stats(&results, &g).entropy_bits.unwrap();
        assert_eq!(format!("{bits:.4}"), "0.0000");
    }

    /// Five accessions, two sequences: the wild type four times, twice cut short, and one
    /// substitution. A cut row is a haplotype of its own until full length is required.
    #[test]
    fn rows_short_of_the_reference_are_counted_apart_and_kept_out_on_request() {
        let g = grid();
        let cohort = |cfg: &Config| -> Vec<AccessionResult> {
            let s = sub(10);
            [("SRRWT1", REF), ("SRRHEAD", &REF[6..]), ("SRRWT2", REF), ("SRRTAIL", &REF[..54]), ("SRRSUB", &s[..])]
                .iter()
                .enumerate()
                .map(|(i, (acc, seq))| result_under(cfg, i, acc, seq, &g))
                .collect()
        };

        let results = cohort(&Config::default());
        let head = results[1].grid.as_ref().unwrap();
        assert_eq!((head.span, &head.row[..6]), ((6, 63), &b"------"[..]));
        assert!(results.iter().all(|r| clean_row(r).is_some()) && !results.iter().any(is_partial));
        let c = collapse(&results);
        let st = c.stats(&results, &g);
        assert_eq!((st.clean, st.unique_haplotypes, st.wildtype), (5, Some(4), 2));
        assert_eq!((st.full_coverage_rows, st.unique_haplotypes_full_coverage), (Some(3), Some(2)));
        assert_eq!(format!("{:.4}", st.entropy_bits.unwrap()), "1.9219");
        assert_eq!(format!("{:.4}", st.entropy_bits_full_coverage.unwrap()), "0.9183");
        let un = uncollapsed_stats(&results, &g);
        assert_eq!((un.full_coverage_rows, un.unique_haplotypes_full_coverage), (None, None));
        assert!(un.entropy_bits_full_coverage.is_none());

        let strict = Config { require_full_length: true, ..Config::default() };
        let results = cohort(&strict);
        let partial: Vec<&str> = results.iter().filter(|r| is_partial(r)).map(|r| &*r.accession).collect();
        assert_eq!(partial, ["SRRHEAD", "SRRTAIL"]);
        assert_eq!(results[1].grid.as_ref().unwrap().verdict.as_str(), "CLEAN_PARTIAL");
        let c = collapse(&results);
        let st = c.stats(&results, &g);
        assert_eq!((st.clean, st.unique_haplotypes, st.wildtype), (3, Some(2), 2));
        assert_eq!((st.full_coverage_rows, st.unique_haplotypes_full_coverage), (Some(3), Some(2)));
        assert_eq!(st.entropy_bits.map(|b| format!("{b:.4}")), st.entropy_bits_full_coverage.map(|b| format!("{b:.4}")));
        assert_eq!(c.rank_of[1], None, "a partial row has no haplotype");
    }

    #[test]
    fn only_clean_placed_rows_are_collapsed_and_ties_keep_input_order() {
        let g = grid();
        let (a, b) = (sub(10), sub(40));
        let mut shifted = REF.to_vec();
        shifted.remove(30);
        let mut results = vec![
            result(0, "SRRA", &a, &g),
            result(1, "SRRWT1", REF, &g),
            result(2, "SRRB", &b, &g),
            result(3, "SRRSHIFT", &shifted, &g),
            result(4, "SRRWT2", REF, &g),
            AccessionResult::empty(5, "SRRNONE".into(), Outcome::NoAnchors, None),
        ];
        // Placed and clean by the rules, but it never reached success.
        results.push(result(6, "SRRUNPLACED", REF, &g));
        results[6].outcome = Outcome::Unplaced;

        let c = collapse(&results);
        assert_eq!(c.n_clean, 4);
        assert_eq!(c.haps.iter().map(|h| (h.first, h.count)).collect::<Vec<_>>(), [(1, 2), (0, 1), (2, 1)]);
        assert_eq!(c.rank_of, [Some(2), Some(1), Some(3), None, Some(1), None, None]);
        let stats = c.stats(&results, &g);
        assert_eq!((stats.clean, stats.unique_haplotypes, stats.wildtype, stats.with_indels), (4, Some(3), 2, 0));
        assert!((stats.entropy_bits.unwrap() - 1.5).abs() < 1e-9, "{:?}", stats.entropy_bits);
        // The same counts without a collapse, and nothing that needs one.
        let bare = uncollapsed_stats(&results, &g);
        assert_eq!((bare.clean, bare.wildtype, bare.with_indels), (4, 2, 0));
        assert_eq!((bare.unique_haplotypes, bare.entropy_bits), (None, None));

        let dir = std::env::temp_dir().join(format!("logan-walker-msa-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let summary = Summary { total: results.len(), success: 5, results };
        write_msa(&summary, &c, &g, &dir.join("aln.fasta")).unwrap();
        write_per_accession(&summary, &g, &dir.join("per.fasta")).unwrap();
        write_flagged(&summary, &dir.join("flagged.fasta")).unwrap();

        let aln = read(&dir, "aln.fasta");
        let reference = String::from_utf8(REF.to_vec()).unwrap();
        assert_eq!(aln[0], ">REFERENCE_gene len=63 count=4 type=reference");
        assert_eq!(aln[1], reference);
        assert_eq!(aln[2], ">haplotype_00001 count=2 freq=0.50000 tag=WT");
        assert_eq!(aln[4], ">haplotype_00002 count=1 freq=0.25000 tag=variant_rank_2");
        assert_eq!(aln[5].as_bytes(), a);
        assert_eq!(aln[6], ">haplotype_00003 count=1 freq=0.25000 tag=variant_rank_3");
        assert_eq!(aln.len(), 8);

        let per = read(&dir, "per.fasta");
        assert_eq!(per[0], ">REFERENCE_gene len=63 type=reference", "no count: nothing is collapsed");
        let names: Vec<&str> = per.iter().step_by(2).skip(1).map(|h| h.split(' ').next().unwrap()).collect();
        assert_eq!(names, [">SRRA", ">SRRWT1", ">SRRB", ">SRRWT2"]);
        assert_eq!(per[2], ">SRRA cov=1.0000 pid=98.41 status=CLEAN_FULL_LENGTH");

        let flagged = read(&dir, "flagged.fasta");
        assert_eq!(flagged.len(), 2);
        assert_eq!(flagged[0], ">SRRSHIFT cov=1.0000 pid=100.00 flag=FRAMESHIFT indels=31del");
        assert_eq!(flagged[1].len(), 63);
    }

    /// `freq=` is the one number both engines format. A count over 64 rows is a decimal tie
    /// at five places, and Python's `{:.5f}`, which `disassembler merge` writes with, rounds
    /// it half to even. A haplotype with trusted indels is counted among `with_indels`.
    #[test]
    fn a_frequency_that_ties_at_five_places_is_written_as_python_writes_it() {
        let g = grid();
        let (a, b) = (sub(10), sub(40));
        let mut del = REF.to_vec();
        del.drain(30..33);
        let mut results: Vec<AccessionResult> =
            (0..58).map(|i| result(i, &format!("SRRWT{i}"), REF, &g)).collect();
        for (i, (name, seq)) in
            [("A1", &a), ("A2", &a), ("A3", &a), ("B1", &b), ("D1", &del), ("D2", &del)].into_iter().enumerate()
        {
            results.push(result(58 + i, &format!("SRR{name}"), seq, &g));
        }
        let c = collapse(&results);
        assert_eq!(c.n_clean, 64);
        let stats = c.stats(&results, &g);
        assert_eq!((stats.wildtype, stats.with_indels), (58, 2));
        assert_eq!(uncollapsed_stats(&results, &g).with_indels, 2);
        let path = std::env::temp_dir().join(format!("logan-walker-msa-freq-{}.fasta", std::process::id()));
        write_msa(&Summary { total: 64, success: 64, results }, &c, &g, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let headers: Vec<&str> = text.lines().filter(|l| l.starts_with(">haplotype")).collect();
        assert_eq!(
            headers,
            [
                ">haplotype_00001 count=58 freq=0.90625 tag=WT",
                ">haplotype_00002 count=3 freq=0.04688 tag=variant_rank_2",
                ">haplotype_00003 count=2 freq=0.03125 tag=variant_rank_3 indels=31_33del",
                ">haplotype_00004 count=1 freq=0.01562 tag=variant_rank_4",
            ]
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn nothing_clean_is_the_reference_row_alone() {
        let g = grid();
        let results = vec![AccessionResult::empty(0, "SRR1".into(), Outcome::NoPath, None)];
        let c = collapse(&results);
        assert_eq!((c.n_clean, c.haps.len()), (0, 0));
        assert_eq!(c.stats(&results, &g).entropy_bits, Some(0.0));
        assert_eq!(uncollapsed_stats(&results, &g).clean, 0);
        let path = std::env::temp_dir().join(format!("logan-walker-msa-empty-{}.fasta", std::process::id()));
        write_msa(&Summary { total: 1, success: 0, results }, &c, &g, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text, format!(">REFERENCE_gene len=63 count=0 type=reference\n{}\n", String::from_utf8_lossy(REF)));
        let _ = std::fs::remove_file(&path);
    }
}
