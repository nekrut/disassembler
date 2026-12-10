//! The accession table: one row per accession, whatever became of it.
//!
//! This is where everything per-accession lives. The summary carries none of it, so that it
//! stays the same few kilobytes at twenty accessions and at twenty thousand.

use super::msa::{haplotype_id, Collapsed};
use super::output::{atomic, outcome_str, seq_sha256};
use crate::error::Result;
use crate::grid::GridRef;
use crate::pipeline::Summary;
use crate::types::AccessionResult;
use std::io::Write;
use std::path::Path;

pub const COLUMNS: &[&str] = &[
    "accession", "outcome", "status", "haplotype_id", "anchor", "length", "cov", "ref_cov",
    "ref_start", "ref_end", "pident", "pident_inherited", "depth", "min_vaf", "mixed",
    "two_allele_sites", "grid_start", "grid_end", "grid_cov", "grid_pident", "aln_mode",
    "indels", "n_stops", "stop_codons", "frameshift", "ins_bases", "internal_gap_runs",
    "split_codons", "alts", "snv_sites", "bubbles", "n_unitigs", "n_anchors", "subgraph_nodes",
    "provisional", "prune", "bias_uncorrected", "majority_corrections", "minority_sites",
    "refused_indels", "depth_saturated", "abundance_missing", "candidates", "seq_sha256",
    "source", "bytes", "sha256", "etag", "revalidated", "detail",
];

pub fn header() -> String {
    COLUMNS.join("\t")
}

/// A list as the tiler writes one: comma-separated, `None` when empty.
fn listed<T: ToString>(items: &[T]) -> String {
    if items.is_empty() {
        "None".to_string()
    } else {
        items.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")
    }
}

fn flag(b: bool) -> String {
    u8::from(b).to_string()
}

fn row(r: &AccessionResult, rank: Option<u32>, grid: Option<&GridRef>) -> Vec<String> {
    let blank = String::new;
    let mut c: Vec<String> = Vec::with_capacity(COLUMNS.len());
    c.push(r.accession.to_string());
    c.push(outcome_str(r.outcome).to_string());
    c.push(r.grid.as_ref().map_or_else(blank, |g| g.verdict.as_str().to_string()));
    c.push(rank.map_or_else(blank, haplotype_id));
    match &r.haplotype {
        Some(h) => {
            let anchor = r.anchor_used.clone().or_else(|| grid.map(|g| g.id.clone())).unwrap_or_default();
            c.extend([
                anchor,
                h.seq.len().to_string(),
                format!("{:.4}", h.cov),
                format!("{:.4}", h.ref_cov),
                h.ref_span.0.to_string(),
                h.ref_span.1.to_string(),
                format!("{:.2}", h.pident),
                flag(h.pident_inherited),
                format!("{:.1}", h.mean_ka),
                format!("{:.4}", h.min_site_vaf),
                flag(h.two_allele_sites >= 2),
                h.two_allele_sites.to_string(),
            ]);
        }
        None => c.extend(std::iter::repeat_with(blank).take(12)),
    }
    match &r.grid {
        Some(g) => c.extend([
            g.span.0.to_string(),
            g.span.1.to_string(),
            format!("{:.4}", g.coverage),
            format!("{:.2}", g.pident),
            g.mode.as_str().to_string(),
            listed(&g.indels.iter().map(|e| e.notation()).collect::<Vec<_>>()),
            g.stop_codons.len().to_string(),
            listed(&g.stop_codons),
            flag(g.frameshift),
            g.qc.ins_bases.to_string(),
            listed(&g.qc.internal_gap_runs),
            listed(&g.qc.split_codons),
        ]),
        None => c.extend(std::iter::repeat_with(blank).take(12)),
    }
    c.push(r.n_alts.to_string());
    c.push(r.grid.as_ref().map_or_else(blank, |g| g.snv_rows.len().to_string()));
    c.push(r.n_bubbles.to_string());
    c.push(r.n_unitigs.to_string());
    c.push(r.n_anchors.to_string());
    c.push(r.subgraph_nodes.to_string());
    c.push(flag(r.provisional));
    c.push(r.prune.as_ref().map_or_else(blank, |p| p.result.as_str().to_string()));
    c.push(flag(r.prune.as_ref().is_some_and(|p| p.result.is_refusal())));
    c.push(r.majority_corrections.to_string());
    // What the consensus looked at and left: the forks, and the indel alleles among them.
    c.push(r.majority.left.total().to_string());
    c.push(listed(&r.majority.refused_indels.iter().map(|e| e.notation()).collect::<Vec<_>>()));
    c.push(flag(r.depth_saturated));
    c.push(r.abundance_missing.to_string());
    // Each reference tried, in a multi-reference run: `id:ref_cov:pident`, the winner first.
    let mut cands: Vec<&crate::types::CandidateReport> = r.candidates.iter().collect();
    cands.sort_by_key(|k| !k.selected);
    c.push(
        cands
            .iter()
            .map(|k| {
                format!(
                    "{}:{}:{}",
                    k.record_id,
                    k.ref_cov.map_or("-".to_string(), |v| format!("{v:.4}")),
                    k.pident.map_or("-".to_string(), |v| format!("{v:.2}"))
                )
            })
            .collect::<Vec<_>>()
            .join(" "),
    );
    c.push(r.haplotype.as_ref().map_or_else(blank, |h| seq_sha256(&h.seq)));
    c.push(r.payload.source.as_str().to_string());
    c.push(r.payload.bytes.map_or_else(blank, |b| b.to_string()));
    c.push(r.payload.sha256.clone().unwrap_or_default());
    c.push(r.payload.etag.clone().unwrap_or_default());
    c.push(r.payload.revalidated.unwrap_or("").to_string());
    c.push(r.error.as_deref().unwrap_or("").replace(['\t', '\n', '\r'], " "));
    debug_assert_eq!(c.len(), COLUMNS.len());
    c
}

/// `collapsed` and `grid` are `None` for `--fetch-only`, where there is nothing to place.
pub fn write_accession_table(
    summary: &Summary,
    collapsed: Option<&Collapsed>,
    grid: Option<&GridRef>,
    path: &Path,
) -> Result<()> {
    atomic(path, |w| {
        writeln!(w, "{}", header())?;
        for (i, r) in summary.results.iter().enumerate() {
            let rank = collapsed.and_then(|c| c.rank_of[i]);
            // An id may carry anything but a tab; nothing else here can.
            let cells: Vec<String> = row(r, rank, grid).iter().map(|v| v.replace('\t', " ")).collect();
            writeln!(w, "{}", cells.join("\t"))?;
        }
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::{Outcome, Payload, PayloadSource};

    #[test]
    fn a_row_has_every_column_whatever_became_of_the_accession() {
        let mut failed = AccessionResult::failed(0, "SRR1".into(), "fetch\tfailed:\nHTTP 503".into());
        failed.payload = Payload { source: PayloadSource::S3, bytes: Some(12), ..Payload::default() };
        let none = AccessionResult::empty(1, "SRR2".into(), Outcome::NoAnchors, None);
        for r in [&failed, &none] {
            assert_eq!(row(r, None, None).len(), COLUMNS.len());
        }
        let cells = row(&failed, None, None);
        let at = |name: &str| cells[COLUMNS.iter().position(|c| *c == name).unwrap()].as_str();
        assert_eq!((at("accession"), at("outcome"), at("status"), at("haplotype_id")), ("SRR1", "error", "", ""));
        assert_eq!((at("source"), at("bytes"), at("sha256")), ("s3", "12", ""));
        assert_eq!(at("detail"), "fetch failed: HTTP 503", "one line, one cell");
        assert_eq!(header().split('\t').count(), COLUMNS.len());
        assert!(header().starts_with("accession\toutcome\tstatus\thaplotype_id\t"));
        assert!(header().ends_with("\tdetail"));
    }

    #[test]
    fn what_the_consensus_left_is_in_the_row() {
        use crate::types::{MinorityLeft, RefusedIndel};
        let mut r = AccessionResult::empty(0, "SRR3".into(), Outcome::NoAnchors, None);
        let at = |cells: &[String], name: &str| {
            cells[COLUMNS.iter().position(|c| *c == name).unwrap()].clone()
        };
        let cells = row(&r, None, None);
        assert_eq!((at(&cells, "minority_sites"), at(&cells, "refused_indels")), ("0".into(), "None".into()));
        r.majority.left = MinorityLeft { exempt_minority: 2, length_refused: 1, ..MinorityLeft::default() };
        r.majority.refused_indels =
            vec![RefusedIndel { delta: -1, vaf: 0.8 }, RefusedIndel { delta: 2, vaf: 0.6125 }];
        let cells = row(&r, None, None);
        assert_eq!(at(&cells, "minority_sites"), "3");
        assert_eq!(at(&cells, "refused_indels"), "-1:0.8000,+2:0.6125");
        assert!(header().contains("\tmajority_corrections\tminority_sites\trefused_indels\tdepth_saturated\t"));
    }

    #[test]
    fn lists_are_written_as_the_tiler_writes_them() {
        assert_eq!(listed::<u32>(&[]), "None");
        assert_eq!(listed(&[3u32, 14]), "3,14");
    }
}
