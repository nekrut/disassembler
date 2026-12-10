//! Everything that leaves the pipeline, apart from the alignment itself (`io::msa`) and
//! the accession table (`io::table`).
//!
//! IN   Summary
//! OUT  the summary, and on request the haplotypes as reconstructed, alternatives, bubbles,
//!      the SNV table and per-accession VCFs
//!
//! JSON is written by hand rather than through serde. The shapes are small and fixed, and
//! keeping one exact layout (two-space indent, fields always in the same order) matters more
//! here than convenience, because summaries are meant to be diffable.

use crate::config::Config;
use crate::error::Result;
use crate::grid::GridRef;
use crate::pipeline::Summary;
use crate::types::{AccessionResult, Outcome, Query, Strand, Timing};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

pub(crate) fn outcome_str(o: Outcome) -> &'static str {
    match o {
        Outcome::Success => "success",
        Outcome::NoAnchors => "no_anchors",
        Outcome::NoPath => "no_path",
        // The file had no adjacency, which is not the same finding as "the sample does
        // not carry this gene".
        Outcome::NoLinks => "no_links",
        Outcome::Unplaced => "unplaced",
        Outcome::NoLoganData => "no_logan_data",
        Outcome::TooLarge => "too_large",
        Outcome::SubgraphTooLarge => "subgraph_too_large",
        Outcome::Failed => "error",
    }
}

fn strand_str(s: Strand) -> &'static str {
    match s {
        Strand::Forward => "+",
        Strand::Reverse => "-",
    }
}

/// Minimal JSON string escaping. Accessions and ids are alphanumeric in practice, but an
/// error message can contain anything.
pub(crate) fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

/// The haplotypes as reconstructed, insertions included (`--reconstructed`). One record per
/// primary, in input order, whether or not it went on to a place in the alignment.
pub fn write_fasta(summary: &Summary, path: &Path) -> Result<()> {
    atomic(path, |w| {
        for r in &summary.results {
            for h in &r.haplotypes {
                w.write_all(haplotype_record(h).as_bytes())?;
            }
        }
        Ok(())
    })
}

/// What a killed run leaves behind.
///
/// Every other output is written after the last accession finishes, so a walltime SIGTERM,
/// an OOM kill or a dropped connection part way through a long shard would otherwise throw
/// away every reconstruction. Each result is therefore also appended, as it lands, to two
/// files beside the alignment, named after `-o`:
///
/// - `<stem>.partial.fasta`, the haplotypes as reconstructed, byte-identical to the records
///   `--reconstructed` would hold, in **completion order** rather than input order;
/// - `<stem>.journal.jsonl`, one line per accession with its status and the numbers needed
///   to tell what happened and what is left to do.
///
/// Both are removed when the run finishes and writes its real outputs, so they exist only
/// while a run is in flight or after one died. They are a salvage, not an output: the
/// alignment, the summary and every on-request output are produced only by a run that
/// reaches the end, and the journal says which accessions a rerun can skip.
///
/// Each record is written and flushed as it arrives. That is enough for a killed process,
/// which is the case this exists for; a machine that loses power can still lose the tail.
pub struct Journal {
    fasta: std::cell::RefCell<std::fs::File>,
    lines: std::cell::RefCell<std::fs::File>,
    fasta_path: PathBuf,
    lines_path: PathBuf,
}

impl Journal {
    /// Open (and truncate) the two files beside the run's other outputs.
    ///
    /// Truncating matters: a `.partial.fasta` left by an earlier run that died under this
    /// same `-o` would otherwise have this run's records appended to it, and the salvage
    /// would be two runs deep with nothing saying so.
    pub fn create(fasta_path: &Path, lines_path: &Path) -> Result<Journal> {
        let (fasta_path, lines_path) = (fasta_path.to_path_buf(), lines_path.to_path_buf());
        let open = |p: &Path| {
            std::fs::File::create(p).map_err(crate::error::file_err("create", p))
        };
        Ok(Journal {
            fasta: std::cell::RefCell::new(open(&fasta_path)?),
            lines: std::cell::RefCell::new(open(&lines_path)?),
            fasta_path,
            lines_path,
        })
    }

    /// Append one accession's result. Errors are reported once and then ignored: the journal
    /// is insurance, and a full disk must not take down a run that is otherwise fine.
    pub fn record(&self, r: &AccessionResult) {
        let mut fasta = self.fasta.borrow_mut();
        for h in &r.haplotypes {
            let _ = fasta.write_all(haplotype_record(h).as_bytes());
        }
        let _ = fasta.flush();

        let hap = r.haplotype.as_ref();
        let line = format!(
            "{{\"index\": {}, \"acc\": \"{}\", \"status\": \"{}\", \"haplotypes\": {}, \
             \"length\": {}, \"seq_sha256\": {}, \"error\": {}}}\n",
            r.index,
            esc(&r.accession),
            outcome_str(r.outcome),
            r.haplotypes.len(),
            hap.map_or(0, |h| h.seq.len()),
            hap.map_or("null".to_string(), |h| format!("\"{}\"", seq_sha256(&h.seq))),
            r.error.as_deref().map_or("null".to_string(), |e| format!("\"{}\"", esc(e))),
        );
        let mut lines = self.lines.borrow_mut();
        let _ = lines.write_all(line.as_bytes());
        let _ = lines.flush();
    }

    /// Remove both files. Called once the run's real outputs are on disk.
    pub fn discard(self) {
        let _ = std::fs::remove_file(&self.fasta_path);
        let _ = std::fs::remove_file(&self.lines_path);
    }

    /// Where the salvage is, for the message a dying run cannot print.
    pub fn paths(&self) -> (&Path, &Path) {
        (&self.fasta_path, &self.lines_path)
    }
}

/// One haplotype as it appears in the FASTA: header line, sequence line, both newline ended.
///
/// Shared by [`write_fasta`] and the crash journal, so a run that is killed leaves
/// records byte-identical to the ones a finished run would have written. `anchor=` is emitted
/// only in multi-anchor mode, which keeps single-anchor output byte-identical to the
/// pre-multi-anchor shape and every golden fixture diffing clean.
pub fn haplotype_record(h: &crate::types::Haplotype) -> String {
    // Emitted only above one site: one two-allele site is a variant, two are a phasing
    // problem, and a flag that fires on every heterozygous accession would be ignored within
    // a week.
    let mixed = if h.two_allele_sites >= 2 { " mixed=1" } else { "" };
    let mut out = format!(
        ">{} cov={:.3} {}={:.1} nodes={} ka={:.1} vaf={:.2} min_vaf={:.3}{}{}\n",
        h.id,
        h.cov,
        if h.pident_inherited { "inherited_pident" } else { "pident" },
        h.pident,
        h.nodes,
        h.mean_ka,
        h.vaf,
        h.min_site_vaf,
        mixed,
        anchor_suffix(h),
    );
    out.push_str(&String::from_utf8_lossy(&h.seq));
    out.push('\n');
    out
}

/// Recovered second alleles, one record per biallelic site.
///
/// A file of their own (`--alts`), never mixed into the alignment: two records from one
/// sample are not two independent observations.
///
/// The header carries the frequencies, so a reader can tell a 50/50 site from a 90/10 one:
///
/// ```text
/// >ACC_alt1 cov=0.999 inherited_pident=98.1 nodes=1281 vaf=0.310 alt_kaf=3600.0 primary_vaf=0.688 fork=49624+
/// ```
///
/// `inherited_pident` is the PRIMARY's alignment identity, not this allele's: an alt is a
/// spliced path with no alignment of its own, so publishing it as `pident=` would read as a
/// measurement of that allele.
///
/// ` ka_sat=1` is appended when the fork is at Logan's abundance ceiling, and
/// ` anchor={rid}` in multi-anchor mode.
pub fn write_alts(summary: &Summary, path: &Path) -> Result<()> {
    atomic(path, |w| {
    for r in &summary.results {
        for a in &r.alts {
            let h = &a.haplotype;
            let anchor_suffix = anchor_suffix(h);
            // Appended only when the fork is clipped, so an unsaturated record is
            // byte-identical to what 0.1.x wrote.
            let ka_sat_suffix = if a.ka_saturated { " ka_sat=1" } else { "" };
            writeln!(
                w,
                ">{} cov={:.3} inherited_pident={:.1} nodes={} vaf={:.3} alt_kaf={:.1} \
                 primary_vaf={:.3} fork={}{} alt_node={}{} detour={} dlen={:+} span={}{}{}",
                h.id, h.cov, h.pident, h.nodes,
                a.alt_vaf, a.alt_abundance, a.taken_vaf,
                a.fork, strand_str(a.fork_strand),
                a.alt_node, strand_str(a.alt_strand),
                a.detour_nodes,
                a.length_delta,
                a.replaced_span,
                anchor_suffix,
                ka_sat_suffix,
            )?;
            w.write_all(&h.seq)?;
            w.write_all(b"\n")?;
        }
    }
    Ok(())
    })
}

/// Full per-bubble detail: fork, merge, and every branch with orientation, coverage and VAF.
///
/// With only a bubble count, a reported quasispecies figure could not be checked by anyone.
/// See `docs/notes/intra_accession_variance.md`.
pub fn write_bubbles(summary: &Summary, path: &Path) -> Result<()> {
    atomic(path, |w| {
    writeln!(w, "[")?;
    for (i, r) in summary.results.iter().enumerate() {
        writeln!(w, "  {{")?;
        writeln!(w, "    \"accession\": \"{}\",", esc(&r.accession))?;
        writeln!(w, "    \"n_bubbles\": {},", r.bubbles.len())?;
        writeln!(w, "    \"bubbles\": [")?;
        for (j, b) in r.bubbles.iter().enumerate() {
            writeln!(w, "      {{")?;
            writeln!(w, "        \"fork\": {}, \"fork_strand\": \"{}\",", b.fork, strand_str(b.fork_strand))?;
            writeln!(w, "        \"merge\": {}, \"merge_strand\": \"{}\",", b.merge, strand_str(b.merge_strand))?;
            // One record per allele set, and this says where that set was found. The
            // first entry is the `fork`/`merge` above, kept as their own fields so a reader
            // written against the old shape still works. More than one entry means the same
            // two alleles are reachable between several flank pairs, which is one site.
            write!(w, "        \"flanks\": [")?;
            for (k, (f, fs, m, ms)) in b.flanks.iter().enumerate() {
                write!(
                    w,
                    "{}{{\"fork\": {f}, \"fork_strand\": \"{}\", \"merge\": {m}, \"merge_strand\": \"{}\"}}",
                    if k == 0 { "" } else { ", " },
                    strand_str(*fs),
                    strand_str(*ms)
                )?;
            }
            writeln!(w, "],")?;
            // Written always, including false, so a consumer can tell an unsaturated
            // bubble from one produced before the flag existed.
            writeln!(w, "        \"ka_saturated\": {},", b.ka_saturated)?;
            writeln!(w, "        \"branches\": [")?;
            for (k, br) in b.branches.iter().enumerate() {
                writeln!(
                    w,
                    "          {{\"node\": {}, \"strand\": \"{}\", \"ka\": {:.1}, \"vaf\": {:.4}}}{}",
                    br.node,
                    strand_str(br.strand),
                    br.abundance,
                    br.vaf,
                    if k + 1 == b.branches.len() { "" } else { "," }
                )?;
            }
            writeln!(w, "        ]")?;
            writeln!(w, "      }}{}", if j + 1 == r.bubbles.len() { "" } else { "," })?;
        }
        writeln!(w, "    ]")?;
        writeln!(w, "  }}{}", if i + 1 == summary.results.len() { "" } else { "," })?;
    }
    writeln!(w, "]")?;
    Ok(())
    })
}

/// The first bytes every walker-written VCF starts with. A `<ACC>.vcf` without them is
/// someone else's and is never replaced or removed.
const VCF_SIGNATURE: &[u8] = b"##fileformat=VCFv4.2\n##source=logan-walker";
/// The same for the SNV table and the accession table.
pub const SNV_TABLE_HEADER: &str =
    "gene\tpos\tref\talt\taccession\taf\tka_alt\tka_ref\tfork\tka_saturated\tblock\tanchor";

/// Whether this path is absent or was written by us, so replacing it loses nothing of
/// anyone else's.
fn walker_owned(path: &Path) -> bool {
    match std::fs::read(path) {
        Err(_) => true, // missing, or unreadable: `File::create` will report it properly
        Ok(bytes) => bytes.starts_with(VCF_SIGNATURE),
    }
}

/// A file that appears at its final path only once it is complete.
///
/// A write error after the compute (a full disk, a directory in the way) would otherwise
/// leave a truncated file under the final name, and a signal mid-write does the same.
/// `stages::stream` writes its cache the same way.
pub(crate) struct AtomicFile {
    tmp: std::path::PathBuf,
    dst: std::path::PathBuf,
    inner: Option<BufWriter<std::fs::File>>,
}

impl AtomicFile {
    pub(crate) fn create(dst: &Path) -> Result<Self> {
        if let Some(parent) = dst.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent)?;
            }
        }
        let tmp = dst.with_extension(format!(
            "{}.tmp.{}",
            dst.extension().and_then(|e| e.to_str()).unwrap_or(""),
            std::process::id()
        ));
        let file = std::fs::File::create(&tmp)?;
        Ok(Self { tmp, dst: dst.to_path_buf(), inner: Some(BufWriter::new(file)) })
    }

    pub(crate) fn w(&mut self) -> &mut BufWriter<std::fs::File> {
        self.inner.as_mut().expect("writer used after commit")
    }

    /// Flush, sync and rename. Only now does anything appear at the final path.
    pub(crate) fn commit(mut self) -> Result<()> {
        let mut bw = self.inner.take().expect("commit called twice");
        bw.flush()?;
        bw.into_inner().map_err(|e| e.into_error())?.sync_all()?;
        std::fs::rename(&self.tmp, &self.dst)?;
        Ok(())
    }
}

impl Drop for AtomicFile {
    fn drop(&mut self) {
        // Uncommitted: the write failed or was interrupted, so leave nothing behind.
        if self.inner.is_some() {
            let _ = std::fs::remove_file(&self.tmp);
        }
    }
}

/// Write `path` through a temporary file, so it appears complete or not at all. A
/// destination that exists and is not a regular file (`/dev/null`, a FIFO) is written in
/// place, since it cannot be renamed over.
pub(crate) fn atomic<F>(path: &Path, body: F) -> Result<()>
where
    F: FnOnce(&mut BufWriter<std::fs::File>) -> Result<()>,
{
    let special = std::fs::metadata(path).map(|m| !m.is_file()).unwrap_or(false);
    if special {
        let mut w = BufWriter::new(std::fs::OpenOptions::new().write(true).open(path)?);
        body(&mut w)?;
        w.flush()?;
        return Ok(());
    }
    let mut af = AtomicFile::create(path)?;
    body(af.w())?;
    af.commit()
}

/// How every summary of the suite opens, for telling one of ours from somebody else's file.
pub const SUMMARY_HEAD: &[u8] = b"{\n  \"schema\": ";

/// Remove a file an earlier run left at a derived name this run was not asked to write, so
/// it cannot be read as part of this run. With `header`, only a file that starts with it;
/// a file somebody else put there is left alone.
pub fn remove_stale(path: &Path, header: Option<&[u8]>) {
    if !path.is_file() {
        return;
    }
    if let Some(h) = header {
        let ours = std::fs::File::open(path)
            .and_then(|mut f| {
                let mut buf = vec![0u8; h.len()];
                std::io::Read::read_exact(&mut f, &mut buf).map(|()| buf == h)
            })
            .unwrap_or(false);
        if !ours {
            return;
        }
    }
    match std::fs::remove_file(path) {
        Ok(()) => eprintln!(
            "[logan-walker] removed {} from an earlier run (not requested this time)",
            path.display()
        ),
        Err(e) => eprintln!("[warn] cannot remove stale {}: {e}", path.display()),
    }
}

/// Remove this run's accessions' VCFs from `dir`, where the walker wrote them.
pub fn remove_stale_vcfs(summary: &Summary, dir: &Path) {
    for r in &summary.results {
        let path = dir.join(format!("{}.vcf", r.accession));
        if path.is_file() && walker_owned(&path) {
            remove_stale(&path, None);
        }
    }
}

/// The ` anchor={rid}` suffix a FASTA header carries in multi-anchor mode, or nothing.
pub(crate) fn anchor_suffix(h: &crate::types::Haplotype) -> String {
    match &h.anchor_used {
        Some(rid) => format!(" anchor={rid}"),
        None => String::new(),
    }
}

/// A float as JSON, or `null` when it is not finite.
///
/// `format!("{:?}")` on an f64 yields the bare tokens `inf` and `NaN`, which **no JSON
/// parser accepts**, so one such value made the whole summary unreadable while the run exited
/// 0. The flags that could carry one are now validated, but a value can still arrive from a
/// division by zero, and a summary that cannot be parsed is worse than one with a null in it.
pub(crate) fn jf(v: f64) -> String {
    if v.is_finite() {
        format!("{v:?}")
    } else {
        "null".to_string()
    }
}

/// Lowercase hex sha256 of a sequence, uppercased first.
///
/// This is how a summary names a sequence (`docs/summaries.md`). It answers the questions the
/// old `seq` field was used for, equality between runs, counting distinct primaries, and
/// joining a record to its FASTA entry, without the summary carrying a second copy of
/// `reconstructed.fasta`.
pub(crate) fn seq_sha256(seq: &[u8]) -> String {
    let upper: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
    crate::types::sha256_hex(&upper)
}

/// `YYYY-MM-DDTHH:MM:SSZ`, second resolution, UTC.
///
/// Written out rather than pulled in: a date crate would be the walker's only dependency that
/// is not doing I/O, and this is 12 lines of arithmetic (Howard Hinnant's `civil_from_days`).
pub(crate) fn iso8601(t: SystemTime) -> String {
    let secs = t.duration_since(UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    let (days, tod) = ((secs / 86_400) as i64, secs % 86_400);
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let day = doy - (153 * mp + 2) / 5 + 1;
    let month = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = yoe + era * 400 + i64::from(month <= 2);
    format!(
        "{year:04}-{month:02}-{day:02}T{:02}:{:02}:{:02}Z",
        tod / 3600,
        (tod % 3600) / 60,
        tod % 60
    )
}

/// `{"p10": .., "p25": .., "p50": .., "p75": .., "p90": .., "mean": ..}` on one line, or
/// `null` when there is nothing to describe. The same five quantiles and the same key names
/// every stage uses, so two summaries can be compared without a translation table.
fn quantiles(mut v: Vec<f64>) -> String {
    if v.is_empty() {
        return "null".to_string();
    }
    v.sort_by(f64::total_cmp);
    // Linear interpolation between the two neighbouring order statistics (numpy "linear",
    // `statistics.quantiles(method="inclusive")`), which is what the Python side does.
    //
    // Not a rounded index: Rust's `round` goes half away from zero and Python's goes to
    // even, so the two stages would disagree on exactly the inputs where it mattered.
    let at = |q: f64| {
        let pos = (v.len() as f64 - 1.0) * q;
        let lo = pos.floor() as usize;
        let hi = (lo + 1).min(v.len() - 1);
        v[lo] + (v[hi] - v[lo]) * (pos - lo as f64)
    };
    let mean = v.iter().sum::<f64>() / v.len() as f64;
    format!(
        "{{\"p10\": {:.4}, \"p25\": {:.4}, \"p50\": {:.4}, \"p75\": {:.4}, \"p90\": {:.4}, \
         \"mean\": {:.4}}}",
        at(0.10),
        at(0.25),
        at(0.50),
        at(0.75),
        at(0.90),
        mean
    )
}

/// What the alignment came to, for the summary's `cohort` block.
#[derive(Debug, Clone, Copy)]
pub struct CleanStats {
    pub clean: usize,
    /// `None` under `--no-merge`, where nothing is collapsed.
    pub unique_haplotypes: Option<usize>,
    pub wildtype: usize,
    pub with_indels: usize,
    /// `None` under `--no-merge`.
    pub entropy_bits: Option<f64>,
    /// The same three over the haplotypes that reach both ends of the reference. `None`
    /// under `--no-merge`.
    pub full_coverage_rows: Option<usize>,
    pub unique_haplotypes_full_coverage: Option<usize>,
    pub entropy_bits_full_coverage: Option<f64>,
}

impl CleanStats {
    /// No alignment at all: `--fetch-only`.
    pub fn empty() -> Self {
        CleanStats {
            clean: 0,
            unique_haplotypes: Some(0),
            wildtype: 0,
            with_indels: 0,
            entropy_bits: Some(0.0),
            full_coverage_rows: Some(0),
            unique_haplotypes_full_coverage: Some(0),
            entropy_bits_full_coverage: Some(0.0),
        }
    }
}

/// What the summary records that the per-accession results do not carry.
pub struct RunInfo<'a> {
    /// GraphAligner's reported version and resolved path. `None` for `--fetch-only`.
    pub graphaligner: Option<(&'a str, &'a str)>,
    pub cfg: &'a Config,
    pub queries: &'a [Query],
    /// `None` for `--fetch-only`.
    pub grid: Option<&'a GridRef>,
    pub clean: CleanStats,
    /// False under `--no-merge`.
    pub merge: bool,
    /// The kinds of file this run wrote besides the summary, in a fixed order.
    pub outputs: Vec<&'static str>,
    pub started: SystemTime,
    pub wall_seconds: f64,
    /// Accessions listed, before duplicates were dropped.
    pub n_requested: usize,
    /// Units that reached the primary output: rows in the alignment, or objects fetched.
    pub n_ok: usize,
    pub exit_code: u8,
    /// Why the run failed as a whole: a failed pre-check, or an output that could not be
    /// written. `None` for a run that wrote everything it was asked for.
    pub error: Option<String>,
}

fn write_tool(w: &mut impl Write, run: &RunInfo) -> Result<()> {
    writeln!(w, "  \"tool\": {{")?;
    // The tool as the suite names it, also when the binary is run on its own.
    writeln!(w, "    \"name\": \"walk\",")?;
    writeln!(w, "    \"version\": \"{}\",", env!("CARGO_PKG_VERSION"))?;
    // Set by `disassembler walk`; null when the binary is run on its own.
    match std::env::var("DISASSEMBLER_VERSION") {
        Ok(v) if !v.is_empty() => writeln!(w, "    \"disassembler\": \"{}\",", esc(&v))?,
        _ => writeln!(w, "    \"disassembler\": null,")?,
    }
    match run.graphaligner {
        Some((version, path)) => writeln!(
            w,
            "    \"external\": [{{\"name\": \"GraphAligner\", \"version\": \"{}\", \"path\": \"{}\"}}]",
            esc(version),
            esc(path)
        )?,
        None => writeln!(w, "    \"external\": []")?,
    }
    writeln!(w, "  }},")?;
    Ok(())
}

/// `(objects read, their bytes, one digest over all of them)`.
///
/// The digest is the sha256 of the lines `<accession>\t<object sha256>\n`, sorted by
/// accession, so it does not depend on list order and can be recomputed from the accession
/// table. Logan's objects are mutable; this is what says two runs read the same bytes.
pub fn objects_digest(results: &[AccessionResult]) -> (usize, u64, Option<String>) {
    let mut lines: Vec<String> = results
        .iter()
        .filter_map(|r| r.payload.sha256.as_ref().map(|h| format!("{}\t{h}\n", r.accession)))
        .collect();
    lines.sort();
    let bytes = results
        .iter()
        .filter(|r| r.payload.sha256.is_some())
        .filter_map(|r| r.payload.bytes)
        .sum();
    let digest = (!lines.is_empty()).then(|| crate::types::sha256_hex(lines.concat().as_bytes()));
    (lines.len(), bytes, digest)
}

fn write_inputs(w: &mut impl Write, s: &Summary, run: &RunInfo) -> Result<()> {
    let c = run.cfg;
    writeln!(w, "  \"inputs\": {{")?;
    if run.queries.is_empty() {
        writeln!(w, "    \"references\": null,")?;
    } else {
        writeln!(w, "    \"references\": [")?;
        for (i, q) in run.queries.iter().enumerate() {
            writeln!(
                w,
                "      {{\"id\": \"{}\", \"length\": {}, \"sha256\": \"{}\"}}{}",
                esc(&q.record_id),
                q.seq.len(),
                seq_sha256(&q.seq),
                if i + 1 == run.queries.len() { "" } else { "," }
            )?;
        }
        writeln!(w, "    ],")?;
    }
    match run.grid {
        Some(g) => writeln!(w, "    \"grid\": \"{}\",", esc(&g.id))?,
        None => writeln!(w, "    \"grid\": null,")?,
    }
    let (kind, id) = match (&c.unitigs_cache, c.offline) {
        (Some(p), true) => ("cache".to_string(), p.display().to_string()),
        (Some(p), false) => ("cache+s3".to_string(), p.display().to_string()),
        (None, _) => ("s3".to_string(), "https://logan-pub.s3.amazonaws.com/u/".to_string()),
    };
    writeln!(
        w,
        "    \"source\": {{\"kind\": \"{}\", \"id\": \"{}\", \"n_requested\": {}}},",
        kind,
        esc(&id),
        run.n_requested
    )?;
    let (n, bytes, digest) = objects_digest(&s.results);
    writeln!(
        w,
        "    \"objects\": {{\"n\": {n}, \"bytes\": {bytes}, \"sha256\": {}}}",
        digest.map_or("null".to_string(), |d| format!("\"{d}\""))
    )?;
    writeln!(w, "  }},")?;
    Ok(())
}

/// Every setting that changes results. Output selection is not one: see `run.outputs`.
fn write_settings(w: &mut impl Write, run: &RunInfo) -> Result<()> {
    use crate::grid::gotoh::{Nucleotide, Scoring};
    let c = run.cfg;
    let grid_bool = |f: fn(&GridRef) -> bool| run.grid.map_or("null".to_string(), |g| f(g).to_string());
    let settings: Vec<(&str, String)> = vec![
        ("k", c.k.to_string()),
        ("graph_k", c.graph_k.to_string()),
        ("min_shared_kmers", c.min_shared_kmers.to_string()),
        ("hops", c.hops.to_string()),
        ("subgraph_nodes_per_base_guard", jf(c.subgraph_nodes_per_base_guard)),
        ("max_size_mb", (c.max_compressed_bytes / (1024 * 1024)).to_string()),
        ("max_subgraph_nodes", c.max_subgraph_nodes.to_string()),
        ("min_cov", jf(c.min_cov)),
        ("primary_metric", format!("\"{}\"", c.primary_metric.as_str())),
        ("primary_tie_eps", jf(c.primary_tie_eps)),
        ("prune_frac", jf(c.prune_frac)),
        ("prune_min_abund", jf(c.prune_min_abund as f64)),
        ("prefer_majority", c.prefer_majority.to_string()),
        ("min_abund", jf(c.min_abund as f64)),
        ("min_abund_frac", jf(c.min_abund_frac)),
        ("min_vaf", jf(c.min_vaf)),
        ("alt_max_detour", c.alt_max_detour.to_string()),
        ("max_alts", c.max_alts.to_string()),
        ("indel_alts", c.allow_indel_alts.to_string()),
        ("max_alt_indel", c.max_alt_indel.to_string()),
        ("allow_frameshift_alts", c.allow_frameshift_alts.to_string()),
        ("graphaligner_threads", c.graphaligner_threads.to_string()),
        ("rescue_minority", c.rescue_minority.to_string()),
        ("revalidate", c.revalidate.to_string()),
        ("genetic_code", c.genetic_code.to_string()),
        ("non_coding", c.non_coding.to_string()),
        ("reference_is_cds", grid_bool(|g| g.is_cds)),
        ("reference_terminal_stop", grid_bool(|g| g.has_term_stop)),
        ("max_internal_stops", c.max_internal_stops.to_string()),
        ("allow_frameshifts", c.allow_frameshifts.to_string()),
        ("require_full_length", c.require_full_length.to_string()),
        ("frameshift_min_span", crate::clean::FRAMESHIFT_MIN_SPAN.to_string()),
        ("indel_edge_window", crate::clean::INDEL_EDGE_WINDOW.to_string()),
        ("align", format!("\"{}\"", if c.align_aa { "aa" } else { "nt" })),
        (
            "align_scores",
            format!(
                "{{\"match\": 1, \"mismatch\": -2, \"gap_open\": {}, \"gap_extend\": {}}}",
                Nucleotide.open(),
                Nucleotide.extend()
            ),
        ),
        ("merge", run.merge.to_string()),
    ];
    writeln!(w, "  \"settings\": {{")?;
    for (i, (k, v)) in settings.iter().enumerate() {
        writeln!(w, "    \"{k}\": {v}{}", if i + 1 == settings.len() { "" } else { "," })?;
    }
    writeln!(w, "  }},")?;
    Ok(())
}

fn write_run_block(w: &mut impl Write, s: &Summary, run: &RunInfo) -> Result<()> {
    let n = s.results.len();
    let ok = run.n_ok;
    // A run that could not write what it was asked for is not a success, whatever it found.
    let status = if run.error.is_some() {
        "failed"
    } else if n > 0 && ok == n {
        "ok"
    } else if ok == 0 {
        "failed"
    } else {
        "partial"
    };
    let sum = |f: fn(&Timing) -> f64| s.results.iter().map(|r| f(&r.timing)).sum::<f64>();
    writeln!(w, "  \"run\": {{")?;
    writeln!(w, "    \"status\": \"{status}\",")?;
    writeln!(w, "    \"exit_code\": {},", run.exit_code)?;
    writeln!(w, "    \"started\": \"{}\",", iso8601(run.started))?;
    writeln!(w, "    \"wall_seconds\": {:.3},", run.wall_seconds)?;
    // Summed across accessions, so with -w above 1 the total exceeds wall_seconds.
    writeln!(
        w,
        "    \"stage_seconds\": {{\"stream\": {:.3}, \"parse\": {:.3}, \"anchor\": {:.3}, \
         \"extract\": {:.3}, \"align\": {:.3}, \"stitch\": {:.3}, \"phase\": {:.3}, \
         \"place\": {:.3}}},",
        sum(|t| t.stream),
        sum(|t| t.parse),
        sum(|t| t.anchor),
        sum(|t| t.extract),
        sum(|t| t.align),
        sum(|t| t.stitch),
        sum(|t| t.phase),
        sum(|t| t.place)
    )?;
    let outputs: Vec<String> = run.outputs.iter().map(|o| format!("\"{o}\"")).collect();
    writeln!(w, "    \"outputs\": [{}],", outputs.join(", "))?;
    writeln!(w, "    \"n_records\": {n},")?;
    match &run.error {
        Some(e) => {
            writeln!(w, "    \"n_ok\": {ok},")?;
            writeln!(w, "    \"error\": \"{}\"", esc(e))?;
        }
        None => writeln!(w, "    \"n_ok\": {ok}")?,
    }
    writeln!(w, "  }},")?;
    Ok(())
}

fn write_discards(w: &mut impl Write, s: &Summary, run: &RunInfo) -> Result<()> {
    use crate::clean::Verdict;
    let count = |o: Outcome| s.results.iter().filter(|r| r.outcome == o).count();
    let flagged = |v: Verdict| {
        s.results
            .iter()
            .filter(|r| r.outcome == Outcome::Success && r.grid.as_ref().is_some_and(|g| g.verdict == v))
            .count()
    };
    let v = |f: fn(&crate::types::VariantStats) -> usize| {
        s.results.iter().map(|r| f(&r.variants)).sum::<usize>()
    };
    writeln!(w, "  \"discards\": {{")?;
    // Every accession that is not in the alignment is in exactly one of these.
    writeln!(
        w,
        "    \"accessions\": {{\"never_reached\": {}, \"no_anchors\": {}, \"no_path\": {}, \
         \"no_links\": {}, \"no_logan_data\": {}, \"too_large\": {}, \
         \"subgraph_too_large\": {}, \"unplaced\": {}, \"flagged_frameshift\": {}, \
         \"flagged_premature_stops\": {}, \"clean_partial\": {}, \"error\": {}}},",
        run.n_requested.saturating_sub(s.results.len()),
        count(Outcome::NoAnchors),
        count(Outcome::NoPath),
        count(Outcome::NoLinks),
        count(Outcome::NoLoganData),
        count(Outcome::TooLarge),
        count(Outcome::SubgraphTooLarge),
        count(Outcome::Unplaced),
        flagged(Verdict::Frameshift),
        flagged(Verdict::PrematureStops),
        flagged(Verdict::Partial),
        count(Outcome::Failed)
    )?;
    writeln!(
        w,
        "    \"alleles\": {{\"beyond_max_alts\": {}, \
         \"no_rejoin\": {}, \"not_substitution\": {}, \"over_indel_cap\": {}, \
         \"frameshifting\": {}, \"window_not_shiftable\": {}, \"identical\": {}, \
         \"snv_off_grid\": {}}},",
        v(|x| x.beyond_cap),
        v(|x| x.no_rejoin),
        v(|x| x.not_substitution),
        v(|x| x.over_indel_cap),
        v(|x| x.frameshifting),
        v(|x| x.window_not_shiftable),
        v(|x| x.identical),
        s.results.iter().filter_map(|r| r.grid.as_ref()).map(|g| g.snv_off_grid as usize).sum::<usize>()
    )?;
    let m = |f: fn(&crate::types::MinorityLeft) -> usize| {
        s.results.iter().map(|r| f(&r.majority.left)).sum::<usize>()
    };
    writeln!(
        w,
        "    \"minority_sites\": {{\"alt_below_floor\": {}, \
         \"not_outright_majority\": {}, \"exempt_minority\": {}, \
         \"saturated\": {}, \
         \"no_rejoin\": {}, \"length_refused\": {}, \"window_not_shiftable\": {}, \
         \"coverage_gate\": {}, \"identical\": {}}}",
        m(|x| x.alt_below_floor),
        m(|x| x.not_outright_majority),
        m(|x| x.exempt_minority),
        m(|x| x.saturated),
        m(|x| x.no_rejoin),
        m(|x| x.length_refused),
        m(|x| x.window_not_shiftable),
        m(|x| x.coverage_gate),
        m(|x| x.identical)
    )?;
    writeln!(w, "  }},")?;
    Ok(())
}

fn write_cohort(w: &mut impl Write, s: &Summary, run: &RunInfo) -> Result<()> {
    let mut hashes: Vec<String> = Vec::new();
    let (mut covs, mut pidents) = (Vec::new(), Vec::new());
    for r in &s.results {
        if let Some(h) = r.haplotypes.first() {
            hashes.push(seq_sha256(&h.seq));
            covs.push(h.cov);
            pidents.push(h.pident);
        }
    }
    hashes.sort();
    let distinct = {
        let mut d = hashes.clone();
        d.dedup();
        d.len()
    };
    let singletons = {
        let (mut n, mut i) = (0usize, 0usize);
        while i < hashes.len() {
            let j = hashes[i..].partition_point(|x| *x == hashes[i]) + i;
            n += (j - i == 1) as usize;
            i = j;
        }
        n
    };
    let count = |f: &dyn Fn(&AccessionResult) -> bool| s.results.iter().filter(|r| f(r)).count();
    let c = run.clean;
    writeln!(w, "  \"cohort\": {{")?;
    writeln!(w, "    \"reconstructed\": {},", hashes.len())?;
    writeln!(w, "    \"clean\": {},", c.clean)?;
    let or_null = |v: Option<String>| v.unwrap_or_else(|| "null".to_string());
    writeln!(
        w,
        "    \"clean_unique_haplotypes\": {},",
        or_null(c.unique_haplotypes.map(|n| n.to_string()))
    )?;
    writeln!(w, "    \"clean_with_indels\": {},", c.with_indels)?;
    writeln!(w, "    \"wildtype_count\": {},", c.wildtype)?;
    writeln!(
        w,
        "    \"wildtype_fraction\": {},",
        if c.clean > 0 { format!("{:.6}", c.wildtype as f64 / c.clean as f64) } else { "0".into() }
    )?;
    writeln!(w, "    \"shannon_entropy_bits\": {},", or_null(c.entropy_bits.map(|b| format!("{b:.4}"))))?;
    writeln!(w, "    \"full_coverage_rows\": {},", or_null(c.full_coverage_rows.map(|n| n.to_string())))?;
    writeln!(
        w,
        "    \"clean_unique_haplotypes_full_coverage\": {},",
        or_null(c.unique_haplotypes_full_coverage.map(|n| n.to_string()))
    )?;
    writeln!(
        w,
        "    \"shannon_entropy_bits_full_coverage\": {},",
        or_null(c.entropy_bits_full_coverage.map(|b| format!("{b:.4}")))
    )?;
    writeln!(
        w,
        "    \"aligned_aa\": {},",
        count(&|r| r.grid.as_ref().is_some_and(|g| g.mode == crate::grid::AlnMode::Aa))
    )?;
    writeln!(w, "    \"provisional\": {},", count(&|r| r.provisional))?;
    writeln!(
        w,
        "    \"bias_uncorrected\": {},",
        count(&|r| r.prune.as_ref().is_some_and(|p| p.result.is_refusal()))
    )?;
    // Written only when it happened, so an ordinary summary is unchanged by its existence.
    let no_abundance = count(&|r| r.abundance_missing > 0);
    if no_abundance > 0 {
        writeln!(w, "    \"abundance_missing\": {no_abundance},")?;
    }
    writeln!(
        w,
        "    \"mixed\": {},",
        count(&|r| r.haplotype.as_ref().is_some_and(|h| h.two_allele_sites >= 2))
    )?;
    writeln!(w, "    \"majority_corrected\": {},", count(&|r| r.majority_corrections > 0))?;
    writeln!(
        w,
        "    \"majority_corrections\": {},",
        s.results.iter().map(|r| r.majority_corrections).sum::<usize>()
    )?;
    writeln!(
        w,
        "    \"minority_rescues\": {},",
        s.results.iter().map(|r| r.majority.minority_rescues).sum::<usize>()
    )?;
    writeln!(
        w,
        "    \"accessions_with_minority_sites\": {},",
        count(&|r| r.majority.left.total() > 0)
    )?;
    writeln!(w, "    \"accessions_depth_saturated\": {},", count(&|r| r.depth_saturated))?;
    writeln!(w, "    \"distinct_primaries\": {distinct},")?;
    writeln!(w, "    \"singleton_primaries\": {singletons},")?;
    writeln!(w, "    \"alts_recovered\": {},", s.results.iter().map(|r| r.n_alts).sum::<usize>())?;
    writeln!(w, "    \"bubbles\": {},", s.results.iter().map(|r| r.n_bubbles).sum::<usize>())?;
    writeln!(
        w,
        "    \"snv_sites\": {},",
        s.results.iter().filter_map(|r| r.grid.as_ref()).map(|g| g.snv_rows.len()).sum::<usize>()
    )?;
    writeln!(w, "    \"cov\": {},", quantiles(covs))?;
    writeln!(w, "    \"pident\": {}", quantiles(pidents))?;
    writeln!(w, "  }}")?;
    Ok(())
}

/// The run summary: schema 3, the same blocks in the same order as every other tool's, and
/// nothing that grows with the number of accessions. Per-accession rows are `io::table`.
pub fn write_summary(summary: &Summary, run: &RunInfo, path: &Path) -> Result<()> {
    atomic(path, |w| {
        writeln!(w, "{{")?;
        writeln!(w, "  \"schema\": 3,")?;
        write_tool(w, run)?;
        write_inputs(w, summary, run)?;
        write_settings(w, run)?;
        write_run_block(w, summary, run)?;
        write_discards(w, summary, run)?;
        write_cohort(w, summary, run)?;
        writeln!(w, "}}")?;
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// SNV table and VCFs
// ---------------------------------------------------------------------------

/// The reference an accession's primary was reconstructed against, when there are several.
fn anchor_of(r: &AccessionResult) -> Option<&str> {
    r.anchor_used.as_deref().or_else(|| r.haplotype.as_ref().and_then(|h| h.anchor_used.as_deref()))
}

/// An id as a VCF INFO value: `;`, `=`, `,`, `%` and whitespace are percent-encoded.
fn info_value(id: &str) -> String {
    let mut out = String::with_capacity(id.len());
    for c in id.chars() {
        if matches!(c, ';' | '=' | ',' | '%') || c.is_whitespace() {
            out.push_str(&format!("%{:02X}", c as u32));
        } else {
            out.push(c);
        }
    }
    out
}

/// One VCF per accession with intra-host SNV sites, in `dir`, on the grid reference's
/// coordinates. An accession without sites gets no file, and a stale one of ours is removed.
pub fn write_vcfs(summary: &Summary, grid: &GridRef, dir: &Path) -> Result<()> {
    std::fs::create_dir_all(dir)?;
    for r in &summary.results {
        let path = dir.join(format!("{}.vcf", r.accession));
        if !walker_owned(&path) {
            eprintln!(
                "[warn] refusing to replace {}: it was not written by logan-walker. Use \
                 another --vcf-dir; this accession's VCF was not written.",
                path.display()
            );
            continue;
        }
        let rows = r.grid.as_ref().map(|g| g.snv_rows.as_slice()).unwrap_or(&[]);
        if rows.is_empty() {
            if let Err(e) = std::fs::remove_file(&path) {
                if e.kind() != std::io::ErrorKind::NotFound {
                    eprintln!("[warn] cannot remove stale {}: {e}", path.display());
                }
            }
            continue;
        }
        let anchor = anchor_of(r);
        let mut af = AtomicFile::create(&path)?;
        let w = af.w();
        write_vcf_header(w, &grid.id, grid.seq.len(), &r.accession, anchor.is_some())?;
        for row in rows {
            let alt_bases: Vec<String> =
                row.alts.iter().map(|&(b, _, _)| (b as char).to_string()).collect();
            let afs: Vec<String> = row.alts.iter().map(|&(_, af, _)| format!("{af:.4}")).collect();
            let aos: Vec<String> = row.alts.iter().map(|&(_, _, ka)| format!("{ka:.1}")).collect();
            writeln!(
                w,
                "{}\t{}\t.\t{}\t{}\t.\t{}\tAF={};AO={};RO={:.1};FORK={}{}{}\tGT:AF:AO:RO\t.:{}:{}:{:.1}",
                grid.id,
                row.pos,
                row.ref_base as char,
                alt_bases.join(","),
                if row.ka_saturated { "KaSat" } else { "PASS" },
                afs.join(","),
                aos.join(","),
                row.ref_ka,
                row.fork,
                row.block.map_or(String::new(), |b| format!(";BLOCK={b}")),
                anchor.map_or(String::new(), |a| format!(";ANCHOR={}", info_value(a))),
                afs.join(","),
                aos.join(","),
                row.ref_ka,
            )?;
        }
        af.commit()?;
    }
    Ok(())
}

/// Every SNV site of the run as one long table, a row per (accession, site, allele), on the
/// grid reference's coordinates. `anchor` is the reference the accession's primary was
/// reconstructed against, which is the grid reference when the run had one.
pub fn write_snv_table(summary: &Summary, grid: &GridRef, path: &Path) -> Result<()> {
    atomic(path, |w| {
        writeln!(w, "{SNV_TABLE_HEADER}")?;
        for r in &summary.results {
            let Some(g) = &r.grid else { continue };
            let anchor = anchor_of(r).unwrap_or(&grid.id);
            for row in &g.snv_rows {
                for &(alt, af, ka_alt) in &row.alts {
                    writeln!(
                        w,
                        "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.1}\t{:.1}\t{}\t{}\t{}\t{}",
                        grid.id,
                        row.pos,
                        row.ref_base as char,
                        alt as char,
                        r.accession,
                        af,
                        ka_alt,
                        row.ref_ka,
                        row.fork,
                        u8::from(row.ka_saturated),
                        row.block.map_or(String::new(), |b| b.to_string()),
                        anchor,
                    )?;
                }
            }
        }
        Ok(())
    })
}

/// Whether `id` can be a VCF contig name (VCF 4.2, section 1.4.7).
pub fn valid_contig_id(id: &str) -> bool {
    fn ok(c: char, first: bool) -> bool {
        c.is_ascii_alphanumeric()
            || "!#$%&+./:;?@^_|~-".contains(c)
            || (!first && (c == '*' || c == '='))
    }
    let mut chars = id.chars();
    match chars.next() {
        None => false,
        Some(c) if !ok(c, true) => false,
        Some(_) => chars.all(|c| ok(c, false)),
    }
}

fn write_vcf_header<W: Write>(w: &mut W, chrom: &str, len: usize, sample: &str, anchored: bool) -> Result<()> {
    writeln!(w, "##fileformat=VCFv4.2")?;
    writeln!(
        w,
        "##source=logan-walker intra-host SNPs. Frequencies are k-mer coverage (ka:f) ratios \
         at a graph fork, a proxy for allele frequency, not read counts. Sites are per-locus \
         and NOT phased: two rows do not assert co-occurrence on one molecule, UNLESS they \
         share a BLOCK, which means one alternative haplotype carries both. ka:f is clipped \
         at 25000, and a row whose fork reaches it is FILTERed KaSat with an overstated AF."
    )?;
    writeln!(w, "##contig=<ID={chrom},length={len}>")?;
    writeln!(w, "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency: this allele ka:f over the total of the fork branches that return to the route\">")?;
    writeln!(w, "##INFO=<ID=AO,Number=A,Type=Float,Description=\"Alternate allele k-mer coverage (ka:f)\">")?;
    writeln!(w, "##INFO=<ID=RO,Number=1,Type=Float,Description=\"Reference allele k-mer coverage (ka:f); 0 if the gene base is not observed\">")?;
    writeln!(w, "##INFO=<ID=FORK,Number=1,Type=Integer,Description=\"Unitig id of the fork on the walked path\">")?;
    writeln!(
        w,
        "##INFO=<ID=BLOCK,Number=1,Type=Integer,Description=\"Rows sharing a BLOCK are \
         substitutions carried by ONE alternative haplotype, so they do co-occur on a single \
         molecule. Absent on an ordinary single-site call\">"
    )?;
    // Only in a run with several references, so a single-reference VCF is as it always was.
    if anchored {
        writeln!(
            w,
            "##INFO=<ID=ANCHOR,Number=1,Type=String,Description=\"The reference this \
             accession was reconstructed against. Positions are on the contig above, whichever \
             reference that was\">"
        )?;
    }
    writeln!(w, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
    writeln!(
        w,
        "##FILTER=<ID=KaSat,Description=\"A branch of this fork is at Logan's ka:f ceiling of \
         25000, so the fork total is a lower bound and AF is overstated. The true depth is not \
         recoverable from the unitig file\">"
    )?;
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype (missing: this is a frequency call, not a diploid genotype)\">")?;
    writeln!(w, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">")?;
    writeln!(w, "##FORMAT=<ID=AO,Number=A,Type=Float,Description=\"Alternate allele k-mer coverage\">")?;
    writeln!(w, "##FORMAT=<ID=RO,Number=1,Type=Float,Description=\"Reference allele k-mer coverage\">")?;
    writeln!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::msa;
    use crate::stages::place;
    use crate::types::{AccessionResult, Outcome, Payload, PayloadSource};
    use std::path::PathBuf;

    const REF: &[u8] = b"ATGGCTGAAAAACTGGGTACCTTCCAGGATATCCGTGTGGCTGAAAAACTGGGTACCTTCTAA";

    fn tmp(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("logan-walker-out-{}-{name}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    fn grid_of(seqs: &[(&str, &[u8])]) -> (GridRef, Vec<Query>) {
        let queries: Vec<Query> = seqs
            .iter()
            .map(|(id, s)| Query {
                name: id.to_string(),
                record_id: id.to_string(),
                seq: s.to_vec(),
                path: PathBuf::from("ref.fa"),
                n_records: seqs.len(),
            })
            .collect();
        (crate::grid::build_grid(&queries, None, 11, false).unwrap(), queries)
    }

    /// A reconstructed accession whose primary is `primary`, placed on `grid`.
    fn placed(i: usize, acc: &str, primary: &[u8], alts: Vec<crate::types::AltHaplotype>, grid: &GridRef) -> AccessionResult {
        let mut r = AccessionResult::empty(i, acc.into(), Outcome::Success, None);
        let mut h = place::tests::hap(primary);
        h.id = format!("{acc}_primary");
        r.grid = Some(place::run(&Config::default(), grid, 0, &h, &alts, acc).unwrap());
        r.haplotype = Some(h.clone());
        r.haplotypes = vec![h];
        r.n_alts = alts.len();
        r.payload = Payload {
            source: PayloadSource::Cache,
            bytes: Some(100 + i as u64),
            sha256: Some(format!("{:064x}", i + 1)),
            ..Payload::default()
        };
        r
    }

    fn summary_of(results: Vec<AccessionResult>) -> Summary {
        let success = results.iter().filter(|r| r.outcome == Outcome::Success).count();
        Summary { total: results.len(), success, results }
    }

    fn info<'a>(cfg: &'a Config, queries: &'a [Query], grid: &'a GridRef, s: &Summary) -> RunInfo<'a> {
        let c = msa::collapse(&s.results);
        RunInfo {
            graphaligner: Some(("GraphAligner 1.0.17b", "/bin/ga")),
            cfg,
            queries,
            grid: Some(grid),
            clean: c.stats(&s.results, grid),
            merge: true,
            outputs: vec!["alignment"],
            started: SystemTime::UNIX_EPOCH,
            wall_seconds: 1.5,
            n_requested: s.results.len(),
            n_ok: c.n_clean,
            exit_code: 0,
            error: None,
        }
    }

    fn with_base(seq: &[u8], i: usize, b: u8) -> Vec<u8> {
        let mut v = seq.to_vec();
        v[i] = b;
        v
    }

    /// The contract: these blocks, in this order, and nothing that grows with the cohort.
    #[test]
    fn the_summary_is_schema_3_with_no_per_accession_block() {
        let (grid, queries) = grid_of(&[("gene", REF)]);
        let cfg = Config::default();
        let few = summary_of((0..3).map(|i| placed(i, &format!("SRR{i}"), REF, vec![], &grid)).collect());
        let many = summary_of((0..300).map(|i| placed(i, &format!("SRR{i}"), REF, vec![], &grid)).collect());
        let dir = tmp("schema3");
        let (a, b) = (dir.join("few.json"), dir.join("many.json"));
        write_summary(&few, &info(&cfg, &queries, &grid, &few), &a).unwrap();
        write_summary(&many, &info(&cfg, &queries, &grid, &many), &b).unwrap();
        let text = std::fs::read_to_string(&a).unwrap();
        let keys: Vec<&str> = text
            .lines()
            .filter(|l| l.starts_with("  \"") && !l.starts_with("   "))
            .map(|l| l.trim().split('"').nth(1).unwrap())
            .collect();
        assert_eq!(keys, ["schema", "tool", "inputs", "settings", "run", "discards", "cohort"]);
        assert!(text.contains("\"schema\": 3,") && text.ends_with("  }\n}\n"), "{text}");
        assert!(!text.contains("\"records\"") && !text.contains("SRR0"), "{text}");
        for needle in ["\"grid\": \"gene\"", "\"outputs\": [\"alignment\"]", "\"n_ok\": 3",
                       "\"clean\": 3", "\"wildtype_count\": 3", "\"reference_is_cds\": true",
                       "\"align\": \"nt\"", "\"place\": ", "\"merge\": true\n",
                       "\"clean_unique_haplotypes\": 1,", "\"shannon_entropy_bits\": 0.0000,",
                       "\"require_full_length\": false,", "\"clean_partial\": 0,",
                       "\"max_subgraph_nodes\": 1000000,", "\"n_ok\": 3\n",
                       "\"full_coverage_rows\": 3,", "\"clean_unique_haplotypes_full_coverage\": 1,",
                       "\"shannon_entropy_bits_full_coverage\": 0.0000,"] {
            assert!(text.contains(needle), "{needle}\n{text}");
        }
        // A hundred times the accessions, the same size to within the digits of the counts.
        let (small, large) = (text.len(), std::fs::read_to_string(&b).unwrap().len());
        assert!(large < small + 64, "{small} bytes for 3 accessions, {large} for 300");
        assert!(small < 4096, "{small}");
    }

    /// A run-level failure is stated in `run`, and it decides the status whatever was found.
    #[test]
    fn a_run_level_error_is_written_escaped_and_makes_the_run_failed() {
        let (grid, queries) = grid_of(&[("gene", REF)]);
        let cfg = Config::default();
        let s = summary_of(vec![placed(0, "SRR0", REF, vec![], &grid)]);
        let run = RunInfo {
            exit_code: 1,
            error: Some("write \"out/x y.fasta\": No space left\non device".to_string()),
            ..info(&cfg, &queries, &grid, &s)
        };
        let p = tmp("runerror").join("s.json");
        write_summary(&s, &run, &p).unwrap();
        let text = std::fs::read_to_string(&p).unwrap();
        for needle in ["\"status\": \"failed\",", "\"exit_code\": 1,", "\"n_ok\": 1,\n",
                       "    \"error\": \"write \\\"out/x y.fasta\\\": No space left\\non device\"\n  },"] {
            assert!(text.contains(needle), "{needle}\n{text}");
        }
    }

    /// Under --no-merge nothing is collapsed, so what only a collapse knows is null and
    /// the rest is counted from the rows. The keys and their order do not change.
    #[test]
    fn an_uncollapsed_run_says_so_and_leaves_the_haplotype_statistics_null() {
        let (grid, queries) = grid_of(&[("gene", REF)]);
        let cfg = Config::default();
        let s = summary_of(vec![
            placed(0, "SRR0", REF, vec![], &grid),
            placed(1, "SRR1", &with_base(REF, 30, b'C'), vec![], &grid),
            placed(2, "SRR2", REF, vec![], &grid),
        ]);
        let keys = |text: &str| -> Vec<String> {
            text.lines().filter_map(|l| l.trim().strip_prefix('"')).map(|l| l.split('"').next().unwrap().to_string()).collect()
        };
        let dir = tmp("nomerge");
        let (a, b) = (dir.join("merged.json"), dir.join("uncollapsed.json"));
        let merged = info(&cfg, &queries, &grid, &s);
        write_summary(&s, &merged, &a).unwrap();
        let run = RunInfo { clean: msa::uncollapsed_stats(&s.results, &grid), merge: false, ..merged };
        write_summary(&s, &run, &b).unwrap();
        let (was, text) = (std::fs::read_to_string(&a).unwrap(), std::fs::read_to_string(&b).unwrap());
        for needle in ["\"merge\": false\n", "\"clean\": 3,", "\"clean_unique_haplotypes\": null,",
                       "\"wildtype_count\": 2,", "\"wildtype_fraction\": 0.666667,",
                       "\"shannon_entropy_bits\": null,", "\"n_ok\": 3",
                       "\"full_coverage_rows\": null,", "\"clean_unique_haplotypes_full_coverage\": null,",
                       "\"shannon_entropy_bits_full_coverage\": null,"] {
            assert!(text.contains(needle), "{needle}\n{text}");
        }
        assert!(was.contains("\"clean_unique_haplotypes\": 2,") && was.contains("\"wildtype_count\": 2,"), "{was}");
        assert_eq!(keys(&was), keys(&text));
    }

    /// One digest over every object read: independent of order, and of nothing else.
    #[test]
    fn the_objects_digest_follows_the_bytes_read_and_not_their_order() {
        let (grid, _) = grid_of(&[("gene", REF)]);
        let a = || placed(0, "SRRA", REF, vec![], &grid);
        let b = || placed(1, "SRRB", REF, vec![], &grid);
        let none = || AccessionResult::empty(2, "SRRC".into(), Outcome::NoLoganData, None);
        let (n, bytes, digest) = objects_digest(&[a(), b(), none()]);
        assert_eq!((n, bytes), (2, 201));
        let want = crate::types::sha256_hex(
            format!("SRRA\t{:064x}\nSRRB\t{:064x}\n", 1, 2).as_bytes(),
        );
        assert_eq!(digest.as_deref(), Some(want.as_str()));
        assert_eq!(objects_digest(&[b(), none(), a()]).2, digest);
        let mut changed = b();
        changed.payload.sha256 = Some("f".repeat(64));
        assert_ne!(objects_digest(&[a(), changed]).2, digest);
        assert_eq!(objects_digest(&[none()]), (0, 0, None));
    }

    #[test]
    fn a_fetch_only_summary_names_no_reference_grid_or_tool() {
        let cfg = Config::default();
        let mut r = AccessionResult::empty(0, "SRR1".into(), Outcome::Success, None);
        r.payload = Payload { source: PayloadSource::S3, bytes: Some(9), sha256: Some("a".repeat(64)), ..Payload::default() };
        let s = summary_of(vec![r]);
        let run = RunInfo {
            graphaligner: None,
            cfg: &cfg,
            queries: &[],
            grid: None,
            clean: CleanStats::empty(),
            merge: true,
            outputs: Vec::new(),
            started: SystemTime::UNIX_EPOCH,
            wall_seconds: 0.0,
            n_requested: 1,
            n_ok: 1,
            exit_code: 0,
            error: None,
        };
        let p = tmp("fetch").join("fetch.summary.json");
        write_summary(&s, &run, &p).unwrap();
        let text = std::fs::read_to_string(&p).unwrap();
        for needle in ["\"references\": null", "\"grid\": null", "\"external\": []",
                       "\"reference_is_cds\": null", "\"objects\": {\"n\": 1, \"bytes\": 9", "\"outputs\": []",
                       "\"clean_unique_haplotypes\": 0,", "\"shannon_entropy_bits\": 0.0000,"] {
            assert!(text.contains(needle), "{needle}\n{text}");
        }
    }

    /// Positions and REF are the grid's, and the reference a primary came from is a column of
    /// its own. The VCF names it only where there was more than one to choose from.
    #[test]
    fn snv_outputs_are_on_the_grid_with_the_anchor_beside_them() {
        let (grid, _) = grid_of(&[("gene", REF)]);
        let primary = with_base(REF, 30, b'C');
        let alts = || vec![place::tests::alt(&with_base(REF, 30, b'G'), 0.3, 30.0)];
        let single = placed(0, "SRR1", &primary, alts(), &grid);
        let mut multi = placed(1, "SRR2", &primary, alts(), &grid);
        multi.anchor_used = Some("strain;B=1".into());
        let s = summary_of(vec![single, multi]);
        let dir = tmp("snv");

        let table = dir.join("snvs.tsv");
        write_snv_table(&s, &grid, &table).unwrap();
        let text = std::fs::read_to_string(&table).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], SNV_TABLE_HEADER);
        // The primary carries C where the grid has A, so both alleles are alternates.
        assert_eq!(lines[1], "gene\t31\tA\tG\tSRR1\t0.3000\t30.0\t0.0\t7\t0\t\tgene");
        assert_eq!(lines[2], "gene\t31\tA\tC\tSRR1\t0.6000\t100.0\t0.0\t7\t0\t\tgene");
        assert!(lines[3].ends_with("\tstrain;B=1"), "{}", lines[3]);

        write_vcfs(&s, &grid, &dir).unwrap();
        let one = std::fs::read_to_string(dir.join("SRR1.vcf")).unwrap();
        assert!(one.contains("##contig=<ID=gene,length=63>"), "{one}");
        assert!(one.contains("gene\t31\t.\tA\tG,C\t.\tPASS\tAF=0.3000,0.6000;AO=30.0,100.0;RO=0.0;FORK=7\t"), "{one}");
        assert!(!one.contains("ANCHOR"), "one reference: the VCF is as it always was\n{one}");
        let two = std::fs::read_to_string(dir.join("SRR2.vcf")).unwrap();
        assert!(two.contains("##INFO=<ID=ANCHOR,"), "{two}");
        assert!(two.contains(";FORK=7;ANCHOR=strain%3BB%3D1\t"), "INFO cannot carry ; or =\n{two}");
    }

    #[test]
    fn a_vcf_that_is_not_ours_is_left_alone_and_a_stale_one_of_ours_is_removed() {
        let (grid, _) = grid_of(&[("gene", REF)]);
        let dir = tmp("vcf-own");
        let primary = with_base(REF, 30, b'C');
        let alts = vec![place::tests::alt(&with_base(REF, 30, b'G'), 0.3, 30.0)];
        let with_sites = summary_of(vec![placed(0, "SRR1", &primary, alts, &grid)]);
        let without = summary_of(vec![placed(0, "SRR1", REF, vec![], &grid)]);

        std::fs::write(dir.join("SRR1.vcf"), "##fileformat=VCFv4.2\n##source=bcftools\n").unwrap();
        write_vcfs(&with_sites, &grid, &dir).unwrap();
        assert!(std::fs::read_to_string(dir.join("SRR1.vcf")).unwrap().contains("bcftools"));
        remove_stale_vcfs(&with_sites, &dir);
        assert!(dir.join("SRR1.vcf").exists(), "not ours to remove either");

        std::fs::remove_file(dir.join("SRR1.vcf")).unwrap();
        write_vcfs(&with_sites, &grid, &dir).unwrap();
        assert!(dir.join("SRR1.vcf").exists());
        write_vcfs(&without, &grid, &dir).unwrap();
        assert!(!dir.join("SRR1.vcf").exists(), "a rerun without sites removes the old file");
    }

    #[test]
    fn an_abandoned_write_leaves_nothing_and_a_stale_file_goes_only_if_it_is_ours() {
        let dir = tmp("atomic");
        let path = dir.join("x.tsv");
        let r: Result<()> = atomic(&path, |w| {
            w.write_all(b"half")?;
            Err(std::io::Error::other("boom").into())
        });
        assert!(r.is_err());
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "no file and no temporary");
        atomic(&path, |w| Ok(w.write_all(b"accession\tx\n")?)).unwrap();
        remove_stale(&path, Some(b"gene\tpos"));
        assert!(path.exists(), "a different header is somebody else's file");
        remove_stale(&path, Some(b"accession\t"));
        assert!(!path.exists());
        // /dev/null cannot be renamed over; it is written in place.
        atomic(std::path::Path::new("/dev/null"), |w| Ok(w.write_all(b"x")?)).unwrap();
        assert!(std::fs::metadata("/dev/null").unwrap().file_type() != std::fs::metadata(&dir).unwrap().file_type());
    }

    #[test]
    fn contig_ids_follow_the_vcf_grammar() {
        for good in ["gene", "NC_045512.2", "lcl|x", "a=b", "chr1*"] {
            assert!(valid_contig_id(good), "{good}");
        }
        for bad in ["", "*x", "=x", "a b", "a,b", "a<b>"] {
            assert!(!valid_contig_id(bad), "{bad}");
        }
    }

    #[test]
    fn primary_identity_key_says_whether_it_was_measured() {
        let mut h = place::tests::hap(b"ACGT");
        assert!(haplotype_record(&h).contains(" pident=100.0 "));
        h.pident_inherited = true;
        assert!(haplotype_record(&h).contains(" inherited_pident=100.0 "));
        h.two_allele_sites = 2;
        h.anchor_used = Some("strain".into());
        assert!(haplotype_record(&h).ends_with(" mixed=1 anchor=strain\nACGT\n"));
    }
}
