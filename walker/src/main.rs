//! logan-walker: Logan unitigs to coding haplotypes.
//!
//! ```text
//!   main.rs        CLI, config, calls pipeline::run
//!   pipeline.rs    threading structure and stage wiring   <- read this for the flow
//!   config.rs      tunables
//!   types.rs       what moves between stages              <- read this for the shapes
//!   error.rs       error type
//!   io/input.rs    accession list, reference CDS          <- INTO the pipeline
//!   io/output.rs   summary, vcf, snv table, alts, bubbles  <- OUT of the pipeline
//!   io/msa.rs      the alignment: collapsed, per accession, flagged
//!   io/table.rs    the accession table
//!   grid/          a primary onto the reference grid (affine alignment, amino-acid mode)
//!   clean/         the frame rule and the stop rule, shared with the tiler
//!   stages/stream.rs    S3 + zstd
//!   stages/parse.rs     BCALM2 headers -> CSR
//!   stages/anchor.rs    canonical k-mers (replaces BLAST)
//!   stages/extract.rs   5-hop BFS + GFA + prune
//!   stages/align.rs     GraphAligner wrapper (external C++ binary)
//!   stages/stitch.rs    path -> sequence
//!   stages/variants.rs  prefer-majority + intra-host alt recovery
//!   stages/phase.rs     forks -> bubbles
//!   stages/place.rs     primary -> grid row, verdict, SNV sites
//! ```
//!
//! Concordance gate: `bench/check_golden.sh`.

// A few items are retained for API symmetry / tests.
#![allow(dead_code, unused_variables)]
// Intentional style, not defects: tab-delimited GFA/VCF examples in doc comments; test setup
// that builds a Config::default() then tweaks a field; and a couple of wide tuples in tests.
// None touch the runtime path.
#![allow(
    clippy::tabs_in_doc_comments,
    clippy::field_reassign_with_default,
    clippy::type_complexity
)]

mod clean;
mod config;
mod error;
mod grid;
mod io;
mod pipeline;
mod scratch;
mod stages;
mod term;
mod types;

use config::{Config, PrimaryMetric};
use std::path::PathBuf;
use std::process::ExitCode;

/// The help. `{prog}` is the name the walker was run under; see `prog`. The layout is the
/// suite's (src/disassembler/helptext.py), and tests/test_help.py checks this text against it.
const USAGE: &str = "\
{prog}

Reconstruct a gene from Logan unitigs for each accession, and write the reconstructions as one
alignment on a reference's coordinates.

USAGE:
    {prog} --ref <FASTA> (--input <FILE> | -a <ACC>) -o <FILE> [OPTIONS]

INPUT:
    -r, --ref <FASTA>             Reference CDS (FASTA). Repeatable, and a file may hold
                                  several records: with two or more, each accession is
                                  reconstructed against the reference that fits it best. They
                                  must be strains of one gene
    -i, --input <FILE>            SRA accessions to walk, one per line
    -a, --accession <ACC>         One SRA accession, instead of --input
        --grid-ref <ID>           The reference whose coordinates the alignment uses, and that
                                  the clean rules read [default: the first reference record]

OUTPUT:
    -o, --output <FILE>           The alignment (FASTA): the reference row, then each distinct
                                  clean row with the number of accessions carrying it. A
                                  summary is written beside it as <-o stem>.summary.json
        --no-summary              Do not write the summary
        --allow-empty             Exit 0 when the alignment is empty. Errors are never forgiven
        --no-merge                Leave the alignment uncollapsed: -o holds the reference row,
                                  then one row per clean accession, for disassembler merge

  Each of the following is written only when asked for. Give the flag alone to write to the
  name shown, derived from -o by replacing its final extension, or give it a path
  (--flag <FILE> or --flag=<FILE>).

        --per-accession [<FILE>]  The alignment before collapsing: the reference row, then one
                                  row per clean accession [<-o stem>.accessions.fasta]
        --accession-table [<FILE>]
                                  One line per accession, whatever became of it: outcome,
                                  coverage, identity, depth, clean verdict, indels, haplotype,
                                  and the size, sha256 and ETag of its Logan object
                                  [<-o stem>.accessions.tsv]
        --flagged [<FILE>]        The rows the clean rules kept out of the alignment, each
                                  labelled with why [<-o stem>.flagged.fasta]
        --reconstructed [<FILE>]  The haplotypes as reconstructed, insertions included and not
                                  on the grid [<-o stem>.reconstructed.fasta]
        --alts [<FILE>]           Alternative alleles at two-allele sites, with their
                                  frequencies [<-o stem>.alts.fasta]
        --bubbles [<FILE>]        Every bubble with its branches, as JSON. The largest output
                                  [<-o stem>.bubbles.json]
        --snv-table [<FILE>]      Every intra-host SNV: a row per accession, site and allele,
                                  on the grid reference's coordinates [<-o stem>.snvs.tsv]
        --vcf-dir <DIR>           One VCF per accession with intra-host SNVs, as
                                  <DIR>/<ACC>.vcf, on the grid reference's coordinates

ALIGNMENT AND CLEAN RULES:
        --align-aa                Place gaps by aligning translations, so every gap is whole
                                  codons. A primary that cannot be read in one frame keeps its
                                  nucleotide alignment. Needs a coding grid reference
        --genetic-code <N>        NCBI genetic code of the reference, for translation and the
                                  stop rule [default: 11]
        --non-coding              The reference is not a CDS: no frame rule and no stop rule. A
                                  length that is not a multiple of 3 implies it
        --max-internal-stops <N>  Premature stops a row may carry and still be in the alignment
                                  [default: 0]
        --allow-frameshifts       Keep a row whose reading frame stays shifted for 30 bases or
                                  more, instead of flagging it
        --require-full-length     Require every reference position to be covered for a
                                  full-length row: a row short of that is CLEAN_PARTIAL and is
                                  left out of the alignment

TUNING:
    -k, --k <N>                   Anchor k-mer size, 1 to 32 [default: 21]
        --hops <N>                Hop radius for subgraph expansion [default: 5]
        --min-abund <F>           Minimum abundance (ka:f) for a variant allele [default: 5.0]
        --min-vaf <F>             Minimum frequency for an alternative allele [default: 0.10]
        --min-abund-frac <F>      Raise the variant floor to this fraction of the gene's depth
                                  [default: 0.0, off]
        --min-cov <F>             Fraction of the reference a reconstruction must span
                                  [default: 0.85]
        --primary-metric <M>      With several references, how the best is chosen: matched,
                                  cov, pident or cov_x_pident [default: matched]
        --primary-tie-eps <F>     With several references, treat scores within this of the best
                                  as tied and give the primary to the deepest route; at 0 the
                                  first listed wins a tie [default: 0.002]
        --min-shared-kmers <N>    Anchor threshold: k-mers a unitig must share with a
                                  reference, 1 to 5 [default: 3]
        --max-size-mb <N>         Skip an accession whose compressed unitigs exceed this many
                                  MB [default: 4096]
        --spool-dir <DIR>         Where graph adjacency spills once it outgrows memory
                                  [default: --unitigs-cache, else the system temp directory]
        --max-subgraph-nodes <N>  Skip an accession whose anchor neighbourhood exceeds this
                                  many unitigs; 0 disables it [default: 1000000]
        --prune-frac <F>          Drop unitigs below this fraction of the gene's depth and
                                  realign; 0 disables it [default: 0.01]
        --prune-min-abund <F>     A unitig at or above this abundance survives the prune
                                  whatever --prune-frac works out to [default: 5.0]
        --alt-max-detour <N>      Unitigs an alternative allele may traverse before it rejoins
                                  the main route [default: 100]
    -t, --threads <N>             Threads per GraphAligner call; above 1 the output is not
                                  reproducible [default: 1]
        --graphaligner <PATH>     The GraphAligner executable [default: GraphAligner on PATH]
        --graphaligner-timeout <SECS>
                                  Seconds a GraphAligner call may take before its accession
                                  fails; 0 waits forever [default: 3600]
    -w, --workers <N>             Compute workers [default: 8]
        --fetch-workers <N>       Fetch workers [default: as -w, at most 8]
        --fetch-attempts <N>      Attempts per accession before it is given up; one that
                                  transferred data resumes and does not count [default: 6]
        --fetch-timeout <SECS>    Seconds one fetch attempt may take [default: 300]

INTRA-HOST VARIANTS:
        --no-prefer-majority      Leave the primary on the reference-matching allele at
                                  two-allele sites, instead of the more abundant one
        --rescue-minority         Also move the primary off a minority branch the aligner
                                  walked, onto the majority of its fork [default: off]
        --max-alts <N>            Most alternative alleles kept per accession; any beyond it
                                  are counted and warned about [default: 32]
        --no-indel-alts           Substitution alleles only: refuse any that change length
        --allow-frameshift-alts   Also accept indel alleles whose length change is not a
                                  multiple of 3. The primary is governed by --allow-frameshifts
        --max-alt-indel <N>       Largest length change treated as an indel allele rather than
                                  a rerouting [default: 30]

SCRATCH:
        --scratch-dir <DIR>       Where the run's scratch directory is made; it is removed when
                                  the run ends [default: /dev/shm where it exists, else the
                                  system temp directory]

OFFLINE / CACHE:
        --unitigs-cache <DIR>     Read-through cache of compressed unitigs:
                                  <DIR>/<ACC>.unitigs.fa.zst is used if present, else fetched
                                  and written there
        --offline                 Never fetch: a cache miss is an error for that accession.
                                  Needs --unitigs-cache
        --revalidate              Check each cache hit against the bucket, and refresh it if
                                  the object has changed. Needs --unitigs-cache; not with
                                  --offline
        --fetch-only              Fetch every accession into --unitigs-cache and stop; --ref is
                                  not needed. -o names the summary
                                  [default: <unitigs-cache>/fetch.summary.json]

    -h, --help                    Print this help
    -V, --version                 Print version

EXIT STATUS:
    0      success
    1      the run failed, or its output is empty and --allow-empty was not given
    2      the command line could not be understood
    3      every accession failed with an error
    4      the output was written, but at least one accession failed with an error
    127    a required program is missing or too old
";

/// Set by `disassembler walk`: the name to show in the help and in errors.
const PROG_ENV: &str = "DISASSEMBLER_PROG";

fn prog() -> String {
    std::env::var(PROG_ENV).ok().filter(|p| !p.is_empty()).unwrap_or_else(|| "logan-walker".into())
}

fn help_text(prog: &str) -> String {
    USAGE.replace("{prog}", prog)
}

/// The usage block of the help, which a usage error is shown under.
fn usage_block(help: &str) -> &str {
    let from = help.find("USAGE:\n").unwrap_or(0);
    let len = help[from..].find("\n\n").map_or(help.len() - from, |n| n + 1);
    &help[from..from + len]
}

/// What a failed run prints, and the code it exits with.
fn report(e: &error::Error) -> ExitCode {
    let prog = prog();
    if matches!(e, error::Error::Usage(_)) {
        eprintln!("{}", usage_block(&help_text(&prog)));
        eprintln!("{prog}: error: {e}");
        eprintln!("Run '{prog} --help' for the options.");
    } else {
        eprintln!("{prog}: error: {e}");
    }
    ExitCode::from(e.exit_code())
}

/// Whether an on-request output was asked for, and where.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
enum Want {
    #[default]
    No,
    /// The flag alone: a name derived from `-o`.
    Derived,
    Named(PathBuf),
}

impl Want {
    fn from(value: Option<String>) -> Want {
        value.map_or(Want::Derived, |v| Want::Named(PathBuf::from(v)))
    }
}

/// Set by `disassembler walk` when it resolved the accession list from a discovery output:
/// what it read, one path per line, `-` for standard input.
const ORIGIN_ENV: &str = "DISASSEMBLER_WALK_INPUT";

fn origin_paths(value: &str) -> Vec<PathBuf> {
    value.lines().filter(|l| !l.is_empty()).map(PathBuf::from).collect()
}

struct Args {
    accession: Option<String>,
    accession_list: Option<PathBuf>,
    /// What `accession_list` was resolved from, when the wrapper wrote it.
    resolved_from: Vec<PathBuf>,
    /// One or more reference FASTAs; more than one record in all is multi-anchor mode.
    query: Vec<PathBuf>,
    /// `-o`: the alignment, or the summary under `--fetch-only`.
    out: Option<PathBuf>,
    /// `--no-summary`: write no summary.
    no_summary: bool,
    /// `--no-merge`: `-o` holds the clean rows uncollapsed, for `disassembler merge`.
    no_merge: bool,
    per_accession: Want,
    accession_table: Want,
    flagged: Want,
    reconstructed: Want,
    alts: Want,
    bubbles: Want,
    snv_table: Want,
    vcf_dir: Option<PathBuf>,
    /// `--scratch-dir`: where the run's private scratch directory is made (see scratch.rs).
    scratch_base: Option<PathBuf>,
    /// Exit 0 on an empty alignment. Off by default: a shard that yields nothing is a failure
    /// a scheduler needs to see.
    allow_empty: bool,
    cfg: Config,
}

/// Every path a run writes, resolved once.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Outputs {
    msa: PathBuf,
    /// None under `--no-summary`.
    summary: Option<PathBuf>,
    partial: PathBuf,
    journal: PathBuf,
    per_accession: Option<PathBuf>,
    accession_table: Option<PathBuf>,
    flagged: Option<PathBuf>,
    reconstructed: Option<PathBuf>,
    alts: Option<PathBuf>,
    bubbles: Option<PathBuf>,
    snv_table: Option<PathBuf>,
    vcf_dir: Option<PathBuf>,
}

/// `out` with its final extension replaced: `x.fasta` gives `x.<word>.<ext>` beside it.
fn derived(out: &std::path::Path, word: &str, ext: &str) -> PathBuf {
    let stem = out.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    out.with_file_name(format!("{stem}.{word}.{ext}"))
}

/// The on-request outputs, in the order they are reported: kind, flag, derived word and
/// extension.
const OPTIONAL: [(&str, &str, &str, &str); 7] = [
    ("per_accession", "--per-accession", "accessions", "fasta"),
    ("accession_table", "--accession-table", "accessions", "tsv"),
    ("flagged", "--flagged", "flagged", "fasta"),
    ("reconstructed", "--reconstructed", "reconstructed", "fasta"),
    ("alts", "--alts", "alts", "fasta"),
    ("bubbles", "--bubbles", "bubbles", "json"),
    ("snv_table", "--snv-table", "snvs", "tsv"),
];

fn usage<T>(msg: impl Into<String>) -> error::Result<T> {
    Err(error::Error::Usage(msg.into()))
}

/// The file a path names, symlinks followed, whether or not it exists yet: `-o target` with
/// `--ref link`, where `link` points at `target`, is one file under two names.
fn real(p: &std::path::Path) -> PathBuf {
    if let Ok(c) = std::fs::canonicalize(p) {
        return c;
    }
    let abs = std::path::absolute(p).unwrap_or_else(|_| p.to_path_buf());
    match (abs.parent().and_then(|d| std::fs::canonicalize(d).ok()), abs.file_name()) {
        (Some(dir), Some(name)) => dir.join(name),
        _ => abs,
    }
}

/// What the run reads: the references, the list, and what the wrapper resolved the list from.
fn input_paths(args: &Args) -> impl Iterator<Item = &PathBuf> {
    args.query
        .iter()
        .chain(&args.accession_list)
        .chain(&args.resolved_from)
        .filter(|p| p.as_os_str() != "-")
}

/// Whether `path` is a file this run reads. Nothing that tidies up may remove one.
fn is_input(args: &Args, path: &std::path::Path) -> bool {
    let target = real(path);
    input_paths(args).any(|input| real(input) == target)
}

/// Refuse an output that would replace an input, or land in a directory read as input.
fn not_an_input(args: &Args, name: &str, path: &std::path::Path) -> error::Result<()> {
    let target = real(path);
    for input in input_paths(args) {
        if target == real(input) {
            return usage(format!("{name} would overwrite the input {}", input.display()));
        }
        if input.is_dir() && target.starts_with(real(input)) {
            return usage(format!(
                "{name} would be written into {}, which is read as input",
                input.display()
            ));
        }
    }
    Ok(())
}

/// How messages name the accession list when the wrapper resolved it.
fn origin_label(from: &[PathBuf]) -> Option<String> {
    let first = from.first()?;
    let name = if first.as_os_str() == "-" {
        "standard input".to_string()
    } else {
        first.display().to_string()
    };
    Some(match from.len() {
        1 => name,
        n => format!("{name} and {} more", n - 1),
    })
}

fn resolve_outputs(args: &Args) -> error::Result<Outputs> {
    let Some(out) = &args.out else {
        return usage(
            "-o <FILE> is required: it names the alignment, and the other outputs are named \
             after it",
        );
    };
    let raw = out.to_string_lossy();
    if raw == "-" || raw.ends_with('/') || out.is_dir() {
        return usage(format!(
            "-o {raw:?} must name a file. It is the alignment itself, not a directory: the \
             summary and any other output are written beside it"
        ));
    }
    if out.extension().is_none() && !args.no_summary {
        eprintln!(
            "[warn] -o {raw} has no extension. It names the alignment FASTA; the summary will \
             be {}",
            derived(out, "summary", "json").display()
        );
    }
    let pick = |want: &Want, word: &str, ext: &str| match want {
        Want::No => None,
        Want::Derived => Some(derived(out, word, ext)),
        Want::Named(p) => Some(p.clone()),
    };
    let o = Outputs {
        msa: out.clone(),
        summary: (!args.no_summary).then(|| derived(out, "summary", "json")),
        partial: derived(out, "partial", "fasta"),
        journal: derived(out, "journal", "jsonl"),
        per_accession: pick(&args.per_accession, "accessions", "fasta"),
        accession_table: pick(&args.accession_table, "accessions", "tsv"),
        flagged: pick(&args.flagged, "flagged", "fasta"),
        reconstructed: pick(&args.reconstructed, "reconstructed", "fasta"),
        alts: pick(&args.alts, "alts", "fasta"),
        bubbles: pick(&args.bubbles, "bubbles", "json"),
        snv_table: pick(&args.snv_table, "snvs", "tsv"),
        vcf_dir: args.vcf_dir.clone(),
    };
    // No two files on one path, and none over an input. The journal is among them: an
    // output at one of its names was removed with it when the run finished.
    let named: Vec<(&str, &PathBuf)> = [
        ("-o", Some(&o.msa)),
        ("the summary", o.summary.as_ref()),
        ("the progress journal", Some(&o.partial)),
        ("the progress journal", Some(&o.journal)),
        ("--per-accession", o.per_accession.as_ref()),
        ("--accession-table", o.accession_table.as_ref()),
        ("--flagged", o.flagged.as_ref()),
        ("--reconstructed", o.reconstructed.as_ref()),
        ("--alts", o.alts.as_ref()),
        ("--bubbles", o.bubbles.as_ref()),
        ("--snv-table", o.snv_table.as_ref()),
    ]
    .into_iter()
    .filter_map(|(n, p)| p.map(|p| (n, p)))
    .collect();
    for (i, (a, pa)) in named.iter().enumerate() {
        for (b, pb) in &named[i + 1..] {
            if real(pa) == real(pb) {
                return usage(format!("{a} and {b} would both be written to {}", pa.display()));
            }
        }
        not_an_input(args, a, pa)?;
    }
    Ok(o)
}

impl Outputs {
    /// `(kind, path)` of each on-request output, written or not.
    fn optional(&self) -> [(&'static str, Option<&PathBuf>); 7] {
        [
            ("per_accession", self.per_accession.as_ref()),
            ("accession_table", self.accession_table.as_ref()),
            ("flagged", self.flagged.as_ref()),
            ("reconstructed", self.reconstructed.as_ref()),
            ("alts", self.alts.as_ref()),
            ("bubbles", self.bubbles.as_ref()),
            ("snv_table", self.snv_table.as_ref()),
        ]
    }

    /// The kinds this run writes, for `run.outputs` in the summary.
    fn written(&self) -> Vec<&'static str> {
        let mut kinds = vec!["alignment"];
        kinds.extend(self.optional().iter().filter(|(_, p)| p.is_some()).map(|(k, _)| *k));
        if self.vcf_dir.is_some() {
            kinds.push("vcfs");
        }
        kinds
    }
}

/// A finite float in `[lo, hi]`, or a usage error naming the flag. A bare `parse()` accepts
/// `inf` and `NaN`, which then reach the summary as tokens no JSON parser reads.
fn finite_in(flag: &str, raw: &str, lo: f64, hi: f64) -> error::Result<f64> {
    let v: f64 = raw
        .parse()
        .map_err(|e| error::Error::Usage(format!("{flag}: {e}")))?;
    if !v.is_finite() {
        return Err(error::Error::Usage(format!(
            "{flag}: {raw:?} is not a finite number"
        )));
    }
    if v < lo || v > hi {
        let upper = if hi == f64::MAX { "".to_string() } else { format!(" and at most {hi}") };
        return Err(error::Error::Usage(format!(
            "{flag}: {v} is out of range (must be at least {lo}{upper})"
        )));
    }
    Ok(v)
}

/// The command line, one flag at a time. `--long=value` is split; a value is otherwise the
/// next token.
struct Cursor<'a> {
    argv: &'a [String],
    next: usize,
    flag: &'a str,
    inline: Option<&'a str>,
}

impl<'a> Cursor<'a> {
    fn advance(&mut self) -> Option<&'a str> {
        let token = self.argv.get(self.next)?.as_str();
        self.next += 1;
        (self.flag, self.inline) = match token.split_once('=') {
            Some((flag, value)) if flag.starts_with("--") => (flag, Some(value)),
            _ => (token, None),
        };
        Some(self.flag)
    }

    fn value(&mut self) -> error::Result<String> {
        if let Some(v) = self.inline.take() {
            return Ok(v.to_string());
        }
        let v = self.argv.get(self.next).ok_or_else(|| {
            error::Error::Usage(format!("{} needs a value", self.flag))
        })?;
        self.next += 1;
        Ok(v.clone())
    }

    /// A value that may be left out: the next token, unless that is another flag. A path
    /// that begins with `-` has to be given as `--flag=path`.
    fn optional(&mut self) -> Option<String> {
        if let Some(v) = self.inline.take() {
            return Some(v.to_string());
        }
        match self.argv.get(self.next) {
            Some(v) if !v.starts_with('-') => {
                self.next += 1;
                Some(v.clone())
            }
            _ => None,
        }
    }

    fn switch(&mut self) -> error::Result<()> {
        match self.inline.take() {
            Some(v) => usage(format!("{} takes no value, got {v:?}", self.flag)),
            None => Ok(()),
        }
    }

    fn parsed<T: std::str::FromStr>(&mut self) -> error::Result<T>
    where
        T::Err: std::fmt::Display,
    {
        let flag = self.flag;
        self.value()?.parse().map_err(|e| error::Error::Usage(format!("{flag}: {e}")))
    }
}

/// What replaced a flag that 0.1.x took.
fn removed_flag(flag: &str) -> Option<&'static str> {
    Some(match flag {
        "-f" | "--out-fasta" => {
            "-o <FILE> now names the alignment; --reconstructed writes the haplotypes as \
             reconstructed"
        }
        "--out-dir" => "-o <FILE> names the alignment, and other outputs are named after it",
        "--emit-alts" => "use --alts",
        "--no-emit-alts" => "alternatives are written only with --alts",
        "--emit-vcf" => "use --vcf-dir <DIR>",
        "--no-emit-vcf" => "VCFs are written only with --vcf-dir",
        "--emit-snv-table" => "use --snv-table",
        "--no-emit-snv-table" => "the SNV table is written only with --snv-table",
        "--summary-seqs" | "--no-summary-seqs" => {
            "the summary holds nothing per accession; use --reconstructed for sequences and \
             --accession-table for the rest"
        }
        _ => return None,
    })
}

fn parse_args(argv: &[String]) -> error::Result<Args> {
    if argv.is_empty() {
        return usage(
            "the following arguments are required: -r/--ref, -i/--input or -a/--accession, \
             -o/--output",
        );
    }
    let mut args = Args {
        accession: None,
        accession_list: None,
        resolved_from: Vec::new(),
        query: Vec::new(),
        out: None,
        no_summary: false,
        no_merge: false,
        per_accession: Want::No,
        accession_table: Want::No,
        flagged: Want::No,
        reconstructed: Want::No,
        alts: Want::No,
        bubbles: Want::No,
        snv_table: Want::No,
        vcf_dir: None,
        scratch_base: None,
        allow_empty: false,
        cfg: Config::default(),
    };
    let mut fetch_workers_given = false;
    let mut c = Cursor { argv, next: 0, flag: "", inline: None };
    while let Some(flag) = c.advance() {
        match flag {
            "-a" | "--accession" => args.accession = Some(c.value()?),
            "--input" | "-i" | "-l" | "--accession-list" => {
                args.accession_list = Some(PathBuf::from(c.value()?))
            }
            "--ref" | "-r" | "-q" | "--query" => args.query.push(PathBuf::from(c.value()?)),
            "--grid-ref" => args.cfg.grid_ref = Some(c.value()?),
            "-o" | "--output" => args.out = Some(PathBuf::from(c.value()?)),
            "--no-summary" => {
                c.switch()?;
                args.no_summary = true;
            }
            "--no-merge" => {
                c.switch()?;
                args.no_merge = true;
            }
            "--per-accession" => args.per_accession = Want::from(c.optional()),
            "--accession-table" => args.accession_table = Want::from(c.optional()),
            "--flagged" => args.flagged = Want::from(c.optional()),
            "--reconstructed" => args.reconstructed = Want::from(c.optional()),
            "--alts" => args.alts = Want::from(c.optional()),
            "--bubbles" => args.bubbles = Want::from(c.optional()),
            "--snv-table" => args.snv_table = Want::from(c.optional()),
            "--vcf-dir" => args.vcf_dir = Some(PathBuf::from(c.value()?)),
            "--align-aa" => {
                c.switch()?;
                args.cfg.align_aa = true;
            }
            "--genetic-code" => args.cfg.genetic_code = c.parsed()?,
            "--non-coding" => {
                c.switch()?;
                args.cfg.non_coding = true;
            }
            "--max-internal-stops" => args.cfg.max_internal_stops = c.parsed()?,
            "--allow-frameshifts" => {
                c.switch()?;
                args.cfg.allow_frameshifts = true;
            }
            "--require-full-length" => {
                c.switch()?;
                args.cfg.require_full_length = true;
            }
            "-k" | "--k" => args.cfg.k = c.parsed()?,
            "--hops" => args.cfg.hops = c.parsed()?,
            "--prune-min-abund" => {
                args.cfg.prune_min_abund = finite_in(flag, &c.value()?, 0.0, f64::MAX)? as f32;
            }
            "--min-abund" => {
                args.cfg.min_abund = finite_in(flag, &c.value()?, 0.0, f64::MAX)? as f32;
            }
            "--min-vaf" => args.cfg.min_vaf = finite_in(flag, &c.value()?, 0.0, 1.0)?,
            "--min-cov" => args.cfg.min_cov = finite_in(flag, &c.value()?, 0.0, 1.0)?,
            "--primary-tie-eps" => {
                args.cfg.primary_tie_eps = finite_in(flag, &c.value()?, 0.0, 1.0)?;
            }
            "--primary-metric" => {
                let raw = c.value()?;
                args.cfg.primary_metric = PrimaryMetric::parse(&raw).ok_or_else(|| {
                    error::Error::Usage(format!(
                        "--primary-metric: expected matched | cov | pident | cov_x_pident, got {raw:?}"
                    ))
                })?;
            }
            "--min-shared-kmers" => args.cfg.min_shared_kmers = c.parsed()?,
            "--spool-dir" => args.cfg.spool_dir = Some(PathBuf::from(c.value()?)),
            "--max-subgraph-nodes" => args.cfg.max_subgraph_nodes = c.parsed()?,
            "--max-size-mb" => {
                let mb: u64 = c.parsed()?;
                // Saturate rather than wrap: an absurd value means "no cap", not a tiny one.
                args.cfg.max_compressed_bytes = mb.saturating_mul(1024 * 1024);
            }
            "-t" | "--threads" => args.cfg.graphaligner_threads = at_least_one("--threads", &c.value()?)?,
            "-w" | "--workers" => args.cfg.compute_workers = at_least_one("--workers", &c.value()?)?,
            "--fetch-workers" => {
                args.cfg.fetch_workers = at_least_one(flag, &c.value()?)?;
                fetch_workers_given = true;
            }
            "--fetch-attempts" => {
                args.cfg.fetch_attempts = at_least_one(flag, &c.value()?)?
                    .try_into()
                    .map_err(|_| error::Error::Usage("--fetch-attempts: too large".to_string()))?;
            }
            "--fetch-timeout" => args.cfg.fetch_timeout_secs = at_least_one(flag, &c.value()?)? as u64,
            "--scratch-dir" => args.scratch_base = Some(PathBuf::from(c.value()?)),
            "--graphaligner" => args.cfg.graphaligner_bin = c.value()?,
            // 0 is meaningful (wait forever), so a plain parse, not `at_least_one`.
            "--graphaligner-timeout" => args.cfg.graphaligner_timeout_secs = c.parsed()?,
            "--alt-max-detour" => args.cfg.alt_max_detour = c.parsed()?,
            // Both spellings of each switch are accepted; the help lists the useful one.
            "--prefer-majority" | "--no-prefer-majority" => {
                c.switch()?;
                args.cfg.prefer_majority = flag == "--prefer-majority";
            }
            "--indel-alts" | "--no-indel-alts" => {
                c.switch()?;
                args.cfg.allow_indel_alts = flag == "--indel-alts";
            }
            "--allow-frameshift-alts" => {
                c.switch()?;
                args.cfg.allow_frameshift_alts = true;
            }
            "--max-alt-indel" => args.cfg.max_alt_indel = c.parsed()?,
            "--allow-empty" => {
                c.switch()?;
                args.allow_empty = true;
            }
            "--unitigs-cache" => args.cfg.unitigs_cache = Some(PathBuf::from(c.value()?)),
            "--offline" => {
                c.switch()?;
                args.cfg.offline = true;
            }
            "--revalidate" => {
                c.switch()?;
                args.cfg.revalidate = true;
            }
            "--fetch-only" => {
                c.switch()?;
                args.cfg.fetch_only = true;
            }
            "--max-alts" => {
                let raw = c.value()?;
                args.cfg.max_alts = raw.parse().map_err(|_| {
                    error::Error::Usage(format!("--max-alts needs a number, got {raw:?}"))
                })?;
            }
            "--rescue-minority" | "--no-rescue-minority" => {
                c.switch()?;
                args.cfg.rescue_minority = flag == "--rescue-minority";
            }
            "--min-abund-frac" | "--prune-frac" => {
                let raw = c.value()?;
                let v: f64 = raw.parse().map_err(|_| {
                    error::Error::Usage(format!("{flag} needs a number, got {raw:?}"))
                })?;
                if !(0.0..1.0).contains(&v) {
                    return usage(format!("{flag} must be in [0.0, 1.0), got {v}"));
                }
                if flag == "--prune-frac" {
                    args.cfg.prune_frac = v;
                } else {
                    args.cfg.min_abund_frac = v;
                }
            }
            other => {
                return match removed_flag(other) {
                    Some(instead) => usage(format!("{other} was removed in 0.2.0: {instead}")),
                    None => usage(format!("unknown flag {other}")),
                }
            }
        }
    }
    // A job given two slots by its scheduler says `-w 2`, and must not open eight downloads.
    // Above eight the bucket's bandwidth is the limit, so more fetchers buy nothing.
    if !fetch_workers_given {
        args.cfg.fetch_workers = args.cfg.compute_workers.min(config::DEFAULT_FETCH_WORKERS);
    }
    Ok(args)
}

/// A count that must be at least 1. Zero compute workers left nothing to drain the fetch
/// queue, so `-w 0` hung on six accessions and silently dropped three.
fn at_least_one(flag: &str, raw: &str) -> error::Result<usize> {
    match raw.parse::<usize>() {
        Ok(0) => Err(error::Error::Usage(format!("{flag} must be at least 1, got 0"))),
        Ok(n) => Ok(n),
        Err(e) => Err(error::Error::Usage(format!("{flag}: {e}"))),
    }
}

/// End quietly when stdout is closed, as other Unix tools do. Rust ignores SIGPIPE, so a
/// write to a closed pipe (`logan-walker ... | head -1`) returns EPIPE, and `println!`
/// panics on it.
#[cfg(unix)]
fn default_sigpipe() {
    // SAFETY: called once at startup, before any thread is spawned.
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }
}

/// Stop glibc's dynamic mmap threshold from turning freed graph arrays into resident slack.
///
/// The parser's five CSR arrays grow by doubling (`stages::parse::build`). glibc services a
/// large allocation with `mmap` only while the request is above its mmap threshold, and that
/// threshold is *dynamic*: each time an mmapped block is freed, glibc raises it towards 32 MiB
/// on the theory that the next allocation of that size should come from the heap instead. One
/// accession per run therefore behaves nothing like twenty. From the second accession on, the
/// arrays grow inside the heap arenas, freed chunks are not returned to the OS, and the steady
/// state measured about 3.17x the compressed size rather than the 1.7x
/// `GRAPH_PEAK_PER_COMPRESSED_BYTE` was calibrated at, which was measured one accession per
/// run.
///
/// Pinning the threshold at 1 MiB makes every array above it an `mmap`/`munmap` pair, so the
/// memory goes back to the OS when the graph is dropped. Measured over 20 cached 34 MB
/// accessions at `-w 1 --fetch-workers 8`: peak RSS 386.5 -> 340.3 MiB, no output change.
///
/// glibc only. musl has no dynamic threshold and no `mallopt` tunable worth setting here, and
/// on other platforms this is a no-op.
///
/// **Deliberately not unit-tested.** glibc exposes no getter for the threshold, and the only
/// observable effect is peak RSS over a multi-accession run, which is not a thing to assert in
/// a unit test. Removing this call changes no output and fails nothing; the evidence is the
/// measurement above, and this comment is here so that a future reader finds the gap stated
/// rather than assumes the guard is covered.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn pin_mmap_threshold() {
    // Safe: `mallopt` takes two ints and touches no memory we own. A failure is not actionable
    // (the allocator keeps its default behaviour), so the return value is deliberately ignored.
    unsafe {
        libc::mallopt(libc::M_MMAP_THRESHOLD, 1 << 20);
    }
}

#[cfg(not(all(target_os = "linux", target_env = "gnu")))]
fn pin_mmap_threshold() {}

fn main() -> ExitCode {
    #[cfg(unix)]
    default_sigpipe();
    pin_mmap_threshold();
    let argv: Vec<String> = std::env::args().skip(1).collect();

    if argv.iter().any(|a| a == "-h" || a == "--help") {
        print!("{}", help_text(&prog()));
        return ExitCode::SUCCESS;
    }
    if argv.iter().any(|a| a == "-V" || a == "--version") {
        crate::outln!("logan-walker {}", env!("CARGO_PKG_VERSION"));
        return ExitCode::SUCCESS;
    }

    let args = match parse_args(&argv) {
        Ok(mut a) => {
            if let Ok(v) = std::env::var(ORIGIN_ENV) {
                a.resolved_from = origin_paths(&v);
            }
            a
        }
        Err(e) => return report(&e),
    };

    let mut args = args;
    let mut known = Known::default();
    let (started, clock) = (std::time::SystemTime::now(), std::time::Instant::now());
    match real_main(&mut args, &mut known) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            write_failed_summary(&args, &known, &e, started, clock.elapsed().as_secs_f64());
            report(&e)
        }
    }
}

/// What a run has established so far, for the summary of one that stops before it writes
/// its own.
#[derive(Default)]
struct Known {
    /// Where the summary goes. `None` until the outputs are resolved, and under --no-summary.
    summary: Option<PathBuf>,
    queries: Option<Vec<types::Query>>,
    grid: Option<grid::GridRef>,
    n_requested: usize,
    /// The run reached its own summary, whether or not the write worked.
    written: bool,
}

/// A run that failed before the pipeline's summary: the summary of an earlier run at the
/// same `-o` would otherwise go on describing an alignment this run did not write. A usage
/// error touches nothing, as in every tool.
fn write_failed_summary(args: &Args, known: &Known, e: &error::Error, started: std::time::SystemTime, wall: f64) {
    let Some(path) = &known.summary else { return };
    if known.written || matches!(e, error::Error::Usage(_)) {
        return;
    }
    let empty = pipeline::Summary { total: 0, success: 0, results: Vec::new() };
    let run = io::output::RunInfo {
        graphaligner: None,
        cfg: &args.cfg,
        queries: known.queries.as_deref().unwrap_or(&[]),
        grid: known.grid.as_ref(),
        clean: io::output::CleanStats::empty(),
        merge: !args.no_merge,
        outputs: Vec::new(),
        started,
        wall_seconds: wall,
        n_requested: known.n_requested,
        n_ok: 0,
        exit_code: e.exit_code(),
        error: Some(e.to_string()),
    };
    if let Err(w) = io::output::write_summary(&empty, &run, path) {
        eprintln!("[warn] the summary of this failed run could not be written to {}: {w}", path.display());
    }
}

/// A line each for the prune outcomes and the provisional results, so a large run's log
/// says how often each happened.
fn decision_lines(results: &[types::AccessionResult], guard: f64) -> Vec<String> {
    use types::PruneResult as P;
    let mut lines = Vec::new();
    let parts: Vec<String> = [
        (P::Applied, "applied"),
        (P::RefusedShorterSpan, "refused (realignment spans less of the reference)"),
        (P::RefusedNoHaplotype, "refused (realignment gave no haplotype)"),
        (P::NothingToRemove, "nothing to remove"),
        (P::WouldEmpty, "skipped (would have removed every unitig)"),
    ]
    .into_iter()
    .filter_map(|(want, label)| {
        let n = results.iter().filter(|r| r.prune.as_ref().map(|p| p.result) == Some(want)).count();
        (n > 0).then(|| format!("{n} {label}"))
    })
    .collect();
    if !parts.is_empty() {
        lines.push(format!("[logan-walker] prune: {}", parts.join(", ")));
    }
    let provisional = results.iter().filter(|r| r.provisional).count();
    if provisional > 0 {
        lines.push(format!(
            "[logan-walker] {provisional} of {} results provisional: neighbourhood above {:.1} \
             unitigs per reference base",
            results.len(),
            guard
        ));
    }
    lines
}

/// Say so when the `-q` pool is not one gene.
///
/// Multi-anchor mode ranks every reference against every other and keeps one primary per
/// accession. That is what it is for across strains of a gene; across *different* genes it
/// answers a different question than the user asked, because an accession carrying both comes
/// back with whichever scored higher, exit 0, and the other appears only as an unselected
/// candidate in `summary.json`. The shipped master target file is 25 genes, so this is
/// reachable by following the README.
///
/// A warning and not a refusal: a deliberately divergent panel also splits, and the walker
/// cannot know which the user meant. Returns the line to print, or `None` when the pool is one
/// group, so a test can read it without running the binary.
fn mixed_gene_warning(cfg: &config::Config, queries: &[types::Query]) -> Option<String> {
    let seqs: Vec<&[u8]> = queries.iter().map(|q| q.seq.as_slice()).collect();
    let groups = stages::anchor::reference_groups(cfg.k, &seqs, stages::anchor::GROUP_MIN_SHARE);
    if groups.len() < 2 {
        return None;
    }
    // Named by the first record of each group, which is enough to recognise the gene, with
    // the rest of the group as a count: a 25-gene panel must stay one readable line.
    const SHOWN: usize = 6;
    let names: Vec<String> = groups
        .iter()
        .take(SHOWN)
        .map(|g| match g.len() {
            1 => format!("[{}]", queries[g[0]].record_id),
            n => format!("[{} +{}]", queries[g[0]].record_id, n - 1),
        })
        .collect();
    let more = if groups.len() > SHOWN {
        format!(" and {} more", groups.len() - SHOWN)
    } else {
        String::new()
    };
    Some(format!(
        "[warn] multi-anchor: the {} references fall into {} groups sharing under {:.0}% of \
         their {}-mers ({}{}); one primary is kept per accession, so an accession carrying \
         more than one of these genes reports only the winner; the accession table lists \
         the others as candidates",
        queries.len(),
        groups.len(),
        stages::anchor::GROUP_MIN_SHARE * 100.0,
        cfg.k,
        names.join(" "),
        more
    ))
}

/// Whether a finished run counts as a success, by what reached the alignment.
///
/// One row is enough: a bad accession must not sink a 10,000-accession shard. With none the
/// run fails, unless `allow_empty` and nothing errored. Any error is a failure of the run,
/// even beside rows: 3 when every accession errored, 4 when some did and rows were written.
fn check_run(results: &[types::AccessionResult], rows: usize, allow_empty: bool) -> error::Result<()> {
    let total = results.len();
    let errors = results.iter().filter(|r| r.outcome == types::Outcome::Failed).count();
    if total == 0 {
        // An empty list: the alignment is empty for want of anything to walk.
        return if allow_empty { Ok(()) } else { Err(error::Error::EmptyCohort) };
    }
    if errors == total {
        return Err(error::Error::AllErrored { total });
    }
    if errors > 0 {
        return Err(if rows > 0 {
            error::Error::SomeErrored { total, success: rows, errors }
        } else {
            error::Error::NothingReconstructed { total, errors }
        });
    }
    if rows > 0 || allow_empty {
        return Ok(());
    }
    Err(error::Error::NothingReconstructed { total, errors })
}

/// The exit code a summary states: a write that failed decides it, as it decides the run's.
fn failed_write_or(first_err: &Option<error::Error>, verdict: &error::Result<()>) -> u8 {
    match (first_err, verdict) {
        (Some(e), _) | (None, Err(e)) => e.exit_code(),
        (None, Ok(())) => 0,
    }
}

/// `--fetch-only` succeeds when every accession is in the cache. `allow_empty` accepts the
/// ones Logan has no data for or that are over the size cap, never an error.
fn check_fetch(ok: usize, negatives: usize, errors: usize, allow_empty: bool) -> error::Result<()> {
    let total = ok + negatives + errors;
    if errors > 0 && errors == total {
        return Err(error::Error::AllErrored { total });
    }
    if errors > 0 || (negatives > 0 && !allow_empty) {
        return Err(error::Error::FetchIncomplete { total, errors, negatives });
    }
    Ok(())
}

/// Where `--fetch-only` writes: `(summary, accession table)`. `-o` names the summary; without
/// it the summary goes beside the objects it describes.
fn fetch_outputs(args: &Args) -> error::Result<(PathBuf, Option<PathBuf>)> {
    for (want, flag) in [
        (&args.per_accession, "--per-accession"),
        (&args.flagged, "--flagged"),
        (&args.reconstructed, "--reconstructed"),
        (&args.alts, "--alts"),
        (&args.bubbles, "--bubbles"),
        (&args.snv_table, "--snv-table"),
    ] {
        if *want != Want::No {
            return usage(format!("{flag} has nothing to write under --fetch-only"));
        }
    }
    if args.vcf_dir.is_some() {
        return usage("--vcf-dir has nothing to write under --fetch-only");
    }
    if args.no_merge {
        return usage("--no-merge has no alignment to leave uncollapsed under --fetch-only");
    }
    if args.no_summary && args.out.is_some() {
        return usage(
            "under --fetch-only -o names the summary, and --no-summary asks for none; name \
             the table with --accession-table <FILE>",
        );
    }
    let cache = args.cfg.unitigs_cache.as_ref().expect("checked by the caller");
    let summary = match &args.out {
        Some(p) if p.is_dir() || p.to_string_lossy().ends_with('/') => {
            return usage(format!("-o {:?} must name a file: under --fetch-only, the summary", p))
        }
        Some(p) => p.clone(),
        None => cache.join("fetch.summary.json"),
    };
    let table = match &args.accession_table {
        Want::No => None,
        Want::Named(p) => Some(p.clone()),
        Want::Derived => {
            let name = summary.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            Some(match name.strip_suffix(".summary.json") {
                Some(stem) => summary.with_file_name(format!("{stem}.accessions.tsv")),
                None => derived(&summary, "accessions", "tsv"),
            })
        }
    };
    not_an_input(args, "-o", &summary)?;
    if let Some(t) = &table {
        not_an_input(args, "--accession-table", t)?;
        if real(t) == real(&summary) {
            return usage(format!(
                "the summary and --accession-table would both be written to {}",
                t.display()
            ));
        }
    }
    Ok((summary, table))
}

fn real_main(args: &mut Args, known: &mut Known) -> error::Result<()> {
    // ---- validate offline / cache flag combinations -----------------------
    if args.cfg.offline && args.cfg.unitigs_cache.is_none() {
        return usage("--offline requires --unitigs-cache <DIR>");
    }
    if args.cfg.fetch_only && args.cfg.unitigs_cache.is_none() {
        return usage("--fetch-only requires --unitigs-cache <DIR>");
    }
    if args.cfg.revalidate && args.cfg.unitigs_cache.is_none() {
        return usage(
            "--revalidate requires --unitigs-cache <DIR>: there is nothing to revalidate \
             without a cache",
        );
    }
    // Refused rather than ignored: --offline forbids the network --revalidate needs.
    if args.cfg.revalidate && args.cfg.offline {
        return usage(
            "--revalidate and --offline are mutually exclusive: revalidating means asking \
             the bucket, which --offline forbids",
        );
    }

    // Where everything goes, before anything is read.
    let fetch_paths = if args.cfg.fetch_only { Some(fetch_outputs(args)?) } else { None };
    let outputs = if args.cfg.fetch_only { None } else { Some(resolve_outputs(args)?) };
    if !args.no_summary {
        known.summary = match (&fetch_paths, &outputs) {
            (Some((summary, _)), _) => Some(summary.clone()),
            (None, Some(o)) => o.summary.clone(),
            (None, None) => None,
        };
    }
    if let Some(o) = &outputs {
        args.cfg.keep_alts = o.alts.is_some();
        args.cfg.keep_bubbles = o.bubbles.is_some();
    }

    // ---- INTO the pipeline ------------------------------------------------
    // --fetch-only needs no reference: the compute stages never run. Each reference file is
    // read once, because it may be a pipe.
    let queries: Option<Vec<crate::types::Query>> = if args.cfg.fetch_only {
        None
    } else {
        if args.query.is_empty() {
            return usage("--ref is required");
        }
        Some(if args.query.len() == 1 {
            let path = args.query[0].clone();
            let bytes = io::input::read_input(&path, "query")?;
            let first = io::input::read_query_from(&path, &bytes)?;
            if first.n_records > 1 {
                io::input::read_query_set_from(&[(path, bytes)])?
            } else {
                vec![first]
            }
        } else {
            io::input::read_query_set(&args.query)?
        })
    };

    // Held in `known`, so a run that fails from here on can still say what it was given.
    known.queries = queries;
    let queries = known.queries.as_deref();

    // The grid, and with it the reference checks, before anything is fetched.
    let grid = match queries {
        None => None,
        Some(q) => {
            let g = grid::build_grid(q, args.cfg.grid_ref.as_deref(), args.cfg.genetic_code, args.cfg.non_coding)?;
            if args.cfg.align_aa && !g.is_cds {
                return usage(format!(
                    "--align-aa needs a coding grid reference, and {} is not one",
                    g.id
                ));
            }
            // The id is CHROM and `##contig=<ID=...>` in every VCF.
            if args.vcf_dir.is_some() && !io::output::valid_contig_id(&g.id) {
                return Err(error::Error::Input(format!(
                    "the grid reference id {:?} cannot be a VCF contig name. Rename the record: \
                     letters, digits and !#$%&+./:;?@^_|~- are allowed, and * = after the first \
                     character.",
                    g.id
                )));
            }
            Some(g)
        }
    };

    known.grid = grid;
    let grid = known.grid.as_ref();

    // `n_listed` is what was asked for, before duplicates were dropped.
    let (accessions, n_listed) = match (&args.accession, &args.accession_list) {
        (Some(_), Some(_)) => return usage("give --accession or --input, not both"),
        (Some(a), None) => {
            let acc = io::input::validate_accession(a, "--accession")
                .map_err(error::Error::on_the_command_line)?;
            if acc != *a {
                eprintln!(
                    "[warn] --accession {a:?} read as {acc:?}: Logan's bucket is \
                     case-sensitive, and the outputs use the uppercase form"
                );
            }
            (vec![acc], 1)
        }
        (None, Some(p)) => io::input::read_accession_list_counted(
            p,
            origin_label(&args.resolved_from).as_deref(),
        )?,
        (None, None) => return usage("provide --accession or --input"),
    };

    // ---- the pipeline -----------------------------------------------------
    // Adjacency spills next to the cache when there is one, because that is a directory the
    // user has already chosen and sized for this run's data. Otherwise the system temp
    // directory. Never the scratch directory, which is a tmpfs by default.
    if args.cfg.spool_dir.is_none() {
        args.cfg.spool_dir = Some(
            args.cfg
                .unitigs_cache
                .clone()
                .unwrap_or_else(std::env::temp_dir),
        );
    }
    if let Some(d) = &args.cfg.spool_dir {
        if d.starts_with("/dev/shm") {
            eprintln!(
                "[warn] --spool-dir {} is a tmpfs, so spilled adjacency stays in RAM and the \
                 memory bound below does not hold",
                d.display()
            );
        }
    }

    // State the memory bound up front: a number that moves with -w, --fetch-workers and
    // --max-size-mb is worth printing rather than documenting.
    let gb = |b: u64| b as f64 / (1024.0 * 1024.0 * 1024.0);
    // What the pipeline will actually process: `n_listed` counts the list before duplicates
    // were dropped, and a duplicate never becomes a second in-flight buffer.
    let n = accessions.len();
    let buffers = args.cfg.peak_compressed_buffers_for(n);
    let graphs = args.cfg.peak_graphs_for(n);
    // Where the slots come from. Under --fetch-only there is no queue and no compute pool, so
    // saying "queued + fetching + parsing" there would name two things that cannot happen.
    let shape = if args.cfg.fetch_only {
        format!("{} fetching", args.cfg.fetch_workers)
    } else {
        format!(
            "{} queued + {} fetching + {} parsing",
            args.cfg.channel_capacity, args.cfg.fetch_workers, args.cfg.compute_workers
        )
    };
    // A short list cannot fill the pipeline, and quoting the pipeline's ceiling at a
    // one-accession run overstates it by the worker count. Compared against this mode's own
    // ceiling: under --fetch-only there are no graphs at all, which is the mode, not the list.
    let plural = |k: usize| if k == 1 { "" } else { "s" };
    let capped = if buffers < args.cfg.peak_compressed_buffers()
        || graphs < args.cfg.peak_graphs_for(usize::MAX)
    {
        format!(", capped by {n} accession{}", plural(n))
    } else {
        String::new()
    };
    let graph_clause = if args.cfg.fetch_only {
        // Saying "0 parsed graphs at up to 1.7x = 0.0 GB" invites the reader to wonder what
        // would make it non-zero. Nothing would: --fetch-only never builds one.
        ", and no parsed graphs, because --fetch-only does not parse".to_string()
    } else if args.cfg.graph_bound_is_set_by_the_gene() {
        // The graph term stopped scaling with the file when adjacency began spooling, but
        // this line went on quoting --max-size-mb x 1.7 and leaving the next line to correct
        // it by a factor of fifty. It now states the bound that applies and that the parser
        // enforces; the next line says what makes it true.
        format!(
            ", plus {graphs} parsed graph{} bounded by --max-subgraph-nodes {} at {:.2} GB \
             each = {:.2} GB",
            plural(graphs),
            args.cfg.max_subgraph_nodes,
            gb(args.cfg.max_graph_bytes_per_accession()),
            gb(args.cfg.max_graph_resident_bytes_for(n)),
        )
    } else {
        format!(
            ", plus {graphs} parsed graph{} at up to {:.1}x their compressed size = {:.1} GB",
            plural(graphs),
            config::GRAPH_PEAK_PER_COMPRESSED_BYTE,
            gb(args.cfg.max_graph_resident_bytes_for(n)),
        )
    };
    // The compressed term is usually nothing: a download is written to disk as it arrives,
    // so an in-flight accession costs one copy buffer rather than its own size and
    // `--max-size-mb` does not appear in the memory bound. Stated in the units it actually
    // has, because "0.00 GB" invites the reader to wonder what is hidden.
    let mib = |b: u64| b as f64 / (1024.0 * 1024.0);
    let buffer_clause = if args.cfg.downloads_stream_to_disk() {
        format!(
            "{buffers} in-flight accession{} ({shape}{capped}) x a {} KiB stream buffer = \
             {:.1} MiB, because compressed objects go to disk as they arrive",
            plural(buffers),
            config::DOWNLOAD_BUFFER_BYTES / 1024,
            mib(args.cfg.max_compressed_resident_bytes_for(n)),
        )
    } else {
        format!(
            "{buffers} compressed buffer{} ({shape}{capped}) x {} MB cap = {:.1} GB",
            plural(buffers),
            args.cfg.max_compressed_bytes / (1024 * 1024),
            gb(args.cfg.max_compressed_resident_bytes_for(n)),
        )
    };
    // Two decimals, because the number this prints is routinely under 1 GB: at the defaults
    // it is 1.24, and one decimal made the total read 0.1 next to a graph term of 0.16,
    // which looks like an arithmetic error rather than a rounding one.
    eprintln!(
        "[logan-walker] memory bound: {buffer_clause}{graph_clause}; {:.2} GB worst case. \
         Excludes GraphAligner, the scratch GFA and the output buffers.",
        gb(args.cfg.max_resident_bytes_for(n)),
    );
    // What makes the bound above a bound rather than a calibration, and what happens when
    // the thing that makes it one is unavailable.
    if args.cfg.graph_bound_is_set_by_the_gene() && !args.cfg.fetch_only {
        eprintln!(
            "[logan-walker] that bound does not mention --max-size-mb, because nothing in the \
             walk scales with accession size: adjacency spools to {} and the neighbourhood is \
             capped. An accession whose adjacency cannot spill there is refused as too_large \
             rather than parsed in RAM.",
            args.cfg.spool_dir.as_ref().map(|d| d.display().to_string()).unwrap_or_default(),
        );
    }

    // Disk, which neither line above covers and which spooling made load-bearing: the memory
    // win of stage 3 was paid for in bytes that now land on a filesystem nobody was asked to
    // size. Two consumers, named separately rather than summed, because they do not share a
    // shape. The spool is transient, dies with its accession and scales with `-w`; the cache
    // is persistent, outlives the run and scales with the accession count. At a 28 GB cap the
    // spool term is 15 GB at `-w 1` and 120 GB at `-w 8`, while the cache term for 50
    // accessions is 1.4 TB at either. Summing them would suggest that lowering `-w` helps
    // with the larger of the two, and it does not.
    let spool_bytes = args.cfg.max_spool_bytes_for(n);
    let cache_bytes = args.cfg.max_cache_bytes_for(n);
    // The bytes streaming moved off the heap. With a cache they land in it and are counted
    // there; without one they are unlinked files under --spool-dir, one per in-flight
    // accession, which is exactly the term that used to be in the memory line above.
    let download_bytes = args.cfg.max_download_bytes_for(n);
    if spool_bytes > 0 || download_bytes > 0 || cache_bytes.is_some() {
        let mut terms: Vec<String> = Vec::new();
        // Distinct directories, in the order they are named. The spool defaults to the cache,
        // so the common case has one filesystem and should report its free space once.
        let mut dirs: Vec<&std::path::Path> = Vec::new();
        if let (true, Some(d)) = (download_bytes > 0, &args.cfg.spool_dir) {
            terms.push(format!(
                "{buffers} downloaded object{} x {} MB cap = {:.2} GB transient in {}",
                plural(buffers),
                args.cfg.max_compressed_bytes / (1024 * 1024),
                gb(download_bytes),
                d.display(),
            ));
            dirs.push(d.as_path());
        }
        if let (true, Some(d)) = (spool_bytes > 0, &args.cfg.spool_dir) {
            terms.push(format!(
                "{graphs} spool{} x {:.2} GB = {:.2} GB transient in {}",
                plural(graphs),
                gb(args.cfg.max_spool_bytes_per_accession()),
                gb(spool_bytes),
                d.display(),
            ));
            if !dirs.contains(&d.as_path()) {
                dirs.push(d.as_path());
            }
        }
        if let (Some(b), Some(d)) = (cache_bytes, &args.cfg.unitigs_cache) {
            terms.push(format!(
                "{n} accession{} x {} MB = {:.2} GB persistent in {}",
                plural(n),
                args.cfg.max_compressed_bytes / (1024 * 1024),
                gb(b),
                d.display(),
            ));
            if !dirs.contains(&d.as_path()) {
                dirs.push(d.as_path());
            }
        }
        // A filesystem that will not answer is left out rather than reported as zero, the
        // same way the fetch gate disables itself on one.
        let free: Vec<String> = dirs
            .iter()
            .filter_map(|d| {
                types::available_bytes(d).map(|a| format!("{:.1} GB free in {}", gb(a), d.display()))
            })
            .collect();
        let free_clause =
            if free.is_empty() { String::new() } else { format!("; {} now", free.join(", ")) };
        // Only name the axis of a term that is actually printed. `--fetch-only` has no spool
        // and an `--offline` run has no cache, and telling either of them what `-w` does to a
        // number it is not being shown is how a reader learns to stop reading these lines.
        let axes = match (spool_bytes > 0 || download_bytes > 0, cache_bytes.is_some()) {
            (true, true) => {
                " The transient terms move with the worker counts, the cache term with the \
                 list length."
            }
            (true, false) => " The transient terms move with the worker counts.",
            _ => " The cache term moves with the list length, not with the worker counts.",
        };
        eprintln!(
            "[logan-walker] disk bound: {}{free_clause}. Worst case, every accession at the \
             cap.{axes}",
            terms.join("; "),
        );
    }

    // The run's own clock, for `run.started` and `run.wall_seconds` in the summary.
    let started = std::time::SystemTime::now();
    let run_clock = std::time::Instant::now();
    let n_requested = n_listed;
    known.n_requested = n_requested;

    // --fetch-only: fill the cache and exit. It still writes a summary, on failure too,
    // unless --no-summary.
    if let Some((summary_path, table_path)) = fetch_paths {
        if let Some(parent) = summary_path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent).map_err(error::file_err("create", parent))?;
        }
        let summary = pipeline::run_fetch_only(&args.cfg, accessions)?;
        let ok = summary.success;
        let negatives = summary.results.iter().filter(|r| r.outcome.is_negative()).count();
        let errors = summary.results.len() - ok - negatives;
        eprintln!(
            "[logan-walker --fetch-only] {ok} fetched, {negatives} not available \
             (no Logan data or over --max-size-mb), {errors} failed"
        );
        let verdict = check_fetch(ok, negatives, errors, args.allow_empty);
        let mut first_err: Option<error::Error> = None;
        let mut keep = |r: error::Result<()>| {
            if let Err(e) = r {
                eprintln!("[logan-walker] write failed: {e}");
                first_err.get_or_insert(e);
            }
        };
        if let Some(p) = &table_path {
            keep(io::table::write_accession_table(&summary, None, None, p).map_err(|e| e.at("write", p)));
        }
        // Last, so it can say whether the table was written.
        let run = io::output::RunInfo {
            graphaligner: None,
            cfg: &args.cfg,
            queries: &[],
            grid: None,
            clean: io::output::CleanStats::empty(),
            merge: true,
            outputs: if table_path.is_some() && first_err.is_none() { vec!["accession_table"] } else { Vec::new() },
            started,
            wall_seconds: run_clock.elapsed().as_secs_f64(),
            n_requested,
            n_ok: ok,
            exit_code: failed_write_or(&first_err, &verdict),
            error: first_err.as_ref().map(|e| e.to_string()),
        };
        known.written = true;
        if args.no_summary {
            io::output::remove_stale(&summary_path, Some(io::output::SUMMARY_HEAD));
        } else if let Err(e) =
            io::output::write_summary(&summary, &run, &summary_path).map_err(|e| e.at("write", &summary_path))
        {
            eprintln!("[logan-walker] write failed: {e}");
            first_err.get_or_insert(e);
        }
        if let Some(e) = first_err {
            // A failed write must not mask a failed fetch.
            verdict?;
            return Err(e);
        }
        if !args.no_summary {
            eprintln!("[logan-walker --fetch-only] wrote {}", summary_path.display());
        }
        return verdict;
    }

    let queries = queries.expect("queries is Some when not --fetch-only");
    let grid = grid.expect("the grid is built whenever there are queries");
    let outputs = outputs.expect("outputs are resolved when not --fetch-only");

    // Checked before any download, so a missing binary fails the run once.
    let bin = stages::align::resolve_binary(&args.cfg)?;
    let version = stages::align::version(&bin)?;
    eprintln!("[logan-walker] GraphAligner: {version} ({})", bin.display());
    if !version.contains("1.0.17b") {
        eprintln!(
            "[warn] the walker is validated against GraphAligner 1.0.17b; 1.0.19 and later \
             clip the query's last base (docs/notes/graphaligner_end_clipping.md)"
        );
    }
    args.cfg.graphaligner_bin = bin.to_string_lossy().into_owned();

    // Removed when `scratch` goes out of scope at the end of this function, or on a signal.
    let scratch = scratch::Scratch::create(args.scratch_base.as_deref())?;
    scratch.remove_on_signal()?;
    args.cfg.scratch_dir = scratch.path().to_path_buf();
    if queries.len() > 1 {
        eprintln!(
            "[logan-walker] multi-anchor mode: {} references from {} --ref file(s); each \
             accession's primary is the reference chosen by --primary-metric {}",
            queries.len(),
            args.query.len(),
            args.cfg.primary_metric.as_str()
        );
        if let Some(line) = mixed_gene_warning(&args.cfg, queries) {
            eprintln!("{line}");
        }
    }
    eprintln!(
        "[logan-walker] grid reference: {} ({} nt, {}); alignment by {}",
        grid.id,
        grid.seq.len(),
        if grid.is_cds { format!("coding, genetic code {}", grid.code.id) } else { "non-coding".to_string() },
        if args.cfg.align_aa { "amino acids" } else { "nucleotides" }
    );
    for line in grid::off_grid_warnings(grid, queries) {
        eprintln!("{line}");
    }

    // Touch every output location BEFORE the cohort runs, so an unusable path fails in a
    // fraction of a second rather than after every accession has been fetched and aligned.
    // The probe leaves the filesystem as it found it.
    let files: Vec<&PathBuf> = [Some(&outputs.msa), outputs.summary.as_ref()]
        .into_iter()
        .flatten()
        .chain(outputs.optional().into_iter().filter_map(|(_, p)| p))
        .collect();
    for path in files {
        if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent).map_err(error::file_err("create", parent))?;
        }
        let existed = path.exists();
        std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path)
            .map_err(error::file_err("open", path))?;
        if !existed {
            let _ = std::fs::remove_file(path);
        }
    }
    if let Some(dir) = &outputs.vcf_dir {
        std::fs::create_dir_all(dir).map_err(error::file_err("create", dir))?;
    }

    // What has finished so far, so a run that is killed leaves its reconstructions and a
    // list of what it got through. Removed once the real outputs are on disk.
    let journal = io::output::Journal::create(&outputs.partial, &outputs.journal)?;
    eprintln!(
        "[logan-walker] progress is journalled to {} and {}; both are removed when the run \
         finishes writing its outputs",
        outputs.partial.display(),
        outputs.journal.display()
    );

    let summary = pipeline::run(&args.cfg, accessions, queries, grid, Some(&journal))?;

    // ---- OUT of the pipeline ----------------------------------------------
    //
    // Every writer is attempted and the summary is always written; the first error is
    // returned at the end. The verdict is reached first, so the summary can state it.
    // Under --no-merge nothing is collapsed: -o is the rows themselves.
    let collapsed = (!args.no_merge).then(|| io::msa::collapse(&summary.results));
    let n_clean = summary.results.iter().filter_map(io::msa::clean_row).count();
    let verdict = check_run(&summary.results, n_clean, args.allow_empty);
    let mut first_err: Option<error::Error> = None;
    // The kinds that could not be written, so the summary does not list them.
    let mut unwritten: Vec<&'static str> = Vec::new();
    {
        let mut keep = |kind: &'static str, r: error::Result<()>, path: &std::path::Path| {
            if let Err(e) = r.map_err(|e| e.at("write", path)) {
                eprintln!("[logan-walker] write failed: {e}");
                unwritten.push(kind);
                first_err.get_or_insert(e);
            }
        };
        match &collapsed {
            Some(c) => keep("alignment", io::msa::write_msa(&summary, c, grid, &outputs.msa), &outputs.msa),
            None => keep("alignment", io::msa::write_per_accession(&summary, grid, &outputs.msa), &outputs.msa),
        }
        if let Some(p) = &outputs.per_accession {
            keep("per_accession", io::msa::write_per_accession(&summary, grid, p), p);
        }
        if let Some(p) = &outputs.accession_table {
            keep(
                "accession_table",
                io::table::write_accession_table(&summary, collapsed.as_ref(), Some(grid), p),
                p,
            );
        }
        if let Some(p) = &outputs.flagged {
            keep("flagged", io::msa::write_flagged(&summary, p), p);
        }
        if let Some(p) = &outputs.reconstructed {
            keep("reconstructed", io::output::write_fasta(&summary, p), p);
        }
        if let Some(p) = &outputs.alts {
            keep("alts", io::output::write_alts(&summary, p), p);
        }
        if let Some(p) = &outputs.bubbles {
            keep("bubbles", io::output::write_bubbles(&summary, p), p);
        }
        if let Some(p) = &outputs.snv_table {
            keep("snv_table", io::output::write_snv_table(&summary, grid, p), p);
        }
        if let Some(dir) = &outputs.vcf_dir {
            keep("vcfs", io::output::write_vcfs(&summary, grid, dir), dir);
        }
    }
    {
        // A rerun asking for fewer outputs must not leave the earlier run's files beside
        // fresh results. Only at derived names, and tables only when they are ours.
        let table_header = io::table::header();
        for (kind, _flag, word, ext) in OPTIONAL {
            // Written at its derived name this run: not stale. Written elsewhere, or not at
            // all: whatever is at the derived name is from an earlier run.
            let at_derived = derived(&outputs.msa, word, ext);
            let here = outputs.optional().iter().any(|(k, p)| *k == kind && p.is_some_and(|p| *p == at_derived));
            // A file this run read is not an earlier run's output, whatever it is called:
            // `--input cohort.accessions.tsv -o cohort.fasta` lost its table here.
            if here || is_input(args, &at_derived) {
                continue;
            }
            let header = match kind {
                "accession_table" => Some(table_header.as_bytes()),
                "snv_table" => Some(io::output::SNV_TABLE_HEADER.as_bytes()),
                _ => None,
            };
            io::output::remove_stale(&at_derived, header);
        }
        let bin_display = bin.display().to_string();
        // Last, so it states what the writers above managed: an output that could not be
        // written is not listed, and the run is not called a success.
        let run = io::output::RunInfo {
            graphaligner: Some((&version, &bin_display)),
            cfg: &args.cfg,
            queries,
            grid: Some(grid),
            clean: match &collapsed {
                Some(c) => c.stats(&summary.results, grid),
                None => io::msa::uncollapsed_stats(&summary.results, grid),
            },
            merge: !args.no_merge,
            outputs: outputs.written().into_iter().filter(|k| !unwritten.contains(k)).collect(),
            started,
            wall_seconds: run_clock.elapsed().as_secs_f64(),
            n_requested,
            n_ok: n_clean,
            exit_code: failed_write_or(&first_err, &verdict),
            error: first_err.as_ref().map(|e| e.to_string()),
        };
        known.written = true;
        match &outputs.summary {
            Some(p) => {
                if let Err(e) = io::output::write_summary(&summary, &run, p).map_err(|e| e.at("write", p)) {
                    eprintln!("[logan-walker] write failed: {e}");
                    first_err.get_or_insert(e);
                }
            }
            // An earlier run's summary would describe a different alignment.
            None => io::output::remove_stale(
                &derived(&outputs.msa, "summary", "json"),
                Some(io::output::SUMMARY_HEAD),
            ),
        }
    }
    if let Some(e) = first_err {
        // The outputs are incomplete, so the journal is the only complete record. It stays.
        return Err(e);
    }
    journal.discard();

    let partial = summary.results.iter().filter(|r| io::msa::is_partial(r)).count();
    let flagged = summary
        .results
        .iter()
        .filter(|r| r.outcome == types::Outcome::Success && r.grid.is_some())
        .count()
        - n_clean
        - partial;
    // Said only when the rule is on, so the line is unchanged without it.
    let short = if args.cfg.require_full_length {
        format!("{partial} short of full length, ")
    } else {
        String::new()
    };
    let held = match &collapsed {
        Some(c) => format!("as {} haplotype(s)", c.haps.len()),
        None => "uncollapsed (--no-merge)".to_string(),
    };
    crate::outln!(
        "[logan-walker] {}/{} accessions reconstructed; {} in the alignment {held}, \
         {short}{} flagged, {} unplaced",
        summary.results.iter().filter(|r| r.haplotype.is_some()).count(),
        summary.total,
        n_clean,
        flagged,
        summary.results.iter().filter(|r| r.outcome == types::Outcome::Unplaced).count(),
    );
    for line in decision_lines(&summary.results, args.cfg.subgraph_nodes_per_base_guard) {
        crate::outln!("{line}");
    }

    // Outputs are written above whatever the verdict, so they stay on disk for inspection.
    verdict
}

#[cfg(test)]
mod flag_tests {
    use super::{
        derived, error, origin_label, origin_paths, parse_args, resolve_outputs, Args, Want, USAGE,
    };
    use std::path::PathBuf;

    fn args(extra: &[&str]) -> error::Result<Args> {
        let mut v: Vec<String> =
            ["-a", "SRR1", "--ref", "q.fa", "-o", "out/x.fasta"].iter().map(|s| s.to_string()).collect();
        v.extend(extra.iter().map(|s| s.to_string()));
        parse_args(&v)
    }

    /// Every long flag the usage text advertises must actually be accepted.
    ///
    /// `parse_args` is a hand-written match and nothing else checks that it and the help
    /// agree. Self-maintaining: a flag added to USAGE but not to the parser fails here.
    #[test]
    fn every_flag_in_the_usage_text_is_accepted() {
        // Flags that need a value get a plausible one; the rest are bare.
        let value_for = |flag: &str| -> Option<&'static str> {
            match flag {
                "--min-cov" | "--min-vaf" | "--prune-frac" | "--min-abund-frac"
                | "--primary-tie-eps" => Some("0.5"),
                "--min-abund" | "--prune-min-abund" => Some("5"),
                "--max-alts" | "--max-alt-indel" | "--alt-max-detour" | "--hops"
                | "--min-shared-kmers" | "--max-size-mb" | "-w" | "--workers"
                | "--fetch-workers" | "-t" | "--threads" | "-k"
                | "--fetch-attempts" | "--fetch-timeout" | "--max-internal-stops" => Some("2"),
                "--genetic-code" => Some("11"),
                "--graphaligner-timeout" => Some("60"),
                "--primary-metric" => Some("matched"),
                "-a" | "--accession" => Some("SRR1"),
                "--input" | "--accession-list" | "--ref" | "--query" | "-o" | "--output"
                | "--scratch-dir" | "--unitigs-cache" | "--graphaligner" | "--vcf-dir"
                | "--spool-dir" | "--grid-ref" => Some("x"),
                _ => None,
            }
        };
        let mut checked = 0;
        for token in USAGE.split_whitespace() {
            let flag = token.trim_matches(|c: char| !c.is_ascii_alphanumeric() && c != '-');
            // `--help` and `--version` are answered in `main` before `parse_args` ever runs,
            // so the parser does not know them and should not.
            if !flag.starts_with("--")
                || flag.len() < 4
                || flag.contains('<')
                // `--flag` and `--flag=<FILE>` are prose in the OUTPUT section, not flags.
                || matches!(flag, "--help" | "--version" | "--flag" | "--flag=")
            {
                continue;
            }
            let mut argv = vec![flag];
            if let Some(v) = value_for(flag) {
                argv.push(v);
            }
            match args(&argv) {
                Err(error::Error::Usage(m)) if m.starts_with("unknown flag") => {
                    panic!("{flag} is in the usage text but the parser rejects it: {m}")
                }
                _ => checked += 1, // accepted, or refused for a reason that is not "unknown"
            }
        }
        assert!(checked > 25, "expected to exercise most of the flags, saw {checked}");
    }

    /// The other half: a flag the parser does not know must be refused, not ignored.
    #[test]
    fn an_unknown_flag_is_refused() {
        let err = match args(&["--vcf-dri", "x"]) {
            Err(e) => e,
            Ok(_) => panic!("a misspelled flag must not be accepted"),
        };
        assert!(
            matches!(&err, error::Error::Usage(m) if m.contains("unknown flag --vcf-dri")),
            "a misspelled flag must not be ignored, got {err:?}"
        );
    }

    /// A flag 0.1.x took is refused with what replaced it, not as a typo.
    #[test]
    fn a_removed_flag_names_its_replacement() {
        for (flag, needs_value, instead) in [
            ("-f", true, "--reconstructed"),
            ("--out-fasta", true, "--reconstructed"),
            ("--out-dir", true, "-o <FILE>"),
            ("--emit-alts", false, "--alts"),
            ("--no-emit-alts", false, "--alts"),
            ("--emit-vcf", false, "--vcf-dir"),
            ("--no-emit-vcf", false, "--vcf-dir"),
            ("--emit-snv-table", false, "--snv-table"),
            ("--no-emit-snv-table", false, "--snv-table"),
            ("--summary-seqs", false, "--accession-table"),
            ("--no-summary-seqs", false, "--accession-table"),
        ] {
            let mut argv = vec![flag];
            if needs_value {
                argv.push("x");
            }
            match args(&argv) {
                Err(error::Error::Usage(m)) => {
                    assert!(m.starts_with(&format!("{flag} was removed in 0.2.0")), "{m}");
                    assert!(m.contains(instead), "{flag}: {m}");
                }
                other => panic!("{flag}: {:?}", other.map(|_| ())),
            }
        }
    }

    /// An on-request output's path may be left out, and leaving it out must not swallow the
    /// flag that follows.
    #[test]
    fn an_optional_output_takes_a_path_or_none() {
        let a = args(&["--accession-table", "--alts", "--allow-empty"]).unwrap();
        assert_eq!((a.accession_table, a.alts, a.allow_empty), (Want::Derived, Want::Derived, true));
        let a = args(&["--accession-table", "t.tsv", "--alts=a.fa", "--bubbles"]).unwrap();
        assert_eq!(a.accession_table, Want::Named(PathBuf::from("t.tsv")));
        assert_eq!(a.alts, Want::Named(PathBuf::from("a.fa")));
        assert_eq!((a.bubbles, a.flagged), (Want::Derived, Want::No));
        // A path beginning with a dash needs the `=` form; a bare one is the next flag.
        let a = args(&["--snv-table=-odd.tsv"]).unwrap();
        assert_eq!(a.snv_table, Want::Named(PathBuf::from("-odd.tsv")));
        // `=` works for an ordinary value too, and a switch refuses one.
        assert_eq!(args(&["--min-cov=0.5"]).unwrap().cfg.min_cov, 0.5);
        assert!(args(&["--offline=yes"]).is_err());
        assert!(!args(&[]).unwrap().no_merge && args(&["--no-merge"]).unwrap().no_merge);
        assert!(args(&["--no-merge=yes"]).is_err());
        // The old and new spellings of the two inputs.
        for spelling in ["--input", "-i", "-l", "--accession-list"] {
            let a = parse_args(&[spelling.to_string(), "l.txt".to_string()]).unwrap();
            assert_eq!(a.accession_list, Some(PathBuf::from("l.txt")), "{spelling}");
        }
        let a = parse_args(&["-q", "a", "--query", "b", "-r", "c", "--ref", "d"].map(String::from)).unwrap();
        assert_eq!(a.query.len(), 4);
    }

    #[test]
    fn derived_names_replace_the_final_extension() {
        let d = |out: &str, word: &str, ext: &str| derived(std::path::Path::new(out), word, ext);
        assert_eq!(d("out/x.fasta", "summary", "json"), PathBuf::from("out/x.summary.json"));
        assert_eq!(d("x.msa.fasta", "accessions", "tsv"), PathBuf::from("x.msa.accessions.tsv"));
        assert_eq!(d("noext", "summary", "json"), PathBuf::from("noext.summary.json"));
    }

    #[test]
    fn outputs_are_derived_from_o_unless_named() {
        let o = resolve_outputs(&args(&["--accession-table", "--alts", "elsewhere/a.fa"]).unwrap()).unwrap();
        assert_eq!(o.msa, PathBuf::from("out/x.fasta"));
        assert_eq!(o.summary, Some(PathBuf::from("out/x.summary.json")));
        let quiet = resolve_outputs(&args(&["--no-summary", "--bubbles", "out/x.summary.json"]).unwrap()).unwrap();
        assert_eq!(quiet.summary, None, "and its name is free for another output");
        assert_eq!(o.partial, PathBuf::from("out/x.partial.fasta"));
        assert_eq!(o.journal, PathBuf::from("out/x.journal.jsonl"));
        assert_eq!(o.accession_table, Some(PathBuf::from("out/x.accessions.tsv")));
        assert_eq!(o.alts, Some(PathBuf::from("elsewhere/a.fa")));
        assert_eq!(o.written(), ["alignment", "accession_table", "alts"]);
        assert_eq!((o.per_accession, o.flagged, o.bubbles, o.vcf_dir), (None, None, None, None));
    }

    #[test]
    fn an_unusable_o_and_colliding_outputs_are_usage_errors() {
        let refused = |argv: &[&str], needle: &str| {
            let v: Vec<String> = argv.iter().map(|s| s.to_string()).collect();
            match parse_args(&v).and_then(|a| resolve_outputs(&a)) {
                Err(error::Error::Usage(m)) => assert!(m.contains(needle), "{argv:?}: {m}"),
                other => panic!("{argv:?}: {:?}", other.map(|_| ())),
            }
        };
        refused(&["-a", "SRR1", "--ref", "q.fa"], "-o <FILE> is required");
        refused(&["-o", "dir/"], "must name a file");
        refused(&["-o", "-"], "must name a file");
        let here = std::env::temp_dir();
        refused(&["-o", here.to_str().unwrap()], "must name a file");
        refused(&["-o", "x.fasta", "--alts", "x.fasta"], "both be written");
        refused(&["-o", "x.fasta", "--alts", "y", "--flagged", "y"], "both be written");
        refused(&["-o", "x.fasta", "--bubbles", "x.summary.json"], "both be written");
        refused(&["-o", "q.fa", "--ref", "q.fa"], "overwrite the input");
        refused(&["-o", "x.fasta", "--input", "l.txt", "--reconstructed", "l.txt"], "overwrite the input");
        // The journal's two names are the run's own, and are removed when it finishes.
        refused(&["-o", "x.fasta", "--reconstructed", "x.partial.fasta"], "the progress journal and --reconstructed");
        refused(&["-o", "x.fasta", "--bubbles", "x.journal.jsonl"], "the progress journal and --bubbles");
        refused(&["-o", "x.fasta", "--ref", "x.partial.fasta"], "the progress journal would overwrite the input");
    }

    /// Paths are compared as the files they name: a symlink is the file it points at.
    #[test]
    fn an_input_reached_through_a_symlink_is_still_the_output() {
        let dir = std::env::temp_dir().join(format!("lw-links-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(dir.join("d")).unwrap();
        let p = |name: &str| dir.join(name).to_string_lossy().into_owned();
        std::fs::write(p("q.fa"), ">g\nACGT\n").unwrap();
        std::os::unix::fs::symlink(p("q.fa"), p("alias.fa")).unwrap();
        std::os::unix::fs::symlink(p("d"), p("d2")).unwrap();
        let refused = |argv: &[&str], needle: &str| {
            let v: Vec<String> = [&["-a", "SRR1"], argv].concat().iter().map(|s| s.to_string()).collect();
            match resolve_outputs(&parse_args(&v).unwrap()) {
                Err(error::Error::Usage(m)) => assert!(m.contains(needle), "{argv:?}: {m}"),
                other => panic!("{argv:?}: {:?}", other.map(|_| ())),
            }
        };
        refused(&["--ref", &p("alias.fa"), "-o", &p("q.fa")], "-o would overwrite the input");
        refused(&["--ref", &p("q.fa"), "-o", &p("alias.fa")], "-o would overwrite the input");
        refused(&["--ref", &p("q.fa"), "-o", &p("d/x.fasta"), "--alts", &p("d2/x.fasta")], "both be written");
        // And one that only shares a name's spelling is fine.
        let v: Vec<String> = ["-a", "SRR1", "--ref", &p("q.fa"), "-o", &p("d/q.fa")].iter().map(|s| s.to_string()).collect();
        assert!(resolve_outputs(&parse_args(&v).unwrap()).is_ok());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// `disassembler walk` hands over a list it resolved from a table; the table is the input
    /// a derived output could replace, and the walker only knows of it through this.
    #[test]
    fn an_output_may_not_replace_what_the_wrapper_read() {
        let dir = std::env::temp_dir().join(format!("lw-origin-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let shards = dir.to_str().unwrap().to_string();
        let refused = |from: &str, extra: &[&str], needle: &str| {
            let mut a = args(&[&["--input", "/dev/fd/3"], extra].concat()).unwrap();
            a.accession = None;
            a.resolved_from = origin_paths(from);
            match resolve_outputs(&a) {
                Err(error::Error::Usage(m)) => assert!(m.contains(needle), "{from:?}: {m}"),
                other => panic!("{from:?}: {:?}", other.map(|_| ())),
            }
        };
        refused("out/x.accessions.tsv", &["--accession-table"], "overwrite the input out/x.accessions.tsv");
        refused("a.json\nout/x.fasta\n", &[], "-o would overwrite the input");
        refused(&shards, &["--alts", &format!("{shards}/alts.fa")], "which is read as input");

        let mut a = args(&["--accession-table"]).unwrap();
        a.resolved_from = origin_paths("-\nelsewhere.tsv");
        assert!(resolve_outputs(&a).is_ok());
        assert_eq!(origin_label(&a.resolved_from).unwrap(), "standard input and 1 more");
        assert_eq!(origin_label(&origin_paths("t.tsv")).unwrap(), "t.tsv");
        assert_eq!(origin_label(&[]), None);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Each flag sets the field it names, and the boolean pairs move in opposite
    /// directions. Covers the 0.2.0 additions, which are the ones with no history behind
    /// them.
    #[test]
    fn each_flag_sets_the_field_it_names() {
        let base = args(&[]).unwrap();
        assert_eq!(base.cfg.min_cov, 0.85);
        assert_eq!(base.cfg.min_vaf, 0.10);

        // The pair the mutant swapped.
        let a = args(&["--min-cov", "0.3", "--min-vaf", "0.5"]).unwrap();
        assert_eq!((a.cfg.min_cov, a.cfg.min_vaf), (0.3, 0.5));

        // --max-size-mb is megabytes in, bytes out; the mutant scaled it twice.
        let a = args(&["--max-size-mb", "1"]).unwrap();
        assert_eq!(a.cfg.max_compressed_bytes, 1024 * 1024);

        // Booleans, both directions.
        for (flag, get) in [
            ("prefer-majority", (|c: &crate::config::Config| c.prefer_majority) as fn(&_) -> bool),
            ("indel-alts", |c| c.allow_indel_alts),
            ("rescue-minority", |c| c.rescue_minority),
        ] {
            let on = args(&[&format!("--{flag}")]).unwrap();
            let off = args(&[&format!("--no-{flag}")]).unwrap();
            assert!(get(&on.cfg), "--{flag} must turn it on");
            assert!(!get(&off.cfg), "--no-{flag} must turn it off");
        }

        let a = args(&["--max-alts", "7"]).unwrap();
        assert_eq!(a.cfg.max_alts, 7);
        // Two flags one word apart that mean different things.
        let a = args(&["--allow-frameshift-alts"]).unwrap();
        assert!(a.cfg.allow_frameshift_alts && !a.cfg.allow_frameshifts);
        let a = args(&["--allow-frameshifts"]).unwrap();
        assert!(a.cfg.allow_frameshifts && !a.cfg.allow_frameshift_alts);
        assert!(!a.cfg.require_full_length && args(&["--require-full-length"]).unwrap().cfg.require_full_length);
        assert!(args(&["--require-full-length=yes"]).is_err());

        let a = args(&["--genetic-code", "4", "--non-coding", "--max-internal-stops", "2",
                       "--align-aa", "--grid-ref", "wuhan", "--vcf-dir", "v"]).unwrap();
        assert_eq!((a.cfg.genetic_code, a.cfg.non_coding, a.cfg.max_internal_stops), (4, true, 2));
        assert!(a.cfg.align_aa);
        assert_eq!(a.cfg.grid_ref.as_deref(), Some("wuhan"));
        assert_eq!(a.vcf_dir, Some(PathBuf::from("v")));
    }
}

#[cfg(test)]
mod range_tests {
    use super::finite_in;

    /// These flags were a bare `parse()`, so `inf` and `NaN` were accepted and then
    /// written into `summary.json` as bare tokens that **no JSON parser accepts**: the run
    /// exited 0 and left a summary `json.load` rejects. `--min-cov NaN` additionally disables
    /// the coverage gate, since every comparison against NaN is false.
    #[test]
    fn non_finite_and_out_of_range_values_are_refused() {
        for bad in ["inf", "-inf", "NaN", "nan", "infinity"] {
            assert!(finite_in("--min-cov", bad, 0.0, 1.0).is_err(), "{bad} must be refused");
        }
        // A fraction above 1 can never be met, and a negative one is meaningless.
        assert!(finite_in("--min-vaf", "5", 0.0, 1.0).is_err(), "5 is not a fraction");
        assert!(finite_in("--min-vaf", "-0.1", 0.0, 1.0).is_err());
        assert!(finite_in("--min-abund", "-1", 0.0, f64::MAX).is_err());
    }

    #[test]
    fn ordinary_values_still_parse() {
        assert_eq!(finite_in("--min-cov", "0.85", 0.0, 1.0).unwrap(), 0.85);
        assert_eq!(finite_in("--min-vaf", "0", 0.0, 1.0).unwrap(), 0.0);
        assert_eq!(finite_in("--min-vaf", "1", 0.0, 1.0).unwrap(), 1.0);
        assert_eq!(finite_in("--min-abund", "5", 0.0, f64::MAX).unwrap(), 5.0);
        assert_eq!(finite_in("--min-abund", "25000", 0.0, f64::MAX).unwrap(), 25000.0);
    }
}

#[cfg(test)]
mod tests {
    use super::{at_least_one, check_fetch, check_run, decision_lines, mixed_gene_warning, parse_args};
    use crate::error::Error;
    use crate::types::{AccessionResult, Outcome};

    fn run_of(outcomes: &[Outcome]) -> Vec<AccessionResult> {
        outcomes
            .iter()
            .enumerate()
            .map(|(i, &o)| AccessionResult::empty(i, format!("SRR{i}"), o, None))
            .collect()
    }

    fn argv(s: &str) -> Vec<String> {
        s.split_whitespace().map(String::from).collect()
    }

    /// Two unrelated genes in the anchor pool must draw a warning naming them, and a
    /// panel of one gene's strains must not. A pool of different genes is not refused: the
    /// walker cannot know whether the user meant a catalogue or a panel, and only one of the
    /// two is a mistake.
    #[test]
    fn a_pool_of_different_genes_is_called_out_and_a_strain_panel_is_not() {
        let seq = |seed: u64, n: usize| -> Vec<u8> {
            let mut x = seed;
            (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[((x >> 33) & 3) as usize]
                })
                .collect()
        };
        let query = |id: &str, s: Vec<u8>| crate::types::Query {
            name: "panel".into(),
            record_id: id.into(),
            seq: s,
            path: std::path::PathBuf::from("panel.fa"),
            n_records: 2,
        };
        let cfg = crate::config::Config::default();

        let gene_a = seq(11, 900);
        let gene_b = seq(22, 900);
        let line = mixed_gene_warning(&cfg, &[
            query("bla_KPC", gene_a.clone()),
            query("bla_NDM", gene_b),
        ])
        .expect("two unrelated genes must warn");
        assert!(line.starts_with("[warn] multi-anchor:"), "{line}");
        assert!(line.contains("2 groups"), "{line}");
        assert!(line.contains("[bla_KPC]") && line.contains("[bla_NDM]"), "{line}");
        assert!(line.contains("21-mers"), "the threshold is in anchor k-mers: {line}");

        // Two strains of one gene: 9 substitutions in 900 bases.
        let mut strain = gene_a.clone();
        for i in (0..strain.len()).step_by(100) {
            strain[i] = if strain[i] == b'A' { b'C' } else { b'A' };
        }
        assert!(
            mixed_gene_warning(&cfg, &[query("wuhan", gene_a), query("jn1", strain)]).is_none(),
            "a strain panel is exactly what multi-anchor mode is for"
        );
    }

    #[test]
    fn decision_lines_count_each_outcome_and_skip_the_absent_ones() {
        use crate::types::{PruneReport, PruneResult};
        let prune = |result| Some(PruneReport {
            result, depth: 100.0, floor: 5.0, unitigs: 10, unitigs_kept: 4,
            unpruned_span: (0, 30), pruned_span: None,
        });
        let mut r = run_of(&[Outcome::Success, Outcome::Success, Outcome::Success, Outcome::NoPath]);
        r[0].prune = prune(PruneResult::Applied);
        r[1].prune = prune(PruneResult::Applied);
        r[2].prune = prune(PruneResult::RefusedShorterSpan);
        r[1].provisional = true;
        assert_eq!(decision_lines(&r, 3.0), vec![
            "[logan-walker] prune: 2 applied, 1 refused (realignment spans less of the reference)",
            "[logan-walker] 1 of 4 results provisional: neighbourhood above 3.0 unitigs per \
reference base",
        ]);
        assert!(decision_lines(&run_of(&[Outcome::NoAnchors]), 0.01).is_empty());
    }

    /// A row in the alignment does not excuse an error beside it.
    #[test]
    fn an_error_beside_a_success_is_still_a_failed_run() {
        let r = run_of(&[Outcome::Failed, Outcome::Success, Outcome::NoAnchors]);
        for allow_empty in [false, true] {
            let e = check_run(&r, 1, allow_empty).unwrap_err();
            assert!(matches!(e, Error::SomeErrored { total: 3, success: 1, errors: 1 }), "{e}");
            // Neither 1 nor 3: this run reconstructed something, and a wrapper that wants to
            // keep the output it did get has to be able to tell it from a run that produced
            // none and from one where nothing worked at all.
            assert_eq!(e.exit_code(), 4);
        }
    }

    /// Accessions where nothing was found still never fail a run that reconstructed something.
    ///
    /// The strict rule is about errors only. Widening it to the negatives would fail almost
    /// every real cohort, since most accessions simply do not carry the gene.
    #[test]
    fn negatives_beside_a_success_are_a_clean_run() {
        let r = run_of(&[
            Outcome::Success,
            Outcome::NoAnchors,
            Outcome::NoLoganData,
            Outcome::TooLarge,
            Outcome::SubgraphTooLarge,
        ]);
        for allow_empty in [false, true] {
            assert!(check_run(&r, 1, allow_empty).is_ok());
        }
    }

    /// The run is judged on its primary output. Accessions that reconstructed and were then
    /// flagged or unplaced leave the alignment as empty as ones that found nothing.
    #[test]
    fn reconstructions_that_never_reach_the_alignment_are_an_empty_run() {
        let r = run_of(&[Outcome::Success, Outcome::Unplaced, Outcome::NoAnchors]);
        assert!(matches!(
            check_run(&r, 0, false),
            Err(Error::NothingReconstructed { total: 3, errors: 0 })
        ));
        assert!(check_run(&r, 0, true).is_ok());
        // An error beside an empty alignment is exit 1, not 4: nothing was produced.
        let r = run_of(&[Outcome::Success, Outcome::Failed]);
        let e = check_run(&r, 0, true).unwrap_err();
        assert!(matches!(e, Error::NothingReconstructed { total: 2, errors: 1 }));
        assert_eq!(e.exit_code(), 1);
    }

    #[test]
    fn allow_empty_accepts_a_run_that_found_nothing() {
        let r = run_of(&[Outcome::NoAnchors, Outcome::NoPath, Outcome::NoLoganData, Outcome::TooLarge]);
        assert!(check_run(&r, 0, true).is_ok());
        assert!(matches!(
            check_run(&r, 0, false),
            Err(Error::NothingReconstructed { total: 4, errors: 0 })
        ));
    }

    #[test]
    fn allow_empty_does_not_hide_a_run_where_every_accession_errored() {
        let r = run_of(&[Outcome::Failed, Outcome::Failed]);
        for allow_empty in [false, true] {
            let e = check_run(&r, 0, allow_empty).unwrap_err();
            assert!(matches!(e, Error::AllErrored { total: 2 }));
            assert_eq!(e.exit_code(), 3);
        }
    }

    #[test]
    fn allow_empty_does_not_hide_errors_mixed_with_negatives() {
        let r = run_of(&[Outcome::NoAnchors, Outcome::Failed]);
        let e = check_run(&r, 0, true).unwrap_err();
        assert!(matches!(e, Error::NothingReconstructed { total: 2, errors: 1 }));
        assert_eq!(e.exit_code(), 1);
    }

    #[test]
    fn fetch_only_accepts_missing_data_only_with_allow_empty() {
        assert!(check_fetch(3, 0, 0, false).is_ok());
        assert!(check_fetch(2, 1, 0, true).is_ok());
        assert!(matches!(
            check_fetch(2, 1, 0, false),
            Err(Error::FetchIncomplete { total: 3, errors: 0, negatives: 1 })
        ));
        assert!(matches!(
            check_fetch(2, 0, 1, true),
            Err(Error::FetchIncomplete { total: 3, errors: 1, negatives: 0 })
        ));
        assert!(matches!(check_fetch(0, 0, 3, true), Err(Error::AllErrored { total: 3 })));
    }

    #[test]
    fn fetch_only_partial_failure_does_not_say_reconstructed() {
        let msg = check_fetch(2, 0, 1, false).unwrap_err().to_string();
        assert!(msg.starts_with("1 of 3 accessions were not cached"), "{msg}");
        assert!(!msg.contains("reconstructed"), "{msg}");
    }

    #[test]
    fn worker_and_thread_counts_must_be_at_least_one() {
        for flag in ["-w", "--workers", "--fetch-workers", "-t", "--threads"] {
            let err = parse_args(&argv(&format!("{flag} 0"))).err().expect(flag);
            assert!(err.to_string().contains("must be at least 1"), "{flag}: {err}");
        }
        let args = parse_args(&argv("-w 2 --fetch-workers 3 -t 1")).unwrap();
        assert_eq!(
            (args.cfg.compute_workers, args.cfg.fetch_workers, args.cfg.graphaligner_threads),
            (2, 3, 1)
        );
        assert!(at_least_one("-w", "two").is_err());
    }

    /// Fetch workers follow `-w` up to eight, unless the run says otherwise.
    #[test]
    fn fetch_workers_follow_the_compute_workers_unless_given() {
        for (flags, want) in [
            ("-t 1", (8, 8)),
            ("-w 1", (1, 1)),
            ("--workers=3", (3, 3)),
            ("-w 32", (32, 8)),
            ("-w 1 --fetch-workers 8", (1, 8)),
            ("--fetch-workers 8 -w 1", (1, 8)),
            ("--fetch-workers 12 -w 2", (2, 12)),
        ] {
            let args = parse_args(&argv(flags)).unwrap();
            assert_eq!((args.cfg.compute_workers, args.cfg.fetch_workers), want, "{flags:?}");
        }
    }
}
