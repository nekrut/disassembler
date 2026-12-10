# Summary outputs: one contract for every tool

Every tool in the suite (`stratify`, `walk`, `tile`, `merge`, `sieve`) writes a summary beside its
primary output. This document is the contract those summaries share.

It is normative. A new tool implements this; it does not invent a shape. The Python tools
write through `src/disassembler/summary.py`, and `walker/src/io/output.rs` is the same contract
on the Rust side.

## Why this exists

Three findings from the 0.2.0 audit, each verified in code at the time:

**The machine-readable summary was a strict subset of stdout, and the part dropped was the part
about what went wrong.** The tiler counted malformed rows, rows for another query and length
mismatches, printed all three and recorded none. The walker printed a full variant rejection
breakdown and a majority-correction count and recorded neither. A run that silently discarded
most of its input and a clean run produced summaries that looked the same.

**The two pathways disagreed arbitrarily.** The walker summary carried full provenance
(versions, references, settings) and no population statistics. The tiler summary carried
quantiles, tiers and entropy and no provenance at all: not its own version, not the input
identity, not one of the flags that change its answer. Neither difference was a considered
decision.

**Summaries carried unbounded data.** Measured on three real runs, between 50.1% and 71.4% of a
0.1.x walker summary was embedded haplotype sequence, a second copy of the FASTA. A first
attempt at a fix kept one small record per accession, and that still grew without limit: the
tiler's summary for 8,395 accessions was 2.76 MB, and a 20,000-accession walker run would have
written about 23 MB of JSON that nobody reads as JSON.

## The four rules

1. **One shape.** The top-level blocks below appear in every summary, in this order, with these
   names. A difference between two summaries means a real difference between the tools.
2. **Nothing that scales with the cohort.** A summary holds run-level facts: what ran, on
   what, with which settings, how it ended, what was discarded and why, and statistics over
   the result. It holds nothing per accession, per haplotype, per variant or per row, and no
   sequence. It is a few kilobytes whether the run covered one accession or five million. What
   does scale with the cohort is a table or a FASTA, written on request (see
   [What is a separate file](#what-is-a-separate-file)).
3. **Everything printed is also recorded.** If a line goes to stdout or stderr describing a
   decision, a rejection or a discard, it has a count in the summary. A reader of the summary
   alone must be able to tell how much was discarded and for which reasons.
4. **A summary is always written**, including on failure, with a status that says so.
   Absence of the file is never the error signal. The exceptions are the cases where no run
   was attempted: a command line that could not be understood (exit 2), a required program
   that is missing or too old (exit 127), and an input that is not ready yet (exit 75, where
   the caller is expected to retry). `walk` has one more: it checks its reference and its
   accession input before it starts, and a fault in either ends it there (exit 1), with the
   reason on stderr and no summary.

   Every tool takes `--no-summary`, which turns the file off for that run, failures
   included. A summary an earlier run left at the same name is removed when the run
   succeeds, so it cannot be read as describing the new output.

## The schema

```jsonc
{
  "schema": 3,

  "tool": {
    "name": "walk",                    // stratify | walk | tile | merge | sieve
    "version": "0.2.0",
    "disassembler": "0.2.0",          // null when the binary is run on its own
    "external": [                      // every external program whose version changes results
      {"name": "GraphAligner", "version": "GraphAligner bioconda 1.0.17b-",
       "path": "/opt/conda/bin/GraphAligner"}
    ]
  },

  "inputs": {
    "references": [                    // null for a tool with no reference
      {"id": "PfCRT", "length": 1275, "sha256": "..."}
    ],
    "source": {
      "kind": "s3",                    // s3 | cache | cache+s3 | file | galaxy | stdin
      "id": "https://logan-pub.s3.amazonaws.com/u/",   // URI, path, or Galaxy dataset id
      "n_requested": 50                // units of work asked for, before any filtering
    }
    // plus what the tool needs to identify its input; see "Per-tool contents"
  },

  "settings": { },                     // every flag that changes the answer, nothing else

  "run": {
    "status": "ok",                    // ok | partial | failed
    "exit_code": 0,
    "started": "2026-12-03T09:12:44Z",
    "wall_seconds": 182.437,
    "stage_seconds": { },              // the tool's own internal phases, summed over units
    "outputs": ["alignment", "accession_table"],   // walker: which files this run wrote
    "n_records": 50,                   // units of work the run took on
    "n_ok": 45                         // units that reached the primary output
    // "error": "..."                  // Python tools, when the run failed
  },

  "discards": { },                     // every rejection, keyed by reason, counts only

  "cohort": { }                        // statistics over the result; omitted where meaningless
}
```

### `tool`

What produced this file. `name` is the tool as the suite names it, one of `stratify`, `walk`,
`tile`, `merge` and `sieve`, and is what says which per-tool contents to expect. The walker writes
`walk` whether it was started by `disassembler walk` or run directly as `logan-walker`.
`external` carries any program whose version changes the result:
GraphAligner for the walker, `kmer-diversity-sieve` for `sieve`. The resolved path is recorded
as well as the version, because the version alone does not say which of several installed
copies ran. `disassembler` is the Python package's version; `disassembler walk` passes it to
the walker, which reports `null` when it is run directly.

### `inputs`

What was consumed. `source.n_requested` is the count asked for, before any filtering, so
`n_requested` minus `run.n_records` is itself a discard that has to be explained in `discards`.
Reference sequences are identified by sha256 (of the uppercase sequence, no header, no line
breaks), not by file path, because a path does not travel between machines and a renamed or
edited reference must not look identical.

`source` describes the run. It cannot describe a single unit of work: a walker run with a
cache and no `--offline` reports `cache+s3` while each accession came from exactly one of the
two. Where each object came from is a column of the walker's accession table.

The walker adds two members:

- `grid`: the id of the reference whose coordinates the alignment, the SNV table and the VCFs
  use (`--grid-ref`, by default the first reference).
- `objects`: `{"n", "bytes", "sha256"}`, the Logan objects the run read. `sha256` is one
  digest over all of them: the sha256 of the lines `<accession>\t<object sha256>\n`, sorted by
  accession. It does not depend on list order, and it can be recomputed from the accession
  table's `accession` and `sha256` columns.

The digest matters because the Logan objects at `logan-pub.s3.amazonaws.com/u/` are
unversioned and mutable, and they do get replaced. A 5,000-key sample across five key ranges on
2026-11-16 found 3.1% of objects rewritten since the 2024-03 bulk load, in waves dated
2025-12-10, 2025-12-14 and 2026-02-08. Without a recorded digest, a rerun after an upstream
regeneration produces different results with no detectable difference in any output. With it,
two summaries say whether two runs read the same bytes, and the two accession tables say which
accession changed.

### `settings`

Every flag that changes the answer, and nothing that does not. Workers, timeouts, output paths
and verbosity are excluded by design: they change cost, not results. Which outputs were
written is not a setting either; the walker lists them under `run.outputs`. A new flag that
changes results and is not added here is a bug.

Facts the tool derived from its input and then acted on are recorded here too, since they
change the answer as a flag would: `reference_is_cds` and `reference_terminal_stop` in `walk`
and `tile` say whether the frame and stop rules were applied.

### `run`

`status` and `exit_code` answer different questions.

`status` is about yield. For `walk`, `tile` and `merge`, whose unit of work is an accession,
it is `ok` when every accession reached the alignment, `partial` when some did, and `failed`
when none did. For `stratify` and `sieve`, whose job is to select, an input that was not
selected is not a failure: `status` is `ok` when the run exited 0 and `failed` otherwise.

A tool that could not do its job at all reports `failed` and still writes `tool`, `inputs` and
`settings`, so a failed run is diagnosable from the summary alone, and the summary an earlier
run left at the same `-o` never outlives a failed rerun. Every tool adds an `error` string
saying what failed. In `walk` that covers a run that stopped before walking anything and an
output that could not be written afterwards; an accession that errored is not a run-level
error, and is counted in `discards.accessions.error`, with its message in the accession
table's `detail` column and on stderr. A usage error (exit 2) writes no summary.

`exit_code` is what the process returned, from one table shared by all five tools:

| code | meaning |
|---|---|
| 0 | success |
| 1 | the run failed (bad input, an I/O error), or its output is empty and `--allow-empty` was not given |
| 2 | the command line could not be understood, or asks for something the input cannot give |
| 3 | every accession failed with an error (`walk`) |
| 4 | the output was written, but at least one accession failed with an error (`walk`) |
| 75 | the input is not ready yet; try again later (`tile -d` on a Galaxy dataset still being produced) |
| 127 | a required program is missing or too old: the walker or sieve binary, or GraphAligner under `walk` |
| 128+N | an external program was killed by signal N (`sieve`) |

Each tool's `--help` ends with the rows it can return, in these words. A usage error (2) is
printed under the tool's usage line; every other failure is one line,
`disassembler <tool>: error: <what went wrong>`.

`--allow-empty` means one thing everywhere: an empty primary output exits 0 instead of 1. It
never forgives an error, and it does not change `status`, so a run whose alignment holds the
reference row alone reports `"status": "failed"` beside `"exit_code": 0` under that flag. For
`walk`, `tile` and `merge` the primary output is the alignment, so a run in which every
accession was flagged is an empty one. `--no-merge` leaves the same rows uncollapsed, so it
does not change which runs are empty.

### `discards`

Counts only, keyed by reason. Every reason the tool can reject something for appears,
including the ones that are zero, so that a consumer can tell "none of these happened" from
"this version did not measure it".

### `cohort`

Statistics over whatever the tool produced: counts of distinct outputs, quantiles, diversity.
Everything in it is bounded by a constant. Where a tool shows examples (the tiler's ten most
frequent haplotypes, each with up to ten sample accessions), the number shown is fixed and
does not grow with the run.

A statistic the run did not compute is `null`, with its key kept, so the shape of a tool's
summary does not depend on its flags. `walk --no-merge` and `tile --no-merge` collapse
nothing, so the figures that need a collapse are `null` there (`clean_unique_haplotypes`,
`shannon_entropy_bits` and the full-coverage fields in both, and in `tile` also
`top_haplotypes` and the folded fields), and `settings.merge` is `false`. The summary of the `merge` that
collapses those runs carries them for the whole cohort.

## What is a separate file

Anything that scales with the run is a file of its own. Each tool has one default output, named
by `-o FILE`, and writes the rest only when asked. A flag given without a path takes a name
derived from `-o`; see [File naming](#file-naming).

| tool | default (`-o`) | on request |
|---|---|---|
| `stratify` | the accession list | `--filtered-table`: the LexicMap rows of the chosen accessions |
| `walk` | the collapsed alignment, reference row first (left uncollapsed by `--no-merge`) | `--per-accession`, `--flagged`, `--accession-table`, `--reconstructed`, `--alts`, `--bubbles`, `--snv-table`, `--vcf-dir DIR` |
| `tile` | the collapsed alignment, reference row first (left uncollapsed by `--no-merge`) | `--per-accession`, `--flagged`, `--accession-table`, `--catalogue`, `--a2m` |
| `merge` | the collapsed alignment of every input, reference row first | `--accession-table`: the input and the haplotype of each accession in it |
| `sieve` | the promoted records, behind the reference row when the input has one | none |

**The accession table is where per-accession data lives.** `walk --accession-table` and
`tile --accession-table` write one row per accession, in input order, including the ones that
produced nothing, with the reason. It is the record of what was run and what became of each
accession, and it joins to the alignment through `haplotype_id`. The two tables share the
column names `accession`, `status`, `haplotype_id`, `indels`, `n_stops` and `stop_codons` and
the vocabulary of `status`. The walker's table also carries each object's `source`, `bytes`,
`sha256` and `etag`, which is what `inputs.objects` summarises.

`merge --accession-table` is a narrower table with the same key: `accession`, `input` and
`haplotype_id`, one row per accession in the merged alignment. It supplies the `haplotype_id`
that the tables of `--no-merge` runs leave empty, and joins to them on `accession`.

## File naming

`-o FILE` names the primary output. Every other file a run writes is named after it, by
replacing its final extension:

| `-o erg11.fasta` gives | |
|---|---|
| `erg11.summary.json` | the summary, always |
| `erg11.accessions.tsv` | `--accession-table` |
| `erg11.accessions.fasta` | `--per-accession` |
| `erg11.flagged.fasta` | `--flagged` |
| `erg11.haplotypes.tsv`, `erg11.a2m` | `tile --catalogue`, `tile --a2m` |
| `erg11.reconstructed.fasta`, `erg11.alts.fasta`, `erg11.bubbles.json`, `erg11.snvs.tsv` | `walk --reconstructed`, `--alts`, `--bubbles`, `--snv-table` |
| `erg11.filtered.tsv` | `stratify --filtered-table` |

A flag given with a path writes there instead. Two outputs on one path, or an output over an
input, is a usage error. Under `walk --fetch-only`, which has no alignment, `-o` names the
summary itself, and without `-o` the summary is `<unitigs-cache>/fetch.summary.json`.

## The size of a summary

Measured on real runs, with schema 3:

| run | units of work | summary |
|---|---|---|
| `walk`, one accession (`SRR8209082` against HIV-1 *pol*) | 1 | 3.7 KB |
| `tile`, *C. auris* ERG11 | 8,395 accessions | 8.5 KB (2.76 MB under schema 2) |
| `stratify`, SARS-CoV-2 kmindex shards | 5,138,371 accessions | 1.7 KB |
| `merge`, the ERG11 cohort tiled as three pieces | 7,498 accessions | 1.1 KB |
| `sieve`, the ERG11 alignment | 283 records | 1.1 KB |

The walker's summary is the same size for one accession as for twenty thousand, because every
member is a count, a quantile or a setting.

Sequences are identified by `seq_sha256` wherever one is named (the accession tables, the
reference list): lowercase hex, sha256 of the uppercase sequence with no header and no line
breaks. This answers equality between runs, counting distinct outputs, and joining a row to its
FASTA record.

## Stability

`schema` is the contract. Within a schema version, fields are only ever added, never renamed
and never removed, and a consumer that does not recognise a field ignores it. A change that
breaks a reader increments `schema`.

**0.2.0 writes schema 3.** Schemas 1 and 2 were written only by development builds on the way
to 0.2.0 and were never in a release; 0.1.x summaries carried no `schema` member at all. What
separates 3 from 2 is one removal: `records[]`, the per-unit rows, is gone from every
summary, and its content is in the accession tables.

Summaries are byte-comparable between runs once the volatile fields are masked.
`bench/mask_summary.py`, which `bench/check_golden.sh` runs before diffing, replaces:

- `tool.version`, `tool.disassembler` and each `tool.external[].path`;
- `inputs.source.id` and `inputs.source.kind`;
- `run.started`, `run.wall_seconds` and `run.stage_seconds`.

With `--table` it masks a walker accession table instead: the `source` and `etag` columns,
which differ between a cold fetch and a cached one.

Everything else is gated. `inputs.objects`, and the table's `bytes` and `sha256`, are
deliberately not masked, because they are the input the run consumed and must not move;
neither is the table's `revalidated` column. Masking `tool.version` is what makes the fixtures
survive a version bump, so the gate does not catch a version regression on its own; the
version floors in `src/disassembler/resolve.py` are what do.

## Per-tool contents

| tool | unit of work | `inputs` adds | `discards` | `cohort` |
|---|---|---|---|---|
| `stratify` | one accession of the discovery output | `format` (what the input was recognised as), `records` (the kmindex records or LexicMap queries it held) | `bins.underfilled`; `accessions.not_selected`; `input`: what was dropped while reading | accessions available and selected, the score range, and per bin the requested, available and selected counts |
| `walk` | one accession | `grid`, `objects` | three groups: `accessions` (twelve outcomes, among them `unplaced`, `flagged_frameshift`, `flagged_premature_stops` and `clean_partial`, the rows `--require-full-length` left out), `alleles` (eight reasons an alternative was rejected) and `minority_sites` (nine reasons the primary still carries the rarer allele) | reconstructed and clean counts, distinct haplotypes, wild-type count and fraction, entropy (raw and full-coverage), coverage and identity quantiles, counts of alternatives, bubbles and SNV sites |
| `tile` | one accession | nothing | `rows` (five reasons a table row was unusable) and `accessions` (four flags) | tiers, quantiles, entropy (raw, full-coverage and folded), wild-type count and fraction, the ten most frequent haplotypes |
| `merge` | one accession counted in an input | `alignments`: how many inputs were read (`n`), how many in each form (`per_accession`, `collapsed`), how many had their own run's summary beside them (`with_summary`) and of those how many record an exit code other than 0 (`nonzero_exit`), and how many pairs look like one run given in both forms (`both_forms`) | `accessions.clean_partial`: rows of `tile --include-partials` passed over | clean count, distinct haplotypes, accessions with trusted indels, wild-type count and fraction, entropy, under the names `walk` uses |
| `sieve` | one input record | nothing | `records`: `exact_duplicates` (null under `--no-dedup`, where copies are not counted apart), `failed_gates`, `no_kmers`, `not_promoted` | records in, unique and promoted, and whether a reference row was carried through; `wildtype_restored`, the wild-type rows (`tag=WT`) written although the sieve had not promoted them, null when the input has none; under `--month-partition`, how many records carry a month (`dated`) and how many months there are (`months`), both null otherwise |

## Migration from the 0.1.x summaries

- **One file name.** `summary.json`, `bins_summary.json`, `<prefix>.summary.json` and
  `<query stem>_walker_summary.json` all become `<stem>.summary.json`, named after `-o`.
- **No per-accession content.** The walker's `results` array and the tiler's ledger are the
  accession tables (`--accession-table`). The walker's `skipped.tsv` is the same table: an
  accession that produced nothing is a row with its `outcome` and the reason in `detail`.
- **No sequence.** `seq` is gone from the summary. Sequences are in the FASTA outputs, and the
  walker's table identifies each by `seq_sha256` and `length`.
- **Top-level keys moved into blocks.** The walker's `logan_walker`, `graphaligner`,
  `references`, `settings`, `total`, `success` and `bubble_events` are now under `tool`,
  `inputs`, `settings`, `run` (`n_records`, `n_ok`) and `cohort`.
- **`n_ok` counts rows in the primary output.** For `walk` that is accessions in the
  alignment (reconstructed, placed on the reference grid and clean), where 0.1.x counted
  reconstructions. `cohort.reconstructed` is the old number.
- **Bubbles are counted as allele sets**, not as the (fork, merge) pairs an allele set was
  found between, and the gate is depth-relative, so counts fall on deep samples. Bubble counts
  are not comparable with 0.1.x.
- **`no_links` and `unplaced` are new outcomes.** `no_links`: the unitig object carried no
  `L:` adjacency at all, so nothing could be walked across unitigs. `unplaced`: a primary was
  reconstructed but could not be placed on the reference grid. Both are negatives, not errors,
  and both are counted under `discards.accessions`.
- **Two walker exit codes moved.** A command line the walker refuses exits 2, as it does in
  the other tools, where 0.1.x returned 1. A GraphAligner that is missing or will not
  start exits 127, where 0.1.x returned 1.
- **Removed commands write nothing.** `harvest`, `fetch`, `msa` and the three composites are
  gone, and with them the per-target score files, the composite manifests and the `msa`
  summary. `walk --fetch-only` writes the summary `fetch` used to.
- **Per-object fetch metadata.** `source`, `bytes`, `sha256` and `etag` are columns of the
  walker's accession table. `last_modified` and `fetched_at` are no longer reported; a run
  with `--unitigs-cache` keeps them in each cached object's `.provenance` file.
