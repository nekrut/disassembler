# disassembler on Galaxy

**Status: planned, nothing published.** There are no disassembler tools on the Tool Shed yet.
Wrappers for 0.1.0 were proposed in
[galaxyproject/tools-iuc#8800](https://github.com/galaxyproject/tools-iuc/pull/8800), which is
closed: it wrapped six subcommands, three of which no longer exist. The suite for 0.2.0 is
being rewritten around the five tools below. This page describes the plan and the things about
the tools that a wrapper, or anyone running them inside a job, has to account for.

Until the tools exist, the command line is the way to run disassembler on data that is in
Galaxy: `disassembler tile -d <dataset id>` reads a LexicMap table straight from a history
(see [`tiler.md`](tiler.md#input)), and a kmindex result downloaded from one is read by
`stratify` and `walk` as it is.

## The planned tools

One Galaxy tool per subcommand, each a thin wrapper around the same command a terminal user
runs, so the two stay in sync. All five install the one `disassembler` Bioconda package (see
[`packaging.md`](packaging.md)).

| tool | wraps | input | default output |
|---|---|---|---|
| `disassembler_stratify` | `stratify` | a kmindex JSON (one dataset or a collection of shards), a LexicMap table, or a table with an `accession` column | an accession list |
| `disassembler_walker` | `walk` | a discovery result or an accession list, plus the reference CDS | the alignment |
| `disassembler_tiler` | `tile` | a LexicMap table with all columns, plus the reference CDS | the alignment |
| `disassembler_merge` | `merge` | a collection of alignments from scattered `walk` or `tile` jobs | the alignment, collapsed over all of them |
| `disassembler_sieve` | `sieve` | an alignment from either engine, or any FASTA | the thinned FASTA |

Each tool has that one output by default, and an "Optional outputs" section for the rest: the
accession table, the per-accession alignment, the flagged rows, the SNV table and so on.
Options that only make sense outside Galaxy (local caches, binary path overrides, output
paths) stay on the command line.

The discovery tools are already in Galaxy and are not part of this suite: the IUC
`kmindex_query` tool and the LexicMap search. `stratify` and `walk` read what they write,
recognised by content, so no conversion step sits between them.

There is no alignment tool and no tree tool. `walk` and `tile` write a finished alignment on
the reference's coordinates, and a tree is built from it with a tool Galaxy already has, such
as FastTree.

Two workflows are planned, one per route, each with `stratify` and `sieve` as optional steps:

```text
kmindex route:   kmindex_query -> [stratify] -> walk -> [sieve] -> tree
LexicMap route:  LexicMap search -> [stratify] -> tile -> [sieve] -> tree
```

`merge` enters when a route is scattered: `walk` is mapped over the pieces of a list with
`--no-merge`, and the collection of alignments it leaves goes through `merge` before `sieve`
(see [Scatter](#scatter)).

More on them, and the questions still open, in
[`notes/galaxy_plan.md`](notes/galaxy_plan.md).

## The walker in a job

- It streams unitigs from the public Logan bucket inside the job, so the Galaxy server needs
  outbound network access. A job without it exits 3 after its first batch of accessions (one to
  three minutes), with one line on stderr saying the bucket did not answer (see
  [`walker_reference.md`](walker_reference.md#when-the-bucket-does-not-answer)).
- Its default scratch directory, `/dev/shm`, is shared by every job on a node and is only
  64 MB inside a default Docker container. A wrapper sets `--scratch-dir` inside the job
  directory.
- `-w` comes from `GALAXY_SLOTS`, and the number of parallel downloads follows it (at most
  eight), so a wrapper sets one flag. Memory is bounded by `-w` and `--max-subgraph-nodes`, not by
  the size of an accession, and the walker prints the bound at startup (see
  [`walker_reference.md`](walker_reference.md#memory)); disk is what `--max-size-mb` bounds
  ([`#disk`](walker_reference.md#disk)).
- `-t` stays at 1, because GraphAligner is not reproducible with more threads.
- `--max-size-mb` is worth exposing rather than fixing: it decides which accessions are in a
  result (see [`walker.md`](walker.md#choosing-the-size-cap)).
- `--unitigs-cache`, `--offline` and `--fetch-only` are not exposed. Galaxy keeps tool outputs
  as datasets, and a collection of unitig files would count against the user's storage quota.

A job whose alignment comes out empty fails unless `--allow-empty` is set, so a workflow
decides whether an empty shard is a soft or a hard failure. That includes a job handed an
empty list, which is what `stratify --allow-empty` writes when nothing was selected: `walk`
takes it as an empty cohort and writes the reference row alone. `--allow-empty` forgives an empty
alignment and nothing else.

Accessions that errored are told apart by the exit code (see
[`walker_reference.md`](walker_reference.md#exit-status)). A job in which every accession
errored exits 3 and fails, whatever `--allow-empty` says. So does one in which some errored
and the rest gave no row, with exit code 1: an empty alignment is forgiven only when nothing
errored. A job in which some errored and the alignment still has rows exits 4, which on the
command line is a failure like any other nonzero code, but which the wrapper declares a
warning: the job succeeds and keeps its outputs, because the alignment it wrote is real, for
the accessions that finished. The ones that errored are missing from it. Their messages are on
the job's stderr, and the accession table, when it was asked for, lists them with the `error`
outcome. An accession Logan does not have, or one over the size cap, is not an error: it gives
no row and leaves the exit code alone.

### Scatter

A discovery result cannot be split across jobs safely: a kmindex JSON does not split by line,
and a LexicMap table split by line can put one genome's rows in two pieces. So a scattered run
starts from a list. `stratify` with no bins writes every accession of a result as a list, in
score order, and Galaxy's **Split file** tool splits that; `walk` is then mapped over the
pieces. How the list is split decides the strategy:

1. **One accession per job:** per-accession retry and provenance, but scheduler overhead
   becomes a problem above roughly 10,000 accessions.
2. **N accessions per job:** each job runs the walker's own list loop. Practical well past
   100,000 accessions, and the only realistic option at SARS-CoV-2 scale (10^5 to 10^6).
3. **One job:** the whole list in one walker run. No per-accession isolation, and no splitting:
   the discovery result can be wired into `walk` directly.

Every job places its rows on the same reference, so rows from different jobs are on the same
coordinates. What cannot be concatenated is the default output: each job collapses its own
rows, so the same haplotype appears once per job that saw it, with that job's count and that
job's `haplotype_00001` numbering. So a scattered job runs with `--no-merge`, which leaves its
alignment uncollapsed, and the collection of alignments goes to `merge`, which collapses them
as one cohort (see [`merge.md`](merge.md)):

```text
stratify -> Split file -> walk --no-merge --allow-empty (mapped) -> merge -> [sieve] -> tree
```

- **`--allow-empty` on the mapped step.** A piece in which no accession is clean then succeeds
  with an alignment holding the reference row alone, which `merge` reads as zero rows. Without
  it one empty piece fails its job and leaves a hole in the collection.
- **A piece in which some accessions errored still goes to `merge`.** Its job succeeds with a
  warning (exit 4, see above), and its alignment holds the accessions that finished, so the
  merged counts leave out the ones that errored. `merge` cannot see this in Galaxy: outside it,
  `merge` reads the summary beside each input and warns about a run that did not exit 0, but a
  dataset has no summary beside it. To find them, turn on the accession table on the mapped
  step and look for the `error` outcome, or read the stderr of jobs that ended with exit code
  4. Those accessions can be walked again as a piece of their own and merged with the rest;
  the counts are then complete, though haplotypes with equal counts may come out in a
  different order than a single job would give them. A piece with errors and no row fails its
  job (exit 3 when every accession errored, 1 otherwise) and leaves a hole in the collection
  until it is rerun.
- **Collection order is cohort order.** `merge` breaks ties between haplotypes of equal count
  by which it met first, reading its inputs in order. When the pieces are contiguous and the
  collection is in the list's order (Split file set to keep the order of the lines, not to
  alternate or randomise them), the merged alignment is byte for byte the one a single job
  over the whole list would write. Any other order changes only the order of tied haplotypes,
  never a count.
- **The accession table of the cohort** is `merge`'s optional output: the job and the
  haplotype of every accession in the alignment. The jobs' own accession tables and SNV
  tables concatenate, minus the repeated headers; under `--no-merge` their `haplotype_id`
  column is empty, and `merge`'s table fills it in, joined on `accession`.
- **`merge` does not check that the jobs agree.** A mapped step runs every job with the same
  parameters, which is what makes their rows comparable.
