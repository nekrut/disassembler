# disassembler on Galaxy

**Status: planned, nothing published.** There are no disassembler tools on the Tool Shed yet.
Wrappers for 0.1.0 were proposed in
[galaxyproject/tools-iuc#8800](https://github.com/galaxyproject/tools-iuc/pull/8800), which is
closed: it wrapped six subcommands, three of which no longer exist. The suite for 0.2.0 is
being rewritten around the four tools below. This page describes the plan and the things about
the tools that a wrapper, or anyone running them inside a job, has to account for.

Until the tools exist, the command line is the way to run disassembler on data that is in
Galaxy: `disassembler tile -d <dataset id>` reads a LexicMap table straight from a history
(see [`tiler.md`](tiler.md#input)), and a kmindex result downloaded from one is read by
`stratify` and `walk` as it is.

## The planned tools

One Galaxy tool per subcommand, each a thin wrapper around the same command a terminal user
runs, so the two stay in sync. All four install the one `disassembler` Bioconda package (see
[`packaging.md`](packaging.md)).

| tool | wraps | input | default output |
|---|---|---|---|
| `disassembler_stratify` | `stratify` | a kmindex JSON (one dataset or a collection of shards), a LexicMap table, or a table with an `accession` column | an accession list |
| `disassembler_walker` | `walk` | a discovery result or an accession list, plus the reference CDS | the alignment |
| `disassembler_tiler` | `tile` | a LexicMap table with all columns, plus the reference CDS | the alignment |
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

More on them, and the questions still open, in
[`notes/galaxy_plan.md`](notes/galaxy_plan.md).

## The walker in a job

- It streams unitigs from the public Logan bucket inside the job, so the Galaxy server needs
  outbound network access.
- Its default scratch directory, `/dev/shm`, is shared by every job on a node and is only
  64 MB inside a default Docker container. A wrapper sets `--scratch-dir` inside the job
  directory.
- `-w` comes from `GALAXY_SLOTS`. Memory is bounded by `-w` and `--max-subgraph-nodes`, not by
  the size of an accession, and the walker prints the bound at startup (see
  [`walker_reference.md`](walker_reference.md#memory)); disk is what `--max-size-mb` bounds
  ([`#disk`](walker_reference.md#disk)).
- `-t` stays at 1, because GraphAligner is not reproducible with more threads.
- `--max-size-mb` is worth exposing rather than fixing: it decides which accessions are in a
  result (see [`walker.md`](walker.md#choosing-the-size-cap)).
- `--unitigs-cache`, `--offline` and `--fetch-only` are not exposed. Galaxy keeps tool outputs
  as datasets, and a collection of unitig files would count against the user's storage quota.

A job whose alignment comes out empty fails unless `--allow-empty` is set, so a workflow
decides whether an empty shard is a soft or a hard failure. `--allow-empty` forgives an empty
alignment and nothing else: a job in which every accession errored fails with exit code 3
regardless, and one in which some did fails too, with 4 when the alignment has rows (see
[`walker_reference.md`](walker_reference.md#exit-status)).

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
coordinates and can be put in one file. What cannot be concatenated as it is, is the default
output: each job collapses its own rows, so the same haplotype appears once per job that saw
it, with that job's count and that job's `haplotype_00001` numbering, and each file opens with
its own reference row. For a scattered run, collect `--per-accession` (one row per clean
accession, no counts), keep one reference row, and concatenate; the accession tables and SNV
tables concatenate the same way, minus the repeated headers (a table's `haplotype_id` names a
row of its own job's alignment). Nothing in the suite re-collapses the result into haplotypes
with counts across jobs yet. With one accession per job, either set
`--allow-empty` or filter failed datasets before collecting.
