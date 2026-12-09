# Documentation

`disassembler` reconstructs one gene's coding sequence from public sequencing data, either by
walking Logan's unitig graphs or by tiling a LexicMap search, and writes the result as one
alignment on the reference's coordinates. These pages document what each of its five tools
does, what it writes, and the measurements the defaults rest on. The project overview is in
the [top-level README](../README.md).

## Start here

| if you want to | read |
|---|---|
| reconstruct a gene from SRA accessions, through Logan's unitig graphs | [`walker.md`](walker.md) |
| look up a `walk` flag, output file or exit code | [`walker_reference.md`](walker_reference.md) |
| reconstruct it from a LexicMap search instead | [`tiler.md`](tiler.md) |
| choose which accessions of a search result to run | [`stratify.md`](stratify.md) |
| run a cohort as several jobs and combine their alignments | [`merge.md`](merge.md) |
| thin an alignment of near-duplicates | [`sieve.md`](sieve.md) |
| parse any tool's summary programmatically | [`summaries.md`](summaries.md) |
| work out why a run failed, or what replaced a 0.1.x command | [`troubleshooting.md`](troubleshooting.md) |

A first pass through the suite reads naturally as the top-level README, then `walker.md` or
`tiler.md`, whichever engine you are using. Everything else is reference.

## The tools

- [`stratify.md`](stratify.md): `stratify`, which turns a kmindex or LexicMap result into an
  accession list, whole or sampled by score.
- [`walker.md`](walker.md): `walk` and the `logan-walker` binary behind it. What it does, how
  to run it, the alignment and the clean rules, several references, the offline cache, and
  what its output can and cannot be read as.
- [`walker_reference.md`](walker_reference.md): every flag, every output file, the accession
  table's columns, the exit statuses, and the memory and disk model.
- [`tiler.md`](tiler.md): `tile`, the LexicMap route, and its six tiers.
- [`merge.md`](merge.md): `merge`, which collapses the alignments of several `walk` or `tile`
  runs into one, and `--no-merge`, which leaves a run's alignment for it.
- [`sieve.md`](sieve.md): `sieve`, diversity thinning, and how to choose its threshold.
- [`summaries.md`](summaries.md): the summary JSON every tool writes, its schema versioning,
  and the exit codes the five tools share.

## Operations

- [`troubleshooting.md`](troubleshooting.md): failure modes by symptom.
- [`galaxy.md`](galaxy.md): the Galaxy tools that are planned, and what running in a job
  involves.
- [`packaging.md`](packaging.md): the three Bioconda packages, the pinned tools, and the
  release checklist.

## Examples

- [`examples/vcf_example.md`](examples/vcf_example.md): intra-host SNVs on a Zika NS5 cohort,
  from the walker's VCFs to a site-by-accession matrix, with the data under
  [`examples/zika_ns5/`](examples/zika_ns5/).

## Notes

Investigations that explain a default or a pin. Each one opens with what it found, when, and
whether the behaviour it describes is still current. They are evidence, not instructions, and
they show commands as they were run at the time: a note written before 0.2.0 uses that
release's flag and file names.

- [`notes/contigs_vs_unitigs.md`](notes/contigs_vs_unitigs.md): why the walker streams unitigs
  rather than Logan's assembled contigs.
- [`notes/intra_accession_variance.md`](notes/intra_accession_variance.md): why path walking
  can take the reference-matching minority allele, and what the pruning and majority-preference
  defaults do about it.
- [`notes/graphaligner_end_clipping.md`](notes/graphaligner_end_clipping.md): why GraphAligner
  is pinned to 1.0.17b.
- [`notes/sieve_calibration.md`](notes/sieve_calibration.md): why the sieve's wrapper defaults
  differ from the binary's own.
- [`notes/galaxy_plan.md`](notes/galaxy_plan.md): the Galaxy workflows that are planned but not
  built.

Related documentation elsewhere in the repository: [`../bench/README.md`](../bench/README.md)
for the golden gate and the benchmarks, [`../walker/README.md`](../walker/README.md) for the
walker's source layout, [`../queries/README.md`](../queries/README.md) for the shipped marker
CDSs, and [`../panels/README.md`](../panels/README.md) for the multi-reference panels.
