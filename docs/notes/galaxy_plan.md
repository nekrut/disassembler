# Galaxy workflows: the plan

**Status:** first written 2026-11-18 for the six 0.1.0 wrappers, when three workflows were
planned, one per composite subcommand. Rewritten 2026-12-08 for 0.2.0, which has no composites
and four tools. Nothing here is built yet. The tools themselves are described in
[`../galaxy.md`](../galaxy.md).

## The two workflows

Two workflows are planned, one per route. Since 0.2.0 has no subcommand that runs several
stages, a workflow is the only place the sequence of steps is written down.

```text
kmindex route:   kmindex_query -> [stratify] -> walk -> [sieve] -> tree
LexicMap route:  LexicMap search -> [stratify] -> tile -> [sieve] -> tree
```

- **`stratify` is optional.** `walk` reads a kmindex result or a LexicMap table directly, and
  `tile` reads a LexicMap table. `stratify` is connected to choose part of a result (score
  bins), to pick one query record out of several, or to write the list that a scattered `walk`
  is split from (see [Scatter](../galaxy.md#scatter)). On the LexicMap route its
  `--filtered-table` output is what goes into `tile`.
- **`sieve` is optional**, and is whether the sieve step is connected. It takes either
  engine's alignment and passes the reference row through.
- **The tree is not ours.** Both engines write a finished alignment on the reference's
  coordinates, so the last step is a tree tool Galaxy already has.
- **The two routes can share a cohort.** One `stratify --filtered-table` on a LexicMap result
  gives a list for `walk` and a table for `tile`, so the two engines can be run on the same
  accessions and compared.

For cohorts, the SNV table is the scalable variant output; a merged multi-sample VCF can be
built with the IUC `bcftools merge` tool from the walker's per-accession VCFs.

## Questions still open

- **Combining a scattered run.** Each `walk` job collapses its own rows, so the per-job
  default outputs cannot simply be concatenated. The per-accession alignments can, but nothing
  then re-collapses them into haplotypes with counts across jobs.
- **A dedicated Logan Galaxy instance.** usegalaxy.org charges user storage and rate-limits
  API calls. A dedicated instance would make a unitig cache (`walk --fetch-only`) worth
  wrapping, perhaps as a data manager, and could allow a larger default `--max-size-mb`.
- **Metadata.** At SARS-CoV-2 scale a random subset of millions of candidates is not very
  informative; joining SRA metadata (date, platform, country) before stratifying would make
  it so. That belongs in the workflow, not in disassembler.
