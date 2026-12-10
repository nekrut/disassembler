# Troubleshooting

Failure modes by symptom, with what to do about each. The exit codes are shared by the five
tools and defined in [`summaries.md`](summaries.md#run); the walker's per-accession outcomes
are in [`walker_reference.md`](walker_reference.md#exit-status).

## The run exits non-zero

| exit | meaning | what to do |
|---|---|---|
| `1` | the run failed: an input could not be read, an I/O error, or the default output came out empty | the message says which. For an empty alignment, ask for `--accession-table`: it has one line per accession with what became of it and why. `--allow-empty` turns an empty result, and only that, into exit 0 |
| `2` | the command line was not understood | the message is under the usage line and names the argument. A 0.1.x flag or subcommand that was removed says what replaced it |
| `3` | `walk`: every accession errored | the run did not work. `--allow-empty` does not apply, and the cause is in each accession's `detail` and on stderr |
| `4` | `walk`: some accessions errored, and the alignment was written with at least one row | the alignment is real; the failures are the `error` rows of the accession table |
| `75` | `tile -d`: a Galaxy dataset was not ready (`queued`, `new`, `running`, `setting_metadata`) | wait for the dataset and run again. 75 is `EX_TEMPFAIL`, so a caller can retry it; `error` and `discarded` are not retryable and are not reported as 75 |
| `127` | a required program is missing or too old | install it, or name it: `--walker-bin`, `--sieve-bin`, or the walker's own `--graphaligner` |
| `128+N` | `sieve`: the sieve binary died on signal N | see the SIGILL entry below for 132 |
| `141` | standard output was closed early, as in a pipeline ending in `head` | expected; the walker removes its scratch directory on the way out |

## A command from 0.1.x no longer works

0.2.0 has five tools, and each writes one default output named by `-o`. What replaced what:

| 0.1.x | 0.2.0 |
|---|---|
| `reconstruct` | `walk`, then `sieve` if wanted; `walk` writes the alignment itself |
| `from-kmindex` | `stratify` on the kmindex result, then `walk` |
| `from-lexicmap` | `tile` on the LexicMap table, then `sieve` if wanted |
| `harvest` | nothing: `stratify` and `walk` read a kmindex result directly |
| `fetch` | `walk --fetch-only` |
| `msa` | nothing: `walk` and `tile` write the alignment themselves. Build a tree from it with a tool of your choice |
| `walker`, `lexicmap` | `walk`, `tile` (the old names still run, with a notice) |

Each removed subcommand, and each removed flag, exits 2 with a line saying what to use
instead. The per-tool tables are at the end of [`stratify.md`](stratify.md),
[`tiler.md`](tiler.md), [`sieve.md`](sieve.md) and in
[`walker_reference.md`](walker_reference.md#removed-in-020). The pages for 0.1.x are at the
`v0.1.1` tag.

## A tool is missing or the wrong version

- **`GraphAligner` not found.** The walker checks it at startup, before downloading anything,
  and exits 127. Put 1.0.17b on `PATH` or name it with `--graphaligner`.
- **GraphAligner is not 1.0.17b.** The run warns and continues. 1.0.19 and later drop the last
  base of every query, so haplotypes come out one base short; see
  [`notes/graphaligner_end_clipping.md`](notes/graphaligner_end_clipping.md).
- **`logan-walker` is too old.** `disassembler walk` runs `logan-walker --version` before
  using it and refuses anything below 0.2.0, with exit 127: an older walker does not know
  this command line. Update the package, or check what `--walker-bin` and
  `DISASSEMBLER_WALKER_BIN` point at.
- **The sieve binary is too old.** `disassembler sieve` needs kmer-diversity-sieve 0.3.0 or
  later and refuses an older one, with exit 127, saying which version it found. A binary that
  does not answer `--version` at all is older than that. Install a newer one, or point
  `--sieve-bin` or `DISASSEMBLER_SIEVE_BIN` at one.
- **A path was named and nothing ran (exit 127).** `--walker-bin`, `--sieve-bin` and the two
  `DISASSEMBLER_*_BIN` variables name the binary to use. If the path is not an executable
  file the run stops and says so; it does not fall back to `PATH` or to the checkout, which
  would run a different build than the one asked for. Unset the variable or fix the path.
- **The sieve binary dies with SIGILL (exit 132).** Its Makefile builds with `-march=native`,
  so a binary copied from another machine is illegal on this CPU. Rebuild it on the machine
  that runs it.
- **MAFFT and FastTree are not found.** Nothing in 0.2.0 calls either. `walk` and `tile`
  write the alignment themselves, and no tool builds a tree.

## The alignment is empty, or smaller than expected

The alignment holds clean rows only, so an accession can be found and still not be in it. Ask
for `--accession-table` and read `outcome` and `status` (`walk`) or `status` and `tier`
(`tile`); `--flagged` writes the rows that were kept out, each labelled with why. The
summary's `discards` block has the same counts for the whole run.

For `walk`, the outcomes that are not errors:

- No accession at all: the list was empty, or the discovery output held no hits. The run says
  `no accessions were given`, writes the reference row alone, and exits 1 unless
  `--allow-empty` is set.
- `no_anchors`: no unitig shares enough k-mers with the reference. The gene is not in that
  accession, or the reference is too divergent. Lowering `--min-shared-kmers` or `-k` widens
  the net.
- `no_path`: the gene is there but no walk spans `--min-cov` of the reference. Partial
  coverage, a tangled neighbourhood, or a genuinely truncated gene.
- `no_links`: the Logan object carries no `L:` adjacency at all, so nothing could be walked
  across unitigs. A property of the object, not of the sample.
- `no_logan_data`: Logan has no unitigs for the accession.
- `too_large` / `subgraph_too_large`: over `--max-size-mb`, over the parsed graph budget, over
  the free space under `--spool-dir`, or over `--max-subgraph-nodes`. The detail says which.
- `unplaced`: a primary was reconstructed and could not be put on the grid reference. It is
  too unlike it, or it was reconstructed against a panel reference that is itself too unlike
  it (the run warns about such a reference at startup), or the alignment would need more than
  256 MiB. The sequence is still in `--reconstructed`. A different `--grid-ref` may suit the
  cohort better.

And the rows that were reconstructed, placed and then kept out by the clean rules:

- `FLAGGED_FRAMESHIFT`: the reading frame stays shifted for 30 bases or more. If that is the
  biology you are after, `--allow-frameshifts` keeps those rows. If the reference is not a
  CDS, say so with `--non-coding`.
- `FLAGGED_PREMATURE_STOPS`: more premature stops than `--max-internal-stops` (default 0).
  Check `--genetic-code` first if the organism reads a stop codon as an amino acid: the
  default is 11, and TGA is Trp in code 4 and in the mitochondrial codes.
- `CLEAN_PARTIAL`: the run was given `--require-full-length` and the row does not cover the
  whole reference. It broke no rule, so it is not in `--flagged`; its sequence is in
  `--reconstructed`.

`tile` adds its own tiers (partial coverage, low-coverage fragments, mixed HSPs), described in
[`tiler.md`](tiler.md).

**The reference is refused at startup.** A coding reference with its own in-frame stop under
the selected genetic code is an error that names the codons: the stop rule would flag every
row. Fix the code, trim the reference to the CDS, or pass `--non-coding`.

## Resource and environment problems

- **`/dev/shm` is 64 MB in a default Docker container**, and that is where the walker puts its
  scratch GFA and GAF. Point `--scratch-dir` at a real directory inside the container.
- **The run is using more memory than expected.** The walker prints its bound at startup. It
  is `--max-subgraph-nodes` times about 150 bytes per compute worker, so lower `-w`
  (`--fetch-workers` follows it unless it is given). See
  [`walker_reference.md`](walker_reference.md#memory).
- **`the Logan bucket has not answered in this run`.** The walker could not reach
  `logan-pub.s3.amazonaws.com`: the machine has no outbound network, a firewall is in the way,
  or a proxy is needed and not set (`HTTPS_PROXY` is honoured). It stops fetching after its
  first batch of accessions and reports the ones it did not try as errors, so the run exits 3,
  or 4 when the cache supplied some rows. When the message says `for N minutes` the bucket
  went quiet in the middle of a run: rerun the same list, with `--unitigs-cache` so what was
  fetched is kept. See
  [`walker_reference.md`](walker_reference.md#when-the-bucket-does-not-answer).
- **The disk filled.** Downloads and the adjacency spool both go under `--spool-dir`, which
  defaults to `--unitigs-cache` when set and the system temp directory otherwise. A write that
  runs out of space is reported as `too_large` for that accession rather than failing the run.
  Point `--spool-dir` somewhere with room; do not point it at `--scratch-dir`, which is tmpfs.
- **A `logan-walker.<pid>.<suffix>` directory was left behind.** A run killed outright cannot
  clean up; the next run with the same `--scratch-dir` sweeps it. Directories left by 0.1.x
  carry no lock and are never swept, so clear those once by hand.

## Cache problems

- **`parse failed: Unknown frame descriptor` on a cached accession.** The cached file is not a
  zstd object, usually a proxy's error page saved under the accession's name. The walker now
  detects this, removes the entry and downloads it again; under `--offline` it refuses and
  names the file for you to inspect.
- **A cache miss is reported as an error under `--offline`.** Either the accession was never
  fetched, or its `.unitigs.absent` note was deleted. Refill the cache with
  `disassembler walk --fetch-only`.
- **`replaced` in the accession table's `revalidated` column.** Logan's `u/` objects are
  mutable, and the bucket now serves different bytes than the cache held. This run used the
  new object; an earlier run of the same command did not. See
  [`walker.md`](walker.md#--revalidate).

## A run was killed

A `walk` that dies leaves `<-o stem>.partial.fasta` and `<-o stem>.journal.jsonl` beside where
the alignment would have been. The FASTA holds every haplotype finished before the run died,
as reconstructed, byte-identical to what `--reconstructed` would have carried; the journal has
one line per finished accession. The alignment, the summary and every on-request output come
only from a run that reaches the end. Use the journal's `acc` column as the list of accessions
a rerun can leave out. Both files are removed on a clean finish, so finding them means a run is
in flight or one died here.

The other four tools write each output at its final path only once it is complete, so a
killed run leaves nothing half-written under a name you asked for.

## The results look wrong

- **Every frequency is empty and the prune did nothing.** The unitig file may carry no
  abundance field. The accession table reports this as `abundance_missing`, and the summary
  as a count of affected accessions. Without abundance, every depth-based stage is inert.
- **`mixed` is 1 for an accession.** The route crossed two or more two-allele sites, so the
  published sequence is a combination nothing in the data links. The alleles it chose between
  are in `--alts` and the VCF. See [`walker.md`](walker.md#what-the-primary-is).
- **`bias_uncorrected` is 1.** The prune ran and its result was thrown away, so the
  first-pass route stands with the aligner's reference pull still in it. Common on amplicon
  data with uneven coverage. See
  [`notes/intra_accession_variance.md`](notes/intra_accession_variance.md).
- **A frequency looks too high.** `ka:f` is clipped at 25,000 in the Logan files, so a fork
  whose major branch is clipped reports every minor allele as more frequent than it is. Those
  rows carry `KaSat` in the VCF FILTER column and `ka_saturated` in the SNV table.
- **A codon in a `walk` row holds one or two `-`.** The nucleotide placement put a gap inside
  it. The accession table's `split_codons` lists them, and `--align-aa` places gaps by codon.
  At the very end of a row it is usually a primary a base or two short of the reference.
- **Many haplotypes are carried by one accession each, and differ only in where their `-`
  are.** A row that stops short of an end of the gene is a haplotype of its own. Compare
  `clean_unique_haplotypes` with `clean_unique_haplotypes_full_coverage` in the summary; if
  they differ, `--require-full-length` on `walk` or `tile` keeps the short rows out. See
  [`walker.md`](walker.md#collapsing).
- **SNV positions moved against a 0.1.x multi-reference run.** They are on the grid
  reference now, for every accession, where 0.1.x used each accession's own winning
  reference. The `anchor` column says which reference that was.
- **The sieve dropped most of the cohort.** Its threshold is a divergence, not a count. See
  [`sieve.md`](sieve.md#choosing-the-threshold).
- **The sieve output has fewer accessions than the input, summed over `count=`.** The sieve
  thins haplotypes and does not re-add the counts of the rows it drops to the ones it keeps.
  A kept row's `count=` is its own.
- **A cohort run in pieces has the same haplotype in every piece's alignment.** Each run
  collapses its own rows, so the pieces' default outputs carry per-run counts and per-run
  `haplotype_NNNNN` ids and cannot be concatenated. `disassembler merge` collapses them as one
  cohort, and `--no-merge` on the runs leaves their alignments in the form it reproduces a
  single run from. See [`merge.md`](merge.md).
- **`merge` says "a sieve has thinned it".** The input was sieved before it was merged, and
  the rows the sieve dropped took their counts with them. Merge the alignments as `walk` or
  `tile` wrote them, then sieve the merged one.
- **`merge` warns that an input "is from a run that exited 4".** That piece's job stopped
  short: some of its accessions errored, and they are not in the merged alignment. The piece's
  accession table says which; rerun the piece, then merge again.
- **`haplotype_id` is empty for every accession, and the summary's haplotype count is
  `null`.** The run was given `--no-merge`, so it numbered and counted nothing.
  `disassembler merge --accession-table` writes the ids for the merged alignment.

## `merge` refuses an input

`merge` reads alignments as `walk`, `tile` and `merge` wrote them, and says in one line why a
file is not one. The cases are listed in [`merge.md`](merge.md#what-it-refuses); the usual
ones:

- **"does not open with a reference row".** The file is another output of the run: the
  flagged rows, the reconstructed sequences, an A2M or an accession table. A glob over a
  run's directory picks these up; name the alignments, or keep them in a directory of their
  own.
- **"is here and in ...; an accession counts once".** Two inputs hold the same accession: a
  piece given under two names, overlapping lists, or a run's `-o` under `--no-merge` beside
  its own `--per-accession` file.
- **"it has been sieved or cut short".** A collapsed alignment's counts no longer add up to
  its reference row's. Merge first, then sieve.
- **"rows on different references share no grid".** The runs were not given the same `--ref`
  (the message carries both lengths and a digest of each sequence), or `walk` was given a
  different `--grid-ref`.
