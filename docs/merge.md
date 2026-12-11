# Merging the alignments of several runs

`disassembler merge` collapses the alignments of several `walk` or `tile` runs into one: the
reference row, then each distinct clean row with the number of accessions carrying it across
every input. It is the last step of a cohort that was run in pieces.

It exists because the collapse inside `walk` and `tile` is per run. A cohort split over ten
jobs comes back as ten alignments, each with its own counts and its own `haplotype_00001`, and
they cannot be concatenated: the same haplotype appears once per job that saw it. `merge`
reads the alignments and collapses their rows together by the rule the engines use themselves,
so the result is the alignment one run over the whole cohort would have written.

## Running it

```bash
# Each job leaves its alignment uncollapsed, and one merge collapses them all
disassembler walk --ref gene.fasta --input part_01.txt -o parts/part_01.fasta --no-merge --allow-empty
disassembler walk --ref gene.fasta --input part_02.txt -o parts/part_02.fasta --no-merge --allow-empty
disassembler merge --input parts/part_01.fasta parts/part_02.fasta -o merged.fasta
```

| flag | meaning |
|---|---|
| `-i, --input <FILE>...` | the alignments to merge, plain or gzipped. Give several after one flag, or repeat the flag; `-` reads standard input, once, and a pipe (`<(zcat part.fasta.gz)`) is read once too. They are read in the order given |
| `-o, --output <FILE>` | the merged alignment; the summary is written beside it as `<-o stem>.summary.json`. An output that lands on an input is refused, but `merge` never reads the reference file, so it cannot tell when `-o` names it: give the merged alignment a name of its own |
| `--accession-table [<FILE>]` | on request: one line per accession in the alignment, with the input it came from and the haplotype it joined (`<-o stem>.accessions.tsv`) |
| `--no-summary` | do not write the summary |
| `--allow-empty` | exit 0 when no input holds a clean row |

```text
[merge] 3 alignment(s) on candida_auris_erg11 (1,575 nt): 3 per-accession, 0 collapsed
[✓] merge: 7,498 accession(s) as 283 haplotype(s) -> erg11.fasta
```

It needs no reference file and no settings: the reference is the row every input opens with,
and the clean rules were applied by the runs that wrote the rows. It exits 0, 1 or 2 with the
meanings every tool shares (see [`summaries.md`](summaries.md#run)).

## What it reads

An input is an alignment as `walk`, `tile` or `merge` wrote it, in either of its two forms.
Which form a file is in is read from its reference row, never from its name, and the two can
be mixed in one merge:

| form | written by | reference row | each row counts |
|---|---|---|---|
| per accession | `-o` of a run with `--no-merge`, or `--per-accession` of any run | no `count=` | 1 |
| collapsed | `-o` of a default run, or of `merge` | `count=<n>` | its own `count=` |

Per accession:

```text
>REFERENCE_zika_ns5 len=2709 type=reference
>SRR6251963 cov=1.0000 pid=99.78 status=CLEAN_FULL_LENGTH
```

Collapsed:

```text
>REFERENCE_zika_ns5 len=2709 count=4 type=reference
>haplotype_00001 count=2 freq=0.50000 tag=variant_rank_1
```

**Prefer the per-accession form.** It is what `--no-merge` writes, and it is the form that
reproduces a single run exactly, lets a repeated accession be caught, and can fill
`--accession-table`. The collapsed form is accepted so that runs already done can be merged
without rerunning them: its counts are exact, and that is all it carries.

What is not an alignment is refused rather than guessed at: the `--flagged` rows, the
`--reconstructed` sequences, an A2M, and an alignment that `sieve` has thinned (its reference
row says so). Clean-partial rows, which `tile --per-accession
--include-partials` writes, are passed over and counted, because the alignment holds
full-length rows only.

## What it writes

**The alignment**, in the format of a default `walk` or `tile` run, so everything that reads
one reads this: `sieve`, a tree builder, or another `merge`.

```text
>REFERENCE_candida_auris_erg11 len=1575 count=7498 type=reference
>haplotype_00001 count=3111 freq=0.41491 tag=variant_rank_1
>haplotype_00002 count=1704 freq=0.22726 tag=variant_rank_2
...
```

A haplotype is a row plus its trusted indels, as in the engines: two accessions that differ
only by an insertion are two haplotypes with identical rows and different headers. An indel
marked `(edge)` in a per-accession header is not trusted and does not split a haplotype.
`count`, `freq`, the rank in `haplotype_NNNNN` and `tag` are all computed afresh; nothing is
carried over from an input's own numbering.

**`--accession-table`** says which haplotype each accession joined, which the runs' own tables
cannot (under `--no-merge` their `haplotype_id` column is empty, since no run knows the final
numbering):

```text
accession   input                 haplotype_id
SRR6251963  parts/part_01.fasta   haplotype_00002
SRR6251967  parts/part_01.fasta   haplotype_00003
SRR6251979  parts/part_02.fasta   haplotype_00001
```

One line per accession in the alignment, in the order read. It joins to the runs' accession
tables on `accession`. It needs every input in the per-accession form, because a collapsed
alignment does not say which accessions it counted.

**The summary** follows the contract every tool writes to ([`summaries.md`](summaries.md)):
the reference, how many inputs of each form were read, how many clean-partial rows were passed
over, and the cohort statistics a single run reports (`clean`, `clean_unique_haplotypes`,
`clean_with_indels`, `wildtype_count`, `wildtype_fraction`, `shannon_entropy_bits`).
`run.status` is about yield, as in `walk` and `tile`: `ok` when every row read is in the
alignment, `partial` when clean-partial rows were passed over, and `failed` when no input
held a clean row, which `--allow-empty` turns into exit 0 without changing the status.

## When the result equals a single run

Counts never depend on how the cohort was cut. The order of haplotypes with equal counts does:
the engines break a tie by which haplotype was met first, and so does `merge`, across the
inputs in the order given. So:

- **Per-accession inputs that are contiguous pieces of the cohort, given in the cohort's
  order, merge to the bytes a single run writes to `-o`.** Checked on real data: a LexicMap
  table of 8,395 runs tiled as three pieces, and eight Zika runs walked as two jobs, each
  merge identical to the whole cohort run at once, haplotype ids included.
- **Any other order, or collapsed inputs, give the same haplotypes with the same counts**,
  and may list haplotypes of equal count in a different order, which also moves their
  `haplotype_NNNNN` ids. Nothing else differs.

Two things quietly change the order:

- A shell glob sorts by character, so `parts/part_*.fasta` reads `part_10` before `part_2`.
  Number the pieces with leading zeros (`split -d -a 3` does).
- `walk` sorts the accessions of a discovery result (a kmindex JSON or a LexicMap table) by
  score in every run, so pieces of the *result* are each reordered. Cut the cohort from the
  list `stratify` writes instead, as below.

## A cohort in pieces

**`walk`**, scattered over a scheduler:

```bash
# The whole cohort as one list, in the order a single run would walk it
disassembler stratify --input kmindex_result.json -o cohort.txt
# Contiguous pieces of 500 accessions: parts/part_000.txt, parts/part_001.txt, ...
mkdir -p parts && split -l 500 -d -a 3 --additional-suffix=.txt cohort.txt parts/part_
# One job per piece (here a loop; on a cluster, one array task each)
for p in parts/part_*.txt; do
    disassembler walk --ref gene.fasta --input "$p" -o "${p%.txt}.fasta" \
        --no-merge --allow-empty --accession-table
done
# Every piece must have finished: one that did not exit 0 has written what it did finish
for p in parts/part_*.txt; do
    grep -qs '"exit_code": 0,' "${p%.txt}.summary.json" || echo "not finished: $p"
done
# One collapse over all of them
disassembler merge --input parts/part_*.fasta -o merged.fasta --accession-table
```

`--allow-empty` on the jobs keeps a piece in which no accession was clean from failing its job:
its alignment is the reference row alone, which `merge` reads as zero rows. It forgives an
empty alignment and nothing else, so a job in which an accession errored still fails (exit 4,
or 3 when every one did). **That job has still written an alignment**, holding the accessions
it finished, at the name the glob picks up. The check before the merge is what finds it: a
piece whose summary is missing, or records an exit code other than 0, is rerun first. `merge`
looks too, where it can (see [what it warns about](#what-it-warns-about)), but it merges
what it is given. The jobs' accession tables (`parts/part_*.accessions.tsv`, one line per
accession whatever became of it) concatenate, minus the repeated header lines, and so do
their SNV tables.

**`tile`**, when a search was run in batches and left several LexicMap tables:

```bash
for t in hits_*.tsv.gz; do
    disassembler tile --ref gene.fasta --input "$t" -o "tiled/$(basename "$t" .tsv.gz).fasta" \
        --no-merge --allow-empty
done
disassembler merge --input tiled/*.fasta -o merged.fasta
```

`--allow-empty` does here what it does for `walk`: a table in which no accession is clean and
full-length writes the reference row alone instead of failing. A table holding only weak hits
often has none.

One LexicMap table does not need this: `tile` streams it in one pass. If a table is cut by
hand, cut it where the accession changes. A run whose rows land in two pieces is tiled twice,
each time from part of its hits, and `merge` refuses an accession it meets in two inputs only
when both copies came out clean.

**Runs already done**, collapsed: give their default outputs. The counts are exact.

```bash
disassembler merge --input batch1/aln.fasta batch2/aln.fasta -o merged.fasta
```

**Then sieve, never before.** `sieve` reads the merged alignment like any other. A thinned
alignment has lost rows, so it is not an input for `merge`: the sieve records what it dropped
in the reference row (`sieved=256/283`, rows kept of rows read), and `merge` refuses a file
that carries it.

## What it refuses

Each of these ends the run with exit 1, one line naming the file, and nothing written but a
summary that says so. An existing `-o` is left as it was.

| refusal | why |
|---|---|
| a file that does not open with a reference row | it is not an alignment of this suite |
| a reference whose id or sequence differs from the first input's | rows on different references share no grid |
| a reference row whose `len=` is not its sequence's length, or a second reference row in one file | the file was cut short, or alignments were concatenated by hand |
| a row that is not the reference's length, or whose header is not of its file's form | the same |
| an accession met twice across per-accession inputs | it would be counted twice |
| a collapsed input whose counts do not add up to its reference row's `count=`, or that holds one haplotype twice | it was sieved, edited or cut short |
| an input whose reference row says a sieve dropped rows (`sieved=<kept>/<read>`), in either form | the rows it dropped took their counts with them |

Three things are usage errors (exit 2): an input given twice, an output that would overwrite
an input (under any name: a symlink to it is the same file), and `--accession-table` with a
collapsed input.

## What it warns about

Two things are warnings on standard error, counted in the summary under
`inputs.alignments`, and never change the exit code:

- **One run in both forms** (`both_forms`): a collapsed input and a per-accession input that
  hold the same haplotypes with the same counts. That is what one run given twice looks like,
  which a glob over a run's directory does (`aln.fasta` and `aln.accessions.fasta`), and it
  would count that run twice. It is not refused, because two small pieces of a cohort can
  legitimately look the same.
- **A piece whose run did not exit 0** (`nonzero_exit`): an alignment does not say what its
  run failed to finish, but the summary beside it does. For each input file, `merge` reads
  `<input stem>.summary.json` when it is there and is that alignment's own (written by `walk`,
  `tile` or `merge`, on the same reference, for the same number of accessions), and warns
  when it records an exit code other than 0, with the number of accessions that errored.
  `with_summary` is how many inputs had such a summary, so 0 there means nothing was checked:
  standard input, a pipe, a run under `--no-summary` and a Galaxy dataset have none.

## What it cannot check

- **That the runs agree.** The rows were judged clean by the runs that wrote them. `merge`
  cannot see whether those runs shared their clean rules (`--min-cov`,
  `--require-full-length`, `--max-internal-stops`, `--allow-frameshifts`, the genetic code)
  or even their engine, and
  the alignment format does not record it. The runs' own summaries do, under `settings`.
- **A repeated accession in collapsed inputs.** A collapsed alignment names no accessions, so
  the same run counted in two of them cannot be seen.
- **Completeness.** A missing piece is a smaller cohort, not an error, and so is a piece
  whose job stopped early with no summary to say so. The summary's `inputs.alignments.n` and
  `cohort.clean` are the numbers to compare with what was sent out.
- **A file thinned by something else.** The sieve marks what it thins; an uncollapsed
  alignment cut down by hand or by another tool carries no count that would show it. That is
  also what makes dropping accessions from one on purpose possible.

It does not write a catalogue or an A2M. `tile --catalogue` and `tile --a2m` describe the
haplotypes of one run, and are not available from a cohort tiled in pieces.
