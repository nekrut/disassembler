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
disassembler walk --ref gene.fasta --input part_01.txt -o parts/part_01.fasta --no-merge
disassembler walk --ref gene.fasta --input part_02.txt -o parts/part_02.fasta --no-merge
disassembler merge --input parts/part_01.fasta parts/part_02.fasta -o gene.fasta
```

| flag | meaning |
|---|---|
| `-i, --input <FILE>...` | the alignments to merge, plain or gzipped. Give several after one flag, or repeat the flag; `-` reads standard input, once. They are read in the order given |
| `-o, --output <FILE>` | the merged alignment; the summary is written beside it as `<-o stem>.summary.json` |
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
`--reconstructed` sequences, an A2M, and an alignment that `sieve` has thinned (its counts no
longer add up to its reference row's). Clean-partial rows, which `tile --per-accession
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
# One collapse over all of them
disassembler merge --input parts/part_*.fasta -o gene.fasta --accession-table
```

`--allow-empty` on the jobs keeps a piece in which no accession was clean from failing its job:
its alignment is the reference row alone, which `merge` reads as zero rows. It forgives an
empty alignment and nothing else, so a job in which an accession errored still fails. The
jobs' accession tables (`parts/part_*.accessions.tsv`, one line per accession whatever became
of it) concatenate, minus the repeated header lines, and so do their SNV tables.

**`tile`**, when a search was run in batches and left several LexicMap tables:

```bash
for t in hits_*.tsv.gz; do
    disassembler tile --ref gene.fasta --input "$t" -o "tiled/$(basename "$t" .tsv.gz).fasta" --no-merge
done
disassembler merge --input tiled/*.fasta -o gene.fasta
```

One LexicMap table does not need this: `tile` streams it in one pass. If a table is cut by
hand, cut it where the accession changes. A run whose rows land in two pieces is tiled twice,
each time from part of its hits, and `merge` refuses an accession it meets in two inputs only
when both copies came out clean.

**Runs already done**, collapsed: give their default outputs. The counts are exact.

```bash
disassembler merge --input batch1/gene.fasta batch2/gene.fasta -o gene.fasta
```

**Then sieve, never before.** `sieve` reads the merged alignment like any other. A thinned
alignment has lost rows, so it is not an input for `merge`.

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

Three things are usage errors (exit 2): an input given twice, an output that would overwrite
an input, and `--accession-table` with a collapsed input.

One thing is a warning: a collapsed input and a per-accession input that hold the same
haplotypes with the same counts. That is what one run given in both forms looks like, which a
glob over a run's directory does (`gene.fasta` and `gene.accessions.fasta`), and it would
count that run twice. It is not refused, because two small pieces of a cohort can
legitimately look the same.

## What it cannot check

- **That the runs agree.** The rows were judged clean by the runs that wrote them. `merge`
  cannot see whether those runs shared their clean rules (`--min-cov`,
  `--require-full-length`, `--max-internal-stops`, `--allow-frameshifts`, the genetic code)
  or even their engine, and
  the alignment format does not record it. The runs' own summaries do, under `settings`.
- **A repeated accession in collapsed inputs.** A collapsed alignment names no accessions, so
  the same run counted in two of them cannot be seen.
- **Completeness.** A missing piece is a smaller cohort, not an error. The summary's
  `inputs.alignments.n` and `cohort.clean` are the numbers to compare with what was sent out.

It does not write a catalogue or an A2M. `tile --catalogue` and `tile --a2m` describe the
haplotypes of one run, and are not available from a cohort tiled in pieces.
