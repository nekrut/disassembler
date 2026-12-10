# `stratify`: choosing a cohort

A discovery search names far more runs than anyone wants to reconstruct. A
[kmindex](https://github.com/tlemane/kmindex) query of a reference CDS against the Logan
indexes returns every SRA accession that contains enough of its k-mers, with a containment
score; a [LexicMap](https://github.com/IndexThePlanet/LexicMap) search returns every Logan
assembly with an alignment to it. `disassembler stratify` turns either result into an
accession list, optionally sampled by score, that `walk` reads directly.

```bash
# Every accession of the result, best score first
disassembler stratify --input kmindex_result.json -o cohort.txt

# 30 accessions: 10 from each of three low-score bins
disassembler stratify --input kmindex_shards/ -o cohort.txt \
    --bin 0.0:0.05:10 --bin 0.05:0.10:10 --bin 0.10:0.15:10

# From a LexicMap table, with the table rows of the chosen accessions
disassembler stratify --input hits.lexicmap.tsv -o subset.txt --bin 80:100:500 --filtered-table
```

You do not need `stratify` to feed `walk`. `disassembler walk --input` recognises the same
inputs and walks every accession, highest score first (see [`walker.md`](walker.md#running-it)).
`stratify` is for when you want fewer of them, one record of a multi-record search, or a plain
list that a scheduler or a Galaxy workflow can split across jobs. A cohort walked as several
jobs is cut from that list, each job run with `--no-merge`, and collapsed once at the end by
`disassembler merge` (see [`merge.md`](merge.md#a-cohort-in-pieces)).

## Input

`--input` takes one of four things, told apart **by content, never by file name** (a Galaxy
dataset arrives as `dataset_<id>.dat`):

| input | recognised by | score |
|---|---|---|
| a kmindex JSON | the first character is `{` | the containment score, 0 to 1 |
| a LexicMap table | a tab-separated header with an `sgenome` column | `qcovGnm`, 0 to 100 |
| any table with an accession column | a tab-separated header with an `accession` column | none, until `--column` names one |
| a bare accession list | every line is one accession | none |

Anything else is refused, with a message listing these. Every input can be plain or
gzip-compressed, and `-` reads standard input. The line `stratify` prints first says what it
recognised and how many accessions came out of it:

```text
[stratify] input: LexicMap table (hits.lexicmap.tsv), 8,912 rows, 8,395 accessions
[stratify] qcovGnm: 3.175 to 100
```

**kmindex results.** On usegalaxy.org a kmindex query runs across about 2,869 index shards and
produces one JSON file per shard; a merged result is one file of the same shape. Both work:
give the merged file, repeat `--input` for several shard files, or give a directory, whose
regular, non-hidden files are all read as shards. Several inputs are only read together when all of them are kmindex JSON.
Both of kmindex's hit shapes are read: `--format json` writes the containment ratio directly,
and `--format json_vec` writes `{"R": ratio, "P": [positions]}` for the same hit. A JSON
object of any other shape is refused, naming the level that is not a kmindex one: a flat
`{accession: score}` file is not read, and neither is one of this suite's own summaries. A hit whose
value is neither is counted and warned about, and if no numeric hit was read at all the run
fails rather than reporting an empty cohort. An accession found in several shards keeps its
best score, and a hit scoring exactly 0 is not a hit.

**Records and queries.** A kmindex query of a multi-record FASTA holds one result per record,
named by the first word of the record's header (a `phiX174` spike-in prefix is stripped, and
path separators become `_`). A LexicMap table of several queries holds them in its `query`
column. By default every record is taken together, each accession with its best score across
them, and the run says so, naming the records. `--target <NAME>` keeps one.

**Tables.** For a table, an accession's score is the highest value of the score column over
its rows. `--column <NAME>` chooses another column than `qcovGnm`, or gives a plain accession
table a score. A bare list has no score to choose.

## Selection

Without `--bin`, every accession passes through: in score order (highest first, ties broken by
accession) when the input has a score, and in file order otherwise.

Each `--bin LO:HI:N` selects up to N accessions whose score falls in `[LO, HI)`, spread evenly
across that bin's sorted range, so the pick is the same on every run.

- **Bins are in the score column's own units**: 0 to 1 for a kmindex score, 0 to 100 for
  LexicMap's `qcovGnm`. The run prints the range it found, and warns when no bin overlaps it,
  which is what `--bin 0.9:1.0:100` against a LexicMap table looks like.
- **Half-open bins.** Bins can touch without double-counting, and overlapping bins are
  refused. The exception is the top: a bin whose `HI` is the highest score present includes
  it, so `0.9:1.0:N` takes perfect kmindex matches and `90:100:N` takes complete LexicMap
  hits. That matters at scale: in a SARS-CoV-2 spike search, 274,808 accessions (5.3%) score
  exactly 1.0.
- **No backfill.** A bin with fewer than N candidates contributes what it has, and no other
  bin is topped up to compensate. The summary counts the bins that came up short.

```text
[stratify] input: LexicMap table (hits.lexicmap.tsv), 8,912 rows, 8,395 accessions
[stratify] qcovGnm: 3.175 to 100
       [0.0, 80.0): 5 of 5 requested (712 available)
     [80.0, 100.0]: 10 of 10 requested (7,683 available)
[stratify] 18 table rows of the chosen accessions -> subset.filtered.tsv
[✓] stratify: 15 of 8,395 accessions -> subset.txt
```

If download volume is the real constraint, sampling by count is the wrong lever. Unitig file
sizes are very skewed: in a 57,000-accession sample of the bucket the median object is 3.4 MB
and the mean 94 MB, so a handful of accessions carry most of the bytes (the distribution is
tabulated in [`walker.md`](walker.md#choosing-the-size-cap)). The walker's `--max-size-mb`
targets the bytes directly, by rejecting an accession on its `Content-Length` before
downloading anything.

## Outputs

| file | when | contents |
|---|---|---|
| `-o <FILE>` | always | the accession list, one per line, highest score first |
| `<-o stem>.summary.json` | unless `--no-summary` | the run, in the shared format of [`summaries.md`](summaries.md) |
| `<-o stem>.filtered.tsv` | `--filtered-table` | for a LexicMap table: its header and the rows of the chosen accessions |

`--filtered-table` is how one subset reaches both engines. The file is a LexicMap table like
the one it was cut from, so `tile --input` tiles it and `walk --input` walks its accessions.
It reads the input a second time, so the input cannot be standard input or a pipe, and it
applies only to a LexicMap table. Give it a path (`--filtered-table rows.tsv`) to write somewhere else.
A filtered table can be the input of a later `stratify` run under the same `-o`: a file the
run reads is never removed as an earlier run's output, and asking to write the table over it
is a usage error.

The summary records what the input was recognised as (`inputs.format`), the records or queries
it held (`inputs.records`), the bins as given (`settings`), and per bin the requested,
available and selected counts (`cohort.bins`). It holds no accession lists: the list is the
`-o` file.

## Exit status

| exit | when |
|---|---|
| `0` | the list was written |
| `1` | the input could not be read or recognised, `--target` names a record that is not there, or the list is empty and `--allow-empty` was not given |
| `2` | the command line could not be understood, or asks for something the input cannot give: `--bin` with no score column, overlapping bins, `--filtered-table` on an input that is not a LexicMap table |

## Options

| flag | default | meaning |
|---|---|---|
| `-i, --input <FILE>` | | the discovery output, plain or gzipped; `-` reads stdin. Repeat it, or give a directory, for kmindex shard files |
| `--target <NAME>` | all, with each accession's best score | keep one kmindex record, or one LexicMap query |
| `-o, --output <FILE>` | | the accession list |
| `--no-summary` | off | do not write the summary |
| `--allow-empty` | off | exit 0 when the list is empty. `walk` reads the empty list as an empty cohort |
| `--filtered-table [<FILE>]` | `<-o stem>.filtered.tsv` | for a LexicMap table: the rows of the chosen accessions |
| `--bin <LO:HI:N>` | none: every accession | sample up to N accessions with a score in `[LO, HI)`; repeatable. `--score-bin` is the 0.1.x spelling and still works |
| `--column <NAME>` | the kmindex score, or `qcovGnm` | the column to bin on |

## Scale

A popular gene can return millions of candidates: a SARS-CoV-2 spike search returned about
5.1 million accessions. Walking all of them is not practical, so stratify (or otherwise subset)
the list, and walk the subset. The summary stays a couple of kilobytes at that size, because it
holds counts and no accessions. On Galaxy the walker is scattered over the list in shards; see
[`galaxy.md`](galaxy.md#scatter). On a cluster, [`merge.md`](merge.md#a-cohort-in-pieces) has
the same recipe as shell commands.

## Coming from 0.1.x

- **`harvest` is gone.** It merged kmindex shards into per-target accession lists and score
  files for `stratify` to read. `stratify` and `walk` now read the kmindex result themselves,
  so there is no intermediate directory: `--input` replaces `harvest --shards-dir` and
  `stratify --scores`, and `-o` names the one list written.
- **No Galaxy API mode.** `harvest` could fetch a shard collection from a Galaxy history. That
  went with it. Download the collection, or the merged result, and point `--input` at it.
- **`--target` replaces the per-target files.** One list is written per run, for one record or
  for all of them, where `harvest` wrote a set of files per record plus a union.
- **Bins are in the column's units**, which is what lets one flag bin LexicMap's `qcovGnm` as
  well as a kmindex score. A `--score-bin` written for kmindex scores in 0.1.x selects the
  same range.
- **Order is fixed.** Lists are ordered by score, highest first, with ties broken by
  accession. Before 0.2.0 only the score was used, so tied accessions kept the order their
  shards arrived in, and kmindex scores tie in bulk: two runs of the same search produced
  different lists and cohorts, and nothing in any output showed it. Cohorts drawn before
  0.2.0 are not reproduced by the new order.
