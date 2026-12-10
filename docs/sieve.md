# Diversity thinning with the k-mer sieve

`disassembler sieve` thins a FASTA or an alignment of near-duplicate sequences to a diverse
subset. Tree building and most analyses that follow it scale badly with the number of
sequences, so on a large cohort of nearly identical lineages, thinning first can be a large
speedup with little loss of phylogenetic signal. It is a separate, optional step: `walk` and
`tile` never run it.

The sieve is the `l1_pipeline_serial` binary from
[kmer-diversity-sieve](https://github.com/stevenweaver/kmer-diversity-sieve) (vendored as the
`extern/kmer-diversity-sieve` submodule, and packaged on Bioconda as `kmer-diversity-sieve`).
It reads sequences in order and promotes one only if it is novel enough against everything
already promoted, using MinHash sketches and LSH. `disassembler sieve` runs it at gene-scale
settings and knows the alignments `tile` and `walk` write.

## What it is not

The sieve is a **lineage-level** reducer. What decides whether a sequence survives is its
absolute divergence from an already-promoted representative, not whether it came from a
different accession. It is **not** an intra-host SNV tool: sequences that differ by a base or
two are below the resolution any usable sketch can distinguish. To keep intra-host single-SNV
variation, use the walker's `--vcf-dir` and `--snv-table` instead (see
[`examples/vcf_example.md`](examples/vcf_example.md)).

It also does one thing only. It applies no length or gap gate unless asked to, and it takes no
reference: what `tile` or `walk` accepted is not re-judged here.

## Running it

```bash
# On the alignment tile or walk wrote
disassembler sieve --input zika_ns5.fasta -o zika_ns5.sieved.fasta

# On any FASTA, with a completeness gate
disassembler sieve --input genomes.fasta.gz -o genomes.sieved.fasta --min-len 27000 --max-gap-frac 0.05
```

| flag | default | meaning |
|---|---|---|
| `-i, --input <FILE>` | | the FASTA or alignment to thin, plain or gzipped |
| `-o, --output <FILE>` | | the thinned FASTA; the summary is written beside it as `<-o stem>.summary.json` |
| `--threshold <F>` | `0.005` | novelty threshold tau. A sequence is promoted only if `1 - maxJaccard >= tau` against the promoted set, so a **higher** tau collapses **more** |
| `--sketch <M>` | `256` | MinHash sketch size. Novelty finer than `1/M` cannot be resolved |
| `--min-len <N>` | off | drop records shorter than this many characters |
| `--max-gap-frac <F>` | off | drop records in which more than this share of the characters are not A, C, G or T. Gaps (`-`) and N both count |
| `--month-partition` | off | judge novelty within each month instead of across the whole input (below) |
| `--no-dedup` | off | do not drop exact duplicates first (below) |
| `--sieve-bin <PATH>` | discovered | the `l1_pipeline_serial` executable: `$DISASSEMBLER_SIEVE_BIN`, then `PATH`, then a build in `extern/kmer-diversity-sieve`. A path named here or in the variable is used or reported missing (exit 127); nothing else is tried |
| `--no-summary` | off | do not write the summary |
| `--allow-empty` | off | exit 0 when nothing was promoted |

The log shows the binary's exact command line and its own report, then one line of result:

```text
seen (input genomes) : 283
  DUPLICATE (exact)  : 0  (0.000%)  [--dedup]
  LOW-QUAL (partial) : 0  (0.000%)  [completeness gate: <0 nt or >100% N]
  admitted           : 283  (100.000%)
PROMOTED to L2       : 256  (90.4594% of input, 90.4594% of admitted)
[✓] sieve: 283 -> 256 records (0 exact duplicates, 0 failed a gate) -> erg11.sieved.fasta
```

## On an alignment from `tile` or `walk`

The alignment those tools write, and the one `merge` writes from several of their runs, is a
reference row followed by one row per distinct haplotype, most common first. The sieve treats
it as what it is:

- **The reference row is passed through, not sieved.** A first record of the form
  `>REFERENCE_<id> ... type=reference` is withheld from the binary and written first in the
  output, its sequence untouched. It is the coordinate system, not a sample, and as the first record it
  would otherwise be the representative that every near-identical haplotype collapsed into,
  the wild type among them.
- **The wild-type row is always kept.** The haplotype identical to the reference
  (`tag=WT`) is sieved like any other row and written whether or not it was promoted, in its
  own place. Greedy thinning keeps the first of each group of near-duplicates, and the wild
  type is rarely first, so without this a cohort's wild type could disappear into a common
  single-substitution neighbour. The log says so when it happens, and the summary counts it as
  `cohort.wildtype_restored`.
- **Order decides who represents a group.** Records are judged in input order, first come
  first kept. Because the alignment is ordered by count, the representative kept for a group
  of near-duplicates is its most common member.
- **Headers are carried through whole**, so each surviving row keeps its own `count=` and
  `freq=`. The counts of the rows it absorbed are not added to it, and the reference row's
  `count=` still says how many accessions were behind the alignment before thinning. When
  rows were dropped the reference row gains `sieved=<rows kept>/<rows read>`, so the file
  itself says it is no longer the whole cohort.
- **Rows that differ only by an insertion are the same row to the sieve.** An insertion has no
  column, so two haplotypes can carry identical rows and differ only in their `indels=`
  header. The sieve compares sequences, so it drops the second as an exact duplicate.

The sieve reads the rows as they are, gaps included. Sequences come out upper-cased, one line
per record.

**A cohort run in pieces is merged first and sieved once.** Thinning each piece and merging
the results is not the same thing: a thinned alignment has lost rows without their counts, so
[`disassembler merge`](merge.md) refuses it. It knows by the reference row, where the sieve
records what it dropped: `sieved=256/283`, rows kept of rows read, written before
`type=reference` whenever a row was dropped (a second pass keeps the first pass's total). An
alignment left uncollapsed by `--no-merge` has one row per accession and no `tag=WT` row, so
it is also the wrong thing to sieve, and the sieve warns when it is given one: merge it, then
sieve the result.

## Before the sieve runs

**Exact duplicates are dropped first**, keeping the first copy, and the report says how many.
A later copy could never be promoted, so this changes nothing in the result; it saves the
binary sketching the same sequence again. `--no-dedup` turns it off, which matters only
together with `--month-partition`, where a copy then survives in each month it appears in.

**No completeness gate unless asked for.** `--min-len` and `--max-gap-frac` are both off by
default. Through 0.1.x the wrapper derived both, and they then acted as a second, undeclared
coverage gate on rows the engine had already accepted. A tiler row is on the reference grid,
with `-` wherever no hit reached, so a 5% gap limit dropped 22% of a default *C. auris* FKS1
cohort, and a third of the distinct haplotypes in a SARS-CoV-2 spike cohort; a clean,
full-length row with an in-frame deletion longer than 5% of the gene went the same way, in a
step documented as near-duplicate thinning. Set the gates when the input is a FASTA nobody has
gated yet, such as whole genomes with dropouts.

Leaving partial rows in has a cost worth knowing. The sieve compares k-mer sets, so a row with
a hole in it looks novel next to a full-length one it otherwise matches, and is rarely
thinned. On a per-accession FKS1 cohort, the sieve promoted the same 391 full-length sequences
with or without the partial rows, plus 1,284 partial rows when they were let in; 154 of those
matched a promoted full-length row wherever they had a base. To thin harder, tile with
`--require-full-length`, or pass `--max-gap-frac`.

**Novelty is judged across the whole input.** The binary can bucket novelty by month, read
from a header of the form `name|YYYY-MM-DD` (the field after the first `|`), which suits a
dated archive: a lineage is then kept once per month it circulates in. `disassembler sieve`
turns that off by default, because a gene cohort has no dates and an accidental `|2024-01` in
a header would silently change what survives. `--month-partition` hands it back. The run then
prints how many records carry a month and how many months there are, records without one
share a bucket, and a run in which no header carries a month says so and changes nothing.

The input can be gzip-compressed. The wrapper hands the binary a plain copy without the
reference row, in a scratch directory beside the output that is removed when the run ends.

## Choosing the threshold

The defaults above are **gene-scale** and deliberately differ from the sieve binary's own
defaults (`tau 0.15`, sketch `64`, `--min-len 27000`), which were calibrated for deduplicating
millions of near-identical SARS-CoV-2 genomes. At the binary's defaults, a gene-scale cohort of
one virus collapses to about one representative.

The divergence a threshold resolves is roughly

```text
d ~ tau / (2k)
```

at the sieve's k-mer size `k = 15`, independent of gene length. The binary's `tau 0.15` sits at
about 0.5% divergence; the wrapper's `0.005` sits near 0.017%. An intra-species gene cohort is
often well below 0.5% (the Zika NS5 test cohort has a median pairwise divergence of 0.18%).

The sketch size sets a separate floor that tau cannot cross: with `M = 64`, novelty below about
0.05% divergence is invisible at any tau, which is why the wrapper uses `256`. A bigger sketch
is not strictly better, because it also widens the LSH bands so that near-duplicates are
compared less often.

Measured at the wrapper defaults:

| cohort | reconstructions | unique | promoted | notes |
|---|---|---|---|---|
| Zika NS5 (36 accessions, PRJNA362728) | 36 | 12 | 9 | topology-identical (RF = 0) on the 9 tips, including the long-branch lineage the binary's defaults drop |
| HIV-1 pol (17 accessions near SRR8209082) | 17 | 17 | 17 | pairwise divergence is 2 to 3%, well above the boundary, so nothing collapses |
| 33 intra-host alternatives of one HIV-1 pol accession | 33 | 33 | 28 | single-SNV alternatives sit near the resolution floor |

**Rule of thumb:** look at your cohort's median pairwise divergence. Below about 0.5%, the sieve
can help; between 0.5% and 1%, it might; above 1%, it is either a no-op or a signal-losing
collapse. Sweep tau on your own data before trusting a setting, and expect the sieve to pay off
only when the cohort is large enough for the steps after it to dominate the run time.

The full calibration study, with the measured transition curves and the reproduction commands,
is in [`notes/sieve_calibration.md`](notes/sieve_calibration.md).

## Outputs

| file | contents |
|---|---|
| `-o <FILE>` | the reference row when the input had one, then the kept records in input order |
| `<-o stem>.summary.json` | the run, in the shared format of [`summaries.md`](summaries.md) |

`discards.records` carries `exact_duplicates` (null under `--no-dedup`, where copies are not
counted apart), `failed_gates`, `no_kmers` and `not_promoted`. `cohort` carries the records in,
unique and promoted, whether a reference row was carried through, `wildtype_restored`, and
under `--month-partition` how many records are dated and how many months there are.
`tool.external` names the sieve binary, its version and its path. The summary holds no record
ids: the output FASTA is the list. It is written on every exit path, failures included, unless
`--no-summary` is given.

## Exit status

| exit | when |
|---|---|
| `0` | the thinned FASTA was written |
| `1` | the input could not be read, or nothing was promoted and `--allow-empty` was not given. An output from an earlier run is left as it was |
| `2` | the command line could not be understood |
| `127` | the sieve binary could not be found, or is older than this wrapper needs |
| `128+N` | the sieve binary was killed by signal N |

## The binary

`disassembler sieve` needs kmer-diversity-sieve **0.3.0 or later**, for the options it calls
the binary with (`--dedup`, `--no-month-partition`, `--emit-by-record`, `--output`). It asks
the binary for its version before using it and stops with exit 127, saying which version it
needs, when the one it found is older. To build it from the submodule (a single C source, so only a C
compiler is needed):

```bash
git submodule update --init && (cd extern/kmer-diversity-sieve && make serial)
```

## Limits and behaviour worth knowing

**The binary's admission gate is off.** It has a second gate besides novelty: after a warm-up
it rejects a record whose count of never-seen k-mers is a statistical outlier, and a rejected
record is never sketched, promoted or added to the k-mer table, so the rest of its clade goes
with it. The binary leaves it off unless given `--warmup`, and the wrapper never arms it,
because the cut-off it imposes is a property of the file rather than of the biology: the band
is `mean + 5*sd` over the running singleton counts, and the first record alone contributes
about fifty times what a later one does, so there is no divergence a user can stay under.
Measured on one 2,100-record cohort, a lineage 3% divergent placed after record 2,000 was
dropped and the same lineage placed first was kept.

**The result depends on input order.** Thinning is greedy, so the same records in another
order can keep a different representative of each group, and near the threshold a different
number of them. The alignments `tile` and `walk` write are ordered by count, with ties in
input order, so shuffling the accessions can change which of two equally common haplotypes
represents a group.

**`-march=native`.** The Makefile builds for the machine that built it, so a binary copied to
another CPU dies with SIGILL. That is reported by name, with the rebuild command, rather than
as "exited -4". The Bioconda build is portable.

## Coming from 0.1.x

- `--sieve` on the composites is gone with the composites: run `disassembler sieve` on the
  alignment. Their `--sieve-threshold`, `--sieve-sketch`, `--sieve-min-len` and
  `--sieve-max-gap-frac` are `--threshold`, `--sketch`, `--min-len` and `--max-gap-frac` here.
- `--ref` is gone. It was used only to derive `--min-len`, which is now off unless given.
- The wrapper no longer works around the binary. Exact deduplication, the month partition,
  whole headers and the single output file are options of kmer-diversity-sieve 0.3.0, and the
  two upstream limits the wrapper used to guard (a hang past about 65,536 promoted records,
  and sketches that stopped at a record's first 65.5 kb) were fixed in 0.2.0.
- The summary is schema 3 and no longer lists the promoted records.
