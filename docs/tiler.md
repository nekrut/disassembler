# The tiler

`disassembler tile` turns a [LexicMap](https://github.com/IndexThePlanet/LexicMap) search of
a reference CDS against Logan into an alignment on the reference's coordinates: each accession's
hits are tiled into one reference-length row, the row is checked for coverage, reading frame
and stop codons, and the clean full-length rows are collapsed into distinct haplotypes with
their counts.

```bash
disassembler tile --ref queries/query_hiv1_pol.fasta --input hiv1_pol_lexicmap.tsv.gz -o hiv1_pol.fasta
```

This engine is fast, because it never downloads unitig graphs, but it reconstructs a projection
of each accession onto the reference rather than walking a haplotype. For haplotypes,
intra-host variants and VCFs, use the walker ([`walker.md`](walker.md)), which writes its
alignment in the same conventions and applies the same frame and stop rules.

Through 0.1.x this subcommand was `disassembler lexicmap`, which read as if it ran LexicMap.
The old name still works and prints a notice.

## Why tiling is needed

LexicMap indexes Logan's **contigs**, not the unitig graph the walker uses. On internally diverse
samples the assembler breaks a gene at every bubble it cannot pop, so the gene is spread across
many short contigs: on Zika NS5 it takes about 50 contig fragments, the longest under 100 nt, to
cover the gene (see [`notes/contigs_vs_unitigs.md`](notes/contigs_vs_unitigs.md)). LexicMap
reports each contig as its own HSP, so a gene split 55/45 across two contigs fails any
single-row filter such
as `qcovHSP >= 80%`, even though together they cover all of it.

## What it does

1. **Tiles HSPs onto the reference.** Rows are grouped by accession (`sgenome`), and every HSP
   at or above `--min-pident` is projected onto reference positions `1..L` using its `qstart`
   and aligned `qseq`/`sseq`. Where HSPs overlap, each position is decided on its own, by
   depth: the base comes from the HSP the position lies furthest inside, measured to the nearer
   of that HSP's two ends, with percent identity only as a tiebreak. Where two HSPs place
   different bases at a position at least 10 bases inside both, and at least one of them spans
   `--min-conflict-hsp-bp` reference bases, the position is recorded as a **conflict** and the
   accession is flagged (tier 6). Reference positions that no HSP covers are written as `-`.

   The length floor is there because depth scales with the HSP: 10 bases of it fit inside a 64
   base fragment, and a conserved gene's termini match such fragments throughout a Logan
   assembly. A position contested only by fragments, with nothing longer over it to settle the
   question, is not evidence of a mixed sample. One long HSP among the two is enough, because a
   bubble branch is short and still worth hearing when a contig spanning the gene disagrees with
   it. The floor changes only which disagreements are reported, never which base is tiled.

   Through 0.1.1 the rule was whole-HSP: the HSP with the higher identity *to the reference*
   won every position it touched. Logan leaves an unpopped SNP bubble as two separate contigs,
   both of which clear LexicMap's default `-l 50 -i 70`, and the reference branch is 100%
   identical while the alternative one is not, so the reference branch overrode the real
   variant regardless of which allele the sample carries. A deletion on the losing HSP was then
   dropped as "not owned", so a premature stop or frameshift disappeared with it and the
   accession came out `CLEAN_FULL_LENGTH` wild type with nothing in any column saying so. Depth
   is the right tiebreak because a bubble branch is short: every one of its positions is near
   one of its ends, while the same positions sit deep inside the contig that spans the gene.
2. **Reads the indels.** A run of `-` in `qseq` is an insertion in the sample, and a run of `-`
   in `sseq` a deletion. A deletion stays in the row as `-` and counts as covered; an insertion
   has no position on the grid, so it is recorded instead (see [Outputs](#outputs)). An indel
   counts only where the HSPs that carry it supplied the row (an indel two overlapping HSPs
   both show is one indel, wherever between them the row passes from one to the other), and
   one within 10 aligned bases of the end
   of **every** HSP that carries it is reported as `(edge)` but not trusted: aligners can close
   an alignment with a forced gap there. Adjacent Logan contigs overlap by k-1 = 30 nt, so an
   indel can sit at one contig's end and deep inside the next; judged from the first contig
   alone a real frameshift was marked `(edge)` and the frame rule then ignored it. An edge
   deletion also never hides a base another HSP supplied: its `-` is replaced by that base and
   the indel is dropped, because an alignment artefact is not a statement about the sample.
   Indels LexicMap did not align through (a contig break, or an insertion too long to bridge)
   split the alignment into separate HSPs and cannot be seen.
3. **Checks the reading frame.** The trusted indels are walked in reference order, tracking how
   far out of frame the sample is (their net length, mod 3). A **frameshift** is a stretch that
   stays out of frame for at least 30 reference bases, or to the end of the gene; a
   deletion's own bases do not count towards that span, because the sample does not have them
   and the frame shifts only after them. Indels that
   restore the frame sooner (for example +1 and then -1 five bases later, a common way for an
   aligner to write a divergent stretch) are treated like an in-frame indel. For the stop scan,
   every indel that is not part of a frameshift is applied to the tiled sequence (deletions
   removed, insertions put back), which is then translated and its coding body scanned for
   premature stops, so a stop formed across an indel, or inside a briefly shifted stretch, is
   found. Positions are reported as reference codon numbers.

   The genetic code is `--genetic-code` (default 11, bacterial and plant plastid). The shipped
   `queries/markers/candida_auris_erg11.fasta` is from a CTG-clade yeast and needs
   `--genetic-code 12`, where CTG is Ser and not Leu. Codes 11 and 12 have the same stop
   codons, so for that marker the choice changes the amino-acid labels in the catalogue and
   the summary and nothing else: on the 8,395-accession ERG11 cohort the alignment, the
   accession table and the flagged rows are byte-identical under either code, while 78 of the
   283 haplotypes are labelled differently (`L74N` under 11 is `S74N` under 12, and six
   haplotypes carry an `L74S` under 11 that is no change at all). The coding body is
   everything before the final stop codon **when the reference ends in one**; six shipped references are polyprotein
   segments that end in a sense codon (`dengue_1_ns5` to `dengue_4_ns5`, `westnile_ns5`,
   `zika_ns5`), and for those the last codon is scanned like any other.

   **The reference is checked before anything else runs.** A reference with its own in-frame
   stop under the selected code is refused, naming the codons: its stops would otherwise be
   counted against every sample, so even perfect matches were flagged and the run ended
   reporting an empty clean cohort, which names the wrong cause. A reference whose length is
   not a multiple of 3 is treated as non-coding, with a warning; pass `--non-coding` for a
   non-coding target whose length happens to be one, which is one target in three. **Both the
   stop rule and the frame rule apply only to a coding reference**, so for an rRNA, ITS or UTR
   marker an indel allele reaches the alignment as `NonCoding_Variant`.

   These are the suite's **clean rules**, and the walker applies the same ones to its own rows.
   The two implementations are held to the same answers by a shared set of cases,
   `tests/fixtures/clean_rules.tsv`.
4. **Sorts accessions into tiers** (the `status` and `tier` columns of the accession table):

   | tier | status | rule |
   |---|---|---|
   | 1 | `CLEAN_FULL_LENGTH` | coverage at least `--min-cov` (100% under `--require-full-length`), at most `--max-internal-stops` premature stops, no frameshift, no conflicting HSPs |
   | 2 | `CLEAN_PARTIAL` | coverage at least `--min-cov-partial`, same stop, frameshift and conflict rules |
   | 3 | `FLAGGED_PREMATURE_STOPS` | covered and in frame, but more than `--max-internal-stops` premature stops, with their codon positions |
   | 4 | `LOW_COVERAGE_FRAGMENT` | coverage below `--min-cov-partial` |
   | 5 | `FLAGGED_FRAMESHIFT` | covered, but out of frame for 30 or more bases; the indels are listed in the `indels` column |
   | 6 | `FLAGGED_MIXED_HSPS` | covered, in frame and without premature stops, but the accession's own HSPs disagree about at least one base; the positions are in the `conflict_sites` column |

   The rules are applied in the order coverage, frameshift, premature stops, conflicting HSPs,
   which is not tier order. Coverage deciding first is what makes the flagged tiers mean
   "covered well enough to judge, and broken": an accession with too little of the gene tiled
   is a fragment whatever its frame and stop codons look like, and a real frameshift cannot be
   told from a gap in the tiling. On the SARS-CoV-2 strict pass, judging frame first would put
   61,897 of 64,034 frameshift calls at a median coverage of 0.18. The conflict rule is judged
   last, so an accession with both a premature stop and conflicting HSPs is reported as the
   stop. `--allow-frameshifts` waives the frameshift rule and `--allow-mixed` the conflict
   rule, each waiving only its own tier; the stop rule still applies. Frameshifts are common in
   practice and mostly not biology: hits from divergent relatives, 1-nt deletions in
   homopolymers in Nanopore and PacBio runs, and, more rarely, real frameshift alleles. The
   accession table lists them with their positions. The frame is judged against the reference,
   so a reference that is itself a pseudogene makes every intact sample look frameshifted; use
   an intact allele as the reference.

   **Only tier 1 is in the alignment.** Tier 2 can be added to the per-accession form with
   `--include-partials`; tiers 3 to 6 are written by `--flagged`.
5. **Collapses haplotypes.** Tier 1 sequences are collapsed into unique haplotypes as they
   stream. Memory grows with the number of distinct haplotypes and, far more slowly, with the
   number of accessions: roughly 100 bytes each for the contiguity check, plus one sequence
   per distinct clean haplotype. It does **not** grow with the number of rows, which is the
   unbounded quantity. For
   each haplotype it records the count and frequency, nucleotide (`198G>A`) and amino acid
   (`V66V`, `I61V`) changes against the reference, its indels (`685_686insT`, `2316_2321del`), a
   mutation class (`WT`, `WT_partial`, `Synonymous`, `Missense`, `Nonsense`, `InFrameIndel`,
   `Frameshift`, and `NonCoding_WT_partial` / `NonCoding_Variant` for a non-coding reference;
   the class is the most severe change), and up to `--samples-per-haplotype` representative
   accessions. A haplotype is its row plus its trusted indels, so an accession that differs
   from the wild type only by an insertion is its own haplotype even though its row is
   identical. It also reports the Shannon entropy of the haplotype distribution.

   Amino-acid changes are read from the sample's own sequence, not from the reference grid, so
   a trusted in-frame indel is described: `P11del`, `K10_P11insA`, `R101_E105delinsKRVQQ`.
   Each cluster of nearby indels is described on its own, so two indels in different parts of
   the gene are two changes rather than one long `delins`. Indels that restore the frame only
   together are one cluster, and so is everything between them: a codon there is read in the
   sample's frame, never the grid's. 3' shifting in a repeat is not
   applied, so a call inside a homopolymer can differ from what another tool prints. An `N` or
   other ambiguity code is missing information rather than a change and is not reported as
   one.

   **Without `--require-full-length` these counts depend on coverage.** A haplotype is the
   whole reference-length row, which carries `-` at every untiled position, and with the
   default `--min-cov 0.80` a tier 1 row can be a fifth `-`, so two accessions that agree
   wherever both are covered but whose contigs stop in different places are two haplotypes.
   `clean_unique_haplotypes`, `shannon_entropy_bits` and `wildtype_fraction` therefore measure
   assembly fragmentation as well as sequence diversity, and track sequencing depth. The
   summary carries coverage-independent figures beside them (the `*_full_coverage` and
   `*_folded` fields [below](#the-summary)). `walk` has the same flag and the same
   `*_full_coverage` fields, so a strict cohort can be defined the same way on both routes.

   **`--no-merge` skips this step.** The tier 1 rows are written to `-o` as they stream, one
   per accession, and nothing is collapsed, counted or catalogued, so memory no longer grows
   with the number of distinct haplotypes. It is for a cohort whose search left several
   LexicMap tables: each is tiled with `--no-merge`, and one
   [`disassembler merge`](merge.md) collapses them together.
6. **Diagnoses the regime.** Coverage and identity quantiles and stop-codon rates go into the
   summary. Quantiles are interpolated linearly between the two neighbouring
   values (numpy's "linear"), so an even cohort's median sits between its two middle values
   rather than being one of them. If the median identity is below 85% or the median coverage
   below 0.60, the target is called **divergent**: reference-guided projection fragments there,
   and the log recommends the walker instead.

   A search that found nothing is `no_data`, with null quantiles and no warning, rather than
   `divergent` with an invented median of 0.0%. A cohort whose HSPs all fell below
   `--min-pident` is divergent and says so in those words.

## Input

A LexicMap search table, run with all columns on (`lexicmap search --all`, or *Output all
columns* in Galaxy) so that `qseq` and `sseq` are present. A table that `stratify
--filtered-table` cut down is the same format and is read the same way. It can come from:

- a local file or a pipe (`--input`, including `--input <(zcat hits.tsv.gz)`);
- standard input (`--input -`);
- a Galaxy dataset streamed over the API (`-d <dataset id>`, with `--base-url`). The API key
  comes from `--api-key`, then `--api-key-file`, then `$GALAXY_API_KEY`, then `/tmp/gxy.txt`.
  Only a dataset in state `ok` is read. One still being produced (`new`, `upload`, `queued`,
  `running`, `setting_metadata`: Galaxy's own non-ready states) exits 75 (`EX_TEMPFAIL`), so a
  script can try again later. A `deferred` or `paused` dataset exits 1 instead, naming what to
  do: neither becomes `ok` on its own, so retrying on 75 would loop until the caller's own
  limit. Any other state (`error`, for example) exits 1.

  A download that ends before the size the server declared exits 1; rerun it. So does a
  truncated or corrupt gzip, naming the file.

Any of them can be plain or gzip-compressed; gzip is detected from the content, not the name.
A zstd-compressed table is refused with a message, so decompress it first
(`zstd -dc hits.tsv.zst | disassembler tile --input - ...`).

All rows for one accession must be contiguous in the input; `tile` stops with an error
naming the accession if one reappears later.

Only the first record of `--ref` is read, and its length defines the coordinate grid.
Whitespace inside a sequence line of the reference FASTA is ignored, and nothing may precede
the first `>` header.

## Running it

```bash
# From a local table (plain or gzipped)
disassembler tile --ref queries/query_hiv1_pol.fasta --input hiv1_pol_lexicmap.tsv.gz -o out/hiv1_pol.fasta

# From standard input
zcat hiv1_pol_lexicmap.tsv.gz | disassembler tile --ref queries/query_hiv1_pol.fasta --input - -o out/hiv1_pol.fasta

# From a Galaxy dataset
disassembler tile --ref queries/markers/zika_ns5.fasta -d <DATASET_ID> -o out/zika_ns5.fasta

# With everything that can be written, at the names derived from -o
disassembler tile --ref queries/markers/candida_auris_erg11.fasta --genetic-code 12 \
    --input erg11.lexicmap.tsv -o erg11.fasta \
    --per-accession --accession-table --catalogue --flagged --a2m

# Thin the result (optional)
disassembler sieve --input erg11.fasta -o erg11.sieved.fasta
```

A search that left several tables is tiled table by table and collapsed once, which gives the
alignment one table holding all of them would (see [`merge.md`](merge.md)):

```bash
disassembler tile --ref gene.fasta --input hits_1.tsv.gz -o tiled/hits_1.fasta --no-merge --allow-empty
disassembler tile --ref gene.fasta --input hits_2.tsv.gz -o tiled/hits_2.fasta --no-merge --allow-empty
disassembler merge --input tiled/hits_1.fasta tiled/hits_2.fasta -o merged.fasta
```

`--allow-empty` keeps a table in which no accession is clean and full-length from failing: its
alignment is the reference row alone, which `merge` reads as zero rows. A table holding only
weak hits often has none.

`-o` names a file, the alignment, and every other output is named after it by replacing its
final extension: `-o erg11.fasta` gives `erg11.summary.json`, `erg11.accessions.tsv` and so
on. The directory is created if it does not exist. A flag given a path
(`--accession-table ledger.tsv`, or `--accession-table=ledger.tsv`) writes there instead. Two
outputs on one path, or an output over an input, is a usage error. Paths are compared as the
files they name, so an input reached through a symlink is still the input.

## Outputs

| file | when | contents |
|---|---|---|
| `-o <FILE>` | always | the alignment: the reference row, then one row per distinct tier 1 haplotype, most common first, with its count and frequency. Under `--no-merge`, one row per tier 1 accession instead |
| `<-o stem>.summary.json` | unless `--no-summary` | the run: provenance, settings, discards and cohort statistics |
| `<-o stem>.accessions.fasta` | `--per-accession` | the alignment before collapsing: the reference row, then one row per tier 1 accession. `--include-partials` adds tier 2 |
| `<-o stem>.accessions.tsv` | `--accession-table` | every accession, whatever became of it: coverage, identity, status, tier, stops, HSPs merged, indels, conflict sites, and the haplotype it joined |
| `<-o stem>.haplotypes.tsv` | `--catalogue` | one line per haplotype: rank, count, frequency, changes, class, representative accessions |
| `<-o stem>.flagged.fasta` | `--flagged` | tiers 3, 4, 5 and 6, each labelled with why |
| `<-o stem>.a2m` | `--a2m` | the reference plus the collapsed haplotypes in A2M format, **nucleotide, not protein**: translate it before using it with a protein MSA model or EVcouplings, which would otherwise accept a 4-letter "protein" of three times the real length and score it |

**The alignment.**

```text
>REFERENCE_candida_auris_erg11 len=1575 count=7498 type=reference
>haplotype_00001 count=3111 freq=0.41491 tag=variant_rank_1
>haplotype_00002 count=1704 freq=0.22726 tag=variant_rank_2
...
>haplotype_00009 count=76 freq=0.01014 tag=WT
>haplotype_00014 count=16 freq=0.00213 tag=variant_rank_14 indels=1289_1290insCTG
```

The reference row comes first and its `count=` is the number of accessions behind the
alignment. Each haplotype's id is its rank; `tag=WT` marks the one identical to the reference,
and `indels=` lists a haplotype's trusted indels. `disassembler sieve` recognises the
reference row and the wild-type row by these headers (see [`sieve.md`](sieve.md)), and the
walker writes its alignment with exactly the same ones.

Every row is on the reference grid, so the file is already column-aligned and needs no
aligner. Under `--require-full-length`, the only `-` in a row are in-frame deletions. With the
default `--min-cov 0.80`, a row can also be up to 20% uncovered. Because an insertion has no
column, two haplotypes can have identical rows; their headers and the catalogue tell them
apart.

**The per-accession form** carries one row per accession rather than per haplotype, for plots
and analyses weighted by how many accessions carry each variant:

```text
>REFERENCE_candida_auris_erg11 len=1575 type=reference
>SRR12363164 cov=1.0000 pid=100.00 status=CLEAN_FULL_LENGTH
```

**Under `--no-merge`** this form is what `-o` holds: the tier 1 rows, never tier 2, so the
rows of `-o` are still the accessions the run counts as its result. `--per-accession` and
`--include-partials` keep their meaning beside it. `--catalogue` and `--a2m` are refused
(exit 2), because they describe the collapsed haplotypes, which the run leaves to
`disassembler merge`. The accession table's `haplotype_id` is empty for every accession, and
`disassembler merge --accession-table` supplies it for the merged alignment.

**The accession table** is where everything per accession lives. One row per accession, in
input order, including the ones that are in no FASTA:

```text
accession    coverage  mean_pident  status                   tier  n_stops  stop_codons  hsps_merged  indels  n_conflicts  conflict_sites  haplotype_id
SRR12363164  1.0000    100.00       CLEAN_FULL_LENGTH        1     0        None         1            None    0            None            haplotype_00009
SRR12659402  1.0000    99.68        FLAGGED_PREMATURE_STOPS  3     1        429          1            None    0            None
```

`haplotype_id` joins a tier 1 accession to its row in the alignment and its line in the
catalogue, and is empty for every other tier. `conflict_sites` holds the first 10 positions,
1-based; `n_conflicts` is always exact. The columns `accession`, `status`, `haplotype_id`,
`indels`, `n_stops` and `stop_codons` have the same names and vocabulary in the walker's
table.

**Flagged rows** say why in the header:

```text
>SRR12659402 cov=1.0000 pid=99.68 flag=PREMATURE_STOPS stops=1 codons=429
>SRR23316988 cov=0.5346 pid=99.53 flag=FRAMESHIFT indels=1086_1087insGATC
>SRR23630643 cov=1.0000 pid=99.94 flag=MIXED_HSPS conflicts=203 sites=858,867,870,873,879,888,889,894,924,930,...
>SRR24035825 cov=0.4451 pid=99.86 flag=LOW_COVERAGE
```

**Indel notation.** Indels are written in a 1-based, HGVS-like notation: `685_686insT` (T
inserted between reference positions 685 and 686), `2316_2321del`, `709del`, with `(edge)`
appended to an untrusted one. They appear in the `indels` column of the accession table, as
`indels=...` in the FASTA headers, and among the `nt_mutations` of the catalogue.

**The outputs appear together or not at all.** Each is written to `<name>.part` and renamed in
only once the run has finished, and a file an earlier run left at a derived name this run was
not asked to write is removed, so a rerun without `--a2m` cannot leave the previous run's A2M
beside a new alignment. A file given an explicit path is never removed, and neither is a file
the run read, whatever its name. The summary is the exception to "together": a failed run
still writes one, saying so, which is how a reader is meant to tell.

### The summary

The summary follows the contract in [`summaries.md`](summaries.md), which the walker's
summary follows too, so one parser reads both. It records the tool version, the reference by
sha256, the input, every setting that changes the answer, and what was discarded:
`discards.rows` counts the table rows that could not be used (`malformed`, `other_query`,
`qlen_mismatch`, `too_few_columns`, `inconsistent_qseq`) and `discards.accessions` the four
flagged tiers. It holds nothing per accession, so it is a few kilobytes at any cohort size
(8.5 KB for 8,395 accessions), and is written even when the run fails. The one exception is a
Galaxy dataset that is not ready yet, which exits 75 without writing anything, because no run
was attempted.

`cohort` carries the tier counts, the coverage and identity quantiles, the regime, the ten most
frequent haplotypes, and the diversity figures. Beside the raw figures it carries ones that do
not move when an accession's contigs stop short:

| field | meaning |
|---|---|
| `full_coverage_rows` | tier 1 rows covering the whole reference (bases placed, plus the reference bases a trusted deletion removes) |
| `clean_unique_haplotypes_full_coverage` | distinct haplotypes among those rows |
| `shannon_entropy_bits_full_coverage` | entropy over those rows |
| `partial_rows_folded` | rows that stop short and match exactly one full-coverage haplotype at every position they do cover, carrying the same trusted indels |
| `partial_rows_unresolved` | rows that match none, or more than one: never guessed, and left out of the folded figures |
| `clean_unique_haplotypes_folded` | distinct haplotypes after folding |
| `shannon_entropy_bits_folded` | entropy after folding |
| `wildtype_compatible_count` / `wildtype_fraction_folded` | wild-type rows after folding, and their share |

A partial row is never folded on its variants alone, because a row whose variant lies in its
own uncovered region would then be called wild type. On the *C. auris* ERG11 search the raw
count is 283 distinct haplotypes among 7,498 clean accessions, and 26 once coverage is taken
out of it.

`settings.merge` says whether the run collapsed its rows. Under `--no-merge` it is `false`,
and every figure that needs the collapse is `null` with its key kept:
`clean_unique_haplotypes`, `shannon_entropy_bits`, `top_haplotypes` and the nine fields of
the table above. The tier counts, the quantiles, the regime, `wildtype_count` and
`wildtype_fraction` are counted row by row and are unchanged. The summary
`disassembler merge` writes has the raw haplotype count and entropy for the merged cohort;
the coverage-independent figures come only from a run that collapses.

## Exit status

| exit | when |
|---|---|
| `0` | the alignment was written and holds at least one haplotype |
| `1` | the run failed (a missing or malformed input, a refused reference, a Galaxy dataset in an error state), or no accession was clean and full-length and `--allow-empty` was not given |
| `2` | the command line could not be understood |
| `75` | the Galaxy dataset is not ready yet; try again later |

`--allow-empty` turns an empty alignment into exit 0 and forgives nothing else. An empty
alignment still holds the reference row.

## Options

| flag | default | meaning |
|---|---|---|
| `-r, --ref <FASTA>` | | reference in-frame CDS, plain or gzipped (first record only) |
| `-i, --input <FILE>` | | LexicMap table, plain or gzipped, raw or filtered by `stratify`; `-` for stdin |
| `-d, --dataset <ID>` | | Galaxy dataset to stream instead of `--input` |
| `--max-records <N>` | | stop after N input rows (for previews); the accession in progress is finished, so the last row of a preview is not mis-tiered |
| `-o, --output <FILE>` | | the alignment |
| `--no-summary` | off | do not write the summary |
| `--allow-empty` | off | exit 0 when the alignment is empty |
| `--no-merge` | off | leave the alignment uncollapsed: `-o` holds the reference row, then one row per tier 1 accession, for `disassembler merge`. Not with `--catalogue` or `--a2m` |
| `--per-accession [<FILE>]` | `<-o stem>.accessions.fasta` | also write one row per clean accession |
| `--include-partials` | off | add tier 2 to `--per-accession`. The collapsed alignment stays tier 1 only |
| `--catalogue [<FILE>]` | `<-o stem>.haplotypes.tsv` | also write the haplotype catalogue |
| `--samples-per-haplotype <N>` | `10` | representative accessions per haplotype in the catalogue |
| `--accession-table [<FILE>]` | `<-o stem>.accessions.tsv` | also write one line per accession |
| `--flagged [<FILE>]` | `<-o stem>.flagged.fasta` | also write the rows of tiers 3 to 6 |
| `--a2m [<FILE>]` | `<-o stem>.a2m` | also write the alignment as nucleotide A2M |
| `--min-cov <F>` | `0.80` | tier 1 coverage gate; ignored under `--require-full-length` |
| `--min-cov-partial <F>` | `0.50` | tier 2 coverage gate; must not exceed the tier 1 gate |
| `--require-full-length` | off | tier 1 requires 100% coverage instead of `--min-cov` |
| `--min-pident <P>` | `60.0` | minimum identity for an HSP to be tiled |
| `--allow-mixed` | off | let accessions whose own HSPs disagree about a base into the clean tiers instead of `FLAGGED_MIXED_HSPS` |
| `--min-conflict-hsp-bp <N>` | `100` | a disagreement counts only if at least one of the two HSPs spans this many reference bases, capped at a tenth of the reference; `0` lets every pair count, as before 0.2.0 |
| `--genetic-code <N>` | `11` | NCBI genetic code id for translation and the stop scan (the shipped *C. auris* ERG11 marker needs `12`) |
| `--non-coding` | off | treat the reference as non-coding: no stop scan, no frame rule |
| `--max-internal-stops <N>` | `0` | premature stops tolerated in the clean tiers |
| `--allow-frameshifts` | off | let accessions with a frameshift into the clean tiers instead of `FLAGGED_FRAMESHIFT` |
| `--base-url <URL>` | `https://usegalaxy.org` | Galaxy server for `-d` |
| `--api-key <KEY>` / `--api-key-file <FILE>` | | Galaxy API key, literal or from a file |

For a strict clean cohort, use `--require-full-length --min-pident 95 --max-internal-stops 0`.

## Coming from 0.1.x

| 0.1.x | 0.2.0 |
|---|---|
| `-q`, `--query` | `--ref` (the old spellings still work) |
| `-f`, `--file` | `--input` (the old spellings still work) |
| `-o PREFIX`, `--out-prefix`, `--out-dir` | `-o FILE`, the alignment itself |
| `<prefix>.clean.msa.fasta` | the `-o` file |
| `<prefix>.clean.accessions.fasta` | `--per-accession`, now with the reference row first |
| `<prefix>.clean_expanded.accessions.fasta` | `--per-accession --include-partials` |
| `<prefix>.clean.haplotypes.tsv` | `--catalogue`, without its `sequence` column |
| `<prefix>.cohort_ledger.tsv`, `--cohort-ledger` | `--accession-table`, with a `haplotype_id` column |
| `<prefix>.flagged.accessions.fasta` | `--flagged` |
| `<prefix>.clean.a2m`, `--no-a2m` | `--a2m`; off unless asked for |
| `<prefix>.msa.fasta`, `.haplotypes.tsv`, `.a2m` (compatibility copies) | gone |
| `records[]` in the summary | the accession table |
| `--allow-frameshift-alts` | `--allow-frameshifts`. The walker keeps `--allow-frameshift-alts` for something else, its alternative alleles |
| an empty clean cohort exited 0 | exits 1 unless `--allow-empty` |
| `from-lexicmap` (tile, sieve, MSA, tree) | `tile`, then `sieve` if wanted. The alignment is the `-o` file: the rows are already on the reference grid, so there is nothing for an aligner to do, and re-aligning them could move a base across an uncovered stretch |
