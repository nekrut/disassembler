<p align="center">
  <img src="assets/logo.jpg" alt="disassembler" width="640">
</p>

# disassembler

Reconstruct the coding haplotypes of a gene across thousands of SRA runs, straight from the
[Logan](https://github.com/IndexThePlanet/Logan) assemblies of the whole SRA, and write them as
one alignment on the reference's coordinates.

Given a reference coding sequence and a search result naming the runs that carry it,
disassembler recovers the gene's sequence in each run, places it on the reference, checks its
reading frame and stop codons, and collapses the clean rows into distinct haplotypes with
their counts. It is five tools:

| tool | does | docs |
|---|---|---|
| `stratify` | chooses a cohort from a kmindex or LexicMap result | [`stratify.md`](docs/stratify.md) |
| `walk` | walks Logan's unitig graphs into an alignment of coding haplotypes | [`walker.md`](docs/walker.md) |
| `tile` | tiles LexicMap hits into an alignment of coding haplotypes | [`tiler.md`](docs/tiler.md) |
| `merge` | merges the alignments of a cohort that was run in pieces | [`merge.md`](docs/merge.md) |
| `sieve` | thins near-duplicate sequences | [`sieve.md`](docs/sieve.md) |

`walk` and `tile` are two engines for the same job. They write the same alignment, in the same
conventions, under the same frame and stop rules, so everything downstream reads either:

- **`walk`** (after a [kmindex](https://github.com/tlemane/kmindex) search, or any list of
  accessions). For each run, `logan-walker` streams Logan's unitig graph from S3, anchors the
  reference by shared k-mers, walks the local subgraph with GraphAligner, and reconstructs the
  full-length gene. It also recovers intra-host alternative alleles and can report them as
  VCFs or one long SNV table. The sequence it publishes is a majority-consensus path, not a
  phased haplotype: where a sample holds two strains differing at sites the graph does not
  link, the walker says so (`mixed` in its accession table) rather than presenting the
  combination as clonal.
- **`tile`** (after a [LexicMap](https://github.com/IndexThePlanet/LexicMap) search). The
  search's hits against Logan's contigs are tiled onto the reference. It is much faster,
  because it never downloads a unitig graph, but it projects each run onto the reference
  rather than walking a haplotype, and it has no intra-host variants.

There is no orchestration and no tree builder inside the suite. Each tool reads a file and
writes a file, a workflow or the recipes below chain them, and the alignment that comes out is
ready for whichever tree builder or selection analysis comes next.

## Install

**Bioconda** (Linux):

```bash
conda install -c conda-forge -c bioconda disassembler
```

This installs the `disassembler` CLI together with `logan-walker`, `kmer-diversity-sieve` and
GraphAligner. See [`docs/packaging.md`](docs/packaging.md). The package is built from release
tags, so it can be behind this branch: `disassembler --version` says what you have. This page
describes 0.2.0. The 0.1.x command line was different (ten subcommands), and is documented at
the `v0.1.1` tag.

**Galaxy:** wrappers for the five tools are planned and not published yet. See
[`docs/galaxy.md`](docs/galaxy.md).

**From source:**

```bash
git clone --recurse-submodules https://github.com/nekrut/disassembler
cd disassembler
conda env create -f environment.yml && conda activate disassembler   # pip install -e . included
(cd walker && cargo build --release)                                # needs Rust (rustup.rs)
(cd extern/kmer-diversity-sieve && make serial)                     # only for `sieve`
```

`disassembler` finds `logan-walker` and the sieve through `--walker-bin` and `--sieve-bin`,
then `DISASSEMBLER_WALKER_BIN` and `DISASSEMBLER_SIEVE_BIN`, then `PATH`, then the source
tree's build locations. A path named by a flag or a variable is the one that runs: if it is
not there the run stops with exit 127, and nothing else is tried. It checks each binary's
version before using it and says so when one is too old.

## Quick start

One accession:

```bash
disassembler walk -a SRR8209082 --ref queries/query_hiv1_pol.fasta -o out/hiv1_pol.fasta
#   out/hiv1_pol.fasta          the alignment
#   out/hiv1_pol.summary.json   what ran, and how it ended
```

**The walker route**, from a kmindex result to a thinned alignment:

```bash
# 200 accessions from the top score bin (leave --bin out to keep every accession)
disassembler stratify --input kmindex_result.json -o cohort.txt --bin 0.9:1.0:200
# Reconstruct and align them, with a table of intra-host SNVs
disassembler walk --ref queries/markers/zika_ns5.fasta --input cohort.txt -o zika_ns5.fasta --snv-table
# Optional: thin near-duplicate haplotypes
disassembler sieve --input zika_ns5.fasta -o zika_ns5.sieved.fasta
```

**The tiler route**, from a LexicMap table to a thinned alignment:

```bash
disassembler tile --ref queries/query_hiv1_pol.fasta --input hiv1_pol_lexicmap.tsv.gz -o hiv1_pol.fasta
disassembler sieve --input hiv1_pol.fasta -o hiv1_pol.sieved.fasta
```

**A cohort in pieces.** A cohort too large for one run is cut into lists and walked as
several jobs. Each job leaves its alignment uncollapsed with `--no-merge`, and one `merge`
collapses them all, to the same alignment a single run over the whole cohort writes:

```bash
disassembler stratify --input kmindex_result.json -o cohort.txt
split -l 500 -d -a 3 --additional-suffix=.txt cohort.txt part_
for p in part_*.txt; do
    disassembler walk --ref queries/markers/zika_ns5.fasta --input "$p" -o "${p%.txt}.fasta" --no-merge --allow-empty
done
# A piece that did not exit 0 has written what it finished: rerun it before merging
for p in part_*.txt; do
    grep -qs '"exit_code": 0,' "${p%.txt}.summary.json" || echo "not finished: $p"
done
disassembler merge --input part_*.fasta -o zika_ns5.fasta
```

`tile` takes `--no-merge` too, for a search that left several LexicMap tables. See
[`docs/merge.md`](docs/merge.md).

**To a tree.** The alignment is reference-length FASTA and rows are named by their first word,
so a tree builder takes it as it is. With FastTree, for example (not installed by this
package):

```bash
FastTree -nt -gtr zika_ns5.sieved.fasta > zika_ns5.nwk
```

**Crossing the routes.** Each tool recognises its input by content, so a search result does not
have to be converted first. `walk --input` takes a kmindex JSON or a LexicMap table as readily
as a list, and `stratify --filtered-table` cuts one LexicMap table down to a subset that `tile`
and `walk` can both read:

```bash
disassembler stratify --input hits.lexicmap.tsv -o subset.txt --bin 80:100:500 --filtered-table
disassembler tile --ref gene.fasta --input subset.filtered.tsv -o tiled.fasta
disassembler walk --ref gene.fasta --input subset.filtered.tsv -o walked.fasta
```

`queries/` holds reference CDSs to start from: PfCRT, HIV-1 *pol* and 26 marker genes under
`queries/markers/`. **One gene per run**: the walker keeps one primary per accession, so a
set of references holding two different genes reports only one of them. Several references are
fine when they are strains of the same gene, as `panels/sarscov2_spike_11strains.fa` is. See
[`queries/README.md`](queries/README.md) and [`panels/README.md`](panels/README.md).

## What comes out

Each tool writes **one file by default, named by `-o`**, and a summary beside it. Everything
else is written only when asked for, and takes its name from `-o` unless given a path.

For `walk`, `tile` and `merge` the default is the alignment: the reference row, then each
distinct clean row with the number of accessions carrying it, most common first.

```text
>REFERENCE_candida_auris_erg11 len=1575 count=7498 type=reference
>haplotype_00001 count=3111 freq=0.41491 tag=variant_rank_1
>haplotype_00002 count=1704 freq=0.22726 tag=variant_rank_2
...
>haplotype_00009 count=76 freq=0.01014 tag=WT
>haplotype_00014 count=16 freq=0.00213 tag=variant_rank_14 indels=1289_1290insCTG
```

Every row is the reference's length. A deletion, or a position the run does not cover, is `-`;
an insertion has no column, so it is named in the header instead. A row is *clean* when it
covers enough of the reference, stays in frame and has no premature stop (each engine's page
gives its exact rules); the rest are kept out of the alignment and written, labelled with why,
by `--flagged`.

On request (the same flags mean the same thing in both engines):

| flag | writes |
|---|---|
| `--per-accession` | the alignment before collapsing: one row per clean accession |
| `--no-merge` | not a file: it leaves `-o` itself uncollapsed, for `merge` to collapse with the alignments of other runs |
| `--accession-table` | one line per accession, whatever became of it, and which haplotype it joined |
| `--flagged` | the rows the clean rules kept out |
| `tile --catalogue`, `tile --a2m` | each haplotype's changes against the reference; the alignment in A2M |
| `walk --reconstructed`, `--alts` | the haplotypes as reconstructed, off the grid; the intra-host alternative alleles |
| `walk --snv-table`, `--vcf-dir`, `--bubbles` | intra-host SNVs as one long table or a VCF per accession; every bubble as JSON |

The walker's own records carry the numbers you need to decide whether to trust one:

```text
>SRR8209082_primary cov=1.000 pident=97.5 nodes=2479 ka=16859.3 vaf=1.00 min_vaf=0.690
>SRR8209082_alt1 cov=1.000 inherited_pident=97.5 nodes=2479 vaf=0.310 alt_kaf=3600.0 primary_vaf=0.690 fork=49624+ alt_node=49763+ detour=31 dlen=+0 span=1
```

`min_vaf=0.690` says the rarest allele this sequence carries was 69% of its fork, so the
primary is the majority at every site it passed. A clonal isolate reads `min_vaf=1.000`, and a
primary that combines alleles from two or more unlinked sites is tagged ` mixed=1`. (`vaf=` on
a primary is the constant 1.0 that earlier releases carried; `min_vaf=` is the measured one.)
The `alt1` record is the 31% allele at that same fork, written as its own full-length sequence
rather than as a coordinate.

`--snv-table` writes one row per (accession, site, allele), which is the form that scales to a
cohort:

```text
gene      pos   ref  alt  accession   af      ka_alt  ka_ref  fork   ka_saturated  block  anchor
hiv1_pol  2451  G    A    SRR8209082  0.3103  3600.0  8000.0  49624  0                    hiv1_pol
```

`--accession-table` is where everything per accession lives, including the accessions that
produced nothing and why. A few of its columns, for the same run:

```text
accession   outcome  status             haplotype_id     cov     pident  min_vaf  mixed  provisional  prune
SRR8209082  success  CLEAN_FULL_LENGTH  haplotype_00001  0.9996  97.52   0.6897   0      1            applied
```

`provisional` is 1 here because the gene's neighbourhood is unusually tangled (42% of this
accession's whole graph), which is the walker saying the walk was ambiguous rather than that it
failed.

Every tool also writes `<-o stem>.summary.json` to one contract
([`docs/summaries.md`](docs/summaries.md)): what ran, on what, with which settings, how it
ended, what was discarded and why, and statistics over the result. It holds nothing per
accession, so it is a few kilobytes at any cohort size, and a workflow can branch on it
without parsing logs:

```json
"run": {"status": "ok", "exit_code": 0, "n_records": 1, "n_ok": 1,
        "outputs": ["alignment", "accession_table", "reconstructed", "alts", "snv_table"]}
```

A worked cohort, from VCFs to a site-by-accession matrix, is in
[`docs/examples/vcf_example.md`](docs/examples/vcf_example.md).

## Conventions the five tools share

- **`--ref`, `--input`, `-o`.** The reference, the input and the one default output are spelled
  the same way everywhere. Every tool has `--help`, which ends with the exit statuses it can
  return.
- **Inputs are recognised by content, never by name.** A bare accession list, a LexicMap table,
  a kmindex JSON (one merged file, shard files, or a directory of them) and any tab-separated
  table with an `accession` column are told apart by what is in them, so a Galaxy
  `dataset_<id>.dat` works. Every input can be plain or gzip-compressed, which is also read
  from the file's first bytes, and most can be a pipe. zstd-compressed input is refused with a
  message; decompress it first.
- **One exit-code table.** 0 is success, 1 a failed run or an empty output, 2 a command line
  that could not be understood. `--allow-empty` turns an empty output into exit 0 and never
  forgives an error. The full table is in [`docs/summaries.md`](docs/summaries.md#run).
- **`--no-summary`** turns the summary off for a run.

**Coming from 0.1.x.** `harvest`, `fetch`, `msa`, `reconstruct`, `from-kmindex` and
`from-lexicmap` were removed in 0.2.0. Each still answers with one line saying what replaced
it. `walker` and `lexicmap` forward to `walk` and `tile` with a notice. Removed walker flags
(`-f`, `--out-dir`, `--emit-vcf`, `--emit-snv-table`, ...) are refused with the name of the
flag to use instead.

## Documentation

[`docs/README.md`](docs/README.md) is the index. In short:

How to use it:

- [`docs/stratify.md`](docs/stratify.md): choosing a cohort from a kmindex or LexicMap result
- [`docs/walker.md`](docs/walker.md): what the walker does, how to run it, its alignment and
  clean rules, multi-reference runs and offline caching, with every flag, output and exit
  code in [`docs/walker_reference.md`](docs/walker_reference.md)
- [`docs/tiler.md`](docs/tiler.md): the tiler, its tiers and its outputs
- [`docs/merge.md`](docs/merge.md): merging the alignments of a cohort that was run in pieces
- [`docs/sieve.md`](docs/sieve.md): diversity thinning and how to choose its threshold
- [`docs/examples/vcf_example.md`](docs/examples/vcf_example.md): intra-host SNVs on a Zika
  cohort, from VCF to the long table and DuckDB
- [`docs/summaries.md`](docs/summaries.md): the summary JSON every tool writes, the exit
  codes, and how output files are named
- [`docs/troubleshooting.md`](docs/troubleshooting.md): failure modes by symptom
- [`docs/galaxy.md`](docs/galaxy.md) and [`docs/packaging.md`](docs/packaging.md): Galaxy
  tools, Bioconda packages and releases

Why it works the way it does:

- [`docs/notes/contigs_vs_unitigs.md`](docs/notes/contigs_vs_unitigs.md): why the walker uses
  unitigs rather than Logan's contigs
- [`docs/notes/intra_accession_variance.md`](docs/notes/intra_accession_variance.md):
  the reference-matching minority allele bias, the pruning and majority-preference defaults
  that correct it, and what they still leave behind
- [`docs/notes/graphaligner_end_clipping.md`](docs/notes/graphaligner_end_clipping.md): why
  GraphAligner is pinned to 1.0.17b
- [`docs/notes/sieve_calibration.md`](docs/notes/sieve_calibration.md): the sieve calibration
  study
- [`bench/`](bench/README.md): the golden concordance gate and the k-mer sensitivity simulation

## Repository layout

```text
src/disassembler/   the Python package and the `disassembler` CLI (cmd/ holds one module per tool)
walker/             logan-walker, the Rust walker (see walker/README.md)
extern/             kmer-diversity-sieve, as a git submodule
queries/            reference CDSs (see queries/README.md)
panels/             multi-strain reference panels for multi-reference runs (see panels/README.md)
bench/              golden fixtures and gate, k-mer sensitivity simulation, accession lists
docs/               user and design documentation
tests/              Python tests, and the clean-rule fixtures both engines are held to
```

## Tests

```bash
(cd walker && cargo test --release)          # offline; network tests are #[ignore]
python -m unittest discover -s tests -t tests
bash tests/test_sieve.sh                      # builds the sieve submodule
bench/check_golden.sh                         # needs GraphAligner 1.0.17b and network
```

## Credits and license

`logan-walker` and the intra-host haplotype recovery method are by Andrew
([@as042](https://github.com/as042)). The diversity sieve is
[kmer-diversity-sieve](https://github.com/stevenweaver/kmer-diversity-sieve). See
[`NOTICE`](NOTICE). MIT licensed; see [`LICENSE`](LICENSE).
