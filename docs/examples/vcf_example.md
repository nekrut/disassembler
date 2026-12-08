# Intra-host SNP VCF: a worked Zika example

`walk --vcf-dir <DIR>` writes the on-path biallelic sites (intra-host SNPs) of each accession
with their `ka:f` frequency, on the reference's coordinates. This is that output on the Zika
NS5 cohort, plus what it becomes when the per-accession files are merged. Files referenced
here live in [`zika_ns5/`](zika_ns5/).

## One accession

```bash
disassembler walk -a SRR6251967 --ref queries/markers/zika_ns5.fasta \
  -o out/zika_ns5.fasta --vcf-dir out/vcf
```

writes the alignment to `out/zika_ns5.fasta` and, because it was asked for,
`out/vcf/SRR6251967.vcf` (the walker names VCFs `<accession>.vcf`; the copy committed
here as [`SRR6251967.zika_ns5.vcf`](zika_ns5/SRR6251967.zika_ns5.vcf) was renamed to
record which gene it came from). It holds 11 SNPs, each
a fork the walked path passes where both alleles clear the abundance and frequency gates:

```text
#CHROM    POS  ID  REF  ALT  QUAL  FILTER  INFO                                     FORMAT       SRR6251967
zika_ns5  246  .   T    G    .     KaSat   AF=0.1497;AO=4400.0;RO=25000.0;FORK=...   GT:AF:AO:RO  .:0.1497:4400.0:25000.0
zika_ns5  496  .   T    C    .     KaSat   AF=0.1166;AO=3300.0;RO=25000.0;FORK=...   GT:AF:AO:RO  .:0.1166:3300.0:25000.0
zika_ns5  517  .   G    A    .     KaSat   AF=0.1611;AO=4800.0;RO=25000.0;FORK=...   GT:AF:AO:RO  .:0.1611:4800.0:25000.0
...
```

Every row here is `KaSat` rather than `PASS`, which is explained [below](#the-kasat-filter):
this run sits at Logan's `ka:f` ceiling, so each frequency is a lower bound.

`REF` is the reference gene's base. `ALT` is **each sample allele that differs from that base**,
and `AF` is that allele's frequency. Usually the sample's minority allele, but **the majority
allele when the sample's consensus differs from the reference**, in which case `AF` is above
0.5, and **both alleles when neither matches the gene base**, in which case `RO` is 0.0.
`AO`/`RO` are the alleles' `ka:f` coverage, `FORK` the unitig id of the fork. `POS` is 1-based
within the reference CDS, and is the same column as in the alignment: both come from one
placement of the accession's sequence on the reference. With several references, every
accession's positions are on the grid reference (the first record, or `--grid-ref`), and an
`ANCHOR` field names the reference the accession was reconstructed against.

This matters for cohort work: filtering or averaging these frequencies as if they were all
minor-allele frequencies mixes in values above 0.5. Where you want the minor allele
specifically, take `min(af, 1 - af)`.

## The cohort, at scale: the long table

A gene can be matched by millions of SRA runs. A merged multi-sample VCF carries one field per
sample on every line, so at that scale it is a million-column, almost-entirely-empty matrix,
and it does not work. The data is sparse (each accession has a handful of SNP sites) and its two
axes are asymmetric: the site axis is bounded by gene length, the sample axis is unbounded. So
the cohort output is a **long ("tidy") table**, one row per `(accession, site, allele)`, not a
wide matrix.

```bash
disassembler walk --input accessions.txt --ref queries/markers/zika_ns5.fasta \
  -o out/zika_ns5.fasta --snv-table   # writes out/zika_ns5.snvs.tsv
```

[`zika_ns5.snvs.tsv`](zika_ns5/zika_ns5.snvs.tsv):

```text
gene      pos   ref  alt  accession    af      ka_alt  ka_ref   fork     ka_saturated  block  anchor
zika_ns5  2225  T    G    SRR6251963   0.1039  2900.0  25000.0  2503128  1                    zika_ns5
zika_ns5  2525  G    A    SRR6251963   0.1438  4200.0  25000.0  1834061  1                    zika_ns5
...
```

`ka_saturated` is the `KaSat` flag as a column, and `block` groups the rows that came from one
alternative haplotype and therefore do sit on one molecule; both are described below. A row
with no block is an independent call, which is most of them. `anchor` is the reference the
accession was reconstructed against, which with one reference is the gene itself.

Total rows are the sum of SNPs across accessions, a few per accession, so a million-run gene is
tens of millions of rows, a sub-GB columnar file. Each cluster shard writes its own file; point
DuckDB at the glob (`read_csv_auto('shard_*/*.snvs.tsv')`) and never materialise a dense matrix.
The two things you actually want are queries over it.

**Per-site summary** (this is what replaces the wide matrix, and it stays compact at any sample
count):

```sql
SELECT pos, ref, alt, count(*) AS n_samples,
       round(avg(af),3) AS mean_af, round(min(af),3) AS min_af, round(max(af),3) AS max_af
FROM read_csv_auto('zika_ns5.snvs.tsv', sep='\t')
GROUP BY pos, ref, alt HAVING count(*) >= 2 ORDER BY n_samples DESC;
```

```text
 pos  change  n_samples  mean_af
 2225 T>G     6          0.130
 2525 G>A     6          0.173
 2064 A>G     4          0.288
 871  G>A     3          0.229
 1762 G>A     3          0.146
 517  G>A     3          0.143
 ...
```

**Cross-sample co-occurrence** of two sites, the input to frequency-covariation phasing, is a
site-filtered self-join, not a scan of a matrix:

```sql
WITH a AS (SELECT accession FROM snv WHERE pos=2225),
     b AS (SELECT accession FROM snv WHERE pos=2525)
SELECT (SELECT count(*) FROM a JOIN b USING(accession)) AS both;   -- 6 of 6
```

Sites 2225 and 2525 carry a non-reference allele in the *same* six samples: perfect co-occurrence in
this cohort, computed without ever touching the sample axis as columns.

## Small cohorts only: merge and heatmap

For a bounded, curated cohort (tens to a few hundred samples) it is convenient to merge into a
multi-sample VCF and look at the dense matrix directly. **Do not do this at planetary scale:**
use the long table above. On this 8-sample example:

```bash
for f in *.vcf; do bcftools sort $f -Oz -o $f.gz; bcftools index $f.gz; done
bcftools merge -m none *.vcf.gz -o zika_ns5.cohort.merged.vcf
```

That gives the merged VCF committed here as
[`zika_ns5.cohort.merged.vcf`](zika_ns5/zika_ns5.cohort.merged.vcf): 32 sites across the 8
samples, 13 of them seen in two or more.

The sites x samples table itself does not need the merge, and the copy here is built straight
from the per-accession VCFs by
[`make_af_matrix.py`](zika_ns5/make_af_matrix.py), which also draws the figure below:

```bash
python3 docs/examples/zika_ns5/make_af_matrix.py out/vcf docs/examples/zika_ns5/zika_ns5
```

[`zika_ns5.af_matrix.tsv`](zika_ns5/zika_ns5.af_matrix.tsv) holds 32 sites across 8 samples, 13
of them seen in two or more.

## The matrix (small-cohort view)

![Zika NS5 intra-host SNP frequencies across the cohort](zika_ns5/zika_ns5.af_matrix.png)

Each cell is the frequency of the non-reference allele, which is the minor allele at these
sites; grey means the site was not polymorphic in that sample. The
picture is the point of the VCF: it has visible cross-sample structure. Two groups fall out.

- **Sites 2225 and 2525** carry a non-reference allele in the *same six* samples (SRR6251963,
  967, 969, 973, 979, 984) at 10-25%. Two rows that light up together across the same samples
  is the correlated-column signal that frequency-covariation phasing would run on.
- **Sites 517, 871, 955, 1762, 2039, 2064, 2153, 2182** cluster in SRR6251992 and SRR6251993
  (and 2064 partly in 6251973 and 6251979), a second, largely disjoint set.

A single sample's marginal frequencies cannot say whether two of its sites sit on the same
molecule (see [`../notes/intra_accession_variance.md`](../notes/intra_accession_variance.md)
section on phasing). But the *covariation of these frequencies across samples* is real linkage
information, and this merged matrix is exactly its input. So the one flag that annotates the
intra-host variation also produces the substrate for exploring cross-sample linkage.

## Caveats, restated

- Frequencies are `ka:f` coverage ratios at a graph fork, a proxy for allele frequency, not
  read counts, and they can be distorted where a unitig is repeat-collapsed.
- The VCF is per-site, not phased: two rows do not assert co-occurrence on one molecule. Both
  caveats are written into every file's `##` header.
- Substitutions only; indel alleles are in the alternatives file (`--alts`).

## INFO after a merge

`AF`, `AO`, `RO` and `FORK` are written to both INFO and FORMAT. After `bcftools merge` the
INFO fields hold **one sample's** values, not the cohort's. At site 517 of the merged file here,
the three samples that carry the allele read 0.1611, 0.132 and 0.1349 in FORMAT, while INFO
reports `AF=0.1349`, the last of them. Read per-sample values from FORMAT and treat merged INFO
as unreliable; the matrix script above reads FORMAT for that reason.

## Linked substitutions share a `BLOCK`

An alternative haplotype carrying more than one substitution is now called site by site, and
those rows carry the same `BLOCK` id. That tag matters for interpretation: the `##source`
caveat says two rows do not assert co-occurrence, and for independent rows that is right, but
rows sharing a BLOCK came from one alternative and therefore **do** sit on one molecule. It is
the only co-occurrence this output asserts.

Until 0.2.0 such alleles were dropped from both the VCF and the SNV table entirely, with no
message, so dense variable regions were under-reported precisely where they are most
interesting. Two rows of `zika_ns5.snvs.tsv` carry a block.

## The `KaSat` filter

From 0.2.0 a row whose fork touches Logan's `ka:f` ceiling of 25,000 is FILTERed `KaSat`
rather than `PASS`. The frequencies on such a row are ratios against a total that is a lower
bound, so `AF` is overstated by an unknown amount; the true depth cannot be recovered from the
unitig file, so the row is published with a flag rather than dropped or silently adjusted.

This matters most on exactly the samples these outputs are for. Deep viral and amplicon runs
sit at the ceiling: `SRR6251967.zika_ns5.vcf` here has `RO=25000.0` in all 11 of its rows, and
58 of the cohort's 59 SNV rows are flagged.

`bcftools view -f PASS` therefore drops these rows now, where in 0.1.x it kept them unmarked.
That is the intended behaviour: a cohort frequency matrix built from saturated rows is built
from lower bounds. To keep them, filter on `KaSat` explicitly and treat the frequencies as
minima.

## Regenerating these files

The eight accessions are `SRR6251963`, `967`, `969`, `973`, `979`, `984`, `992` and `993`.
The VCF, the merged VCF and the matrix come from one run on 2026-11-18, under GraphAligner
1.0.17b and bcftools 1.21. The SNV table is from a rerun under 0.2.0 on 2026-12-08, which
reproduced that run exactly: the per-accession VCF is byte-identical, and the table is the
earlier one plus its `anchor` column.

```bash
disassembler walk --input accessions.txt --ref queries/markers/zika_ns5.fasta \
    -o out/zika_ns5.fasta --vcf-dir out/vcf --snv-table
cp out/zika_ns5.snvs.tsv  docs/examples/zika_ns5/zika_ns5.snvs.tsv
cp out/vcf/SRR6251967.vcf docs/examples/zika_ns5/SRR6251967.zika_ns5.vcf
python3 docs/examples/zika_ns5/make_af_matrix.py out/vcf docs/examples/zika_ns5/zika_ns5

cd out/vcf && for f in SRR*.vcf; do bcftools sort $f -Oz -o $f.gz; bcftools index $f.gz; done
bcftools merge -m none ./*.vcf.gz -o merged.vcf   # -> zika_ns5.cohort.merged.vcf
```

The same run writes the cohort's alignment, `out/zika_ns5.fasta`: the reference row and five
distinct haplotypes among the eight accessions. All eight are marked `mixed` in the accession
table, since each primary crosses two or more of the sites above, which is what this page is
about: the alignment carries one majority sequence per accession, and the alleles it chose
between are here.

Run the merge from the directory holding the VCFs, with relative paths: `bcftools` writes its
whole command line into `##bcftools_mergeCommand`, so absolute paths end up committed.
