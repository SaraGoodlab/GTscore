GTscore
================

<!-- README.md is generated from README.Rmd. Please edit that file -->

GTscore calls SNP and microhaplotype genotypes from amplicon sequencing
reads or existing allele counts. This repository is a fork of [Garrett
McKinney’s GTscore](https://github.com/gjmckinney/GTscore).

- See [what changed in this fork](FORK_CHANGES.md) for differences in
  read counting, genotype calling, and exports.
- Read the [GTscore manual](MANUAL.md) for input formats, pipeline
  options, results, and troubleshooting.
- Follow the [Chinook salmon tutorial](TUTORIAL.Rmd) to reproduce the
  analysis in R.

## Set up

Install R and Perl with `IO::Uncompress::Gunzip`. The examples below use
base R and standard Perl modules. Download or clone
[SaraGoodlab/GTscore](https://github.com/SaraGoodlab/GTscore) and open a
terminal in the directory containing `GTscore_pipeline.R`.

Check that Perl can load the gzip module and R can display the pipeline
options. Run all commands from this directory.

``` bash
perl -MIO::Uncompress::Gunzip -e 'print "Perl $^V, Gunzip $IO::Uncompress::Gunzip::VERSION\n"'
Rscript GTscore_pipeline.R --help
```

For the tested package versions, optional plots with `ggplot2`, or an
Apptainer container, see the [dependency guide](DEPENDENCIES.md).

## Try the bundled example

The [Chinook salmon example](example/) includes count tables, so you can
call SNP genotypes without downloading FASTQ files. For each run, set
`--out-dir` to a directory that does not yet exist.

``` bash
Rscript GTscore_pipeline.R \
  --locus-table example/LocusTable_singleSNPs.txt \
  --allele-reads example/AlleleReads_singleSNPs.txt \
  --read-summary example/GTscore_individualSummary.txt \
  --mode singleSNPs --qc-report --out-dir example-results
```

Open `example-results/QC_report.html` in a browser. In the **Samples**
table, click **Imbalance** twice to bring the highest values to the top.
Choose **Inspect** to examine the allele counts for one sample. In the
**Loci** table, the same button shows all samples at a single biallelic
locus.

You can [inspect points and save
plots](MANUAL.md#html-report-and-call-diagnostics) as PNG or SVG files
offline. Add `--plots` to the pipeline command if you also want a JPEG
for every eligible sample and locus. The genotype calls are in
`example-results/polyGenResults_singleSNPs.txt`.

## Analyze your own FASTQ files

1.  Put one plain or gzipped FASTQ per sample in `reads/`.
2.  Create `samples.tsv` with two tab-separated columns named `Sample`
    and `Path`. Give each sample a unique ID and a path relative to
    `reads/`.
3.  Save your assay’s primer and probe panel as `panel.tsv`. See the
    [input formats and examples](MANUAL.md#prepare-fastq-inputs).

Run the pipeline to count reads and call both SNPs and microhaplotypes.

``` bash
Rscript GTscore_pipeline.R \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --mode both --qc-report --out-dir results
```

The pipeline writes separate genotype tables for each mode and one
combined report at `results/QC_report.html`. See the [output
guide](MANUAL.md#read-the-results) for file descriptions.
