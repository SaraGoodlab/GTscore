# GTscore fork manual

This manual covers the SaraGoodlab fork’s command-line workflow and R functions for calling genotypes from amplicon sequencing data. The original Word manual is available for reference. [Original GTscore manual](GTScoreDocumentation%20V1.3.docx)

- [Get started](#get-started)
- [Prepare FASTQ inputs](#prepare-fastq-inputs)
- [Count reads and call genotypes](#count-reads-and-call-genotypes)
- [Run in parallel and resume counting](#run-in-parallel-and-resume-counting)
- [Start from existing count tables](#start-from-existing-count-tables)
- [Read the results](#read-the-results)
- [Use GTscore from R](#use-gtscore-from-r)
- [Inspect individual read sequences](#inspect-individual-read-sequences)
- [Troubleshoot a run](#troubleshoot-a-run)

## Get started

Run each command with `--help` for its current CLI options. This guide includes workflows and explains how the options affect outputs.

Run commands from the repository root. Install R and a Perl installation with `IO::Uncompress::Gunzip`. Install `ggplot2` if you use `--plots` or call the R plotting functions. A Perl build with `fork` support is required for parallel counting. The dependency guide explains how to restore the pinned R environment and install the optional alignment tools. [Dependency guide](DEPENDENCIES.md)

The `example/` directory contains Chinook salmon count tables, read summaries, and the panel and sample manifest. Run this example to try the genotype caller and QC report with the bundled data.

```bash
Rscript GTscore_pipeline.R \
  --locus-table example/LocusTable_singleSNPs.txt --allele-reads example/AlleleReads_singleSNPs.txt \
  --out-dir example-results --qc-report --call-diagnostics \
  --read-summary example/GTscore_individualSummary.txt
```

Open `example-results/QC_report.html` in a browser. The output directory must be new for every completed pipeline run. The [README](README.md#about-the-data) describes the example data and shows the resulting plots.

## Prepare FASTQ inputs

### Sample manifest

Use a tab-separated manifest with one row per sample. The first column is a unique sample ID and the second is a FASTQ path. Keep the tab separators when copying the example.

```tsv
Sample	Path
sample.01	sample.01.fastq.gz
sample.02	sample.02.fastq
```

A one-column list of FASTQ paths also works. GTscore derives each ID from the filename by removing its FASTQ extension and any `.gz` suffix. Dots within the ID are preserved. Relative paths resolve from `--in-dir` when provided or from the working directory. Absolute paths can appear in either manifest format. Provide one read stream per sample. If a sample spans several lanes, combine compatible lane files upstream. GTscore processes individual FASTQ records and has no mate-pair matching step.

The R pipeline uses `--input-format auto` by default. It treats paths ending in `.gz` as gzip and reads all members of a concatenated gzip file. Use `fq` or `fastqgz` to select a format explicitly for the entire run. Inputs use four lines per FASTQ record with equal sequence and quality lengths.

### Primer and probe panel

Create a tab-separated panel with these eight columns in order. The counter also accepts `Locus_ID` for the first column.

```tsv
Locus	Ploidy	SNPpos	Allele1	Allele2	Probe1	Probe2	Primer
L1	2	1	A	C	CCCCCC	CCCCCG	AAAA
```

| Column | What to enter |
| --- | --- |
| `Locus` | Amplicon ID. Reuse it for multiple SNPs or alternate primers at the same locus. |
| `Ploidy` | Positive integer giving the number of allele copies. Use consistent ploidy for each locus. |
| `SNPpos` | Integer identifying and ordering the SNP within a locus. The SNP output uses IDs such as `L1_1`. Probe matching searches the read sequence without using this value as an offset. |
| `Allele1`, `Allele2` | Two distinct allele labels. Avoid commas and whitespace. Use the same allele pair for repeated rows at the same SNP. |
| `Probe1`, `Probe2` | Probe sequences corresponding to the two allele labels. The counter accepts literal sequences and its supported pattern syntax, including character classes such as `[AG]` and repeat quantifiers. |
| `Primer` | Exact `A`, `C`, `G`, or `T` sequence expected at the start of the read. |

For SNP read correction, append two numeric columns, conventionally `Corr1` and `Corr2`, in allele order. Repeat the same correction factor for each allele at that SNP if it appears in multiple rows.

### Demultiplex pooled reads

If the input is one pooled FASTQ, `DemultiplexGTseq.pl` can split it using index sequences already present in the FASTQ headers. Prepare a three-column TSV with a header and the sample ID, i7 sequence, and i5 sequence in that order. The script looks up the final colon-delimited header field as `i7+i5`. Use the index orientation recorded in the headers and give each barcode pair a unique entry.

```bash
mkdir demultiplexed
perl DemultiplexGTseq.pl -b barcodes.tsv -s pooled.fastq.gz --outDir demultiplexed
```

The command writes plain FASTQ files by sample, a FASTQ of discarded reads, and barcode counts in the run log and discard summary. List the per-sample FASTQs in the manifest for counting.

## Count reads and call genotypes

Starting from sample FASTQs, this command writes both SNP and microhaplotype calls, the QC report, and the per-call diagnostics. The manifest paths in the preceding example are relative to `reads`.

```bash
Rscript GTscore_pipeline.R \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --out-dir results --mode both --qc-report --call-diagnostics
```

### How reads are assigned

The counter first checks the start of the read against the listed primers. By default it uses the length of the shortest primer in the panel for every prefix. With `--use-full-primer`, it checks full-length primers, trying the longest matching length first and moving to shorter matches if it finds no probe support. At candidate loci, it searches the read for each probe and its reverse complement. To count both read orientations, provide the starting primer expected for each orientation and assign those rows to the same locus.

- **Off-target** reads have no matching starting primer.
- **Primer only** reads have a matching primer and no supporting probes. They contribute to a locus’s primer tally when the primer identifies one locus.
- **Primer and probe** reads are assigned to a single locus. A read can count toward SNP alleles when it supports only part of the locus. Haplotype counting requires one supported allele at every SNP in the locus.
- **Ambiguous** reads support both alleles at a SNP or have probe support at multiple candidate loci. The counter reports them separately and excludes them from SNP and haplotype allele counts. Each implicated locus receives an ambiguity tally.

### Calling and export options

| Option | Effect |
| --- | --- |
| `--mode singleSNPs`, `haplotypes`, or `both` | Choose which genotypes to call. The default is `singleSNPs`. `both` requires FASTQ inputs. |
| `--max-haplotype-snps N` | Cap SNPs per locus during FASTQ counting (default 8). Increasing the cap allows larger allele tables and may require substantially more memory for genotype calling. |
| `--allele-order alphabetical` or `original` | Set SNP table allele order. The default is `alphabetical`. Haplotype labels are sorted. |
| `--p-thresh 0.05` | Set the likelihood-ratio p-value cutoff. With multiple genotype candidates, a call must pass the cutoff. Lower values are more stringent. |
| `--epsilon 0.01` | Set the caller’s modeled error rate. |
| `--correct-reads` | Use adjusted counts for SNP calling and QC. Requires two finite correction factors per SNP. Use it with `singleSNPs` or `both`. |
| `--genepop` | Write a Genepop file containing diploid loci. The R export function can also include haploid loci. |
| `--rubias` | Write a Rubias TSV for diploid loci. Add `--metadata metadata.tsv` to include sample metadata. |
| `--plots` | Save scatterplots as JPEGs by locus and sample, where applicable. |
| `--duplicates` | Compare each sample pair, treating swapped allele order as the same genotype. Optionally filter the pair TSV with `--min-match` and `--min-common`, both on a 0–1 scale. |

Rubias metadata uses `sample_type`, `repunit`, `collection`, and `indiv` columns. Set `indiv` to the exact sample ID and give each sample at most one row. Metadata rows may appear in any order.

The duplicate comparison divides matching genotypes by the number of loci called in both samples. It divides shared calls by all loci under comparison to report the shared-locus proportion. In an unfiltered pair TSV, a pair with zero shared calls has an undefined match proportion, written as `NA`.

## Run in parallel and resume counting

```bash
Rscript GTscore_pipeline.R \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --out-dir parallel-results --mode both --workers 4 --batch-size 25000 \
  --sequence-budget 100000 --checkpoint-dir count-checkpoints --retries 1
```

- `--workers` sets the maximum number of samples counted concurrently. The default is one.
- `--batch-size` sets the maximum number of distinct sequences buffered per worker. The default is 25,000. Smaller batches may repeat classification for sequences that recur across batches.
- `--sequence-budget` limits buffered distinct sequences across workers. GTscore can reduce the worker count or shrink the batch to meet this limit. The default `0` disables the combined limit. Actual RAM use also depends on read lengths, the panel, and other per-worker data.
- `--checkpoint-dir` saves a result after each completed sample. Use a directory outside `--out-dir`. GTscore fingerprints the FASTQ contents and checks the sample ID, panel, resolved input format, settings that affect output, and counter implementation. Checkpoint reuse still reads the FASTQ files to verify their contents.
- `--retries` is the number of additional attempts for a sample reporting a counting error. It defaults to zero.

After a failure or interruption, rerun with the same checkpoint directory and a new or absent results directory. GTscore prints the number of checkpoints reused. The merged count tables and read summaries follow the current manifest order. The checkpoint directory can hold older versions as well as the current entries when inputs or settings change.

## Start from existing count tables

Pass a matching locus table and allele count table for one mode. This allows the same read counts to be reused with different caller or reporting options.

```bash
Rscript GTscore_pipeline.R \
  --locus-table results/LocusTable_haplotypes.txt \
  --allele-reads results/AlleleReads_haplotypes.txt \
  --mode haplotypes --out-dir haplotype-review --qc-report \
  --read-summary results/GTscore_individualSummary.txt
```

Both tables are TSVs despite the `.txt` extension. The locus table has `Locus_ID`, `ploidy`, and `alleles` columns. SNP tables can also have a `correctionFactors` column. The allele count table has a locus ID in the first field and one column per sample. Each sample cell holds comma-separated nonnegative integer counts in the allele order listed for that locus. Use `0,0` for zero depth at a biallelic locus. Keep sample and locus IDs unique.

## Read the results

### Output files

| Files | Contents |
| --- | --- |
| `LocusTable_<mode>.txt`, `AlleleReads_<mode>.txt` | Raw locus and allele count tables for both modes when starting from FASTQs. |
| `GTscore_individualSummary.txt`, `GTscore_locusSummary.txt` | Read assignment summaries by sample and locus for FASTQ runs. |
| `polyGenResults_<mode>.txt` | Genotype grid for each requested mode. Rows are loci and columns are samples. Calls use comma-separated allele labels. A no-call is written as `0`. |
| `sampleSummary_<mode>.tsv`, `locusSummary_<mode>.tsv` | Genotype call rate, eligible balance tests, and other QC metrics. |
| `AlleleReads_singleSNPs_corrected.txt` | Adjusted SNP counts when `--correct-reads` is enabled. |
| `Genepop_<mode>.txt`, `Rubias_<mode>.tsv` | Optional exports. |
| `locusPlots_<mode>/`, `samplePlots_<mode>/` | Optional per-locus and per-sample JPEGs. |
| `QC_report.html`, `callDiagnostics_<mode>.tsv`, `duplicatePairs_<mode>.tsv` | Optional QC, call diagnostics, and pair comparisons. |
| `run.tsv`, `inputs.tsv`, `session-info.txt` | Run settings and code checksums, absolute input paths and SHA-256 checksums, and R session details. `run.tsv` also records software versions and the Git revision when available. |

`<mode>` is either `singleSNPs` or `haplotypes`. The sample QC column `Heterozygosity` uses all assayed loci as the denominator. `HeterozygosityCalled` uses called loci. The balance score `conScore` is the fraction of eligible diploid heterozygotes with a two-sided balance-test p-value at or below 0.05. `BalanceEligible` gives that denominator. The locus average read depth uses samples with positive depth. An undefined proportion is written as `NA`.

### HTML report and call diagnostics

Open `QC_report.html` to filter sample and locus tables by ID, call rate, or allele imbalance. Use **Inspect** to draw a scatterplot for a biallelic locus or for a sample across diploid biallelic loci. FASTQ runs include read assignment automatically. Add `--read-summary` together with `--qc-report` to include a read assignment TSV from an earlier counting run. The report includes up to 100 duplicate candidates per mode when `--duplicates` is set. Its default screening thresholds are 80% genotype match and 75% shared loci. Use `--min-match` and `--min-common` to set your own thresholds for both the report and the TSV.

With `--call-diagnostics`, the TSV has one row per locus and sample. `ReadDepth` reflects the counts used by the caller, including any corrections. `LogLikelihoodGap` is the best genotype’s natural-log likelihood minus the runner-up’s. It can be `Inf` if only the best candidate has a finite likelihood. `LikelihoodPValue` gives the p-value for that comparison. Both fields are `NA` when a comparison is unavailable.

| `NoCallReason` | Meaning |
| --- | --- |
| `zero_depth` | The allele counts used for the call sum to zero. |
| `no_finite_likelihood` | Every candidate genotype has a non-finite likelihood. |
| `likelihood_tie` | Multiple genotypes share the highest likelihood. |
| `insufficient_likelihood_gap` | The best genotype missed the likelihood-ratio cutoff. |
| `NA` | A genotype was called. |

## Use GTscore from R

Load the counts as character data to preserve sample IDs such as `002` and the comma-separated allele count cells. Parse and validate those counts once with `prepareAlleleCounts()` before reusing them for calling, summaries, or plotting.

```r
source("GTscore.R")
read_tsv <- function(path, row_names = NULL) {
  read.delim(path, row.names = row_names, check.names = FALSE,
             colClasses = "character", quote = "", comment.char = "")
}

loci <- read_tsv("example/LocusTable_singleSNPs.txt")
reads <- prepareAlleleCounts(loci, read_tsv("example/AlleleReads_singleSNPs.txt", 1L))
calls <- polyGen(loci, reads, p_thresh = 0.05, epsilon = 0.01)
qc <- summarizeQC(calls, reads, loci)
locus_qc <- qc$locus
sample_qc <- qc$sample
```

For per-call output, pass `diagnostics_file = "calls.tsv"` to `polyGen()`. Use `plotGenotypes()` for locus plots and `plotGenotypes_sample()` for sample plots. Both accept `type = "scatter"` or `type = "ratio"` on eligible loci. The R functions `exportGenepop()`, `exportRubias()`, and `IDduplicateSamples()` support manual export and duplicate screening.

## Inspect individual read sequences

### Standalone read counter

Use the Perl counter to create only the read tables and summaries, or to inspect which sequences were counted or discarded. Create the output directory before invoking a Perl command. The Perl tools refuse to replace existing output files.

```bash
mkdir read-counts
perl AmpliconReadCounter.pl -p panel.tsv --files samples.tsv --inDir reads \
  --outDir read-counts --i auto --printMatched --printDiscarded
```

`--printMatched` writes `<sample>_matchedReads.txt`. `--printDiscarded` writes `<sample>_unmatchedReads.txt` for primer-only and off-target sequences, and `<sample>_ambiguousReads.txt` for ambiguous sequences. Listing rows contain a unique sequence and its summed count for that sample. For parallel or resumable counting, the Perl flags are `--workers`, `--batchSize`, `--sequenceBudget`, `--checkpointDir`, and `--retries`. The FASTQ tools default to `auto`. Use `--input-format` (alias `--i`) to force `fq` or `fastqgz`. The counter and matcher accept `--panel` (alias `-p`), `--samples` (alias `--files`), and `--in-dir` (alias `--inDir`). The Perl tools that accept `--outDir` also accept `--out-dir`.

Use `--prefix` to label outputs, `--useFullPrimer` to match the entire primer, and `--alleleOrder original` to keep SNP alleles in panel order. The counter's `--inputDigests` option writes a NUL-delimited FASTQ checksum sidecar. Its first field is the sample count, followed by one sample ID, absolute FASTQ path, and SHA-256 digest per manifest entry.


### Locus diagnostics and mismatch plots

Use `matchReads.pl` to produce a TSV of sequences by sample and locus. Select `primerProbe` for SNP-level matches or `primer` for reads that start with a listed primer. The `primer` mode can report a sequence against several loci if they share a primer prefix. Use equivalent primer options in counting and diagnostics when comparing their results. The matcher accepts `--useFullPrimer`, `--batchSize`, and `--prefix`.

```bash
mkdir locus-diagnostics
perl matchReads.pl -p panel.tsv --files samples.tsv --inDir reads \
  --i auto --matchType primerProbe --outDir locus-diagnostics

perl seqMismatchPositions.pl --amplicons reference.fasta \
  --matchedSeqs locus-diagnostics/matchedReads_primerProbeAligned.txt \
  --matchType primerProbe --outDir locus-diagnostics
```

The mismatch tool also accepts a `Locus` and `RefSeq` TSV. Set `--prefix` to label the mismatch output. Give each reference the amplicon ID used in the panel, such as `L1` for SNP `L1_1`. The tool compares read and reference positions from the start of each sequence and sums mismatches weighted by read count. Use same-orientation references for this position-by-position comparison. Run `summarizeMismatches()` in R to plot the resulting `mismatchPositions_primerProbe.txt` table.

For a multiple-sequence alignment, load the panel and matched reads in R. This example filters to one SNP before alignment. The function writes FASTA and aligned TSV files and can also produce formatted workbooks with `xlsx = TRUE`. Use `type = "primer"` and the amplicon ID when using the primer-only listing. [Optional alignment dependencies](DEPENDENCIES.md#optional-diagnostics)

```r
source("GTscore.R")
panel <- read.delim("panel.tsv")
matched <- read.delim("locus-diagnostics/matchedReads_primerProbeAligned.txt")
alignMatchedSeqs(primerProbes = subset(panel, Locus == "L1" & SNPpos == 1),
                 matchedReads = subset(matched, Locus == "L1_1"),
                 saveDir = "locus-diagnostics/alignment", xlsx = FALSE)
```

## Troubleshoot a run

| Symptom | What to check |
| --- | --- |
| FASTQ parsing or decompression stops | Use the indicated file and record number to locate the problem. Confirm the gzip format and check for incomplete records or inconsistent sequence and quality lengths. |
| Unexpectedly many off-target reads | Check whether reads start at the expected primer and in the orientation listed in the panel. Check for sequence before the primer and determine whether full-primer matching is enabled. |
| Many primer-only or ambiguous reads | Compare the per-sample read listings with the locus definitions. For ambiguous reads, check for shared primer prefixes and support for both allele probes or for multiple loci. |
| A checkpoint is skipped | Verify that the FASTQ content, sample ID, panel, input format, settings that affect output, and counter implementation match the earlier run. The counter prints how many checkpoints were reused. |
| A checkpoint reports damaged counts | Remove the individual checkpoint directory named in the error and rerun with the same checkpoint root to recount that sample. |
| High memory use or slow counting | Lower `--batch-size` or `--sequence-budget` to reduce buffering. Review I/O throughput before increasing `--workers`, especially for compressed data or a shared filesystem. |
| The pipeline reports that the output directory exists | Choose a new `--out-dir`. Keep the checkpoint directory separate so you can reuse it across runs. |
