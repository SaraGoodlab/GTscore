# GTscore fork manual

The SaraGoodlab fork of GTscore calls genotypes from amplicon sequencing data. You can run it from the command line or call its functions from R. [Original GTscore manual](GTScoreDocumentation%20V1.3.docx)

- [Get started](#get-started)
- [Prepare FASTQ inputs](#prepare-fastq-inputs)
- [Count reads and call genotypes](#count-reads-and-call-genotypes)
- [Run in parallel and resume counting](#run-in-parallel-and-resume-counting)
- [Start from existing count tables](#start-from-existing-count-tables)
- [Read the results](#read-the-results)
  - [Interpret QC metrics](#interpret-qc-metrics)
  - [Use the HTML report](#html-report-and-call-diagnostics)
- [Use GTscore from R](#use-gtscore-from-r)
- [Inspect individual read sequences](#inspect-individual-read-sequences)
- [Troubleshoot a run](#troubleshoot-a-run)

## Get started

Run the commands from the repository root. Use `--help` to see the options for each command. You need R and Perl with `IO::Uncompress::Gunzip`. Install `ggplot2` if you use `--plots` or call plotting functions in R. For parallel counting, use a Perl build that supports `fork`. For the pinned R environment and optional alignment tools, see the [dependency guide](DEPENDENCIES.md).

To try the genotype caller and QC report, use the Chinook salmon SNP tables and sample read summary in `example/`. The directory also holds the panel and sample manifest.

```bash
Rscript GTscore_pipeline.R \
  --locus-table example/LocusTable_singleSNPs.txt --allele-reads example/AlleleReads_singleSNPs.txt \
  --out-dir example-results --qc-report --call-diagnostics \
  --read-summary example/GTscore_individualSummary.txt
```

Open `example-results/QC_report.html` in a browser. Choose a fresh output directory each time you run the pipeline. The [Chinook salmon tutorial](TUTORIAL.Rmd) walks through the analysis in R. [Build the documentation](DEPENDENCIES.md#build-the-readme-and-tutorial) to see the tutorial with plots.

## Prepare FASTQ inputs

### Sample manifest

List one sample per row, with a unique sample ID followed by a tab and the FASTQ path. Keep the tabs if you copy this example.

```tsv
Sample	Path
sample.01	sample.01.fastq.gz
sample.02	sample.02.fastq
```

You can also list just the FASTQ paths. GTscore takes each ID from the filename, stripping the FASTQ extension and any `.gz` suffix and keeping dots within the ID. Either format accepts absolute paths. GTscore resolves relative paths against `--in-dir` or, if you omit it, the working directory.

Give each sample one read stream. If a sample spans several lanes, combine compatible lane files before running GTscore. It processes FASTQ records one at a time and does not match mate pairs.

With the default `--input-format auto`, the R pipeline treats paths ending in `.gz` as gzip and reads every member of a concatenated gzip file. Use `fq` or `fastqgz` to force one format for the whole run. Each FASTQ record needs four lines, and the sequence and quality strings must have the same length. The counter checks the quality string and uses the sequence for matching. It cannot read sample sequences in FASTA format. The [mismatch tool](#locus-diagnostics-and-mismatch-plots) accepts FASTA references.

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
| `SNPpos` | Integer that identifies and orders the SNP within a locus. The SNP output uses IDs such as `L1_1`. Probe matching searches the whole read, independent of this position. |
| `Allele1`, `Allele2` | Two distinct allele labels. Avoid commas and whitespace. Use the same allele pair for repeated rows at the same SNP. |
| `Probe1`, `Probe2` | One probe for each allele label. The counter accepts literal sequences and patterns with character classes such as `[AG]` and repeat quantifiers. |
| `Primer` | Exact `A`, `C`, `G`, or `T` sequence expected at the start of the read. |

For SNP read correction, append two numeric columns, conventionally `Corr1` and `Corr2`, in allele order. Repeat the same correction factor for each allele at that SNP if it appears in multiple rows.

### Demultiplex pooled reads

To split a pooled FASTQ, run `DemultiplexGTseq.pl` with a three-column TSV listing the sample ID, i7 sequence, and i5 sequence in that order, with a header row. The script looks for `i7+i5` in the last colon-delimited field of each FASTQ header. Use the index orientation recorded in those headers and enter each barcode pair once.

```bash
mkdir demultiplexed
perl DemultiplexGTseq.pl -b barcodes.tsv -s pooled.fastq.gz --outDir demultiplexed
```

The command writes a plain FASTQ for each sample and a separate FASTQ for discarded reads. Find the barcode counts in the run log and discard summary. List the sample FASTQs in the manifest for counting.

## Count reads and call genotypes

This run calls SNPs and microhaplotypes from sample FASTQs. It writes a single QC report, plus a per-call diagnostics file for each mode. The relative paths in the manifest start at `reads`.

```bash
Rscript GTscore_pipeline.R \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --out-dir results --mode both --qc-report --call-diagnostics
```

### How reads are assigned

The counter checks the start of each read for a primer match. By default, it trims every primer to the length of the shortest one in the panel. With `--use-full-primer`, it starts with the longest matching primer and tries shorter matches if the probes give no support. At each candidate locus, the counter searches the read for each probe and its reverse complement. To count both read orientations, give the expected starting primer for each orientation and use the same locus ID for both rows.

- Off-target reads have no matching primer at the start.
- Primer-only reads match a primer and have no probe support. The counter adds them to a locus's primer tally when the primer identifies a single locus.
- Primer-and-probe reads match a single locus. A read with support at only some SNPs can still count toward those SNP alleles. For a haplotype, the read must support one allele at every SNP in the locus.
- Ambiguous reads support both alleles at a SNP or have probe support at more than one candidate locus. The counter tallies them separately for each implicated locus and leaves them out of SNP and haplotype allele counts.

### Calling and export options

| Option | Effect |
| --- | --- |
| `--mode singleSNPs`, `haplotypes`, or `both` | Choose which genotypes to call. The default is `singleSNPs`. `both` requires FASTQ inputs. |
| `--max-haplotype-snps N` | Cap SNPs per locus during FASTQ counting (default 8). Increasing the cap allows larger allele tables and may require substantially more memory for genotype calling. |
| `--allele-order alphabetical` or `original` | Set SNP table allele order. The default is `alphabetical`. The counter sorts haplotype labels. |
| `--p-thresh 0.05` | Set the likelihood-ratio p-value cutoff. With multiple genotype candidates, a call must pass the cutoff. Lower values are more stringent. |
| `--epsilon 0.01` | Set the caller’s modeled error rate. |
| `--correct-reads` | Use adjusted counts for SNP calling and QC. Requires two finite correction factors per SNP. Use it with `singleSNPs` or `both`. |
| `--genepop` | Write a Genepop file containing diploid loci. The R export function can also include haploid loci. |
| `--rubias` | Write a Rubias TSV for diploid loci. Add `--metadata metadata.tsv` to include sample metadata. |
| `--qc-report` | Write one HTML report with sortable tables, interactive scatterplots and individual PNG and SVG downloads. |
| `--plots` | Use `ggplot2` to save all eligible locus and sample scatterplots as JPEGs. You can use this option together with `--qc-report`. |
| `--duplicates` | Compare each sample pair, treating swapped allele order as the same genotype. To filter the pair TSV, set `--min-match` and `--min-common` to values from 0 to 1. |

Rubias metadata uses `sample_type`, `repunit`, `collection`, and `indiv` columns. Set `indiv` to the exact sample ID and give each sample at most one row. Metadata rows may appear in any order.

For each pair, the match proportion is the fraction of shared calls with the same genotype. The common proportion is the fraction of all compared loci with a call in both samples. In an unfiltered pair TSV, pairs with no shared calls have a match proportion of `NA`.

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

After a failure or interruption, rerun with the same checkpoint directory and a fresh results path. GTscore prints how many checkpoints it reused and writes the merged count tables and read summaries in the order of the current manifest. If inputs or settings change, old checkpoint files can remain alongside new ones.

## Start from existing count tables

To rerun calling or reporting with different options, pass the existing locus and allele count tables for one mode.

```bash
Rscript GTscore_pipeline.R \
  --locus-table results/LocusTable_haplotypes.txt \
  --allele-reads results/AlleleReads_haplotypes.txt \
  --mode haplotypes --out-dir haplotype-review --qc-report \
  --read-summary results/GTscore_individualSummary.txt
```

Both tables are tab-separated files with a `.txt` extension. The locus table has `Locus_ID`, `ploidy`, and `alleles` columns. SNP tables can also have a `correctionFactors` column. The allele count table has a locus ID in the first field and one column per sample. In each sample cell, list nonnegative integer counts separated by commas, in the allele order for that locus. Use `0,0` for zero depth at a biallelic locus. Keep sample and locus IDs unique.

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

`<mode>` is either `singleSNPs` or `haplotypes`.

### Interpret QC metrics

The sample and locus summaries give proportions as fractions. The HTML report displays them as percentages. An undefined proportion appears as `NA` in the TSV and as a dash in the report.

| Report column | TSV field | Interpretation |
| --- | --- | --- |
| Call rate | `GenotypeRate` | For a sample, the fraction of assayed loci with a call. For a locus, the fraction of samples with a call. |
| Heterozygosity among calls | `HeterozygosityCalled` | Heterozygous calls divided by all called loci in that sample. The separate `Heterozygosity` field in the TSV uses all assayed loci as the denominator. |
| Balance tests | `BalanceEligible` | Number of diploid heterozygous calls with at least one read across the two called alleles. The sample table counts loci and the locus table counts samples. |
| Imbalance | `conScore` | Fraction of balance tests with a two-sided exact binomial p-value ≤ 0.05 under an expected 1:1 read ratio. |
| Mean nonzero depth | `AvgReadDepth` | Mean read depth at a locus across samples with positive depth. |

GTscore tests the counts for the two called alleles, even when a locus has more than two possible alleles. The cutoff for this test stays at 0.05. The `--p-thresh` option controls the separate likelihood-ratio test used to call genotypes.

Read **Imbalance** alongside **Balance tests**. A single imbalanced call gives 100% if it is the only eligible call. With no eligible calls, imbalance is undefined. An elevated score warrants a closer look at read depth, allele counts and heterozygosity before drawing conclusions about contamination or amplification bias.

### HTML report and call diagnostics

Open `QC_report.html` in a browser. Click a column heading to sort in ascending order and click again to reverse the order. The arrow marks the active column and direction. Numeric columns use unrounded values, and missing values stay last in both directions. Sorting affects only the current table and preserves its filters.

Search for a sample or locus by ID. Set a lower limit for call rate or an upper limit for imbalance to highlight rows outside those limits. Enter percentages and select **Flagged only** to hide the other rows. Click **Inspect** to plot allele counts. Filtering the table leaves all eligible observations in the plot.

- **Loci.** Each point represents a sample at one biallelic locus. The axes name the two alleles, and colours distinguish the observed genotypes, including different allele dosages in polyploids. The corresponding JPEGs are in `locusPlots_<mode>/`.
- **Samples.** Each point represents a diploid biallelic locus in one sample. The axes follow the allele order at each locus. Colours distinguish homozygotes, heterozygotes and no-calls. The corresponding JPEGs are in `samplePlots_<mode>/`.

Hover over or tap a point to see its ID, genotype and read count for each allele. If points overlap at the same counts, the list includes every observation there. You can also focus the plot and use the arrow keys. **Download PNG** and **Download SVG** save the plot with its legend and summary. Both formats work offline without `--plots`.

The HTML and JPEG plots use the same counts and calls. Both axes share a scale, even when one allele has few reads. The plot's mean depth includes zero-read observations, as in the locus JPEGs. The locus table's **Mean nonzero depth** excludes them. The plot's genotype rate is the percentage of plotted observations with a call. For a sample, this rate can differ from the table's call rate because the plot includes only diploid biallelic loci.

FASTQ runs include read assignment. To include a read assignment TSV from an earlier run, pass `--read-summary` with `--qc-report`. The report shows the share of reads in each category when the counts account for all reported reads and the total is positive. Older summaries may lack ambiguous-read counts. The report omits those columns when the field is absent.

With `--duplicates`, the report lists up to 100 pairs per mode and screens by 80% genotype match and 75% shared loci by default. Set `--min-match` and `--min-common` to apply your own thresholds to the report and TSV.

With `--call-diagnostics`, the TSV has one row per locus and sample. `ReadDepth` uses the same counts as the caller, with any corrections applied. `LogLikelihoodGap` subtracts the runner-up's log likelihood from the best genotype's log likelihood (natural logs). The gap can be `Inf` when only the best candidate has a finite likelihood. `LikelihoodPValue` gives the p-value for the comparison. GTscore writes `NA` for both fields when it cannot make the comparison.

| `NoCallReason` | Meaning |
| --- | --- |
| `zero_depth` | The allele counts used for the call sum to zero. |
| `no_finite_likelihood` | Every candidate genotype has a non-finite likelihood. |
| `likelihood_tie` | Multiple genotypes share the highest likelihood. |
| `insufficient_likelihood_gap` | The best genotype missed the likelihood-ratio cutoff. |
| `NA` | A genotype was called. |

## Use GTscore from R

Read counts as character data so R keeps sample IDs such as `002` and leaves comma-separated counts intact. Use `prepareAlleleCounts()` to parse and check the counts once before calling genotypes, summarizing them, or plotting.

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

Run the Perl counter on its own if you need count tables and summaries or want to inspect the sequences it counted or discarded. Create the output directory first. The Perl tools stop if a file with the same output name already exists.

```bash
mkdir read-counts
perl AmpliconReadCounter.pl -p panel.tsv --files samples.tsv --inDir reads \
  --outDir read-counts --i auto --printMatched --printDiscarded
```

`--printMatched` writes `<sample>_matchedReads.txt`. `--printDiscarded` writes `<sample>_unmatchedReads.txt` for primer-only and off-target sequences, and `<sample>_ambiguousReads.txt` for ambiguous sequences. Each listing has one row per distinct sequence with its total count for that sample. To run in parallel or resume a count, use `--workers`, `--batchSize`, `--sequenceBudget`, `--checkpointDir`, and `--retries`. The FASTQ tools default to `auto`. Use `--input-format` (alias `--i`) to force `fq` or `fastqgz`. The counter and matcher accept `--panel` (alias `-p`), `--samples` (alias `--files`), and `--in-dir` (alias `--inDir`). Where supported, `--outDir` and `--out-dir` mean the same thing.

Use `--prefix` to label outputs, `--useFullPrimer` to match the entire primer, and `--alleleOrder original` to keep SNP alleles in panel order. The counter's `--inputDigests` option writes a NUL-delimited FASTQ checksum sidecar. The first field gives the number of samples. For each manifest entry, the remaining fields give the sample ID, absolute FASTQ path, and SHA-256 digest.

### Locus diagnostics and mismatch plots

`matchReads.pl` lists sequences by sample and locus in a TSV. Choose `primerProbe` to match at the SNP level or `primer` to list reads that start with a primer from the panel. In `primer` mode, a sequence can appear under several loci that share a primer prefix. Use the same primer settings for the counter and matcher if you plan to compare their results. The matcher accepts `--useFullPrimer`, `--batchSize`, and `--prefix`.

```bash
mkdir locus-diagnostics
perl matchReads.pl -p panel.tsv --files samples.tsv --inDir reads \
  --i auto --matchType primerProbe --outDir locus-diagnostics

perl seqMismatchPositions.pl --amplicons reference.fasta \
  --matchedSeqs locus-diagnostics/matchedReads_primerProbeAligned.txt \
  --matchType primerProbe --outDir locus-diagnostics
```

The mismatch tool also accepts a `Locus` and `RefSeq` TSV. Set `--prefix` to label the mismatch output. Give each reference the amplicon ID used in the panel, such as `L1` for SNP `L1_1`. Use references in the same orientation as the reads. The script compares positions from the start of each sequence and weights each mismatch by the read count. Run `summarizeMismatches()` in R to plot the resulting `mismatchPositions_primerProbe.txt` table.

For a multiple-sequence alignment, load the panel and matched reads in R and select the SNP you want to align. The function writes FASTA and aligned TSV files. Set `xlsx = TRUE` for a formatted workbook. For a primer-only listing, pass `type = "primer"` and use the amplicon ID. [Optional alignment dependencies](DEPENDENCIES.md#optional-diagnostics)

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
