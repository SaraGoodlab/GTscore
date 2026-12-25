# Changes in the GTscore fork

The file paths below are relative to the [repository root](https://github.com/SaraGoodlab/GTscore). See the [manual](MANUAL.md) for commands and input formats.

## Running and resuming a pipeline

| Problem or limitation | Change in the fork |
| --- | --- |
| The upstream pipeline example set a machine-specific working directory and used hard-coded filenames. Running it on another dataset required editing the script and arranging the input files. | `GTscore_pipeline.R` accepts paths and options on the command line. Start from a panel and FASTQ manifest to call SNPs, microhaplotypes, or both. Start from a matching pair of count tables to rerun calling or reporting for one mode. |
| The upstream example wrote named files directly and tried to read Rubias metadata after genotype calling. A rerun could replace existing outputs, and bad metadata could surface after the caller had done its work. | The fork checks optional metadata and read summaries before counting. It stages the selected outputs and publishes them to a fresh results directory after the run succeeds. |
| Output tables alone could not tell a reader which inputs, settings, or software produced them. | The pipeline records settings, code checksums, and software versions in `run.tsv`, absolute input paths and SHA-256 digests in `inputs.tsv`, and R session details in `session-info.txt`. Count workers supply the FASTQ inputs so R can reuse them. |
| An interrupted counting run had no per-sample checkpoint to reuse. Processing samples in the original counter was serial. | The counter can run samples in parallel, retry failures, and reuse completed checkpoints after verifying the input and settings that affect counts. Output follows manifest order. Changing the batch size or worker count alone allows checkpoint reuse. |

## FASTQ parsing and read assignment

| Problem or limitation | Change in the fork |
| --- | --- |
| The upstream counter selected sequence lines by position without checking complete FASTQ records and split filenames at the first dot when assigning sample IDs. A truncated file could pass unnoticed, and distinct dotted names could produce the same ID. | The shared Perl reader in `lib/GTscore/IO.pm` validates every record and reads all members of a concatenated gzip file. The FASTQ tools detect gzip by filename by default. Manifests can specify IDs explicitly, and filename-derived IDs preserve internal dots. |
| Upstream demultiplexing reported discarded barcodes in FASTQ lines, giving four times the read count for a complete four-line record. | `DemultiplexGTseq.pl` reports discarded reads per barcode in read units. |
| The original counter added the read count for each matching probe. When a read supported both alleles at a SNP or several loci under a shared primer, it could contribute to multiple counts. | The fork evaluates the probe evidence before assigning the read. It preserves alternate primers and puts ambiguous reads in their own tally. Unambiguous partial matches can count toward SNPs. A haplotype requires one supported allele at every SNP. See `lib/GTscore/Panel.pm` for the matching rules. |
| A degenerate IUPAC symbol such as `R` needs to match either `A` or `G`. Treating it literally misses valid reads. | The fork expands IUPAC codes when compiling forward and reverse-complement probes. The cases in `t/probe.t` illustrate the expected matches. |
| Holding every distinct sequence for a sample in memory made counting and matched-read listings grow with sample depth. The count tables also needed to be assembled across samples. | `AmpliconReadCounter.pl` and `matchReads.pl` classify sequences in batches and merge sorted detail runs on disk. The counter assembles the allele tables in blocks. |
| Each additional biallelic SNP doubles the number of possible haplotypes at a locus, which can make allele tables and genotype models large. | FASTQ counting caps a haplotype locus at eight SNPs by default. Set `--max-haplotype-snps` to change the cap. |

## Genotype calling, QC, and exports

| Problem or limitation | Change in the fork |
| --- | --- |
| The original caller joined the locus table and count grid by row position. Reordering one table could pair the counts with the wrong locus. | `GTscore.R` aligns inputs by locus and sample ID where applicable and validates ploidy, counts, and genotype labels. |
| A no-call in the genotype grid did not explain whether a sample had zero depth, a tie, or a weak likelihood difference. | The optional per-call TSV reports depth, the final call, the likelihood gap, the p-value, and the reason for a no-call. |
| Substring matching could count a short allele label inside a longer one. A heterozygosity rate or balance score could also be hard to interpret without knowing which calls its denominator included. | `summarizeQC()` counts exact allele labels and returns sample and locus tables together. It reports heterozygosity over all assayed loci and over called loci, and gives the count of eligible balance tests. |
| The upstream duplicate screen built every pair in memory and compared genotype strings directly. This used more memory as sample counts grew and could treat reversed allele order as a mismatch. | The fork canonicalizes allele order, compares samples in bounded blocks, and can stream pairs that meet the selected cutoffs to a TSV. |
| Genepop string substitutions could miscode overlapping allele labels. In Rubias export, substitutions on column names could change locus IDs containing `.X1` or `.X2`, and duplicate metadata IDs could duplicate rows. | Genepop encodes complete allele labels with a consistent width. Diploid loci are the default, and haploid loci can be included on request. Rubias uses diploid loci, preserves locus names, and matches metadata by unique `indiv`. |
| Reviewing a sample or locus required comparing separate summaries and plots. | The [HTML QC report](MANUAL.md#html-report-and-call-diagnostics) combines read assignment, sortable tables, allele counts and optional duplicate candidates. Select a sample or locus to inspect individual observations and save a PNG or SVG. The report runs offline. |
| When one allele had few or no reads, the difference in axis ranges could compress the scatterplot into a narrow strip. | Both axes now use the same read-count range. Locus plots distinguish genotype dosages, and sample plots distinguish homozygotes, heterozygotes and no-calls across diploid biallelic loci. Use `--plots` to save all eligible scatterplots as JPEGs. |
| The mismatch script replaced earlier lines of wrapped FASTA records and skipped the first matched read for each locus. | `seqMismatchPositions.pl` joins wrapped reference lines and includes the first read in its tally. R loads plotting dependencies when requested. Alignment can write FASTA and TSV without requiring a workbook. |

## Repository and reproducibility

| Problem or limitation | Change in the fork |
| --- | --- |
| Example inputs sat alongside generated tables, large plot directories, and RStudio session files. It was easy to confuse files needed for the example with outputs from an older run. | [example/](example/) holds the Chinook panel, sample manifest, SNP tables and sample read summary. The documentation build regenerates all [tutorial](TUTORIAL.Rmd) plots from the bundled data. The original Word manual remains available alongside the [fork manual](MANUAL.md). |
| The upstream repository had no pinned runtime or automated regression checks. Package changes or code edits could change the example results without a comparison. | The fork pins dependencies in `GTscore.def` and separate R lockfiles. GitHub Actions (`.github/workflows/checks.yml`) checks the core workflow, optional alignment and workbook output, and the documentation build. The test runner (`tests/run.sh`) runs R, Perl and Python tests and compares the bundled SNP results with stored checksums. See the [dependency and build instructions](DEPENDENCIES.md). |
