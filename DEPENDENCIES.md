# GTscore dependencies

## Core workflow

The development checks used R 4.3.3, Perl 5.38.2, and IO::Uncompress::Gunzip 2.204. The Perl entry points use modules distributed with Perl. The R workflow uses ggplot2, with pinned R packages and versions in [renv.lock](renv.lock).

To restore the R dependencies from the repository root in a Bash-compatible shell, run the following. Keep the same exported library path when invoking GTscore from another directory.

```bash
mkdir -p .deps
export R_LIBS_USER="$PWD/.deps"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
```

## Optional diagnostics

Multiple-sequence alignment uses the Bioconductor packages Biostrings and msa. Use the Bioconductor release for your R version. The CI configuration uses release 3.18 with R 4.3.3. Workbook generation also requires the Perl module Excel::Writer::XLSX. On Debian and Ubuntu it is available as `libexcel-writer-xlsx-perl`. Pass `xlsx = FALSE` to `alignMatchedSeqs()` to produce FASTA and TSV output without the workbook. [Bioconductor msa](https://bioconductor.org/packages/msa/)

Rendering the historical README example also requires rmarkdown, knitr, dplyr, and Pandoc. The example reads committed, precomputed Chinook tables and has a disabled read-counting chunk. See the README for the study accession and the three pooled sample pairs.

## Tests

Run the checks from the repository root. The end-to-end test generates a small two-sample FASTQ dataset and checks counting, genotype calls, QC, both export files and a rerun from the generated count tables. Python 3 is needed for the test script.

```bash
for test in tests/test-*.R; do Rscript --vanilla "$test" || exit; done
python3 tests/test_reads.py
```

With the optional dependencies installed, run `GTSCORE_TEST_MSA=1 Rscript --vanilla tests/test-diagnostics.R` to check alignment and workbook output.
