# GTscore dependencies

## Core workflow

The development checks used R 4.3.3, Perl 5.38.2, and `IO::Uncompress::Gunzip` 2.204. The Perl scripts use modules distributed with Perl.

The HTML report includes the data and JavaScript for interactive plots and PNG and SVG downloads. Open it in a browser with JavaScript enabled. Only the R plotting functions and the pipeline's `--plots` option require `ggplot2`. The [R lockfile](renv.lock) specifies the package versions.

To restore the R dependencies from the repository root in a Bash-compatible shell, run the following. Keep the same exported library path when invoking GTscore from another directory.

```bash
mkdir -p .deps
export R_LIBS_USER="$PWD/.deps"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
```

## Run in a container

Build `GTscore.def` from the repository root with Apptainer or SingularityCE. The resulting image runs the core workflow, including parallel counting, reports, and exports. The optional multiple-sequence alignment and workbook tools use the dependencies in the next section.

```bash
apptainer build --fakeroot GTscore.sif GTscore.def
apptainer test --cleanenv GTscore.sif
sha256sum GTscore.sif > GTscore.sif.sha256
```

The build requires a site that supports fakeroot or an administrator-provided build environment. The test checks the R package versions and runs counting and genotype calling on a small mixed plain and gzip FASTQ dataset.

Run from the directory containing `panel.tsv`, `samples.tsv`, and `reads/`, with `GTscore.sif` either there or available by absolute path. The bind mount makes inputs and outputs available at `/work` inside the image. Resolve manifest paths within that mount or add binds for other input directories.

```bash
apptainer run --cleanenv --bind "$PWD:/work" --pwd /work GTscore.sif \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --out-dir results --workers 4 --checkpoint-dir count-checkpoints --qc-report
```

Use `apptainer run GTscore.sif --help` for pipeline options. Keep the built SIF and its checksum with the run metadata to reuse the same environment across runs.

## Optional diagnostics

Multiple-sequence alignment uses the Bioconductor packages `Biostrings` and [msa](https://bioconductor.org/packages/msa/). Use the Bioconductor release for your R version. The CI job uses Bioconductor 3.18 with R 4.3.3 and Rcpp 1.0.12.

On Debian and Ubuntu, install `libcurl4-openssl-dev` before building the R dependencies from source. It provides `curl-config`, which `RCurl` needs during installation. Workbook export requires the Perl module `Excel::Writer::XLSX`, available as `libexcel-writer-xlsx-perl`. Pass `xlsx = FALSE` to `alignMatchedSeqs()` to write FASTA and TSV files without the workbook.

## Build the README and tutorial

Edit `README.Rmd` and `TUTORIAL.Rmd`. The documentation build in `.github/workflows/checks.yml` uses Pandoc 3.1.3 and the packages in [docs/renv.lock](docs/renv.lock). Run these commands from the repository root to restore the documentation packages in a separate R library.

```bash
(
  set -e
  mkdir -p .deps/docs
  export R_LIBS_USER="$PWD/.deps/docs"
  Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(lockfile="docs/renv.lock", library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
  Rscript --vanilla scripts/render-readme.R docs-build
)
```

Choose a new output directory for each build. The renderer runs the examples in a temporary directory and generates the figures from the bundled SNP counts. Open `docs-build/TUTORIAL.md` to review the analysis. If you edited the README, copy `docs-build/README.md` to the repository root.

## Tests

Run the checks from the repository root. The end-to-end test generates a small two-sample FASTQ dataset and checks counting, genotype calls, QC, both export files and a rerun from the generated count tables. Python 3 is needed for the test script.

```bash
bash tests/run.sh
```

With the optional dependencies installed, run `GTSCORE_TEST_MSA=1 Rscript --vanilla tests/test-diagnostics.R` to check alignment and workbook output.
