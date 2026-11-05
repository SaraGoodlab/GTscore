# GTscore dependencies

## Core workflow

The development checks used R 4.3.3, Perl 5.38.2, and IO::Uncompress::Gunzip 2.204. The Perl entry points use modules distributed with Perl. R plotting functions and the pipeline `--plots` option require ggplot2. Its version and dependencies are pinned in [renv.lock](renv.lock).

To restore the R dependencies from the repository root in a Bash-compatible shell, run the following. Keep the same exported library path when invoking GTscore from another directory.

```bash
mkdir -p .deps
export R_LIBS_USER="$PWD/.deps"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
```

## Run in a container

Build `GTscore.def` from the repository root on an x86-64 Linux builder with Apptainer or SingularityCE. It copies the current checkout’s runtime code and pins the Rocker R 4.3.3 base image by digest, the Ubuntu archive snapshot used to install Perl, and the R packages listed in `renv.lock`. The build downloads these dependencies. The resulting image runs the core workflow, including parallel counting, reports, and exports. The optional multiple-sequence alignment and workbook tools use the dependencies in the next section.

```bash
apptainer build --fakeroot GTscore.sif GTscore.def
apptainer test --cleanenv GTscore.sif
sha256sum GTscore.sif > GTscore.sif.sha256
```

Use `singularity` in place of `apptainer` on SingularityCE. The build requires a site that supports fakeroot or an administrator-provided build environment. The test checks the R package versions and runs counting and genotype calling on a small mixed plain and gzip FASTQ dataset.

Run from the directory containing `panel.tsv`, `samples.tsv`, and `reads/`, with `GTscore.sif` either there or available by absolute path. The bind mount makes inputs and outputs available at `/work` inside the image. Resolve manifest paths within that mount or add binds for other input directories.

```bash
apptainer run --cleanenv --bind "$PWD:/work" --pwd /work GTscore.sif \
  --panel panel.tsv --samples samples.tsv --in-dir reads \
  --out-dir results --workers 4 --checkpoint-dir count-checkpoints --qc-report
```

Use `apptainer run GTscore.sif --help` for pipeline options. Keep the built SIF and its checksum with the run metadata to reuse the same environment across runs.

## Optional diagnostics

Multiple-sequence alignment uses the Bioconductor packages Biostrings and msa. Use the Bioconductor release for your R version. The CI configuration uses Bioconductor 3.18 with R 4.3.3 and Rcpp 1.0.12 to build that release of msa. Workbook generation also requires the Perl module Excel::Writer::XLSX. On Debian and Ubuntu it is available as `libexcel-writer-xlsx-perl`. Pass `xlsx = FALSE` to `alignMatchedSeqs()` to produce FASTA and TSV output without the workbook. [Bioconductor msa](https://bioconductor.org/packages/msa/)

## Build the README

The documentation build uses Pandoc 3.1.3 and the R packages pinned in [docs/renv.lock](docs/renv.lock). Restore that lockfile into a separate library and render from a checkout with the bundled tables and example figures.

```bash
mkdir -p .deps/docs
export R_LIBS_USER="$PWD/.deps/docs"
Rscript --vanilla -e 'if (!requireNamespace("renv", quietly=TRUE)) install.packages("renv", repos="https://cloud.r-project.org"); renv::restore(lockfile="docs/renv.lock", library=Sys.getenv("R_LIBS_USER"), prompt=FALSE)'
Rscript --vanilla scripts/render-readme.R docs-build
```

The renderer stages the inputs in a temporary directory and publishes a new `docs-build` directory containing the README, its figures and the linked guides. It reads the bundled SNP locus and count tables, the sample read summary and six archived scatterplots. It recomputes genotype calls, QC, duplicate comparisons, summary figures and export examples. Example output tables stay in the temporary workspace. To refresh the checked-in README, copy back the generated `README.md` and its `docs/readme-figures/` figures. GitHub Actions builds the README in a fresh checkout and uploads the rendered documentation.

## Tests

Run the checks from the repository root. The end-to-end test generates a small two-sample FASTQ dataset and checks counting, genotype calls, QC, both export files and a rerun from the generated count tables. Python 3 is needed for the test script.

```bash
bash tests/run.sh
```

With the optional dependencies installed, run `GTSCORE_TEST_MSA=1 Rscript --vanilla tests/test-diagnostics.R` to check alignment and workbook output.
