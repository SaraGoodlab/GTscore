# Render in an isolated directory so the example cannot overwrite the bundled tables.
render_readme <- function(repository, output) {
  output <- sub("[/\\\\]+$", "", output)
  if (!nzchar(output) || file.exists(output)) stop("Use a new output directory", call. = FALSE)

  stage <- tempfile("gtscore-readme-")
  if (!dir.create(stage)) stop("Could not create a documentation workspace", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE))

  inputs <- c("README.Rmd", "GTscore.R", "example/LocusTable_singleSNPs.txt",
              "example/AlleleReads_singleSNPs.txt", "example/GTscore_individualSummary.txt")
  guides <- c("MANUAL.md", "DEPENDENCIES.md", "GTScoreDocumentation V1.3.docx",
              "renv.lock", "docs/renv.lock")
  figures <- file.path("docs", "figures", list.files(file.path(repository, "docs", "figures")))
  copy_files <- function(paths, from, to) {
    for (path in paths) {
      target <- file.path(to, path)
      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(file.path(from, path), target)) {
        stop("Could not copy ", path, " to ", to, call. = FALSE)
      }
    }
  }
  copy_files(c(inputs, figures), repository, stage)

  message("Reading bundled inputs: ", paste(inputs[3:5], collapse = ", "))
  message("Reading archived scatterplots: ", paste(basename(figures), collapse = ", "))
  message("Recomputing genotype calls, QC, duplicate comparisons, summary figures and export examples")
  rmarkdown::render(file.path(stage, "README.Rmd"),
                    output_format = rmarkdown::github_document(html_preview = FALSE),
                    envir = new.env(), quiet = TRUE)
  figure_dir <- file.path("docs", "readme-figures")
  plots <- list.files(file.path(stage, figure_dir), pattern = "\\.png$")
  if (!length(plots)) stop("The README build produced no summary figures", call. = FALSE)

  if (!dir.create(output, recursive = TRUE)) stop("Could not create ", output, call. = FALSE)
  copy_files(c("README.md", file.path(figure_dir, plots)), stage, output)
  examples <- file.path("example", list.files(file.path(repository, "example")))
  copy_files(c(figures, guides, examples), repository, output)
  message("Built ", file.path(output, "README.md"))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/render-readme.R NEW_OUTPUT_DIRECTORY", call. = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
repository <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
render_readme(repository, args[1])
