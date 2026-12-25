# Render in an isolated directory so the example cannot overwrite the bundled tables.
render_readme <- function(repository, output) {
  output <- sub("[/\\\\]+$", "", output)
  if (!nzchar(output) || file.exists(output)) stop("Use a new output directory", call. = FALSE)

  stage <- tempfile("gtscore-readme-")
  if (!dir.create(stage)) stop("Could not create a documentation workspace", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE))

  documents <- c("README.Rmd", "TUTORIAL.Rmd")
  inputs <- c("example/LocusTable_singleSNPs.txt", "example/AlleleReads_singleSNPs.txt",
              "example/GTscore_individualSummary.txt")
  guides <- c("MANUAL.md", "FORK_CHANGES.md", "DEPENDENCIES.md", "TUTORIAL.Rmd", "GTScoreDocumentation V1.3.docx",
              "renv.lock", "docs/renv.lock")
  copy_files <- function(paths, from, to) {
    for (path in paths) {
      target <- file.path(to, path)
      dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
      if (!file.copy(file.path(from, path), target)) {
        stop("Could not copy ", path, " to ", to, call. = FALSE)
      }
    }
  }
  copy_files(c(documents, "GTscore.R", inputs), repository, stage)

  message("Reading bundled inputs: ", paste(inputs, collapse = ", "))
  message("Recomputing genotype calls, QC, duplicate comparisons, summary figures and export examples")
  for (document in documents) {
    rmarkdown::render(file.path(stage, document),
                      output_format = rmarkdown::github_document(html_preview = FALSE),
                      envir = new.env(), quiet = TRUE)
  }
  figure_dir <- file.path("docs", "tutorial-figures")
  plots <- list.files(file.path(stage, figure_dir), pattern = "\\.png$")
  if (!length(plots)) stop("The tutorial build produced no summary figures", call. = FALSE)

  if (!dir.create(output, recursive = TRUE)) stop("Could not create ", output, call. = FALSE)
  copy_files(c("README.md", "TUTORIAL.md", file.path(figure_dir, plots)), stage, output)
  copy_files(c(guides, inputs, "example/primerProbeFile.txt", "example/sampleFiles.txt"), repository, output)
  message("Built ", file.path(output, "README.md"))
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/render-readme.R NEW_OUTPUT_DIRECTORY", call. = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
repository <- dirname(dirname(normalizePath(script, mustWork = TRUE)))
render_readme(repository, args[1])
