#!/usr/bin/env Rscript

gt_pipeline_usage <- function() {
  cat(
    "Usage: Rscript GTscore_pipeline.R --out-dir NEW_DIRECTORY [options]\n",
    "  Start from read tables: --locus-table FILE --allele-reads FILE\n",
    "  Start from FASTQs:       --panel FILE --samples FILE [--in-dir DIR] [--input-format auto|fq|fastqgz]\n",
    "  Options:\n",
    "    --mode singleSNPs|haplotypes|both   Default singleSNPs, both requires FASTQ inputs\n",
    "    --use-full-primer --allele-order alphabetical|original --batch-size N (default 25000)\n",
    "    --workers N --checkpoint-dir DIR --retries N (defaults: 1 worker, 0 retries)\n",
    "    --sequence-budget N (distinct sequences across workers, 0 disables the limit)\n",
    "    --p-thresh VALUE --epsilon VALUE --correct-reads --call-diagnostics\n",
    "    --genepop --rubias [--metadata FILE] --plots --duplicates\n",
    "    --qc-report [--read-summary FILE]  Write one HTML QC report\n",
    "    --min-match VALUE --min-common VALUE   Filter duplicate comparisons\n",
    sep = ""
  )
}

gt_pipeline_options <- function(args) {
  options <- list(out_dir = "", locus_table = "", allele_reads = "", panel = "", samples = "",
                  in_dir = "", input_format = "auto", mode = "singleSNPs", use_full_primer = FALSE,
                  allele_order = "alphabetical", batch_size = 25000, workers = 1,
                  checkpoint_dir = "", retries = 0, sequence_budget = 0,
                  p_thresh = 0.05, epsilon = 0.01, correct_reads = FALSE, call_diagnostics = FALSE,
                  genepop = FALSE, rubias = FALSE, metadata = "", plots = FALSE, duplicates = FALSE,
                  qc_report = FALSE, read_summary = "",
                  min_match = NA_real_, min_common = NA_real_)
  seen <- character()
  i <- 1L
  while (i <= length(args)) {
    option <- args[i]
    key <- gsub("-", "_", sub("^--", "", option), fixed = TRUE)
    if (!startsWith(option, "--") || !key %in% names(options)) stop("Unknown option ", option, call. = FALSE)
    if (key %in% seen) stop("Repeated option ", option, call. = FALSE)
    seen <- c(seen, key)
    if (is.logical(options[[key]])) {
      options[[key]] <- TRUE
    } else {
      i <- i + 1L
      if (i > length(args) || startsWith(args[i], "--")) stop("Missing value for ", option, call. = FALSE)
      value <- args[i]
      if (is.numeric(options[[key]])) {
        value <- suppressWarnings(as.numeric(value))
        if (!is.finite(value)) stop("Invalid numeric value for ", option, call. = FALSE)
      }
      options[[key]] <- value
    }
    i <- i + 1L
  }
  options
}

gt_pipeline_fastqs <- function(script_dir, manifest, input_dir) {
  output <- tempfile()
  on.exit(unlink(output))
  # Use the same manifest and path rules for provenance and counting. NUL preserves path bytes.
  list_paths <- r"(
    my @samples = sample_files(@ARGV);
    binmode STDOUT, ':raw' or die $!;
    print join("\0", scalar @samples, map { $_->[1] } @samples), "\0" or die $!;
    close STDOUT or die $!;
  )"
  arguments <- c("-I", file.path(script_dir, "lib"), "-MGTscore::IO=sample_files",
                 "-e", list_paths, "--", manifest, input_dir)
  status <- system2("perl", shQuote(arguments), stdout = output)
  if (!identical(status, 0L)) stop("Cannot read sample manifest ", manifest, call. = FALSE)
  paths <- file(output, open = "rb")
  on.exit(close(paths), add = TRUE, after = FALSE)
  sample_count <- as.integer(readBin(paths, "character", n = 1L))
  readBin(paths, "character", n = sample_count)
}

gt_pipeline_directory_path <- function(path) {
  parent <- dirname(path)
  if (dir.exists(path) || identical(path, parent)) {
    return(normalizePath(path, winslash = "/", mustWork = TRUE))
  }
  parent <- gt_pipeline_directory_path(parent)
  name <- basename(path)
  if (name == "..") return(dirname(parent))
  if (name == ".") return(parent)
  file.path(parent, name, fsep = "/")
}

gt_pipeline_table <- function(path, row_names = NULL) {
  read.delim(path, header = TRUE, row.names = row_names, check.names = FALSE,
             stringsAsFactors = FALSE, colClasses = "character", quote = "", comment.char = "")
}

gt_pipeline_tsv <- function(data, path, row_names = FALSE) {
  write.table(data, file = path, sep = "\t", quote = FALSE, row.names = row_names,
              col.names = if (row_names) NA else TRUE)
}

gt_pipeline <- function(args, script_dir) {
  if (!length(args) || identical(args, "--help")) {
    gt_pipeline_usage()
    return(invisible(NULL))
  }
  options <- gt_pipeline_options(args)
  raw <- nzchar(options$panel) || nzchar(options$samples)
  tables <- nzchar(options$locus_table) || nzchar(options$allele_reads)
  if (raw == tables || (raw && !(nzchar(options$panel) && nzchar(options$samples))) ||
      (tables && !(nzchar(options$locus_table) && nzchar(options$allele_reads)))) {
    stop("Supply either --panel and --samples or --locus-table and --allele-reads", call. = FALSE)
  }
  if (!nzchar(options$out_dir)) stop("--out-dir is required", call. = FALSE)
  mode <- match.arg(options$mode, c("singleSNPs", "haplotypes", "both"))
  options$input_format <- match.arg(options$input_format, c("auto", "fq", "fastqgz"))
  options$allele_order <- match.arg(options$allele_order, c("alphabetical", "original"))
  if (options$batch_size < 1 || options$batch_size != floor(options$batch_size)) {
    stop("--batch-size requires a positive integer", call. = FALSE)
  }
  if (options$workers < 1 || options$workers != floor(options$workers)) {
    stop("--workers requires a positive integer", call. = FALSE)
  }
  if (options$retries < 0 || options$retries != floor(options$retries)) {
    stop("--retries requires a nonnegative integer", call. = FALSE)
  }
  if (options$sequence_budget < 0 || options$sequence_budget != floor(options$sequence_budget)) {
    stop("--sequence-budget requires a nonnegative integer", call. = FALSE)
  }
  if (tables && (options$workers != 1 || options$retries != 0 || options$sequence_budget != 0 ||
                 nzchar(options$checkpoint_dir))) {
    stop("Worker, checkpoint, retry and sequence budget options apply to FASTQ inputs", call. = FALSE)
  }
  if (tables && mode == "both") stop("--mode both requires FASTQ inputs", call. = FALSE)
  if (options$correct_reads && mode == "haplotypes") stop("--correct-reads requires SNP counts", call. = FALSE)
  modes <- if (mode == "both") c("singleSNPs", "haplotypes") else mode
  if (nzchar(options$read_summary) && !options$qc_report) {
    stop("--read-summary requires --qc-report", call. = FALSE)
  }
  if (nzchar(options$metadata) && !options$rubias) stop("--metadata requires --rubias", call. = FALSE)
  if ((!is.na(options$min_match) || !is.na(options$min_common)) && !options$duplicates) {
    stop("--min-match and --min-common require --duplicates", call. = FALSE)
  }

  source(file.path(script_dir, "GTscore.R"), local = TRUE)
  gt_validate_probability(options$p_thresh, "p-thresh")
  gt_validate_probability(options$epsilon, "epsilon", allow_one = FALSE)
  for (field in c("min_match", "min_common")) {
    if (!is.na(options[[field]])) gt_validate_probability(options[[field]], field)
  }

  out <- sub("[/\\\\]+$", "", options$out_dir)
  if (!nzchar(out) || file.exists(out) || dir.exists(out)) {
    stop("Output directory must be new: ", options$out_dir, call. = FALSE)
  }
  parent <- normalizePath(gt_output_dir(dirname(out)), winslash = "/", mustWork = TRUE)
  out <- file.path(parent, basename(out))
  if (nzchar(options$checkpoint_dir)) {
    options$checkpoint_dir <- gt_pipeline_directory_path(path.expand(options$checkpoint_dir))
    # The results directory must stay absent until the complete run is published.
    output_path <- gt_pipeline_directory_path(out)
    checkpoint_path <- options$checkpoint_dir
    if (.Platform$OS.type == "windows") {
      output_path <- tolower(output_path)
      checkpoint_path <- tolower(checkpoint_path)
    }
    if (identical(checkpoint_path, output_path) || startsWith(checkpoint_path, paste0(output_path, "/"))) {
      stop("--checkpoint-dir must be outside --out-dir", call. = FALSE)
    }
  }
  stage <- tempfile(pattern = ".gtscore-", tmpdir = parent)
  if (!dir.create(stage)) stop("Cannot create run directory in ", parent, call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE))

  paths <- if (raw) c(options$panel, options$samples, gt_pipeline_fastqs(script_dir, options$samples, options$in_dir)) else {
    c(options$locus_table, options$allele_reads)
  }
  if (nzchar(options$metadata)) paths <- c(paths, options$metadata)
  if (nzchar(options$read_summary)) paths <- c(paths, options$read_summary)
  paths <- unique(normalizePath(paths, winslash = "/", mustWork = TRUE))
  checksums <- tools::md5sum(paths)
  if (anyNA(checksums)) stop("Could not fingerprint all run inputs", call. = FALSE)

  if (raw) {
    counter <- file.path(script_dir, "AmpliconReadCounter.pl")
    arguments <- c(counter, "-p", options$panel, "--files", options$samples, "--outDir", stage,
                   "--i", options$input_format, "--alleleOrder", options$allele_order,
                   "--batchSize", format(options$batch_size, scientific = FALSE, trim = TRUE),
                   "--workers", format(options$workers, scientific = FALSE, trim = TRUE),
                   "--retries", format(options$retries, scientific = FALSE, trim = TRUE),
                   "--sequenceBudget", format(options$sequence_budget, scientific = FALSE, trim = TRUE))
    if (nzchar(options$checkpoint_dir)) arguments <- c(arguments, "--checkpointDir", options$checkpoint_dir)
    if (nzchar(options$in_dir)) arguments <- c(arguments, "--inDir", options$in_dir)
    if (options$use_full_primer) arguments <- c(arguments, "--useFullPrimer")
    status <- system2("perl", shQuote(arguments))
    if (!identical(status, 0L)) stop("Read counting failed (status ", status, ")", call. = FALSE)
  }

  meta <- if (nzchar(options$metadata)) gt_pipeline_table(options$metadata)
  report <- NULL
  if (options$qc_report) {
    source(file.path(script_dir, "GTscore_report.R"), local = TRUE)
    read_summary_file <- if (nzchar(options$read_summary)) options$read_summary else if (raw) {
      file.path(stage, "GTscore_individualSummary.txt")
    }
    read_summary <- if (!is.null(read_summary_file)) gt_pipeline_table(read_summary_file)
    report <- file(file.path(stage, "QC_report.html"), open = "wt", encoding = "UTF-8")
    on.exit(if (!is.null(report)) close(report), add = TRUE, after = FALSE)
    gt_report_start(report, file.path(script_dir, "lib/qc-report.css"), modes, options)
  }
  for (kind in modes) {
    locus_path <- if (raw) file.path(stage, paste0("LocusTable_", kind, ".txt")) else options$locus_table
    reads_path <- if (raw) file.path(stage, paste0("AlleleReads_", kind, ".txt")) else options$allele_reads
    loci <- gt_loci(gt_pipeline_table(locus_path))
    reads <- prepareAlleleCounts(loci, gt_pipeline_table(reads_path, row_names = 1L))
    corrected <- options$correct_reads && kind == "singleSNPs"
    if (corrected) {
      reads <- gt_correct_counts(loci, reads)
      gt_pipeline_tsv(gt_correction_table(reads), file.path(stage, "AlleleReads_singleSNPs_corrected.txt"),
                      row_names = TRUE)
    }
    diagnostics <- if (options$call_diagnostics) file.path(stage, paste0("callDiagnostics_", kind, ".tsv"))
    calls <- polyGen(loci, reads, p_thresh = options$p_thresh, epsilon = options$epsilon,
                     diagnostics_file = diagnostics)
    summaries <- gt_qc(calls, reads, loci)
    gt_pipeline_tsv(calls, file.path(stage, paste0("polyGenResults_", kind, ".txt")), row_names = TRUE)
    gt_pipeline_tsv(summaries$locus, file.path(stage, paste0("locusSummary_", kind, ".tsv")))
    gt_pipeline_tsv(summaries$sample, file.path(stage, paste0("sampleSummary_", kind, ".tsv")))
    if (options$genepop) exportGenepop(calls, loci, filename = file.path(stage, paste0("Genepop_", kind, ".txt")))
    if (options$rubias) exportRubias(calls, loci, meta, filename = file.path(stage, paste0("Rubias_", kind, ".tsv")))
    if (options$plots) {
      plotGenotypes(loci, reads, calls, "scatter", "Y", file.path(stage, paste0("locusPlots_", kind)))
      plotGenotypes_sample(loci, reads, calls, "scatter", "Y", file.path(stage, paste0("samplePlots_", kind)))
    }
    duplicate_result <- NULL
    if (options$duplicates) {
      min_match <- if (!is.na(options$min_match)) options$min_match
      min_common <- if (!is.na(options$min_common)) options$min_common
      collector <- if (!is.null(report)) gt_report_duplicates(min_match, min_common)
      IDduplicateSamples(calls, minMatch = min_match, minCommon = min_common,
                         filename = file.path(stage, paste0("duplicatePairs_", kind, ".tsv")),
                         on_pairs = collector$accept)
      if (!is.null(collector)) duplicate_result <- collector$result()
    }
    if (!is.null(report)) {
      if (kind == modes[1]) gt_report_read_assignment(report, read_summary, colnames(calls))
      gt_report_mode(report, kind, loci, calls, reads, summaries, duplicate_result, diagnostics, corrected)
    }
  }
  if (!is.null(report)) {
    gt_report_finish(report, file.path(script_dir, "lib/qc-report.js"))
    close(report)
    report <- NULL
  }
  revision <- if (nzchar(Sys.which("git"))) {
    attempt <- suppressWarnings(system2("git", c("-C", shQuote(script_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
    if (is.null(attr(attempt, "status")) && length(attempt)) attempt[1]
  }
  perl_version <- if (raw) system2("perl", c("-e", shQuote("print $^V")), stdout = TRUE) else "unused"
  implementation <- c("GTscore.R", "GTscore_pipeline.R", if (raw) c("AmpliconReadCounter.pl",
                                                                  "lib/GTscore/IO.pm", "lib/GTscore/Panel.pm",
                                                                  "lib/GTscore/DetailRuns.pm", "lib/GTscore/SampleJobs.pm"),
                      if (options$qc_report) c("GTscore_report.R", "lib/qc-report.css", "lib/qc-report.js"))
  code_hashes <- setNames(unname(tools::md5sum(file.path(script_dir, implementation))),
                         paste0("md5.", implementation))
  details <- c(unlist(options), code_hashes, code_revision = if (length(revision)) revision else NA_character_,
               R = R.version.string, Perl = perl_version, ggplot2 = as.character(packageVersion("ggplot2")))
  gt_pipeline_tsv(data.frame(field = names(details), value = unname(details)), file.path(stage, "run.tsv"))
  gt_pipeline_tsv(data.frame(path = paths, md5 = unname(checksums)), file.path(stage, "inputs.tsv"))
  timezone <- Sys.getenv("TZ", unset = NA_character_)
  if (is.na(timezone) || !nzchar(timezone)) {
    Sys.setenv(TZ = "UTC")
    on.exit(if (is.na(timezone)) Sys.unsetenv("TZ") else Sys.setenv(TZ = timezone), add = TRUE)
  }
  writeLines(capture.output(sessionInfo()), file.path(stage, "session-info.txt"))
  if (file.exists(out) || !file.rename(stage, out)) stop("Cannot publish run directory ", out, call. = FALSE)
  message("Completed GTscore run in ", out)
  invisible(out)
}

if (sys.nframe() == 0L) {
  invoked <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  script_dir <- dirname(normalizePath(invoked, winslash = "/", mustWork = TRUE))
  tryCatch(gt_pipeline(commandArgs(TRUE), script_dir), error = function(error) {
    message("GTscore: ", conditionMessage(error))
    quit(status = 1L)
  })
}
