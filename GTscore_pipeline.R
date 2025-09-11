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
    "    --max-haplotype-snps N (maximum SNPs per haplotype locus, default 8)\n",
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
                  checkpoint_dir = "", retries = 0, sequence_budget = 0, max_haplotype_snps = NA_real_,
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

gt_pipeline_input_hashes <- function(paths, script_dir) {
  paths <- unique(normalizePath(paths, winslash = "/", mustWork = TRUE))
  hash_files <- 'print scalar(file_digest($_)), "\n" for @ARGV'
  arguments <- c("-I", file.path(script_dir, "lib"), "-MGTscore::SampleJobs=file_digest",
                 "-e", hash_files, "--", paths)
  checksums <- suppressWarnings(system2("perl", shQuote(arguments), stdout = TRUE))
  if (!is.null(attr(checksums, "status")) || length(checksums) != length(paths) ||
      any(!grepl("^[0-9a-f]{64}$", checksums))) {
    stop("Could not fingerprint all run inputs", call. = FALSE)
  }
  data.frame(path = paths, sha256 = checksums)
}

gt_pipeline_fastq_hashes <- function(path) {
  handle <- file(path, open = "rb")
  on.exit(close(handle))
  count <- suppressWarnings(as.integer(readBin(handle, "character", n = 1L)))
  if (length(count) != 1L || is.na(count) || count < 1L) stop("Invalid FASTQ checksum sidecar", call. = FALSE)
  fields <- readBin(handle, "character", n = 3 * count)
  if (length(fields) != 3 * count) stop("Incomplete FASTQ checksum sidecar", call. = FALSE)
  rows <- matrix(fields, ncol = 3L, byrow = TRUE)
  if (any(!nzchar(rows[, 2L])) || any(!grepl("^[0-9a-f]{64}$", rows[, 3L]))) {
    stop("Invalid FASTQ path or checksum in sidecar", call. = FALSE)
  }
  data.frame(path = rows[, 2L], sha256 = rows[, 3L])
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

gt_pipeline_validate <- function(options, core) {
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
  core$gt_validate_integer(options$batch_size, "--batch-size")
  core$gt_validate_integer(options$workers, "--workers")
  core$gt_validate_integer(options$retries, "--retries", min = 0L)
  core$gt_validate_integer(options$sequence_budget, "--sequence-budget", min = 0L)
  if (tables && (options$workers != 1 || options$retries != 0 || options$sequence_budget != 0 ||
                 nzchar(options$checkpoint_dir))) {
    stop("Worker, checkpoint, retry and sequence budget options apply to FASTQ inputs", call. = FALSE)
  }
  if (!is.na(options$max_haplotype_snps)) {
    if (tables) stop("--max-haplotype-snps applies to FASTQ inputs", call. = FALSE)
    core$gt_validate_integer(options$max_haplotype_snps, "--max-haplotype-snps")
  }
  if (tables && mode == "both") stop("--mode both requires FASTQ inputs", call. = FALSE)
  if (options$correct_reads && mode == "haplotypes") stop("--correct-reads requires SNP counts", call. = FALSE)
  if (nzchar(options$read_summary) && !options$qc_report) {
    stop("--read-summary requires --qc-report", call. = FALSE)
  }
  if (nzchar(options$metadata) && !options$rubias) stop("--metadata requires --rubias", call. = FALSE)
  if ((!is.na(options$min_match) || !is.na(options$min_common)) && !options$duplicates) {
    stop("--min-match and --min-common require --duplicates", call. = FALSE)
  }

  core$gt_validate_probability(options$p_thresh, "p-thresh")
  core$gt_validate_probability(options$epsilon, "epsilon", allow_one = FALSE)
  for (field in c("min_match", "min_common")) {
    if (!is.na(options[[field]])) core$gt_validate_probability(options[[field]], field)
  }

  meta <- if (nzchar(options$metadata)) core$gt_metadata_validate(gt_pipeline_table(options$metadata))
  read_summary <- if (nzchar(options$read_summary)) {
    core$gt_read_summary_validate(gt_pipeline_table(options$read_summary))
  }
  list(options = options, raw = raw, modes = if (mode == "both") c("singleSNPs", "haplotypes") else mode,
       meta = meta, read_summary = read_summary)
}

gt_pipeline_prepare <- function(options, raw, script_dir, core) {
  out <- sub("[/\\\\]+$", "", options$out_dir)
  if (!nzchar(out) || file.exists(out) || dir.exists(out)) {
    stop("Output directory must be new: ", options$out_dir, call. = FALSE)
  }
  parent <- normalizePath(core$gt_output_dir(dirname(out)), winslash = "/", mustWork = TRUE)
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
  paths <- if (raw) c(options$panel, options$samples) else {
    c(options$locus_table, options$allele_reads)
  }
  if (nzchar(options$metadata)) paths <- c(paths, options$metadata)
  if (nzchar(options$read_summary)) paths <- c(paths, options$read_summary)
  inputs <- gt_pipeline_input_hashes(paths, script_dir)

  stage <- tempfile(pattern = ".gtscore-", tmpdir = parent)
  if (!dir.create(stage)) stop("Cannot create run directory in ", parent, call. = FALSE)
  list(stage = stage, out = out, checkpoint_dir = options$checkpoint_dir,
       inputs = inputs)
}

gt_pipeline_count <- function(options, stage, script_dir) {
  counter <- file.path(script_dir, "AmpliconReadCounter.pl")
  arguments <- c(counter, "-p", options$panel, "--files", options$samples, "--outDir", stage,
                 "--i", options$input_format, "--alleleOrder", options$allele_order, "--inputDigests",
                 "--batchSize", format(options$batch_size, scientific = FALSE, trim = TRUE),
                 "--workers", format(options$workers, scientific = FALSE, trim = TRUE),
                 "--retries", format(options$retries, scientific = FALSE, trim = TRUE),
                 "--sequenceBudget", format(options$sequence_budget, scientific = FALSE, trim = TRUE))
  if (!is.na(options$max_haplotype_snps)) {
    arguments <- c(arguments, "--max-haplotype-snps", format(options$max_haplotype_snps, scientific = FALSE, trim = TRUE))
  }
  if (nzchar(options$checkpoint_dir)) arguments <- c(arguments, "--checkpointDir", options$checkpoint_dir)
  if (nzchar(options$in_dir)) arguments <- c(arguments, "--inDir", options$in_dir)
  if (options$use_full_primer) arguments <- c(arguments, "--useFullPrimer")
  status <- system2("perl", shQuote(arguments))
  if (!identical(status, 0L)) stop("Read counting failed (status ", status, ")", call. = FALSE)
  sidecar <- file.path(stage, "FASTQ_inputDigests.bin")
  hashes <- gt_pipeline_fastq_hashes(sidecar)
  if (unlink(sidecar) != 0L) stop("Cannot remove FASTQ checksum sidecar", call. = FALSE)
  hashes
}

gt_pipeline_mode <- function(kind, options, stage, raw, meta, core) {
  locus_path <- if (raw) file.path(stage, paste0("LocusTable_", kind, ".txt")) else options$locus_table
  reads_path <- if (raw) file.path(stage, paste0("AlleleReads_", kind, ".txt")) else options$allele_reads
  loci <- core$gt_loci(gt_pipeline_table(locus_path))
  reads <- core$prepareAlleleCounts(loci, gt_pipeline_table(reads_path, row_names = 1L))
  corrected <- options$correct_reads && kind == "singleSNPs"
  if (corrected) {
    reads <- core$gt_correct_counts(loci, reads)
    gt_pipeline_tsv(core$gt_correction_table(reads), file.path(stage, "AlleleReads_singleSNPs_corrected.txt"),
                    row_names = TRUE)
  }
  diagnostics <- if (options$call_diagnostics) file.path(stage, paste0("callDiagnostics_", kind, ".tsv"))
  calls <- core$polyGen(loci, reads, p_thresh = options$p_thresh, epsilon = options$epsilon,
                   diagnostics_file = diagnostics)
  summaries <- core$summarizeQC(calls, reads, loci)
  gt_pipeline_tsv(calls, file.path(stage, paste0("polyGenResults_", kind, ".txt")), row_names = TRUE)
  gt_pipeline_tsv(summaries$locus, file.path(stage, paste0("locusSummary_", kind, ".tsv")))
  gt_pipeline_tsv(summaries$sample, file.path(stage, paste0("sampleSummary_", kind, ".tsv")))
  if (options$genepop) core$exportGenepop(calls, loci, filename = file.path(stage, paste0("Genepop_", kind, ".txt")))
  if (options$rubias) core$exportRubias(calls, loci, meta, filename = file.path(stage, paste0("Rubias_", kind, ".tsv")))
  if (options$plots) {
    core$plotGenotypes(loci, reads, calls, "scatter", TRUE, file.path(stage, paste0("locusPlots_", kind)))
    core$plotGenotypes_sample(loci, reads, calls, "scatter", TRUE, file.path(stage, paste0("samplePlots_", kind)))
  }
  duplicate_result <- NULL
  if (options$duplicates) {
    min_match <- if (!is.na(options$min_match)) options$min_match
    min_common <- if (!is.na(options$min_common)) options$min_common
    collector <- if (options$qc_report) core$gt_report_duplicates(min_match, min_common)
    core$IDduplicateSamples(calls, min_match = min_match, min_common = min_common,
                       filename = file.path(stage, paste0("duplicatePairs_", kind, ".tsv")),
                       on_pairs = collector$accept)
    if (!is.null(collector)) duplicate_result <- collector$result()
  }
  list(kind = kind, loci = loci, calls = calls, reads = reads, summaries = summaries,
       duplicate_result = duplicate_result, diagnostics = diagnostics, corrected = corrected)
}

gt_pipeline_modes <- function(options, run, validated, script_dir, core) {
  stage <- run$stage
  report <- NULL
  read_summary <- validated$read_summary
  modes <- validated$modes
  if (options$qc_report) {
    if (is.null(read_summary) && validated$raw) {
      read_summary <- core$gt_read_summary_validate(gt_pipeline_table(file.path(stage, "GTscore_individualSummary.txt")))
    }
    report <- file(file.path(stage, "QC_report.html"), open = "wt", encoding = "UTF-8")
    on.exit(close(report))
    core$gt_report_start(report, file.path(script_dir, "lib/qc-report.css"), modes, options)
  }
  for (kind in modes) {
    result <- gt_pipeline_mode(kind, options, stage, validated$raw, validated$meta, core)
    if (!is.null(report)) {
      if (kind == modes[1L]) core$gt_report_read_assignment(report, read_summary, colnames(result$calls))
      core$gt_report_mode(report, kind, result$loci, result$calls, result$reads, result$summaries,
                          result$duplicate_result, result$diagnostics, result$corrected)
    }
  }
  if (!is.null(report)) core$gt_report_finish(report, file.path(script_dir, "lib/qc-report.js"))
}

gt_pipeline_provenance <- function(options, run, raw, script_dir) {
  stage <- run$stage
  revision <- if (nzchar(Sys.which("git"))) {
    attempt <- suppressWarnings(system2("git", c("-C", shQuote(script_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE))
    if (is.null(attr(attempt, "status")) && length(attempt)) attempt[1]
  }
  perl_version <- system2("perl", c("-e", shQuote("print $^V")), stdout = TRUE)
  library_paths <- list.files(file.path(script_dir, "lib"), recursive = TRUE)
  implementation <- c("GTscore.R", "GTscore_pipeline.R", if (raw) "AmpliconReadCounter.pl",
                      if (options$qc_report) "GTscore_report.R", file.path("lib", library_paths))
  code_hashes <- setNames(unname(tools::md5sum(file.path(script_dir, implementation))),
                         paste0("md5.", implementation))
  ggplot_version <- if (length(find.package("ggplot2", quiet = TRUE))) {
    as.character(packageVersion("ggplot2"))
  } else NA_character_
  details <- c(unlist(options), code_hashes, code_revision = if (length(revision)) revision else NA_character_,
               R = R.version.string, Perl = perl_version, ggplot2 = ggplot_version)
  gt_pipeline_tsv(data.frame(field = names(details), value = unname(details)), file.path(stage, "run.tsv"))
  gt_pipeline_tsv(run$inputs, file.path(stage, "inputs.tsv"))
  timezone <- Sys.getenv("TZ", unset = NA_character_)
  if (is.na(timezone) || !nzchar(timezone)) {
    Sys.setenv(TZ = "UTC")
    on.exit(if (is.na(timezone)) Sys.unsetenv("TZ") else Sys.setenv(TZ = timezone), add = TRUE)
  }
  writeLines(capture.output(sessionInfo()), file.path(stage, "session-info.txt"))
}

gt_pipeline_publish <- function(run) {
  out <- run$out
  if (file.exists(out) || !file.rename(run$stage, out)) stop("Cannot publish run directory ", out, call. = FALSE)
  message("Completed GTscore run in ", out)
  invisible(out)
}

gt_pipeline <- function(args, script_dir) {
  if (!length(args) || identical(args, "--help")) {
    gt_pipeline_usage()
    return(invisible(NULL))
  }
  options <- gt_pipeline_options(args)
  core <- new.env(parent = environment(gt_pipeline))
  sys.source(file.path(script_dir, "GTscore.R"), envir = core)
  if (options$qc_report) sys.source(file.path(script_dir, "GTscore_report.R"), envir = core)
  validated <- gt_pipeline_validate(options, core)
  options <- validated$options
  run <- gt_pipeline_prepare(options, validated$raw, script_dir, core)
  on.exit(unlink(run$stage, recursive = TRUE))
  options$checkpoint_dir <- run$checkpoint_dir
  if (validated$raw) {
    run$inputs <- unique(rbind(run$inputs, gt_pipeline_count(options, run$stage, script_dir)))
    if (anyDuplicated(run$inputs$path)) stop("An input changed between readings", call. = FALSE)
  }
  gt_pipeline_modes(options, run, validated, script_dir, core)
  gt_pipeline_provenance(options, run, validated$raw, script_dir)
  gt_pipeline_publish(run)
}

if (sys.nframe() == 0L) {
  invoked <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  script_dir <- dirname(normalizePath(invoked, winslash = "/", mustWork = TRUE))
  tryCatch(gt_pipeline(commandArgs(TRUE), script_dir), error = function(error) {
    message("GTscore: ", conditionMessage(error))
    quit(status = 1L)
  })
}
