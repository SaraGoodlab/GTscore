# Validation and ID alignment

GT_ALLELE_LIST <- "^[^,[:space:]]+(,[^,[:space:]]+)*$"

# Keep older argument names and partial matching while accepting exact snake_case names.
gt_check_unused_args <- function(count) {
  if (count) stop("Unused arguments", call. = FALSE)
}

gt_check_ids <- function(ids, size, label) {
  if (length(ids) != size || anyNA(ids) || any(!nzchar(ids))) {
    stop(label, " must have a nonempty ID for every entry", call. = FALSE)
  }
  if (anyDuplicated(ids)) {
    stop("Duplicate ", label, ": ", paste(unique(ids[duplicated(ids)]), collapse = ", "), call. = FALSE)
  }
}

gt_required_columns <- function(value, columns, label) {
  if (!is.data.frame(value) || anyDuplicated(names(value)) || !all(columns %in% names(value))) {
    stop(label, " requires columns: ", paste(columns, collapse = ", "), call. = FALSE)
  }
}

gt_validate_probability <- function(value, label, allow_one = TRUE) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || value > 1 || (!allow_one && value == 1)) {
    interval <- if (allow_one) "[0, 1]" else "[0, 1)"
    stop(label, " must be a number in ", interval, call. = FALSE)
  }
}

gt_validate_integer <- function(value, label, min = 1L) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < min || value != floor(value)) {
    requirement <- if (min == 0L) "a nonnegative integer" else if (min == 1L) "a positive integer" else {
      paste("an integer of at least", min)
    }
    stop(label, " must be ", requirement, call. = FALSE)
  }
}

gt_loci <- function(locusTable) {
  required <- c("Locus_ID", "ploidy", "alleles")
  cached <- attr(locusTable, "gt_loci_cache", exact = TRUE)
  if (inherits(locusTable, "gt_loci") && is.list(cached) &&
      identical(names(locusTable), cached$columns) &&
      identical(locusTable$Locus_ID, cached$ids) && identical(locusTable$ploidy, cached$ploidy) &&
      identical(locusTable$alleles, cached$alleles)) return(locusTable)
  gt_required_columns(locusTable, required, "locusTable")
  locusTable$Locus_ID <- as.character(locusTable$Locus_ID)
  locusTable$alleles <- as.character(locusTable$alleles)
  gt_check_ids(locusTable$Locus_ID, nrow(locusTable), "locusTable locus IDs")
  locusTable$ploidy <- suppressWarnings(as.numeric(as.character(locusTable$ploidy)))
  invalid <- !is.finite(locusTable$ploidy) | locusTable$ploidy < 1 |
    locusTable$ploidy != floor(locusTable$ploidy)
  if (any(invalid)) {
    stop("Invalid ploidy at locus ", locusTable$Locus_ID[which(invalid)[1]], call. = FALSE)
  }
  allele_list <- strsplit(locusTable$alleles, ",", fixed = TRUE)
  for (i in seq_len(nrow(locusTable))) {
    entries <- locusTable$alleles[i]
    if (is.na(entries) || !grepl(GT_ALLELE_LIST, entries) ||
        anyDuplicated(allele_list[[i]])) {
      stop("Expected distinct, comma-separated alleles at locus ", locusTable$Locus_ID[i], call. = FALSE)
    }
  }
  attr(locusTable, "gt_loci_cache") <- list(columns = names(locusTable), ids = locusTable$Locus_ID,
                                         ploidy = locusTable$ploidy, alleles = locusTable$alleles,
                                         allele_list = allele_list, n_alleles = lengths(allele_list))
  class(locusTable) <- unique(c("gt_loci", class(locusTable)))
  locusTable
}

gt_locus_alleles <- function(loci) {
  attr(loci, "gt_loci_cache", exact = TRUE)$allele_list
}

gt_locus_widths <- function(loci) {
  attr(loci, "gt_loci_cache", exact = TRUE)$n_alleles
}

gt_grid <- function(x, label) {
  if (!is.matrix(x) && !is.data.frame(x)) {
    stop(label, " must be a locus-by-sample matrix or data frame", call. = FALSE)
  }
  if (nrow(x) > 0 && is.data.frame(x) && .row_names_info(x, 1L) < 0L) {
    stop(label, " must have explicit locus IDs as row names", call. = FALSE)
  }
  gt_check_ids(rownames(x), nrow(x), paste(label, "locus IDs"))
  gt_check_ids(colnames(x), ncol(x), paste(label, "sample IDs"))
  as.matrix(x)
}

gt_match_ids <- function(keys, actual, label) {
  missing <- setdiff(keys, actual)
  unexpected <- setdiff(actual, keys)
  if (length(missing) || length(unexpected)) {
    describe <- function(ids) if (length(ids)) paste(ids, collapse = ", ") else "none"
    stop(label, " do not match (missing: ", describe(missing),
         "; unexpected: ", describe(unexpected), ")", call. = FALSE)
  }
  match(keys, actual)
}

gt_align_grid <- function(x, loci, label, samples = NULL) {
  x <- gt_grid(x, label)
  rows <- gt_match_ids(loci$Locus_ID, rownames(x), paste(label, "locus IDs"))
  cols <- if (is.null(samples)) seq_len(ncol(x)) else {
    gt_match_ids(samples, colnames(x), paste(label, "sample IDs"))
  }
  x[rows, cols, drop = FALSE]
}

# Allele counts

gt_parse_counts <- function(values, locus, samples, n_alleles) {
  values <- as.character(values)
  missing <- is.na(values) | values == "."
  values[missing] <- paste(rep.int("0", n_alleles), collapse = ",")
  counts <- strsplit(values, ",", fixed = TRUE)
  invalid <- !grepl("^[0-9]+(,[0-9]+)*$", values) | lengths(counts) != n_alleles
  counts <- suppressWarnings(lapply(counts, as.numeric))
  invalid <- invalid | vapply(counts, function(x) any(!is.finite(x)), logical(1))
  if (any(invalid)) {
    i <- which(invalid)[1]
    stop("Expected ", n_alleles, " nonnegative integer counts at locus ", locus,
         ", sample ", samples[i], call. = FALSE)
  }
  counts
}

gt_count_matrix <- function(values, locus, samples, n_alleles) {
  if (is.null(n_alleles)) {
    first <- which(!is.na(values) & values != ".")[1L]
    n_alleles <- if (is.na(first)) 1L else {
      value <- as.character(values[first])
      1L + nchar(value) - nchar(gsub(",", "", value, fixed = TRUE))
    }
  }
  counts <- gt_parse_counts(values, locus, samples, n_alleles)
  matrix(as.numeric(unlist(counts, use.names = FALSE)),
         nrow = n_alleles, ncol = length(samples))
}

# Each stored matrix has alleles in rows and samples in columns.
gt_allele_counts <- function(loci, samples, values) {
  structure(list(locus_ids = loci$Locus_ID, allele_order = loci$alleles,
                 samples = samples, values = values, allele_list = gt_locus_alleles(loci)),
            class = "gt_allele_counts")
}

gt_prepare_counts <- function(loci, reads, label) {
  if (inherits(reads, "gt_allele_counts")) return(reads)
  aligned <- gt_align_grid(reads, loci, label)
  samples <- colnames(aligned)
  widths <- gt_locus_widths(loci)
  values <- lapply(seq_len(nrow(loci)), function(i) {
    gt_count_matrix(aligned[i, ], loci$Locus_ID[i], samples, widths[i])
  })
  gt_allele_counts(loci, samples, values)
}

gt_count_view <- function(loci, reads, label, samples = NULL) {
  rows <- gt_match_ids(loci$Locus_ID, reads$locus_ids, paste(label, "locus IDs"))
  if (!is.null(loci$alleles)) {
    changed <- which(loci$alleles != reads$allele_order[rows])
    if (length(changed)) {
      stop("Prepared allele order differs at locus ", loci$Locus_ID[changed[1]], call. = FALSE)
    }
  }
  columns <- NULL
  if (is.null(samples)) {
    samples <- reads$samples
  } else if (!identical(samples, reads$samples)) {
    columns <- gt_match_ids(samples, reads$samples, paste(label, "sample IDs"))
  }
  get_locus <- function(i) {
    counts <- reads$values[[rows[i]]]
    if (is.null(columns)) counts else counts[, columns, drop = FALSE]
  }
  list(samples = samples, get_locus = get_locus)
}

prepareAlleleCounts <- function(locusTable, alleleReads, ..., locus_table = locusTable,
                                allele_reads = alleleReads) {
  gt_check_unused_args(...length())
  loci <- gt_loci(locus_table)
  prepared <- gt_prepare_counts(loci, allele_reads, "alleleReads")
  if (!inherits(allele_reads, "gt_allele_counts")) return(prepared)
  view <- gt_count_view(loci, prepared, "alleleReads")
  gt_allele_counts(loci, view$samples, lapply(seq_len(nrow(loci)), view$get_locus))
}

# File output

gt_output_dir <- function(path) {
  if (is.null(path) || !nzchar(path)) path <- "."
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE, showWarnings = FALSE)) {
    stop("Cannot create output directory ", path, call. = FALSE)
  }
  path
}

gt_safe_names <- function(ids) {
  make.unique(gsub("[^A-Za-z0-9_.-]", "_", ids), sep = "_")
}

gt_write_output <- function(filename, writer) {
  temporary <- tempfile(pattern = ".gtscore-", tmpdir = dirname(filename))
  on.exit(unlink(temporary))
  value <- writer(temporary)
  if (!file.rename(temporary, filename)) stop("Cannot publish ", filename, call. = FALSE)
  value
}

# Genotype calling

gt_genotype_model <- function(n_alleles, ploidy, epsilon) {
  # Increasing combinations become combinations with replacement after subtracting 0:(ploidy - 1).
  genotypes <- combn(seq_len(n_alleles + ploidy - 1), ploidy) - seq_len(ploidy) + 1L
  dosage <- vapply(seq_len(ncol(genotypes)), function(i) {
    tabulate(genotypes[, i], nbins = n_alleles) / ploidy
  }, numeric(n_alleles))
  dim(dosage) <- c(n_alleles, ncol(genotypes))
  probabilities <- dosage * (1 - epsilon) + (1 - dosage) * epsilon / 3
  impossible <- probabilities == 0
  probabilities[impossible] <- 1
  list(genotypes = genotypes, log_probabilities = log(probabilities), impossible = impossible)
}

gt_call_locus <- function(counts, alleles, model, p_thresh, emit = NULL) {
  n_samples <- ncol(counts)
  calls <- rep.int("0", n_samples)
  if (!n_samples) return(calls)
  depth <- colSums(counts)
  has_reads <- depth > 0
  if (ncol(model$genotypes) == 1L) {
    calls[has_reads] <- paste(alleles[model$genotypes[, 1]], collapse = ",")
    if (!is.null(emit)) {
      reason <- ifelse(has_reads, NA_character_, "zero_depth")
      emit(seq_len(n_samples), depth, calls, NA_real_, NA_real_, reason)
    }
    return(calls)
  }

  # Limit the likelihood matrix for large panels while scoring samples in batches.
  block_size <- max(1, floor(1e6 / ncol(model$genotypes)))
  for (start in seq.int(1, n_samples, by = block_size)) {
    columns <- seq.int(start, min(n_samples, start + block_size - 1))
    reads <- counts[, columns, drop = FALSE]
    scores <- crossprod(model$log_probabilities, reads)
    if (any(model$impossible)) scores[crossprod(model$impossible * 1, reads) > 0] <- -Inf
    best <- max.col(t(scores), ties.method = "first")
    best_index <- cbind(best, seq_along(columns))
    best_score <- scores[best_index]
    scores[best_index] <- -Inf
    runner_up <- apply(scores, 2, max)
    eligible <- which(has_reads[columns] & is.finite(best_score))
    gap <- best_score[eligible] - runner_up[eligible]
    p_value <- pchisq(2 * gap, 1, lower.tail = FALSE)
    passing <- eligible[p_value < p_thresh]
    calls[columns[passing]] <- vapply(best[passing], function(i) {
      paste(alleles[model$genotypes[, i]], collapse = ",")
    }, character(1))
    if (!is.null(emit)) {
      reason <- ifelse(has_reads[columns], "no_finite_likelihood", "zero_depth")
      reason[eligible] <- ifelse(gap == 0, "likelihood_tie", "insufficient_likelihood_gap")
      reason[passing] <- NA_character_
      full_gap <- full_p <- rep(NA_real_, length(columns))
      full_gap[eligible] <- gap
      full_p[eligible] <- p_value
      emit(columns, depth[columns], calls[columns], full_gap, full_p, reason)
    }
  }
  calls
}

gt_call_grid <- function(loci, reads, p_thresh, epsilon, diagnostics = NULL) {
  result <- matrix("0", nrow(loci), length(reads$samples),
                   dimnames = list(loci$Locus_ID, reads$samples))
  if (!length(result)) return(result)

  models <- list()
  for (i in seq_len(nrow(loci))) {
    alleles <- gt_locus_alleles(loci)[[i]]
    ploidy <- loci$ploidy[i]
    counts <- reads$get_locus(i)
    key <- paste(length(alleles), ploidy, sep = "/")
    if (is.null(models[[key]])) {
      models[[key]] <- gt_genotype_model(length(alleles), ploidy, epsilon)
    }
    emit <- if (!is.null(diagnostics)) {
      function(columns, depth, calls, gap, p, reason) {
        rows <- data.frame(Locus_ID = loci$Locus_ID[i], Sample = reads$samples[columns],
                           ReadDepth = depth, Genotype = calls, LogLikelihoodGap = gap,
                           LikelihoodPValue = p, NoCallReason = reason)
        write.table(rows, diagnostics, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
      }
    }
    result[i, ] <- gt_call_locus(counts, alleles, models[[key]], p_thresh, emit)
  }
  result
}

polyGen <- function(locusTable, readCounts, p_thresh = 0.05, epsilon = 0.01, diagnostics_file = NULL, ...,
                    locus_table = locusTable, read_counts = readCounts) {
  gt_check_unused_args(...length())
  gt_validate_probability(p_thresh, "p_thresh")
  gt_validate_probability(epsilon, "epsilon", allow_one = FALSE)
  loci <- gt_loci(locus_table)
  prepared <- gt_prepare_counts(loci, read_counts, "readCounts")
  reads <- gt_count_view(loci, prepared, "readCounts")
  if (is.null(diagnostics_file)) return(gt_call_grid(loci, reads, p_thresh, epsilon))

  if (any(grepl("[\t\r\n]", c(loci$Locus_ID, reads$samples)))) {
    stop("Diagnostics TSV sample and locus IDs cannot contain tabs or line breaks", call. = FALSE)
  }
  gt_write_output(diagnostics_file, function(path) {
    handle <- file(path, open = "wt")
    on.exit(close(handle))
    header <- c("Locus_ID", "Sample", "ReadDepth", "Genotype", "LogLikelihoodGap",
                "LikelihoodPValue", "NoCallReason")
    writeLines(paste(header, collapse = "\t"), handle)
    gt_call_grid(loci, reads, p_thresh, epsilon, handle)
  })
}

# Legacy single-row helper for scripts that pass a combined locus and read vector.
genoSetup <- function(genoData, epsilon = 0.01, p_thresh = 0.05) {
  locus <- data.frame(Locus_ID = genoData[[1]], ploidy = genoData[[2]], alleles = genoData[[3]])
  entries <- genoData[-seq_len(3)]
  samples <- if (is.null(names(entries))) as.character(seq_along(entries)) else names(entries)
  reads <- matrix(unname(entries), nrow = 1, dimnames = list(locus$Locus_ID, samples))
  result <- polyGen(locus, reads, p_thresh = p_thresh, epsilon = epsilon)[1, ]
  if (is.null(names(entries))) unname(result) else result
}

# Read count correction

# Read correction truncates fractional counts toward zero, matching the Campbell calculation.
gt_correct_locus <- function(counts, factors, locus) {
  factors <- suppressWarnings(as.numeric(strsplit(as.character(factors), ",", fixed = TRUE)[[1]]))
  if (length(factors) != 2L || any(!is.finite(factors))) {
    stop("Expected two numeric correction factors at locus ", locus, call. = FALSE)
  }
  if (nrow(counts) != 2L) stop("Read correction requires two alleles at locus ", locus, call. = FALSE)
  adjusted <- trunc(counts - outer(factors, colSums(counts) / 4))
  if (any(!is.finite(adjusted))) stop("Read correction overflow at locus ", locus, call. = FALSE)
  adjusted[adjusted <= 0] <- 0
  adjusted
}

gt_correct_counts <- function(locusTable, readCounts) {
  loci <- gt_loci(locusTable)
  prepared <- gt_prepare_counts(loci, readCounts, "readCounts")
  reads <- gt_count_view(loci, prepared, "readCounts")
  if (!"correctionFactors" %in% names(loci)) stop("locusTable must include correctionFactors", call. = FALSE)
  if (!length(reads$samples)) return(prepareAlleleCounts(loci, readCounts))
  values <- lapply(seq_len(nrow(loci)), function(i) {
    gt_correct_locus(reads$get_locus(i), loci$correctionFactors[i], loci$Locus_ID[i])
  })
  gt_allele_counts(loci, reads$samples, values)
}

gt_format_counts <- function(counts, alleles) {
  # The unused alleles argument keeps the same interface as gt_campbell_calls.
  sprintf("%.0f,%.0f", counts[1, ], counts[2, ])
}

gt_campbell_calls <- function(counts, alleles) {
  # Nate Campbell's GT-seq method (https://github.com/GTseq).
  zero_count <- 0.1
  minimum_depth <- 10
  homozygote_ratio <- c(0.1, 10)
  heterozygote_ratio <- c(0.5, 2)
  ratio <- ifelse(counts[1, ] == 0, zero_count, counts[1, ]) /
    ifelse(counts[2, ] == 0, zero_count, counts[2, ])
  calls <- rep("00", length(ratio))
  enough <- colSums(counts) >= minimum_depth
  calls[enough & ratio >= homozygote_ratio[2]] <- paste(alleles[1], alleles[1], sep = ",")
  calls[enough & ratio <= homozygote_ratio[1]] <- paste(alleles[2], alleles[2], sep = ",")
  calls[enough & ratio > heterozygote_ratio[1] & ratio <= heterozygote_ratio[2]] <- paste(alleles, collapse = ",")
  calls
}

gt_correction_table <- function(reads, process = gt_format_counts) {
  alleles <- reads$allele_list
  if (is.null(alleles)) alleles <- strsplit(reads$allele_order, ",", fixed = TRUE)
  result <- matrix(character(), length(reads$locus_ids), length(reads$samples),
                   dimnames = list(reads$locus_ids, reads$samples))
  if (!length(result)) return(result)
  for (i in seq_along(reads$locus_ids)) {
    result[i, ] <- process(reads$values[[i]], alleles[[i]])
  }
  result
}

correctReads <- function(locusTable, readCounts, ..., locus_table = locusTable, read_counts = readCounts) {
  gt_check_unused_args(...length())
  gt_correction_table(gt_correct_counts(locus_table, read_counts))
}

campbellStyle <- function(locusTable, readCounts, ..., locus_table = locusTable, read_counts = readCounts) {
  gt_check_unused_args(...length())
  gt_correction_table(gt_correct_counts(locus_table, read_counts), gt_campbell_calls)
}

gt_correct_row <- function(readData, process) {
  alleles <- strsplit(readData[[3]], ",", fixed = TRUE)[[1]]
  values <- readData[-seq_len(4)]
  samples <- if (is.null(names(values))) as.character(seq_along(values)) else names(values)
  counts <- gt_count_matrix(values, readData[[1]], samples, length(alleles))
  adjusted <- gt_correct_locus(counts, readData[[4]], readData[[1]])
  process(adjusted, alleles)
}

# Legacy single-row correction and calling helpers.
readCorrection <- function(readData) gt_correct_row(readData, gt_format_counts)

campbellType <- function(readData) gt_correct_row(readData, gt_campbell_calls)

# Quality control

gt_called <- function(genotypes) {
  !is.na(genotypes) & genotypes != "0" & genotypes != "00"
}

gt_genotype_tokens <- function(values) {
  strsplit(values, ",", fixed = TRUE)
}

gt_call_tokens <- function(values, locus, samples, alleles = NULL, ploidy = NULL) {
  called <- gt_called(values)
  if (!is.null(alleles) && "00" %in% alleles) called <- called | (!is.na(values) & values == "00")
  values[!called] <- ""
  tokens <- gt_genotype_tokens(values)
  invalid <- called & !grepl(GT_ALLELE_LIST, values)
  if (!is.null(ploidy)) invalid <- invalid | (called & lengths(tokens) != ploidy)
  if (!is.null(alleles)) {
    owner <- rep.int(seq_along(tokens), lengths(tokens))
    invalid[owner[!unlist(tokens, use.names = FALSE) %in% alleles]] <- TRUE
  }
  if (any(invalid)) {
    stop("Invalid genotype at locus ", locus, ", sample ", samples[which(invalid)[1L]], call. = FALSE)
  }
  tokens
}

gt_ratio <- function(numerator, denominator) {
  ratio <- numerator / denominator
  ratio[rep_len(denominator == 0, length(ratio))] <- NA_real_
  ratio
}

summarizeQC <- function(genotypes, allele_reads, locus_table = NULL) {
  if (is.null(locus_table)) {
    calls <- gt_grid(genotypes, "genotypes")
    loci <- data.frame(Locus_ID = as.character(rownames(calls)))
  } else {
    loci <- gt_loci(locus_table)
    calls <- gt_align_grid(genotypes, loci, "genotypes")
  }
  samples <- as.character(colnames(calls))
  prepared <- gt_prepare_counts(loci, allele_reads, "allele_reads")
  reads <- gt_count_view(loci, prepared, "allele_reads", samples)
  depth <- matrix(0, nrow(calls), ncol(calls))
  balance <- matrix(NA_real_, nrow(calls), ncol(calls))
  heterozygous <- called <- matrix(FALSE, nrow(calls), ncol(calls))
  min_af <- max_af <- rep(NA_real_, nrow(calls))
  frequencies <- rep(NA_character_, nrow(calls))

  for (i in seq_len(nrow(calls))) {
    alleles <- gt_locus_alleles(loci)[[i]]
    locus <- loci$Locus_ID[i]
    tokens <- gt_call_tokens(calls[i, ], locus, samples, alleles, loci$ploidy[i])
    counts <- reads$get_locus(i)
    depth[i, ] <- colSums(counts)
    called[i, ] <- lengths(tokens) > 0
    heterozygous[i, ] <- vapply(tokens, function(x) length(unique(x)) > 1L, logical(1))
    if (!is.null(alleles) && any(called[i, ])) {
      dosage <- tabulate(match(unlist(tokens, use.names = FALSE), alleles), nbins = length(alleles))
      freq <- dosage / sum(dosage)
      min_af[i] <- min(freq)
      max_af[i] <- max(freq)
      frequencies[i] <- paste(round(freq, 2), collapse = ",")
    }
    het <- which(heterozygous[i, ] & lengths(tokens) == 2L)
    if (!length(het) || (is.null(alleles) && nrow(counts) != 2L)) next
    selected <- if (is.null(alleles)) counts[, het, drop = FALSE] else {
      index <- match(unlist(tokens[het], use.names = FALSE), alleles)
      matrix(counts[cbind(index, rep(het, each = 2L))], nrow = 2L)
    }
    total <- colSums(selected)
    ok <- total > 0
    smaller <- pmin(selected[1L, ], selected[2L, ])
    balance[i, het[ok]] <- pmin(1, 2 * pbinom(smaller[ok], total[ok], 0.5))
  }

  locus <- data.frame(
    Locus_ID = loci$Locus_ID,
    AvgReadDepth = gt_ratio(rowSums(depth), rowSums(depth > 0)),
    GenotypeRate = gt_ratio(rowSums(called), ncol(calls)),
    minAF = min_af, majAF = max_af, alleles = if (is.null(locus_table)) rep(NA_character_, nrow(loci)) else loci$alleles,
    allFreqs = frequencies,
    conScore = gt_ratio(rowSums(balance <= 0.05, na.rm = TRUE), rowSums(!is.na(balance))),
    Called = rowSums(called),
    BalanceEligible = rowSums(!is.na(balance)),
    stringsAsFactors = FALSE
  )
  sample <- data.frame(
    sample = if (is.null(samples)) character() else samples,
    GenotypeRate = gt_ratio(colSums(called), nrow(calls)),
    Heterozygosity = gt_ratio(colSums(heterozygous), nrow(calls)),
    conScore = gt_ratio(colSums(balance <= 0.05, na.rm = TRUE), colSums(!is.na(balance))),
    HeterozygosityCalled = gt_ratio(colSums(heterozygous), colSums(called)),
    Called = colSums(called),
    BalanceEligible = colSums(!is.na(balance)),
    stringsAsFactors = FALSE
  )
  list(locus = locus[order(locus$Locus_ID), ], sample = sample[order(sample$sample), ])
}

gt_qc <- function(genotypes, alleleReads, locusTable = NULL) {
  summarizeQC(genotypes, alleleReads, locusTable)
}

summarizeGTscore <- function(alleleReads, locusTable, genotypes, ..., locus_table = locusTable,
                             allele_reads = alleleReads) {
  gt_check_unused_args(...length())
  summarizeQC(genotypes, allele_reads, locus_table)$locus
}

summarizeSamples <- function(genotypes, alleleReads, locusTable = NULL, ..., locus_table = locusTable,
                             allele_reads = alleleReads) {
  gt_check_unused_args(...length())
  summarizeQC(genotypes, allele_reads, locus_table)$sample
}

sampleGenoRate <- function(genotypes) {
  genotypes <- gt_grid(genotypes, "genotypes")
  data.frame(sample = colnames(genotypes), GenotypeRate = gt_ratio(colSums(gt_called(genotypes)), nrow(genotypes)))
}

# Genotype exports

gt_export_selection <- function(polygenResults, locusTable, sampleWhitelist, locusWhitelist,
                                sampleBlacklist, locusBlacklist, ploidies) {
  loci <- gt_loci(locusTable)
  calls <- gt_align_grid(polygenResults, loci, "polygenResults")
  include <- function(ids, white, black) {
    (is.null(white) | ids %in% white) & !ids %in% black
  }
  keep_locus <- include(loci$Locus_ID, locusWhitelist, locusBlacklist)
  if (!is.null(ploidies)) keep_locus <- keep_locus & loci$ploidy %in% ploidies
  keep_sample <- include(colnames(calls), sampleWhitelist, sampleBlacklist)
  if (!any(keep_locus) || !any(keep_sample)) {
    stop("Export requires at least one selected locus and sample", call. = FALSE)
  }
  list(loci = loci[keep_locus, , drop = FALSE], alleles = gt_locus_alleles(loci)[keep_locus],
       calls = calls[keep_locus, keep_sample, drop = FALSE])
}

gt_export_tokens <- function(selection, i) {
  locus <- selection$loci[i, ]
  alleles <- selection$alleles[[i]]
  list(alleles = alleles,
       tokens = gt_call_tokens(selection$calls[i, ], locus$Locus_ID, colnames(selection$calls),
                               alleles, locus$ploidy))
}

exportGenepop <- function(polygenResults, locusTable, exportParalogs = FALSE,
                          sampleWhitelist = NULL, locusWhitelist = NULL,
                          sampleBlacklist = NULL, locusBlacklist = NULL,
                          filename = "polygenResults.genepop", ..., polygen_results = polygenResults,
                          locus_table = locusTable, sample_whitelist = sampleWhitelist,
                          locus_whitelist = locusWhitelist, sample_blacklist = sampleBlacklist,
                          locus_blacklist = locusBlacklist, export_paralogs = exportParalogs) {
  gt_check_unused_args(...length())
  ploidies <- if (!export_paralogs) 2
  selection <- gt_export_selection(polygen_results, locus_table, sample_whitelist, locus_whitelist,
                                   sample_blacklist, locus_blacklist, ploidies)
  if (any(selection$loci$ploidy > 2)) {
    stop("Genepop supports haploid and diploid loci only", call. = FALSE)
  }
  samples <- colnames(selection$calls)
  if (any(grepl("[,\r\n]", c(samples, selection$loci$Locus_ID)))) {
    stop("Genepop sample and locus IDs cannot contain commas or line breaks", call. = FALSE)
  }

  legacy <- c(A = 1L, C = 2L, G = 3L, T = 4L, "-" = 5L)
  codes <- matrix("", nrow = length(samples), ncol = nrow(selection$loci))
  for (i in seq_len(ncol(codes))) {
    data <- gt_export_tokens(selection, i)
    if (length(data$alleles) > 999L) {
      stop("Genepop allows at most 999 alleles at locus ", selection$loci$Locus_ID[i], call. = FALSE)
    }
    numbers <- if (all(data$alleles %in% names(legacy))) legacy[data$alleles] else seq_along(data$alleles)
    width <- if (length(numbers) <= 99) 2L else 3L
    format <- paste0("%0", width, "d")
    missing <- strrep("0", width * selection$loci$ploidy[i])
    codes[, i] <- vapply(data$tokens, function(tokens) {
      if (length(tokens)) paste(sprintf(format, numbers[match(tokens, data$alleles)]), collapse = "")
      else missing
    }, character(1))
  }
  rows <- paste0(samples, ",\t", apply(codes, 1L, paste, collapse = "\t"))
  gt_write_output(filename, function(path) writeLines(c("Title Line:", selection$loci$Locus_ID, "Pop", rows), path))
  invisible(filename)
}

GT_RUBIAS_METADATA <- c("sample_type", "repunit", "collection", "indiv")

gt_metadata_validate <- function(data) {
  gt_required_columns(data, GT_RUBIAS_METADATA, "Sample metadata")
  gt_check_ids(data$indiv, nrow(data), "metadata sample IDs")
  data
}

exportRubias <- function(polygenResults, locusTable, sampleMetaData = NULL,
                         sampleWhitelist = NULL, locusWhitelist = NULL,
                         sampleBlacklist = NULL, locusBlacklist = NULL,
                         filename = "polygenResults_rubias.txt", ..., polygen_results = polygenResults,
                         locus_table = locusTable, sample_whitelist = sampleWhitelist,
                         locus_whitelist = locusWhitelist, sample_blacklist = sampleBlacklist,
                         locus_blacklist = locusBlacklist, sample_metadata = sampleMetaData) {
  gt_check_unused_args(...length())
  selection <- gt_export_selection(polygen_results, locus_table, sample_whitelist, locus_whitelist,
                                   sample_blacklist, locus_blacklist, 2)
  samples <- colnames(selection$calls)
  meta_cols <- GT_RUBIAS_METADATA
  if (is.null(sample_metadata)) {
    meta <- data.frame(sample_type = NA_character_, repunit = NA_character_,
                       collection = NA_character_, indiv = samples, stringsAsFactors = FALSE)
  } else {
    sample_metadata <- gt_metadata_validate(sample_metadata)
    meta <- sample_metadata[match(samples, sample_metadata$indiv), meta_cols, drop = FALSE]
    meta$indiv <- samples
  }

  loci <- selection$loci$Locus_ID
  names <- as.vector(rbind(loci, paste0(loci, ".1")))
  gt_check_ids(c(meta_cols, names), length(meta_cols) + length(names), "Rubias column names")
  alleles <- matrix(NA_character_, nrow = length(samples), ncol = length(names),
                    dimnames = list(NULL, names))
  for (i in seq_along(loci)) {
    data <- gt_export_tokens(selection, i)
    alleles[, c(2*i - 1L, 2*i)] <- t(vapply(data$tokens, function(tokens) {
      if (length(tokens)) tokens else rep(NA_character_, 2L)
    }, character(2)))
  }
  export <- cbind(meta, as.data.frame(alleles, check.names = FALSE))
  if (any(grepl("[\t\r\n]", unlist(export, use.names = FALSE))) ||
      any(grepl("[\t\r\n]", names))) {
    stop("Rubias TSV cells and headers cannot contain tabs or line breaks", call. = FALSE)
  }
  gt_write_output(filename, function(path) {
    write.table(export, path, quote = FALSE, sep = "\t", row.names = FALSE)
  })
  invisible(filename)
}

# Duplicate screening

IDduplicateSamples <- function(genotypes, MAF = NULL, minMatch = NULL, minCommon = NULL,
                               filename = NULL, blockSize = 128L, on_pairs = NULL, ..., maf = MAF,
                               min_match = minMatch, min_common = minCommon, block_size = blockSize) {
  gt_check_unused_args(...length())
  genotypes <- gt_grid(genotypes, "genotypes")
  thresholds <- list(maf = maf, min_match = min_match, min_common = min_common)
  for (name in names(thresholds)) {
    if (!is.null(thresholds[[name]])) gt_validate_probability(thresholds[[name]], name)
  }
  gt_validate_integer(block_size, "blockSize")

  if (!is.null(on_pairs) && !is.function(on_pairs)) {
    stop("on_pairs must be a function", call. = FALSE)
  }

  levels <- unique(genotypes[gt_called(genotypes)])
  # Accept slash-separated calls from older duplicate-screen scripts.
  tokens <- gt_genotype_tokens(chartr("/", ",", levels))
  canonical <- vapply(tokens, function(alleles) paste(sort(alleles), collapse = ","), character(1))
  index <- matrix(match(genotypes, levels), nrow(genotypes), ncol(genotypes))
  codes <- matrix(match(canonical, unique(canonical))[index], nrow(genotypes), ncol(genotypes),
                  dimnames = dimnames(genotypes))
  if (!is.null(maf)) {
    keep <- vapply(seq_len(nrow(genotypes)), function(i) {
      called <- index[i, ]
      frequency <- table(unlist(tokens[called[!is.na(called)]], use.names = FALSE))
      minor <- if (length(frequency) > 1) min(frequency) / sum(frequency) else 0
      length(frequency) > 0 && minor >= maf
    }, logical(1))
    codes <- codes[keep, , drop = FALSE]
  }
  samples <- colnames(codes)
  called <- !is.na(codes)
  n_loci <- nrow(codes)
  n_samples <- ncol(codes)
  empty <- data.frame(
    Sample1 = character(), Sample2 = character(), matchedGenotypes = integer(),
    commonGenotypes = integer(), proportionMatch = numeric(), proportionCommon = numeric(),
    totalLoci = integer(), stringsAsFactors = FALSE
  )

  scan_pairs <- function(emit) {
    if (n_samples < 2L) return(invisible(NULL))
    for (i in seq_len(n_samples - 1L)) {
      for (start in seq.int(i + 1L, n_samples, by = block_size)) {
        j <- seq.int(start, min(n_samples, start + block_size - 1))
        common <- colSums(called[, j, drop = FALSE] & called[, i])
        matched <- colSums(codes[, j, drop = FALSE] == codes[, i], na.rm = TRUE)
        match_rate <- gt_ratio(matched, common)
        common_rate <- gt_ratio(common, n_loci)
        keep <- rep(TRUE, length(j))
        if (!is.null(min_match)) keep <- keep & !is.na(match_rate) & match_rate >= min_match
        if (!is.null(min_common)) keep <- keep & !is.na(common_rate) & common_rate >= min_common
        if (any(keep)) {
          rows <- data.frame(Sample1 = samples[i], Sample2 = samples[j][keep],
                             matchedGenotypes = matched[keep], commonGenotypes = common[keep],
                             proportionMatch = match_rate[keep], proportionCommon = common_rate[keep],
                             totalLoci = n_loci, row.names = NULL, stringsAsFactors = FALSE)
          emit(rows)
          if (!is.null(on_pairs)) on_pairs(rows)
        }
      }
    }
  }
  if (!is.null(filename)) {
    gt_write_output(filename, function(path) {
      handle <- file(path, open = "wt")
      on.exit(close(handle))
      write.table(empty, handle, sep = "\t", quote = FALSE, row.names = FALSE)
      scan_pairs(function(rows) {
        write.table(rows, handle, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
      })
    })
    return(invisible(filename))
  }
  chunks <- list(empty)
  scan_pairs(function(rows) chunks[[length(chunks) + 1L]] <<- rows)
  do.call(rbind, chunks)
}

# Plots and sequence alignment

gt_require_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 to create plots", call. = FALSE)
}

gt_plot_inputs <- function(locusTable, alleleReads, genotypes, diploid_only) {
  loci <- gt_loci(locusTable)
  genotypes <- gt_align_grid(genotypes, loci, "genotypes")
  samples <- as.character(colnames(genotypes))
  prepared <- gt_prepare_counts(loci, alleleReads, "alleleReads")
  reads <- gt_count_view(loci, prepared, "alleleReads", samples)
  biallelic <- gt_locus_widths(loci) == 2L
  if (diploid_only) biallelic <- biallelic & loci$ploidy == 2L
  selected <- which(biallelic)
  first <- second <- matrix(0, length(selected), length(samples),
                            dimnames = list(loci$Locus_ID[selected], samples))
  for (i in seq_along(selected)) {
    counts <- reads$get_locus(selected[i])
    first[i, ] <- counts[1, ]
    second[i, ] <- counts[2, ]
  }
  list(first = first, second = second, calls = genotypes[selected, , drop = FALSE])
}

gt_genotype_plot <- function(first, second, calls, type, title, by_sample) {
  calls[!gt_called(calls)] <- "no-call"
  d <- data.frame(first, second, ratio = gt_ratio(first, first + second), calls)
  d$state <- vapply(gt_genotype_tokens(d$calls), function(tokens) {
    if (identical(tokens, "no-call")) "no-call"
    else if (length(unique(tokens)) > 1L) "heterozygous" else "homozygous"
  }, character(1))
  caption <- if (!by_sample) {
    paste("Mean depth", round(mean(first + second), 2), "· Genotype rate", round(mean(calls != "no-call"), 2))
  }
  plot <- ggplot2::ggplot(d) + ggplot2::theme_bw() + ggplot2::labs(title = title, subtitle = caption)
  if (type == "ratio") {
    layer <- if (by_sample) {
      ggplot2::geom_histogram(ggplot2::aes(x = ratio), binwidth = 0.01, na.rm = TRUE)
    } else {
      ggplot2::geom_histogram(ggplot2::aes(x = ratio, fill = calls), binwidth = 0.01, alpha = 0.5, na.rm = TRUE)
    }
    if (!by_sample) plot <- plot + ggplot2::labs(fill = "Genotype")
    plot + layer + ggplot2::xlim(-0.01, 1.01) + ggplot2::labs(x = "Allele ratio", y = "Frequency")
  } else {
    layer <- if (by_sample) ggplot2::geom_point(ggplot2::aes(first, second, color = state)) else {
      ggplot2::geom_point(ggplot2::aes(first, second, color = calls))
    }
    plot + layer + ggplot2::coord_fixed() + ggplot2::labs(x = "Allele 1 reads", y = "Allele 2 reads", color = "Genotype")
  }
}

gt_genotype_plots <- function(locus_table, allele_reads, genotypes, type, save_plot, save_dir, by_sample) {
  type <- match.arg(type, c("ratio", "scatter"))
  if (!is.logical(save_plot)) save_plot <- match.arg(save_plot, c("N", "Y")) == "Y"
  input <- gt_plot_inputs(locus_table, allele_reads, genotypes, by_sample)
  if (!length(input$calls)) return(invisible(NULL))
  ids <- if (by_sample) colnames(input$calls) else rownames(input$calls)
  if (save_plot) {
    files <- file.path(gt_output_dir(save_dir), paste0(gt_safe_names(ids), "_", type, ".jpg"))
  }
  for (i in seq_along(ids)) {
    select <- function(x) if (by_sample) x[, i] else x[i, ]
    plot <- gt_genotype_plot(select(input$first), select(input$second), select(input$calls),
                             type, ids[i], by_sample)
    if (save_plot) {
      ggplot2::ggsave(files[i], plot, width = 6, height = 6, dpi = 100)
    } else {
      print(plot)
    }
  }
  invisible(NULL)
}

plotGenotypes <- function(locusTable, alleleReads, genotypes, type = "ratio", savePlot = FALSE, saveDir = "", ...,
                          locus_table = locusTable, allele_reads = alleleReads, save_plot = savePlot,
                          save_dir = saveDir) {
  gt_check_unused_args(...length())
  gt_require_ggplot2()
  gt_genotype_plots(locus_table, allele_reads, genotypes, type, save_plot, save_dir, FALSE)
}

plotGenotypes_sample <- function(locusTable, alleleReads, genotypes, type = "ratio", savePlot = FALSE, saveDir = "", ...,
                                 locus_table = locusTable, allele_reads = alleleReads, save_plot = savePlot,
                                 save_dir = saveDir) {
  gt_check_unused_args(...length())
  gt_require_ggplot2()
  gt_genotype_plots(locus_table, allele_reads, genotypes, type, save_plot, save_dir, TRUE)
}

summarizeMismatches <- function(mismatchData, saveDir, ..., mismatch_data = mismatchData, save_dir = saveDir) {
  gt_check_unused_args(...length())
  gt_require_ggplot2()
  gt_required_columns(mismatch_data, c("Locus", "RefSeq", "Mismatches"), "mismatchData")
  out <- gt_output_dir(save_dir)
  ids <- gt_safe_names(mismatch_data$Locus)
  for (i in seq_len(nrow(mismatch_data))) {
    locus <- mismatch_data$Locus[i]
    bases <- strsplit(mismatch_data$RefSeq[i], "", fixed = TRUE)[[1]]
    counts <- gt_parse_counts(mismatch_data$Mismatches[i], locus, "mismatch summary", length(bases))[[1]]
    data <- data.frame(position = seq_along(bases), mismatches = counts, base = bases)
    plot <- ggplot2::ggplot(data, ggplot2::aes(position, mismatches)) + ggplot2::geom_point() + ggplot2::geom_line() +
      ggplot2::geom_text(ggplot2::aes(y = -max(counts)/30, label = base), family = "mono") +
      ggplot2::labs(title = locus, x = "Position", y = "Mismatches") + ggplot2::theme_bw()
    ggplot2::ggsave(file.path(out, paste0(ids[i], ".jpg")), plot, width = 8, height = 6, dpi = 120)
  }
  invisible(NULL)
}

gt_probe_template <- function(probe) {
  # The display sequence uses one symbol per token, independent of the matching quantifier.
  probe <- gsub("[?+*]|\\{[0-9]+(,[0-9]*)?\\}", "", toupper(probe))
  classes <- gregexpr("\\[[ACGT]+\\]", probe)
  parts <- regmatches(probe, classes)
  code <- Biostrings::IUPAC_CODE_MAP
  if (length(parts[[1]])) {
    regmatches(probe, classes) <- list(vapply(parts[[1]], function(x) {
      bases <- sort(unique(strsplit(gsub("[^ACGT]", "", x), "", fixed = TRUE)[[1]]))
      names(code)[match(paste(bases, collapse = ""), unname(code))]
    }, character(1)))
  }
  probe
}

alignMatchedSeqs <- function(referenceSeqs = NULL, primerProbes, matchedReads, minReads = 1,
                             maxAlignedSeqs = 100, type = "primerProbe", saveDir = "",
                             xlsx = TRUE, formatter = "formatMSAalignments.pl", ...,
                             reference_seqs = referenceSeqs, primer_probes = primerProbes,
                             matched_reads = matchedReads, min_reads = minReads,
                             max_aligned_seqs = maxAlignedSeqs, save_dir = saveDir) {
  gt_check_unused_args(...length())
  type <- match.arg(type, c("primerProbe", "primer"))
  probe_cols <- c("Locus", "Probe1", "Probe2", if (type == "primerProbe") "SNPpos")
  gt_required_columns(primer_probes, probe_cols, "primerProbes")
  gt_required_columns(matched_reads, c("Locus", "Sequence", "Count"), "matchedReads")
  if (!is.null(reference_seqs)) {
    gt_required_columns(reference_seqs, c("Locus", "refSeq"), "referenceSeqs")
    gt_check_ids(reference_seqs$Locus, nrow(reference_seqs), "reference IDs")
  }
  if (!is.numeric(min_reads) || length(min_reads) != 1L || !is.finite(min_reads) || min_reads < 1) {
    stop("minReads must be positive", call. = FALSE)
  }
  gt_validate_integer(max_aligned_seqs, "maxAlignedSeqs")
  if (!is.numeric(matched_reads$Count) || any(!is.finite(matched_reads$Count) | matched_reads$Count < 0)) {
    stop("matchedReads must have nonnegative numeric counts", call. = FALSE)
  }
  if (!requireNamespace("msa", quietly = TRUE) || !requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Multiple sequence alignment requires the Bioconductor packages msa and Biostrings", call. = FALSE)
  }
  if (xlsx && !file.exists(formatter)) stop("Cannot find workbook formatter ", formatter, call. = FALSE)
  out <- gt_output_dir(save_dir)
  ids <- if (type == "primerProbe") paste(primer_probes$Locus, primer_probes$SNPpos, sep = "_") else primer_probes$Locus
  unique_ids <- unique(ids)
  safe <- gt_safe_names(unique_ids)
  for (i in seq_along(unique_ids)) {
    id <- unique_ids[i]
    rows <- which(ids == id)
    reads <- matched_reads[which(matched_reads$Locus == id), , drop = FALSE]
    if (!nrow(reads)) next
    reads$Sequence <- toupper(reads$Sequence)
    reads <- aggregate(Count ~ Sequence, data = reads, FUN = sum)
    reads <- reads[reads$Count >= min_reads, , drop = FALSE]
    reads <- head(reads[order(-reads$Count, reads$Sequence), , drop = FALSE], max_aligned_seqs)
    if (!nrow(reads)) next
    ref <- toupper(reference_seqs$refSeq[which(reference_seqs$Locus == primer_probes$Locus[rows[1]])])
    probes <- as.vector(rbind(primer_probes$Probe1[rows], primer_probes$Probe2[rows]))
    probe_ids <- as.vector(rbind(paste0("probe1_", seq_along(rows)), paste0("probe2_", seq_along(rows))))
    sequences <- Biostrings::DNAStringSet(c(ref, reads$Sequence, vapply(probes, gt_probe_template, character(1))))
    names(sequences) <- c(rep("Reference", length(ref)), paste0("read", seq_len(nrow(reads)), "_", reads$Count), probe_ids)
    fasta <- file.path(out, paste0(safe[i], ".fasta"))
    Biostrings::writeXStringSet(sequences, fasta)
    aligned <- Biostrings::unmasked(msa::msa(sequences, method = "ClustalW", order = "input"))
    table <- file.path(out, paste0(safe[i], ".txt"))
    write.table(data.frame(seqCount = names(aligned), seq = as.character(aligned)), table,
                quote = FALSE, row.names = FALSE, sep = "\t")
    if (xlsx) {
      workbook <- file.path(out, paste0(safe[i], ".xlsx"))
      status <- system2("perl", shQuote(c(formatter, table, workbook)))
      if (!identical(status, 0L)) stop("Workbook formatter failed for ", id, " (status ", status, ")", call. = FALSE)
    }
  }
  invisible(NULL)
}

# Sex genotyping

genotypeSex <- function(locusReads, sexLocus, controlLocus, p_thresh = 0.05,
                        epsilon = 0.01, plotGenotypes = FALSE, saveDir = NULL, ..., locus_reads = locusReads,
                        sex_locus = sexLocus, control_locus = controlLocus, plot_genotypes = plotGenotypes,
                        save_dir = saveDir) {
  gt_check_unused_args(...length())
  gt_check_ids(c(sex_locus, control_locus), 2L, "sex and control locus IDs")
  if (inherits(locus_reads, "gt_allele_counts")) {
    ids <- locus_reads$locus_ids
  } else {
    locus_reads <- gt_grid(locus_reads, "locusReads")
    ids <- rownames(locus_reads)
  }
  targets <- c(sex_locus, control_locus)
  missing <- setdiff(targets, ids)
  if (length(missing)) stop("Missing target locus: ", paste(missing, collapse = ", "), call. = FALSE)

  if (!inherits(locus_reads, "gt_allele_counts")) {
    locus_reads <- gt_prepare_counts(data.frame(Locus_ID = targets),
                                   locus_reads[targets, , drop = FALSE], "locusReads")
  }
  samples <- locus_reads$samples
  depth <- lapply(match(targets, locus_reads$locus_ids), function(i) colSums(locus_reads$values[[i]]))
  locus <- data.frame(Locus_ID = paste(sex_locus, control_locus, sep = "_"), ploidy = 2, alleles = "X,Y")
  sex_counts <- gt_allele_counts(locus, samples, list(rbind(depth[[1]], depth[[2]])))
  calls <- polyGen(locus, sex_counts, p_thresh, epsilon)
  result <- data.frame(samples = samples, alleleReads_1 = depth[[1]], alleleReads_2 = depth[[2]],
                       genotypes = unname(calls[1, ]), row.names = samples, stringsAsFactors = FALSE)
  if (isTRUE(plot_genotypes) || identical(plot_genotypes, "Y")) {
    plotGenotypes(locus, sex_counts, calls, type = "scatter", save_plot = TRUE, save_dir = save_dir)
  }
  result
}
