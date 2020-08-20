################################################################################################
#
#                                   POLYGEN REGENOTYPING CALCULATIONS
#
################################################################################################
library(ggplot2)

gt_check_ids <- function(ids, size, label) {
  if (length(ids) != size || anyNA(ids) || any(!nzchar(ids))) {
    stop(label, " must have a nonempty ID for every entry", call. = FALSE)
  }
  if (anyDuplicated(ids)) {
    stop("Duplicate ", label, ": ", paste(unique(ids[duplicated(ids)]), collapse = ", "), call. = FALSE)
  }
}

gt_loci <- function(locusTable) {
  required <- c("Locus_ID", "ploidy", "alleles")
  if (!is.data.frame(locusTable) || anyDuplicated(names(locusTable)) ||
      !all(required %in% names(locusTable))) {
    stop("locusTable requires unique Locus_ID, ploidy, and alleles columns", call. = FALSE)
  }
  locusTable$Locus_ID <- as.character(locusTable$Locus_ID)
  locusTable$alleles <- as.character(locusTable$alleles)
  gt_check_ids(locusTable$Locus_ID, nrow(locusTable), "locusTable locus IDs")
  locusTable$ploidy <- suppressWarnings(as.numeric(as.character(locusTable$ploidy)))
  invalid <- !is.finite(locusTable$ploidy) | locusTable$ploidy < 1 |
    locusTable$ploidy != floor(locusTable$ploidy)
  if (any(invalid)) {
    stop("Invalid ploidy at locus ", locusTable$Locus_ID[which(invalid)[1]], call. = FALSE)
  }
  for (i in seq_len(nrow(locusTable))) {
    entries <- locusTable$alleles[i]
    if (is.na(entries) || !grepl("^[^,[:space:]]+(,[^,[:space:]]+)*$", entries) ||
        anyDuplicated(strsplit(entries, ",", fixed = TRUE)[[1]])) {
      stop("Expected distinct, comma-separated alleles at locus ", locusTable$Locus_ID[i], call. = FALSE)
    }
  }
  locusTable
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

gt_parse_counts <- function(values, locus, samples, n_alleles = NULL) {
  values <- as.character(values)
  missing <- is.na(values) | values == "."
  width <- if (is.null(n_alleles)) 1L else n_alleles
  values[missing] <- paste(rep.int("0", width), collapse = ",")
  counts <- strsplit(values, ",", fixed = TRUE)
  invalid <- !grepl("^[0-9]+(,[0-9]+)*$", values)
  if (!is.null(n_alleles)) invalid <- invalid | lengths(counts) != n_alleles
  counts <- suppressWarnings(lapply(counts, as.numeric))
  invalid <- invalid | vapply(counts, function(x) any(!is.finite(x)), logical(1))
  if (any(invalid)) {
    i <- which(invalid)[1]
    expected <- if (is.null(n_alleles)) "nonnegative integer counts" else {
      paste(n_alleles, "nonnegative integer counts")
    }
    stop("Expected ", expected, " at locus ", locus, ", sample ", samples[i], call. = FALSE)
  }
  counts
}

gt_validate_probability <- function(value, label, allow_one = TRUE) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) ||
      value < 0 || value > 1 || (!allow_one && value == 1)) {
    interval <- if (allow_one) "[0, 1]" else "[0, 1)"
    stop(label, " must be a number in ", interval, call. = FALSE)
  }
}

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

gt_call_locus <- function(counts, alleles, model, p_thresh) {
  n_samples <- ncol(counts)
  calls <- rep.int("0", n_samples)
  if (!n_samples) return(calls)
  has_reads <- colSums(counts) > 0
  if (ncol(model$genotypes) == 1L) {
    calls[has_reads] <- paste(alleles[model$genotypes[, 1]], collapse = ",")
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
    lr <- 2 * (best_score[eligible] - runner_up[eligible])
    passing <- eligible[pchisq(lr, 1, lower.tail = FALSE) < p_thresh]
    calls[columns[passing]] <- vapply(best[passing], function(i) {
      paste(alleles[model$genotypes[, i]], collapse = ",")
    }, character(1))
  }
  calls
}

polyGen <- function(locusTable, readCounts, p_thresh = 0.05, epsilon = 0.01) {
  gt_validate_probability(p_thresh, "p_thresh")
  gt_validate_probability(epsilon, "epsilon", allow_one = FALSE)
  loci <- gt_loci(locusTable)
  reads <- gt_align_grid(readCounts, loci, "readCounts")
  result <- matrix("0", nrow(reads), ncol(reads), dimnames = dimnames(reads))
  if (!length(reads)) return(result)

  models <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(loci))) {
    alleles <- strsplit(loci$alleles[i], ",", fixed = TRUE)[[1]]
    ploidy <- loci$ploidy[i]
    counts <- gt_parse_counts(reads[i, ], loci$Locus_ID[i], colnames(reads), length(alleles))
    counts <- matrix(unlist(counts, use.names = FALSE), nrow = length(alleles))
    key <- paste(length(alleles), ploidy, sep = "/")
    if (!exists(key, models, inherits = FALSE)) {
      models[[key]] <- gt_genotype_model(length(alleles), ploidy, epsilon)
    }
    result[i, ] <- gt_call_locus(counts, alleles, models[[key]], p_thresh)
  }
  result
}

# Retain the single-row helper for scripts that pass a combined locus and read vector.
genoSetup <- function(genoData, epsilon = 0.01, p_thresh = 0.05) {
  locus <- data.frame(Locus_ID = genoData[[1]], ploidy = genoData[[2]], alleles = genoData[[3]])
  entries <- genoData[-seq_len(3)]
  samples <- if (is.null(names(entries))) as.character(seq_along(entries)) else names(entries)
  reads <- matrix(unname(entries), nrow = 1, dimnames = list(locus$Locus_ID, samples))
  result <- polyGen(locus, reads, p_thresh = p_thresh, epsilon = epsilon)[1, ]
  if (is.null(names(entries))) unname(result) else result
}

################################################################################################
#
#                                         FILE CONVERSION
#
################################################################################################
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
  list(loci = loci[keep_locus, , drop = FALSE], calls = calls[keep_locus, keep_sample, drop = FALSE])
}

gt_export_tokens <- function(selection, i) {
  locus <- selection$loci[i, ]
  alleles <- strsplit(locus$alleles, ",", fixed = TRUE)[[1]]
  list(alleles = alleles,
       tokens = gt_call_tokens(selection$calls[i, ], locus$Locus_ID, colnames(selection$calls),
                               alleles, locus$ploidy))
}

gt_write_output <- function(filename, writer) {
  temporary <- tempfile(pattern = ".gtscore-", tmpdir = dirname(filename))
  on.exit(unlink(temporary))
  writer(temporary)
  if (!file.rename(temporary, filename)) stop("Cannot publish ", filename, call. = FALSE)
  invisible(filename)
}

exportGenepop <- function(polygenResults, locusTable, exportParalogs = FALSE,
                          sampleWhitelist = NULL, locusWhitelist = NULL,
                          sampleBlacklist = NULL, locusBlacklist = NULL,
                          filename = "polygenResults.genepop") {
  ploidies <- if (!exportParalogs) 2
  selection <- gt_export_selection(polygenResults, locusTable, sampleWhitelist, locusWhitelist,
                                   sampleBlacklist, locusBlacklist, ploidies)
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
}

exportRubias <- function(polygenResults, locusTable, sampleMetaData = NULL,
                         sampleWhitelist = NULL, locusWhitelist = NULL,
                         sampleBlacklist = NULL, locusBlacklist = NULL,
                         filename = "polygenResults_rubias.txt") {
  selection <- gt_export_selection(polygenResults, locusTable, sampleWhitelist, locusWhitelist,
                                   sampleBlacklist, locusBlacklist, 2)
  samples <- colnames(selection$calls)
  meta_cols <- c("sample_type", "repunit", "collection", "indiv")
  if (is.null(sampleMetaData)) {
    meta <- data.frame(sample_type = NA_character_, repunit = NA_character_,
                       collection = NA_character_, indiv = samples, stringsAsFactors = FALSE)
  } else {
    if (!is.data.frame(sampleMetaData) || anyDuplicated(names(sampleMetaData)) ||
        !all(meta_cols %in% names(sampleMetaData))) {
      stop("Sample metadata requires sample_type, repunit, collection and indiv columns", call. = FALSE)
    }
    gt_check_ids(sampleMetaData$indiv, nrow(sampleMetaData), "metadata sample IDs")
    meta <- sampleMetaData[match(samples, sampleMetaData$indiv), meta_cols, drop = FALSE]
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
}

################################################################################################
#
#                                         DATA SUMMARIES
#
################################################################################################

gt_called <- function(genotypes) {
  !is.na(genotypes) & genotypes != "0" & genotypes != "00"
}

gt_call_tokens <- function(values, locus, samples, alleles = NULL, ploidy = NULL) {
  called <- gt_called(values)
  if (!is.null(alleles) && "00" %in% alleles) called <- called | (!is.na(values) & values == "00")
  values[!called] <- ""
  tokens <- strsplit(values, ",", fixed = TRUE)
  for (i in which(called)) {
    if (!grepl("^[^,[:space:]]+(,[^,[:space:]]+)*$", values[i]) ||
        (!is.null(ploidy) && length(tokens[[i]]) != ploidy) ||
        (!is.null(alleles) && any(!tokens[[i]] %in% alleles))) {
      stop("Invalid genotype at locus ", locus, ", sample ", samples[i], call. = FALSE)
    }
  }
  tokens
}

gt_ratio <- function(numerator, denominator) {
  ratio <- numerator / denominator
  ratio[rep_len(denominator == 0, length(ratio))] <- NA_real_
  ratio
}

gt_qc <- function(genotypes, alleleReads, locusTable = NULL) {
  calls <- gt_grid(genotypes, "genotypes")
  if (is.null(locusTable)) {
    loci <- data.frame(Locus_ID = rownames(calls))
  } else {
    loci <- gt_loci(locusTable)
    calls <- gt_align_grid(calls, loci, "genotypes")
  }
  samples <- colnames(calls)
  reads <- gt_align_grid(alleleReads, loci, "alleleReads", samples)
  depth <- matrix(0, nrow(calls), ncol(calls))
  balance <- matrix(NA_real_, nrow(calls), ncol(calls))
  heterozygous <- called <- matrix(FALSE, nrow(calls), ncol(calls))
  min_af <- max_af <- rep(NA_real_, nrow(calls))
  frequencies <- rep(NA_character_, nrow(calls))

  for (i in seq_len(nrow(calls))) {
    alleles <- if (!is.null(locusTable)) strsplit(loci$alleles[i], ",", fixed = TRUE)[[1]]
    locus <- loci$Locus_ID[i]
    tokens <- gt_call_tokens(calls[i, ], locus, samples, alleles, loci$ploidy[i])
    counts <- gt_parse_counts(reads[i, ], locus, samples, if (!is.null(alleles)) length(alleles))
    depth[i, ] <- vapply(counts, sum, numeric(1))
    called[i, ] <- lengths(tokens) > 0
    heterozygous[i, ] <- vapply(tokens, function(x) length(unique(x)) > 1L, logical(1))
    if (!is.null(alleles) && any(called[i, ])) {
      dosage <- tabulate(match(unlist(tokens, use.names = FALSE), alleles), nbins = length(alleles))
      freq <- dosage / sum(dosage)
      min_af[i] <- min(freq)
      max_af[i] <- max(freq)
      frequencies[i] <- paste(round(freq, 2), collapse = ",")
    }
    for (j in which(heterozygous[i, ] & lengths(tokens) == 2L)) {
      if (is.null(alleles) && length(counts[[j]]) != 2L) next
      selected <- if (is.null(alleles)) counts[[j]] else counts[[j]][match(tokens[[j]], alleles)]
      total <- sum(selected)
      if (total > 0) {
        balance[i, j] <- min(1, 2 * pbinom(min(selected), total, 0.5))
      }
    }
  }

  locus <- data.frame(
    Locus_ID = loci$Locus_ID,
    AvgReadDepth = gt_ratio(rowSums(depth), rowSums(depth > 0)),
    GenotypeRate = gt_ratio(rowSums(called), ncol(calls)),
    minAF = min_af, majAF = max_af, alleles = if (is.null(locusTable)) rep(NA_character_, nrow(loci)) else loci$alleles,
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

summarizeGTscore <- function(alleleReads, locusTable, genotypes) {
  gt_qc(genotypes, alleleReads, locusTable)$locus
}

sampleGenoRate <- function(genotypes) {
  genotypes <- gt_grid(genotypes, "genotypes")
  data.frame(sample = colnames(genotypes), GenotypeRate = gt_ratio(colSums(gt_called(genotypes)), nrow(genotypes)))
}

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

gt_plot_inputs <- function(locusTable, alleleReads, genotypes, diploid_only) {
  loci <- gt_loci(locusTable)
  genotypes <- gt_align_grid(genotypes, loci, "genotypes")
  samples <- colnames(genotypes)
  reads <- gt_align_grid(alleleReads, loci, "alleleReads", samples)
  biallelic <- lengths(strsplit(loci$alleles, ",", fixed = TRUE)) == 2L
  if (diploid_only) biallelic <- biallelic & loci$ploidy == 2L
  loci <- loci[biallelic, ]
  reads <- reads[biallelic, , drop = FALSE]
  first <- second <- matrix(0, nrow(reads), ncol(reads), dimnames = dimnames(reads))
  for (i in seq_len(nrow(reads))) {
    counts <- gt_parse_counts(reads[i, ], loci$Locus_ID[i], samples, 2L)
    first[i, ] <- vapply(counts, `[[`, numeric(1), 1L)
    second[i, ] <- vapply(counts, `[[`, numeric(1), 2L)
  }
  list(first = first, second = second, calls = genotypes[biallelic, , drop = FALSE])
}

gt_genotype_plot <- function(first, second, calls, type, title, by_sample) {
  calls[!gt_called(calls)] <- "no-call"
  d <- data.frame(first, second, ratio = gt_ratio(first, first + second), calls)
  d$state <- vapply(strsplit(d$calls, ",", fixed = TRUE), function(tokens) {
    if (identical(tokens, "no-call")) "no-call"
    else if (length(unique(tokens)) > 1L) "heterozygous" else "homozygous"
  }, character(1))
  caption <- if (!by_sample) {
    paste("Mean depth", round(mean(first + second), 2), "· Genotype rate", round(mean(calls != "no-call"), 2))
  }
  plot <- ggplot(d) + theme_bw() + labs(title = title, subtitle = caption)
  if (type == "ratio") {
    layer <- if (by_sample) {
      geom_histogram(aes(x = ratio), binwidth = 0.01, na.rm = TRUE)
    } else {
      geom_histogram(aes(x = ratio, fill = calls), binwidth = 0.01, alpha = 0.5, na.rm = TRUE)
    }
    if (!by_sample) plot <- plot + labs(fill = "Genotype")
    plot + layer + xlim(-0.01, 1.01) + labs(x = "Allele ratio", y = "Frequency")
  } else {
    layer <- if (by_sample) geom_point(aes(first, second, color = state)) else {
      geom_point(aes(first, second, color = calls))
    }
    plot + layer + coord_fixed() + labs(x = "Allele 1 reads", y = "Allele 2 reads", color = "Genotype")
  }
}

gt_genotype_plots <- function(locusTable, alleleReads, genotypes, type, savePlot, saveDir, by_sample) {
  type <- match.arg(type, c("ratio", "scatter"))
  savePlot <- match.arg(savePlot, c("N", "Y"))
  input <- gt_plot_inputs(locusTable, alleleReads, genotypes, by_sample)
  if (!length(input$calls)) return(invisible(NULL))
  ids <- if (by_sample) colnames(input$calls) else rownames(input$calls)
  if (savePlot == "Y") {
    files <- file.path(gt_output_dir(saveDir), paste0(gt_safe_names(ids), "_", type, ".jpg"))
  }
  for (i in seq_along(ids)) {
    select <- function(x) if (by_sample) x[, i] else x[i, ]
    plot <- gt_genotype_plot(select(input$first), select(input$second), select(input$calls),
                             type, ids[i], by_sample)
    if (savePlot == "Y") {
      ggsave(files[i], plot, width = 6, height = 6, dpi = 100)
    } else {
      print(plot)
    }
  }
  invisible(NULL)
}

plotGenotypes <- function(locusTable, alleleReads, genotypes, type = "ratio", savePlot = "N", saveDir = "") {
  gt_genotype_plots(locusTable, alleleReads, genotypes, type, savePlot, saveDir, FALSE)
}

plotGenotypes_sample <- function(locusTable, alleleReads, genotypes, type = "ratio", savePlot = "N", saveDir = "") {
  gt_genotype_plots(locusTable, alleleReads, genotypes, type, savePlot, saveDir, TRUE)
}

summarizeMismatches <- function(mismatchData, saveDir) {
  gt_required_columns(mismatchData, c("Locus", "RefSeq", "Mismatches"), "mismatchData")
  out <- gt_output_dir(saveDir)
  ids <- gt_safe_names(mismatchData$Locus)
  for (i in seq_len(nrow(mismatchData))) {
    locus <- mismatchData$Locus[i]
    bases <- strsplit(mismatchData$RefSeq[i], "", fixed = TRUE)[[1]]
    counts <- gt_parse_counts(mismatchData$Mismatches[i], locus, "mismatch summary", length(bases))[[1]]
    data <- data.frame(position = seq_along(bases), mismatches = counts, base = bases)
    plot <- ggplot(data, aes(position, mismatches)) + geom_point() + geom_line() +
      geom_text(aes(y = -max(counts)/30, label = base), family = "mono") +
      labs(title = locus, x = "Position", y = "Mismatches") + theme_bw()
    ggsave(file.path(out, paste0(ids[i], ".jpg")), plot, width = 8, height = 6, dpi = 120)
  }
  invisible(NULL)
}

gt_required_columns <- function(value, columns, label) {
  if (!is.data.frame(value) || anyDuplicated(names(value)) || !all(columns %in% names(value))) {
    stop(label, " requires columns: ", paste(columns, collapse = ", "), call. = FALSE)
  }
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
                             xlsx = TRUE, formatter = "formatMSAalignments.pl") {
  type <- match.arg(type, c("primerProbe", "primer"))
  probe_cols <- c("Locus", "Probe1", "Probe2", if (type == "primerProbe") "SNPpos")
  gt_required_columns(primerProbes, probe_cols, "primerProbes")
  gt_required_columns(matchedReads, c("Locus", "Sequence", "Count"), "matchedReads")
  if (!is.null(referenceSeqs)) {
    gt_required_columns(referenceSeqs, c("Locus", "refSeq"), "referenceSeqs")
    gt_check_ids(referenceSeqs$Locus, nrow(referenceSeqs), "reference IDs")
  }
  if (!is.numeric(minReads) || length(minReads) != 1L || !is.finite(minReads) || minReads < 1 ||
      !is.numeric(maxAlignedSeqs) || length(maxAlignedSeqs) != 1L || !is.finite(maxAlignedSeqs) ||
      maxAlignedSeqs < 1 || maxAlignedSeqs != floor(maxAlignedSeqs)) {
    stop("minReads must be positive and maxAlignedSeqs must be a positive integer", call. = FALSE)
  }
  if (!is.numeric(matchedReads$Count) || any(!is.finite(matchedReads$Count) | matchedReads$Count < 0)) {
    stop("matchedReads must have nonnegative numeric counts", call. = FALSE)
  }
  if (!requireNamespace("msa", quietly = TRUE) || !requireNamespace("Biostrings", quietly = TRUE)) {
    stop("Multiple sequence alignment requires the Bioconductor packages msa and Biostrings", call. = FALSE)
  }
  if (xlsx && !file.exists(formatter)) stop("Cannot find workbook formatter ", formatter, call. = FALSE)
  out <- gt_output_dir(saveDir)
  ids <- if (type == "primerProbe") paste(primerProbes$Locus, primerProbes$SNPpos, sep = "_") else primerProbes$Locus
  unique_ids <- unique(ids)
  safe <- gt_safe_names(unique_ids)
  for (i in seq_along(unique_ids)) {
    id <- unique_ids[i]
    rows <- which(ids == id)
    reads <- matchedReads[which(matchedReads$Locus == id), , drop = FALSE]
    if (!nrow(reads)) next
    reads$Sequence <- toupper(reads$Sequence)
    reads <- aggregate(Count ~ Sequence, data = reads, FUN = sum)
    reads <- reads[reads$Count >= minReads, , drop = FALSE]
    reads <- head(reads[order(-reads$Count, reads$Sequence), , drop = FALSE], maxAlignedSeqs)
    if (!nrow(reads)) next
    ref <- toupper(referenceSeqs$refSeq[which(referenceSeqs$Locus == primerProbes$Locus[rows[1]])])
    probes <- as.vector(rbind(primerProbes$Probe1[rows], primerProbes$Probe2[rows]))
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

summarizeSamples <- function(genotypes, alleleReads, locusTable = NULL) {
  gt_qc(genotypes, alleleReads, locusTable)$sample
}

################################################################################################
#
#                SEX GENOTYPING USING SEX-SPECIFIC LOCUS AND AUTOSOMAL CONTROL LOCUS
#
################################################################################################

genotypeSex<-function(locusReads,sexLocus,controlLocus,p_thresh=0.05,epsilon=0.01,plotGenotypes="N",saveDir=NULL){
  #save locus name as concatenated sexLocus and controlLocus
  sexLocus_genoID<-paste(sexLocus,controlLocus,sep="_")
  #make locus table
  sexLocusTable<-data.frame(Locus_ID=sexLocus_genoID,ploidy=2,alleles="X,Y")
  reads <- gt_grid(locusReads, "locusReads")
  gt_check_ids(c(sexLocus, controlLocus), 2L, "sex and control locus IDs")
  targets <- c(sexLocus, controlLocus)
  missing <- setdiff(targets, rownames(reads))
  if (length(missing)) stop("Missing target locus: ", paste(missing, collapse = ", "), call. = FALSE)
  depth <- lapply(targets, function(locus) {
    vapply(gt_parse_counts(reads[locus, ], locus, colnames(reads)), sum, numeric(1))
  })
  sexLocus_alleleReads <- matrix(paste(depth[[1]], depth[[2]], sep = ","), nrow = 1,
                                dimnames = list(sexLocus_genoID, colnames(reads)))
  #genotype with polygen
  sexLocus_genotypes<-polyGen(sexLocusTable,sexLocus_alleleReads,p_thresh,epsilon)
  
  combinedData <- data.frame(samples = colnames(reads), alleleReads_1 = depth[[1]],
                             alleleReads_2 = depth[[2]], genotypes = unname(sexLocus_genotypes[1, ]),
                             row.names = colnames(reads), stringsAsFactors = FALSE)

  #plot genotypes
  if(plotGenotypes=="Y"){
   plotGenotypes(sexLocusTable, sexLocus_alleleReads, sexLocus_genotypes, type='scatter', savePlot="Y", saveDir=saveDir)
  }
  #return results
  #return(t(sexLocus_genotypes))
  return(combinedData)
}


# Read correction truncates fractional counts toward zero, matching the Campbell calculation.
gt_correct_locus <- function(values, alleles, factors, locus, samples) {
  factors <- suppressWarnings(as.numeric(strsplit(as.character(factors), ",", fixed = TRUE)[[1]]))
  if (length(factors) != 2L || any(!is.finite(factors))) {
    stop("Expected two numeric correction factors at locus ", locus, call. = FALSE)
  }
  if (length(alleles) != 2L) stop("Read correction requires two alleles at locus ", locus, call. = FALSE)
  counts <- gt_parse_counts(values, locus, samples, 2L)
  counts <- matrix(unlist(counts, use.names = FALSE), nrow = 2L)
  adjusted <- trunc(counts - outer(factors, colSums(counts) / 4))
  if (any(!is.finite(adjusted))) stop("Read correction overflow at locus ", locus, call. = FALSE)
  adjusted[adjusted <= 0] <- 0
  adjusted
}

gt_apply_correction <- function(locusTable, readCounts, process) {
  loci <- gt_loci(locusTable)
  reads <- gt_align_grid(readCounts, loci, "readCounts")
  if (!"correctionFactors" %in% names(loci)) stop("locusTable must include correctionFactors", call. = FALSE)
  result <- matrix(character(), nrow(reads), ncol(reads), dimnames = dimnames(reads))
  if (!length(reads)) return(result)

  for (i in seq_len(nrow(loci))) {
    alleles <- strsplit(loci$alleles[i], ",", fixed = TRUE)[[1]]
    counts <- gt_correct_locus(reads[i, ], alleles, loci$correctionFactors[i], loci$Locus_ID[i], colnames(reads))
    result[i, ] <- process(counts, alleles)
  }
  result
}

gt_format_counts <- function(counts, alleles) {
  sprintf("%.0f,%.0f", counts[1, ], counts[2, ])
}

gt_campbell_calls <- function(counts, alleles) {
  ratio <- ifelse(counts[1, ] == 0, 0.1, counts[1, ]) / ifelse(counts[2, ] == 0, 0.1, counts[2, ])
  calls <- rep("00", length(ratio))
  enough <- colSums(counts) >= 10
  calls[enough & ratio >= 10] <- paste(alleles[1], alleles[1], sep = ",")
  calls[enough & ratio <= 0.1] <- paste(alleles[2], alleles[2], sep = ",")
  calls[enough & ratio > 0.5 & ratio <= 2] <- paste(alleles, collapse = ",")
  calls
}

correctReads <- function(locusTable, readCounts) {
  gt_apply_correction(locusTable, readCounts, gt_format_counts)
}

campbellStyle <- function(locusTable, readCounts) {
  gt_apply_correction(locusTable, readCounts, gt_campbell_calls)
}

gt_correct_row <- function(readData, process) {
  alleles <- strsplit(readData[[3]], ",", fixed = TRUE)[[1]]
  values <- readData[-seq_len(4)]
  samples <- if (is.null(names(values))) as.character(seq_along(values)) else names(values)
  counts <- gt_correct_locus(values, alleles, readData[[4]], readData[[1]], samples)
  process(counts, alleles)
}

readCorrection <- function(readData) gt_correct_row(readData, gt_format_counts)

campbellType <- function(readData) gt_correct_row(readData, gt_campbell_calls)

IDduplicateSamples <- function(genotypes, MAF = NULL, minMatch = NULL, minCommon = NULL,
                               filename = NULL, blockSize = 128L) {
  genotypes <- gt_grid(genotypes, "genotypes")
  for (name in c("MAF", "minMatch", "minCommon")) {
    value <- get(name)
    if (!is.null(value)) gt_validate_probability(value, name)
  }
  if (!is.numeric(blockSize) || length(blockSize) != 1L || !is.finite(blockSize) ||
      blockSize < 1 || blockSize != floor(blockSize)) {
    stop("blockSize must be a positive integer", call. = FALSE)
  }

  levels <- unique(genotypes[gt_called(genotypes)])
  tokens <- strsplit(levels, "[,/]")
  canonical <- vapply(tokens, function(alleles) paste(sort(alleles), collapse = ","), character(1))
  index <- match(genotypes, levels)
  codes <- matrix(match(canonical, unique(canonical))[index], nrow(genotypes), ncol(genotypes),
                  dimnames = dimnames(genotypes))
  if (!is.null(MAF)) {
    keep <- vapply(seq_len(nrow(genotypes)), function(i) {
      called <- index[i + nrow(genotypes) * (seq_len(ncol(genotypes)) - 1L)]
      frequency <- table(unlist(tokens[called[!is.na(called)]], use.names = FALSE))
      minor <- if (length(frequency) > 1) min(frequency) / sum(frequency) else 0
      length(frequency) > 0 && minor >= MAF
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
      for (start in seq.int(i + 1L, n_samples, by = blockSize)) {
        j <- seq.int(start, min(n_samples, start + blockSize - 1))
        common <- colSums(called[, j, drop = FALSE] & called[, i])
        matched <- colSums(codes[, j, drop = FALSE] == codes[, i], na.rm = TRUE)
        match_rate <- gt_ratio(matched, common)
        common_rate <- gt_ratio(common, n_loci)
        keep <- rep(TRUE, length(j))
        if (!is.null(minMatch)) keep <- keep & !is.na(match_rate) & match_rate >= minMatch
        if (!is.null(minCommon)) keep <- keep & !is.na(common_rate) & common_rate >= minCommon
        if (any(keep)) {
          emit(data.frame(Sample1 = samples[i], Sample2 = samples[j][keep],
                          matchedGenotypes = matched[keep], commonGenotypes = common[keep],
                          proportionMatch = match_rate[keep], proportionCommon = common_rate[keep],
                          totalLoci = n_loci, row.names = NULL, stringsAsFactors = FALSE))
        }
      }
    }
  }
  if (!is.null(filename)) {
    return(gt_write_output(filename, function(path) {
      handle <- file(path, open = "wt")
      on.exit(close(handle))
      write.table(empty, handle, sep = "\t", quote = FALSE, row.names = FALSE)
      scan_pairs(function(rows) {
        write.table(rows, handle, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
      })
    }))
  }
  chunks <- list(empty)
  scan_pairs(function(rows) chunks[[length(chunks) + 1L]] <<- rows)
  do.call(rbind, chunks)
}
