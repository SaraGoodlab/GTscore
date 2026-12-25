# The report is written in mode order so the pipeline can release each count table after use.
gt_report_escape <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- "—"
  value <- gsub("&", "&amp;", value, fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  value <- gsub('"', "&quot;", value, fixed = TRUE)
  gsub("'", "&#39;", value, fixed = TRUE)
}

# Keep the original numbers for sorting even when the displayed values round to a tie.
gt_report_pct <- function(value) {
  result <- rep(NA_character_, length(value))
  finite <- is.finite(value)
  result[finite] <- sprintf("%.1f%%", 100 * value[finite])
  structure(result, sort_value = value)
}

gt_report_number <- function(value, digits = 0L) {
  result <- rep(NA_character_, length(value))
  finite <- is.finite(value)
  result[finite] <- formatC(value[finite], format = "f", digits = digits, big.mark = ",")
  structure(result, sort_value = value)
}

gt_report_total <- function(values) {
  if (all(is.na(values))) NA_real_ else sum(values, na.rm = TRUE)
}

gt_report_stat <- function(label, value) {
  paste0("<div><dt>", gt_report_escape(label), "</dt><dd>", gt_report_escape(value), "</dd></div>")
}

gt_report_modes <- c(singleSNPs = "Single SNPs", haplotypes = "Haplotypes")

gt_report_start <- function(handle, stylesheet, modes, options) {
  links <- paste0('<a href="#', modes, '">', gt_report_modes[modes], '</a>')
  writeLines(c(
    '<!doctype html>', '<html lang="en">', '<head>', '<meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1">',
    '<title>GTscore QC report</title>', '<style>', readLines(stylesheet, warn = FALSE), '</style>',
    '</head>', '<body>', '<a class="skip-link" href="#report-main">Skip to report</a>',
    '<header class="page-header"><div class="page-width">',
    '<h1>GTscore <span>Quality control report</span></h1>',
    '<nav aria-label="Report sections">', '<a href="#read-assignment">Read assignment</a>', links, '</nav>',
    '</div></header>', '<main class="page-width" id="report-main">',
    '<section class="run-info" aria-label="Run settings">',
    paste0('<span>Likelihood cutoff <strong>', gt_report_escape(options$p_thresh), '</strong></span>'),
    paste0('<span>Error rate <strong>', gt_report_escape(options$epsilon), '</strong></span>'),
    '<div class="downloads"><a href="run.tsv">Run settings TSV</a>', '<a href="inputs.tsv">Input checksums</a></div>',
    '</section>'
  ), handle)
}

gt_report_finish <- function(handle, javascript) {
  writeLines(c('</main>', '<script>', readLines(javascript, warn = FALSE), '</script>', '</body></html>'), handle)
}

gt_report_table <- function(handle, values, label, actions = NULL, call_rate = NULL, imbalance = NULL) {
  if (!nrow(values)) {
    writeLines("<p>No rows to display.</p>", handle)
    return(invisible(NULL))
  }

  headings <- paste0('<th scope="col" data-sort>', gt_report_escape(names(values)), '</th>')
  cells <- lapply(values, function(column) {
    number <- attr(column, "sort_value")
    key <- if (is.null(number)) "" else {
      paste0(' data-value="', ifelse(is.finite(number), sprintf("%.17g", number), ""), '"')
    }
    paste0('<td', key, '>', gt_report_escape(column), '</td>')
  })
  cells[[1]] <- paste0('<th scope="row">', gt_report_escape(values[[1]]), '</th>')
  if (!is.null(actions)) {
    headings <- c(headings, '<th scope="col">Scatterplot</th>')
    cells <- c(cells, list(paste0("<td>", actions, "</td>")))
  }
  attributes <- if (!is.null(call_rate)) {
    as_data <- function(value) ifelse(is.finite(value), sprintf("%.12g", 100 * value), "")
    paste0(' data-call-rate="', as_data(call_rate), '" data-imbalance="', as_data(imbalance), '"')
  } else ""
  rows <- paste0("<tr", attributes, ">", do.call(paste0, unname(cells)), "</tr>")
  writeLines(c(paste0('<div class="table-scroll" tabindex="0" role="region" aria-label="',
                      gt_report_escape(label), '">'),
               '<table>', paste0('<thead><tr>', paste0(headings, collapse = ""), '</tr></thead>'),
               '<tbody>', rows, '</tbody></table></div>'), handle)
}

gt_read_summary_validate <- function(summary) {
  required <- c("Sample", "Total Reads", "Off-target Reads", "Primer Only Reads", "Primer Probe Reads")
  gt_required_columns(summary, required, "Read summary")
  gt_check_ids(summary$Sample, nrow(summary), "read summary sample IDs")
  columns <- c(required[-1L], intersect("Ambiguous Reads", names(summary)))
  for (column in columns) {
    original <- summary[[column]]
    count <- suppressWarnings(as.numeric(original))
    if (any(!is.na(original) & (!is.finite(count) | count < 0 | count != floor(count)))) {
      stop("Read summary has an invalid count in ", column, call. = FALSE)
    }
    summary[[column]] <- count
  }
  summary
}

gt_report_read_assignment <- function(handle, summary, samples) {
  writeLines('<section id="read-assignment"><div class="section-heading"><h2>Read assignment</h2>', handle)
  if (is.null(summary)) {
    writeLines(c("</div><p>Read assignment is available for FASTQ runs and count-table runs with a read summary.</p>",
                 "</section>"), handle)
    return(invisible(NULL))
  }
  rows <- match(samples, summary$Sample)
  data <- summary[rows, , drop = FALSE]
  total <- data[["Total Reads"]]
  off_target <- data[["Off-target Reads"]]
  primer_only <- data[["Primer Only Reads"]]
  probe <- data[["Primer Probe Reads"]]
  ambiguous <- data[["Ambiguous Reads"]]
  categories <- list("Primer and probe" = probe, "Primer only" = primer_only, "Off-target" = off_target)
  if (!is.null(ambiguous)) categories[["Ambiguous"]] <- ambiguous
  reads <- gt_report_total(total)
  counts <- vapply(categories, gt_report_total, numeric(1))
  writeLines(paste0('<span class="read-total">Total reads <strong>', gt_report_escape(gt_report_number(reads)),
                    '</strong></span></div>'), handle)

  # Only show a composition when the categories account for every reported read.
  reported <- !is.na(rows)
  classified <- Reduce(`+`, categories)
  complete <- isTRUE(reads > 0 && all(classified[reported] == total[reported]))
  if (complete) {
    writeLines(c('<div class="read-bar" aria-hidden="true">',
                 sprintf('<span style="flex-grow:%.12g"></span>', counts / reads), '</div>'), handle)
  }
  shares <- if (complete) paste0("<strong>", gt_report_pct(counts / reads), "</strong> ") else ""
  writeLines(c(if (complete) '<ul class="read-key">' else '<ul class="read-key counts-only">',
               paste0('<li>', names(categories), ' ', shares, '<span>', gt_report_escape(gt_report_number(counts)),
                      '</span></li>'), '</ul>'), handle)

  display <- data.frame(Sample = samples, "Total reads" = gt_report_number(total), check.names = FALSE)
  for (name in names(categories)) display[[name]] <- gt_report_number(categories[[name]])
  if (!is.null(ambiguous)) display[["Ambiguous rate"]] <- gt_report_pct(gt_ratio(ambiguous, total))
  gt_report_table(handle, display, "Read assignment by sample")
  if (anyNA(rows)) {
    writeLines("<p>Samples missing from the read summary have dashes in place of counts. Totals exclude these samples.</p>", handle)
  }
  if (is.null(ambiguous)) {
    writeLines("<p>This read summary predates the ambiguous-read count.</p>", handle)
  }
  writeLines('</section>', handle)
}

gt_report_duplicates <- function(min_match, min_common) {
  if (is.null(min_match)) min_match <- 0.8
  if (is.null(min_common)) min_common <- 0.75
  count <- 0
  preview <- NULL
  preview_limit <- 100L
  accept <- function(rows) {
    keep <- !is.na(rows$proportionMatch) & rows$proportionMatch >= min_match &
      !is.na(rows$proportionCommon) & rows$proportionCommon >= min_common
    if (!any(keep)) return(invisible(NULL))
    count <<- count + sum(keep)
    candidates <- rbind(preview, rows[keep, , drop = FALSE])
    rank <- order(-candidates$proportionMatch, -candidates$proportionCommon, candidates$Sample1, candidates$Sample2)
    preview <<- candidates[head(rank, preview_limit), , drop = FALSE]
  }
  result <- function() list(count = count, rows = preview, min_match = min_match, min_common = min_common)
  list(accept = accept, result = result)
}

gt_report_filter_table <- function(handle, heading, display, summaries, actions) {
  writeLines(c('<section data-qc-table>', paste0('<h3>', heading, '</h3>'),
               '<div class="filters" hidden>',
               '<label>Find an ID <input type="search" data-qc-search></label>',
               '<label>Flag call rate below (%) <input type="number" min="0" max="100" step="any" data-qc-call></label>',
               '<label>Flag imbalance above (%) <input type="number" min="0" max="100" step="any" data-qc-imbalance></label>',
               '<label class="checkbox"><input type="checkbox" data-qc-flagged> Flagged only</label>',
               '<output data-qc-status aria-live="polite"></output>',
               '</div>'), handle)
  gt_report_table(handle, display, heading, actions, summaries$GenotypeRate, summaries$conScore)
  writeLines('</section>', handle)
}

gt_report_plot_actions <- function(ids, available, axis, kind) {
  if (length(available) == 1L) available <- rep(available, length(ids))
  ifelse(available, paste0('<button type="button" hidden data-plot-axis="', axis, '" data-plot-index="', ids,
                           '" aria-controls="', kind, '-plot">Inspect</button>'), "—")
}

gt_report_plot_data <- function(handle, kind, loci, reads, calls, biallelic) {
  if (!any(biallelic) || !ncol(calls)) return(invisible(NULL))
  writeLines(c(paste0('<section class="scatter-panel" id="', kind, '-plot" tabindex="-1" hidden>'),
               '<div class="scatter-heading"><h3 data-plot-title></h3>',
               '<div class="downloads">',
               '<button type="button" data-download="png">Download PNG</button>',
               '<button type="button" data-download="svg">Download SVG</button>',
               '<button type="button" data-plot-close>Close</button></div>',
               '</div><output data-plot-summary aria-live="polite"></output>',
               '<div class="plot-layout"><div data-plot-graph></div>',
               '<div class="plot-info"><ul class="legend" aria-label="Genotype counts"></ul>',
               '<p>Hover or tap a point, or focus the plot and use the arrow keys.</p>',
               '<div data-point-details aria-live="polite"></div>',
               '</div></div></section>',
               '<script type="text/plain" data-plot-counts>'), handle)
  # Keep identifiers out of the script markup and independent of the sortable tables.
  encode <- function(x) utils::URLencode(enc2utf8(x), reserved = TRUE, repeated = TRUE)
  writeLines(paste(encode(colnames(calls)), collapse = "\t"), handle)
  # Each point stores both counts and the dosage of allele 2 (-1 for no call).
  for (i in which(biallelic)) {
    counts <- reads$values[[i]]
    alleles <- gt_locus_alleles(loci)[[i]]
    tokens <- gt_call_tokens(calls[i, ], loci$Locus_ID[i], colnames(calls), alleles, loci$ploidy[i])
    dosage <- vapply(tokens, function(call) if (length(call)) sum(call == alleles[2]) else -1L, integer(1))
    points <- paste(paste(counts[1, ], counts[2, ], dosage, sep = ","), collapse = ";")
    writeLines(paste(i, loci$ploidy[i], encode(loci$Locus_ID[i]), encode(loci$alleles[i]), points,
                     sep = "\t"), handle)
  }
  writeLines('</script>', handle)
}

gt_report_mode <- function(handle, result) {
  kind <- result$kind
  loci <- result$loci
  calls <- result$calls
  qc <- result$summaries
  diagnostics <- result$diagnostics
  duplicate_result <- result$duplicate_result
  label <- gt_report_modes[[kind]]
  writeLines(c(paste0('<section id="', kind, '" data-mode>'),
               paste0('<div class="section-heading"><h2>', label, '</h2>'),
               '<div class="downloads">',
               paste0('<a href="sampleSummary_', kind, '.tsv">Sample summary TSV</a>'),
               paste0('<a href="locusSummary_', kind, '.tsv">Locus summary TSV</a>'),
               if (!is.null(diagnostics)) paste0('<a href="', gt_report_escape(basename(diagnostics)), '">Per-call diagnostics TSV</a>'),
               '</div></div>',
               '<dl class="stats">',
               gt_report_stat("Samples", gt_report_number(ncol(calls))),
               gt_report_stat("Loci", gt_report_number(nrow(calls))),
               gt_report_stat("Overall call rate", gt_report_pct(gt_ratio(sum(qc$sample$Called), length(calls)))),
               gt_report_stat("Balance tests", gt_report_number(sum(qc$sample$BalanceEligible))),
               '</dl>',
               paste0('<p>', if (result$corrected) 'Read depths use corrected allele counts.' else 'Read depths use input allele counts.',
                      ' Imbalance is the percentage of tested diploid heterozygotes that depart from a 1:1 ratio (p ≤ 0.05).</p>')), handle)

  biallelic <- gt_locus_widths(loci) == 2L
  sample <- qc$sample[order(qc$sample$GenotypeRate, qc$sample$sample), , drop = FALSE]
  locus <- qc$locus[order(qc$locus$GenotypeRate, qc$locus$Locus_ID), , drop = FALSE]
  sample_index <- match(sample$sample, colnames(calls))
  locus_index <- match(locus$Locus_ID, loci$Locus_ID)
  sample_data <- data.frame(Sample = sample$sample, "Call rate" = gt_report_pct(sample$GenotypeRate),
                            "Called loci" = gt_report_number(sample$Called),
                            "Heterozygosity among calls" = gt_report_pct(sample$HeterozygosityCalled),
                            "Imbalance" = gt_report_pct(sample$conScore),
                            "Balance tests" = gt_report_number(sample$BalanceEligible), check.names = FALSE)
  locus_data <- data.frame(Locus = locus$Locus_ID, "Call rate" = gt_report_pct(locus$GenotypeRate),
                           "Called samples" = gt_report_number(locus$Called),
                           Alleles = locus$alleles,
                           "Mean nonzero depth" = gt_report_number(locus$AvgReadDepth, 1L),
                           "Minor allele frequency" = gt_report_pct(locus$minAF),
                           "Imbalance" = gt_report_pct(locus$conScore),
                           "Balance tests" = gt_report_number(locus$BalanceEligible), check.names = FALSE)
  gt_report_filter_table(handle, "Samples", sample_data, sample,
                         gt_report_plot_actions(sample_index, any(biallelic & loci$ploidy == 2L), "sample", kind))
  gt_report_filter_table(handle, "Loci", locus_data, locus,
                         gt_report_plot_actions(locus_index, biallelic[locus_index] & ncol(calls) > 0,
                                                "locus", kind))
  gt_report_plot_data(handle, kind, loci, result$reads, calls, biallelic)

  writeLines('<section><h3>Duplicate candidates</h3>', handle)
  if (is.null(duplicate_result)) {
    writeLines('<p>Enable duplicate comparisons with <code>--duplicates</code> to include candidates.</p>', handle)
  } else {
    candidates <- duplicate_result$rows
    result_text <- if (duplicate_result$count == 1L) " pair meets" else " pairs meet"
    writeLines(c(paste0('<p>', gt_report_number(duplicate_result$count), result_text,
                       ' the screening criteria of at least ', gt_report_pct(duplicate_result$min_match),
                       ' match and ', gt_report_pct(duplicate_result$min_common), ' shared loci.</p>'),
                 paste0('<p><a href="duplicatePairs_', kind, '.tsv">Download duplicate comparisons TSV</a></p>')),
               handle)
    if (duplicate_result$count > 0) {
      if (duplicate_result$count > nrow(candidates)) {
        writeLines(paste0('<p>Showing the ', nrow(candidates), ' highest-matching pairs.</p>'), handle)
      }
      pairs <- data.frame("Sample 1" = candidates$Sample1, "Sample 2" = candidates$Sample2,
                          "Match" = gt_report_pct(candidates$proportionMatch),
                          "Shared loci" = gt_report_pct(candidates$proportionCommon),
                          "Matched calls" = gt_report_number(candidates$matchedGenotypes),
                          "Comparable calls" = gt_report_number(candidates$commonGenotypes), check.names = FALSE)
      gt_report_table(handle, pairs, "Duplicate candidates")
    }
  }
  writeLines(c('</section>', '</section>'), handle)
}
