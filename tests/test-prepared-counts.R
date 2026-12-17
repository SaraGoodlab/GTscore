source("GTscore.R")
source("tests/helpers.R")

loci <- data.frame(Locus_ID = c("L.X1_target", "L2", "L3"), ploidy = c(2, 2, 4),
                   alleles = c("AA,AAC,T", "C,G", "A,T"),
                   correctionFactors = c("0,0", "1,0", "0,0.5"))
reads <- matrix(c("55,45,0", "30,30", "80,0",
                  ".", "0,60", "25,75",
                  "0,0,100", NA, "0,0"), nrow = 3,
                dimnames = list(loci$Locus_ID, c("S-a.1", "002", "s three")))
biallelic <- 2:3
calls <- polyGen(loci, reads)
qc <- summarizeQC(calls, reads, loci)
permuted_qc <- summarizeQC(calls[, 3:1], reads, loci)
sample_qc_without_loci <- summarizeSamples(calls, reads)
per_locus_plots <- gt_plot_inputs(loci, reads, calls, FALSE)
per_sample_plots <- gt_plot_inputs(loci, reads, calls, TRUE)
sex <- genotypeSex(reads, "L.X1_target", "L2")
corrected <- correctReads(loci[biallelic, ], reads[biallelic, ])
corrected_calls <- polyGen(loci[biallelic, ], corrected)
campbell <- campbellStyle(loci[biallelic, ], reads[biallelic, ])

reordered <- reads[3:1, , drop = FALSE]
parse <- gt_parse_counts
parsed_loci <- character()
gt_parse_counts <- function(values, locus, samples, n_alleles = NULL) {
  parsed_loci <<- c(parsed_loci, locus)
  parse(values, locus, samples, n_alleles)
}
prepared <- prepareAlleleCounts(loci, reordered)
stopifnot(identical(parsed_loci, loci$Locus_ID))
prepared_biallelic <- prepareAlleleCounts(loci[biallelic, ], reads[biallelic, ])
empty <- prepareAlleleCounts(loci[1, ], reads[1, integer(), drop = FALSE])

gt_parse_counts <- function(...) stop("Count text was parsed again")
stopifnot(identical(polyGen(loci, prepared), calls))
stopifnot(identical(polyGen(loci[3:1, ], prepared), calls[3:1, , drop = FALSE]))
stopifnot(identical(summarizeQC(calls, prepared, loci), qc))
stopifnot(identical(summarizeQC(calls[, 3:1], prepared, loci), permuted_qc))
stopifnot(identical(summarizeSamples(calls, prepared), sample_qc_without_loci))
stopifnot(identical(gt_plot_inputs(loci, prepared, calls, FALSE), per_locus_plots))
stopifnot(identical(gt_plot_inputs(loci, prepared, calls, TRUE), per_sample_plots))
permuted_plots <- lapply(per_locus_plots, function(x) x[, 3:1, drop = FALSE])
stopifnot(identical(gt_plot_inputs(loci, prepared, calls[, 3:1], FALSE), permuted_plots))
stopifnot(identical(genotypeSex(prepared, "L.X1_target", "L2"), sex))
stopifnot(identical(dim(polyGen(loci[1, ], empty)), c(1L, 0L)))

adjusted <- gt_correct_counts(loci[biallelic, ], prepared_biallelic)
stopifnot(identical(gt_correction_table(adjusted), corrected))
stopifnot(identical(polyGen(loci[biallelic, ], adjusted), corrected_calls))
stopifnot(identical(correctReads(loci[biallelic, ], prepared_biallelic), corrected))
stopifnot(identical(campbellStyle(loci[biallelic, ], prepared_biallelic), campbell))

relabelled <- gt_loci(loci)
relabelled$alleles[1] <- "AAC,AA,T"
expect_error(polyGen(relabelled, prepared), "Prepared allele order differs at locus L.X1_target", fixed = TRUE)
empty_cache <- structure(data.frame(), class = c("gt_loci", "data.frame"))
expect_error(gt_loci(empty_cache), "locusTable requires columns", fixed = TRUE)
bad_loci <- gt_loci(loci)
bad_loci$ploidy[1] <- 0
expect_error(gt_loci(bad_loci), "Invalid ploidy at locus L.X1_target", fixed = TRUE)
bad_loci <- gt_loci(loci)
bad_loci$Locus_ID[1] <- bad_loci$Locus_ID[2]
expect_error(gt_loci(bad_loci), "Duplicate locusTable locus IDs", fixed = TRUE)
gt_parse_counts <- parse
invalid <- reads
invalid["L2", "002"] <- "60"
expect_error(prepareAlleleCounts(loci, invalid), "locus L2, sample 002", fixed = TRUE)

inferred <- gt_prepare_counts(data.frame(Locus_ID = loci$Locus_ID), reads, "alleleReads")
stopifnot(identical(dim(inferred$values[[1]]), c(3L, 3L)),
          identical(inferred$values[[1]][, 2], c(0, 0, 0)),
          identical(inferred$values[[2]][, 3], c(0, 0)))
expect_error(summarizeSamples(calls, invalid), "Expected 2 nonnegative integer counts at locus L2, sample 002",
             fixed = TRUE)
