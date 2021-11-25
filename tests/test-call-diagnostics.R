source("GTscore.R")

loci <- data.frame(Locus_ID = c("bi", "tri", "mono"), ploidy = 2,
                   alleles = c("A,C", "A,C,G", "T"))
samples <- c("002", "low", "empty")
reads <- matrix(c("20,20", "20,20,0", "10", "1,0", "20,20,20", "1",
                  "0,0", "0,0,0", "0"), nrow = 3,
                dimnames = list(loci$Locus_ID, samples))
counts <- prepareAlleleCounts(loci, reads)
path <- tempfile()
plain <- polyGen(loci, counts)
reported <- polyGen(loci, counts, diagnostics_file = path)
stopifnot(identical(reported, plain))
diagnostics <- read.delim(path, colClasses = c("character", "character", "numeric", "character",
                                               "numeric", "numeric", "character"))
stopifnot(identical(diagnostics$Locus_ID, rep(loci$Locus_ID, each = length(samples))),
          identical(diagnostics$Sample, rep(samples, length(loci$Locus_ID))),
          identical(diagnostics$Genotype, c(t(plain))),
          identical(diagnostics$ReadDepth, c(40, 1, 0, 40, 60, 0, 10, 1, 0)))
stopifnot(is.na(diagnostics$NoCallReason[1]),
          diagnostics$NoCallReason[2] == "insufficient_likelihood_gap",
          diagnostics$NoCallReason[3] == "zero_depth",
          diagnostics$LogLikelihoodGap[1] > 0,
          is.na(diagnostics$LogLikelihoodGap[3]),
          all(is.na(diagnostics$LogLikelihoodGap[7:9])),
          all(is.na(diagnostics$LikelihoodPValue[7:9])))
stopifnot(isTRUE(all.equal(
  diagnostics$LikelihoodPValue[1:2], pchisq(2 * diagnostics$LogLikelihoodGap[1:2], 1, lower.tail = FALSE)
)))

invisible(polyGen(loci, counts, epsilon = 0, diagnostics_file = path))
zero_error <- read.delim(path)
stopifnot(zero_error$NoCallReason[5] == "no_finite_likelihood",
          is.na(zero_error$LogLikelihoodGap[5]),
          is.infinite(zero_error$LogLikelihoodGap[4]), zero_error$LikelihoodPValue[4] == 0)

invisible(polyGen(loci, counts, epsilon = 0.75, diagnostics_file = path))
tied <- read.delim(path)
stopifnot(tied$NoCallReason[1] == "likelihood_tie", tied$LogLikelihoodGap[1] == 0,
          tied$LikelihoodPValue[1] == 1, is.na(tied$NoCallReason[7]))
empty_calls <- polyGen(loci, reads[, integer(), drop = FALSE], diagnostics_file = path)
stopifnot(identical(dim(empty_calls), c(3L, 0L)), length(readLines(path)) == 1L)
unlink(path)
