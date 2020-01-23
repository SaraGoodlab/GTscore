source("GTscore.R")

expect_error <- function(expr, pattern) {
  error <- tryCatch({ force(expr); NULL }, error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}

loci <- data.frame(Locus_ID = c("L1", "L2"), ploidy = c(2, 2), alleles = c("A,C", "G,T"))
reads <- matrix(c("100,0", "0,100", "0,100", "100,0"), nrow = 2,
                dimnames = list(loci$Locus_ID, c("S.1", "S-2")))
expected <- matrix(c("A,A", "T,T", "C,C", "G,G"), nrow = 2, dimnames = dimnames(reads))
stopifnot(identical(polyGen(loci, reads), expected))
stopifnot(identical(polyGen(loci[c("alleles", "Locus_ID", "ploidy")], reads[2:1, ]), expected))
stopifnot(identical(polyGen(loci[2:1, ], reads), expected[2:1, , drop = FALSE]))
stopifnot(identical(polyGen(loci, reads[, 1, drop = FALSE]), expected[, 1, drop = FALSE]))
stopifnot(identical(polyGen(loci, reads, epsilon = 0), expected))

invalid <- reads
invalid[1, 1] <- "100"
expect_error(polyGen(loci, invalid), "locus L1, sample S.1")
invalid[1, 1] <- "100,0,"
expect_error(polyGen(loci, invalid), "locus L1, sample S.1")
invalid[1, 1] <- "100,oops"
expect_error(polyGen(loci, invalid), "locus L1, sample S.1")
expect_error(polyGen(loci, reads[1, , drop = FALSE]), "missing: L2")
expect_error(polyGen(loci, reads, p_thresh = NA_real_), "p_thresh")
expect_error(polyGen(loci, reads, epsilon = 1), "epsilon")

haploid <- transform(loci[1, ], ploidy = 1)
stopifnot(identical(unname(polyGen(haploid, reads[1, , drop = FALSE])), matrix(c("A", "C"), 1)))
monomorphic <- transform(loci[1, ], alleles = "A")
one_count <- matrix(c("12", ".", NA), 1, dimnames = list("L1", c("S1", "S2", "S3")))
stopifnot(identical(unname(polyGen(monomorphic, one_count)), matrix(c("A,A", "0", "0"), 1)))

balanced <- replace(reads, 1, "100,100")
stopifnot(polyGen(loci, balanced)["L1", "S.1"] == "A,C")
stopifnot(polyGen(loci, replace(balanced, 1, "0,0"))["L1", "S.1"] == "0")
multiallelic <- transform(haploid, ploidy = 4, alleles = "AA,CA,GA")
multi_reads <- matrix(c("30,10,0", "0,0,100"), 1, dimnames = list("L1", c("S1", "S2")))
stopifnot(identical(unname(polyGen(multiallelic, multi_reads)), matrix(c("AA,AA,AA,CA", "GA,GA,GA,GA"), 1)))

loci$correctionFactors <- c("1,0", "0,0")
corrected <- correctReads(loci[c(4, 1, 3, 2)], reads[2:1, 1, drop = FALSE])
stopifnot(identical(unname(corrected), matrix(c("75,0", "0,100"), 2)))
expect_error(correctReads(loci[1:3], reads), "correctionFactors")

sex_reads <- replace(reads, 1, "0,0")
stopifnot(identical(genotypeSex(sex_reads, "L1", "L2"), genotypeSex(sex_reads[2:1, ], "L1", "L2")))
expect_error(genotypeSex(reads, "L1", "absent"), "Missing target locus: absent")
