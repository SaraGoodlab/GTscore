source("GTscore.R")
source("tests/helpers.R")

loci <- data.frame(Locus_ID = c("L.X1_target", "L2", "L3"), ploidy = c(2, 2, 4),
                   alleles = c("AA,AAC,T", "C,G", "A,C"))
calls <- matrix(c("AAC,AA", "C,C", "A,A,A,C", "AAC,AAC", "0", "0"), nrow = 3,
                dimnames = list(loci$Locus_ID, c("S1", "S2")))
reads <- matrix(c("40,40,0", "40,0", "30,10", "0,100,0", "0,0", "0,0"), nrow = 3,
                dimnames = dimnames(calls))
qc <- summarizeGTscore(reads[3:1, 2:1], loci, calls)
stopifnot(qc$allFreqs[1] == "0.25,0.75,0", qc$majAF[1] == 0.75,
          qc$BalanceEligible[1] == 1, qc$conScore[1] == 0,
          qc$BalanceEligible[3] == 0, is.na(qc$conScore[3]))
samples <- summarizeSamples(calls, reads, loci)
both <- summarizeQC(genotypes = calls, allele_reads = reads, locus_table = loci)
stopifnot(identical(both$locus, qc), identical(both$sample, samples))
stopifnot(samples$Heterozygosity[1] == 2/3, samples$HeterozygosityCalled[1] == 2/3,
          identical(samples$BalanceEligible, c(1, 0)), is.na(samples$conScore[2]))
stopifnot(summarizeSamples(calls, reads)$BalanceEligible[1] == 0)
one <- summarizeGTscore(reads[1, 1, drop = FALSE], loci[1, ], calls[1, 1, drop = FALSE])
stopifnot(nrow(one) == 1, one$GenotypeRate == 1)

path <- tempfile()
exportGenepop(calls[3:1, ], loci, sampleWhitelist = "S2", locusWhitelist = "L.X1_target", filename = path)
stopifnot(identical(readLines(path), c("Title Line:", "L.X1_target", "Pop", "S2,\t0202")))
exportGenepop(polygen_results = calls, locus_table = loci, locus_whitelist = "L2", filename = path)
stopifnot(identical(tail(readLines(path), 2), c("S1,\t0202", "S2,\t0000")))
expect_error(exportGenepop(calls, loci, exportParalogs = TRUE, filename = path), "haploid and diploid")
stopifnot(identical(tail(readLines(path), 2), c("S1,\t0202", "S2,\t0000")))

meta <- data.frame(indiv = c("S2", "S1", "extra"), collection = c("C2", "C1", "C3"),
                   repunit = NA_character_, sample_type = "mixture")
exportRubias(calls, loci, meta, filename = path)
rubias <- read.delim(path, check.names = FALSE)
stopifnot(identical(names(rubias), c("sample_type", "repunit", "collection", "indiv",
                                   "L.X1_target", "L.X1_target.1", "L2", "L2.1")),
          identical(rubias$indiv, c("S1", "S2")), identical(rubias$collection, c("C1", "C2")),
          is.na(rubias$L2[2]))
expect_error(exportRubias(calls, loci, meta[c(1, 1, 2), ], filename = path), "Duplicate metadata sample IDs")

long_locus <- data.frame(Locus_ID = "long", ploidy = 2, alleles = paste0("H", 1:100, collapse = ","))
long_calls <- matrix("H100,H1", 1, dimnames = list("long", "sample"))
exportGenepop(long_calls, long_locus, filename = path)
stopifnot(tail(readLines(path), 1) == "sample,\t100001")
unlink(path)
