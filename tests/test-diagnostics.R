source("GTscore.R")

out <- tempfile(pattern = "outputs with spaces ")
loci <- data.frame(Locus_ID = "L.X1_target", ploidy = 2, alleles = "A,C")
counts <- matrix("23,15", 1, dimnames = list(loci$Locus_ID, "sample.1"))
calls <- polyGen(loci, counts)
plotGenotypes(loci, counts, calls, "scatter", "Y", out)
plotGenotypes_sample(loci, counts, calls, "ratio", "Y", out)
summarizeMismatches(data.frame(Locus = "L1", RefSeq = "AAA", Mismatches = "0,7,0"), out)
stopifnot(all(file.exists(file.path(out, c("L.X1_target_scatter.jpg", "sample.1_ratio.jpg", "L1.jpg")))))

if (requireNamespace("Biostrings", quietly = TRUE)) {
  stopifnot(gt_probe_template("A[AG]T?C+G{2}") == "ARTCG")
}
if (identical(Sys.getenv("GTSCORE_TEST_MSA"), "1")) {
  probes <- data.frame(Locus = "L1", SNPpos = 1L, Probe1 = "ATAAAC", Probe2 = "ATACAC")
  matched <- data.frame(Locus = "L1_1", Sequence = c("ATAAACCCGG", "ATACACCCGG"), Count = c(12, 10))
  alignMatchedSeqs(primerProbes = probes, matchedReads = matched, saveDir = out)
  stopifnot(all(file.exists(file.path(out, paste0("L1_1.", c("fasta", "txt", "xlsx"))))))
}
unlink(out, recursive = TRUE)
