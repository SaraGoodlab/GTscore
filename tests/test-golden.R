source("GTscore_pipeline.R")

check_golden_outputs <- function() {
  collation <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", collation))
  Sys.setlocale("LC_COLLATE", "C")
  out <- tempfile("gtscore-golden-")
  on.exit(unlink(out, recursive = TRUE), add = TRUE)
  gt_pipeline(c("--locus-table", "example/LocusTable_singleSNPs.txt",
                "--allele-reads", "example/AlleleReads_singleSNPs.txt",
                "--out-dir", out, "--genepop", "--rubias"), getwd())
  snapshot <- read.delim("tests/golden-singleSNPs.tsv", colClasses = "character")
  actual <- unname(tools::md5sum(file.path(out, snapshot$file)))
  different <- is.na(actual) | actual != snapshot$md5
  if (any(different)) stop("Outputs differ from snapshots: ", paste(snapshot$file[different], collapse = ", "))
}

check_golden_outputs()
