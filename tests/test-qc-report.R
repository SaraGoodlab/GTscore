source("GTscore.R")
source("GTscore_report.R")

samples <- sprintf("S%02d", seq_len(16))
calls <- matrix("A,A", 2, length(samples), dimnames = list(c("L1", "L2"), samples))
preview <- gt_report_duplicates(NULL, NULL)
file <- tempfile()
IDduplicateSamples(calls, filename = file, blockSize = 2, on_pairs = preview$accept)
result <- preview$result()
stopifnot(result$count == 120L, nrow(result$rows) == 100L,
          result$min_match == 0.8, result$min_common == 0.75,
          result$rows$Sample1[1] == "S01", result$rows$Sample2[1] == "S02",
          nrow(read.delim(file)) == 120L)
unlink(file)

no_candidates <- gt_report_duplicates(1, 1)
discordant <- matrix(c("A,A", "0", "C,C", "C,C"), 2,
                     dimnames = list(c("L1", "L2"), c("First", "Second")))
invisible(IDduplicateSamples(discordant, on_pairs = no_candidates$accept))
stopifnot(no_candidates$result()$count == 0L)
