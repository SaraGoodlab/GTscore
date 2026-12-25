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

# Sorting must distinguish rounded percentages and keep missing counts separate from zero.
display <- data.frame(Sample = c("S10", "S2", "S1"),
                      Rate = gt_report_pct(c(0.5, 0.5001, NA_real_)),
                      Count = gt_report_number(c(1234, 0, NA_real_)))
html <- capture.output(gt_report_table(stdout(), display, "Samples", actions = rep("Inspect", 3)))
headings <- grep("<thead>", html, value = TRUE, fixed = TRUE)
stopifnot(length(headings) == 1L,
          grepl('<th scope="col" data-sort>Sample</th>', headings, fixed = TRUE),
          grepl('<th scope="col">Scatterplot</th>', headings, fixed = TRUE))
rows <- grep('<th scope="row">', html, value = TRUE, fixed = TRUE)
rates <- as.numeric(sub('.*?<td data-value="([^"]*)">.*', '\\1', rows, perl = TRUE))
stopifnot(identical(rates, c(0.5, 0.5001, NA_real_)),
          all(grepl('>50.0%</td>', rows[1:2], fixed = TRUE)),
          grepl('<td data-value="1234">1,234</td>', rows[1], fixed = TRUE),
          grepl('<td data-value="0">0</td>', rows[2], fixed = TRUE),
          grepl('<td data-value="">—</td>', rows[3], fixed = TRUE))

read_summary <- data.frame(Sample = "S1", "Total Reads" = 100, "Primer Probe Reads" = 65,
                           "Primer Only Reads" = 25, "Off-target Reads" = 10, check.names = FALSE)
assignment <- function(summary) {
  paste(capture.output(gt_report_read_assignment(stdout(), summary, c("S1", "S2"))), collapse = "\n")
}
legacy <- assignment(read_summary)
stopifnot(grepl('class="read-bar"', legacy), grepl('65.0%', legacy, fixed = TRUE),
          !grepl('Ambiguous rate', legacy), grepl('Samples missing', legacy))
read_summary[["Ambiguous Reads"]] <- 5
stopifnot(!grepl('class="read-bar"', assignment(read_summary)))
read_summary[["Off-target Reads"]] <- 5
current <- assignment(read_summary)
stopifnot(grepl('class="read-bar"', current), grepl('Ambiguous rate', current),
          grepl('Ambiguous <strong>5.0%</strong>', current, fixed = TRUE))
read_summary[["Off-target Reads"]] <- NA_real_
stopifnot(!grepl('class="read-bar"', assignment(read_summary)))
read_summary[-1] <- 0
stopifnot(!grepl('class="read-bar"', assignment(read_summary)))

# Biallelic dosage preserves distinct tetraploid calls, including zero copies
# of allele 2. Uncalled samples must remain distinguishable from that genotype.
plot_loci <- gt_loci(data.frame(Locus_ID = "L</script>", ploidy = 4, alleles = "A,C"))
plot_calls <- matrix(c("A,A,A,A", "A,A,A,C", "A,A,C,C", "A,C,C,C", "C,C,C,C", "0"),
                     nrow = 1, dimnames = list(plot_loci$Locus_ID, c("S%23", "B", "C", "D", "E", "F")))
plot_counts <- matrix(c("40,0", "30,10", "20,20", "10,30", "0,40", "0,0"),
                      nrow = 1, dimnames = dimnames(plot_calls))
payload <- capture.output(gt_report_plot_data(stdout(), "singleSNPs", plot_loci,
                            prepareAlleleCounts(plot_loci, plot_counts), plot_calls, TRUE))
stopifnot(identical(tail(payload, 3L), c(
  "S%2523\tB\tC\tD\tE\tF",
  "1\t4\tL%3C%2Fscript%3E\tA%2CC\t40,0,0;30,10,1;20,20,2;10,30,3;0,40,4;0,0,-1",
  "</script>")))
