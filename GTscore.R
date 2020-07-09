################################################################################################
#
#                                   POLYGEN REGENOTYPING CALCULATIONS
#
################################################################################################
library(stringr)
library(ggplot2)
library(pbapply)
library(dplyr)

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

#PLOT GENOTYPE RESULTS
#This code works for bi-allelic data only
#Plotting ratios for more than two alleles requires three-dimensional space,
#Plotting in three-dimensional space is possible but requires significant revision

plotGenotypes<-function(locusTable,alleleReads,genotypes,type="ratio",savePlot="N",saveDir=""){
	#remove correction factor column from locusTable (if present)
	if("correctionFactors" %in% colnames(locusTable)){
		locusTable<-locusTable %>% select(-correctionFactors)
	}
	#combine data to allow running through apply
	#add a column specifying the number of columns for each section
	#genotypes, total allele reads, and allele ratios should all have the same number of columns
	sectionColumns<-dim(genotypes)[2]
	combinedData<-cbind(locusTable,sectionColumns,genotypes,alleleReads)
	#use invisible to suppress stdout from dev.off() while allowing errors to print
	invisible(pbapply(combinedData,1,plotGenotypes_setup,type,savePlot,saveDir))
}

plotGenotypes_setup<-function(genoData,type,savePlot,saveDir){
	#separate data into categories
	locusTable<-genoData[1:3]
	sectionColumns<-as.numeric(genoData[4])
	genotypesStart<-5
	genotypesEnd<-5+sectionColumns-1
	alleleReadsStart<-genotypesEnd+1
	alleleReadsEnd<-alleleReadsStart+sectionColumns-1
	genotypes<-genoData[genotypesStart:genotypesEnd]
	alleleReads<-genoData[alleleReadsStart:alleleReadsEnd]
	#split reads by allele
	alleleReads_1<-str_split_fixed(alleleReads,",",2)[,1]
	alleleReads_2<-str_split_fixed(alleleReads,",",2)[,2]
	#combine results into data frame
	combinedData<-data.frame(genotypes,alleleReads_1,alleleReads_2,stringsAsFactors=FALSE)
	combinedData$alleleReads_1<-as.numeric(combinedData$alleleReads_1)
	combinedData$alleleReads_2<-as.numeric(combinedData$alleleReads_2)
	#calculate total reads
	combinedData$totalReads<-combinedData$alleleReads_1+combinedData$alleleReads_2
	#calculate read ratio
	combinedData$ratios<-combinedData$alleleReads_1/combinedData$totalReads
	
	#calculate summary statistics
	genotypeRate<-(length(combinedData$genotypes)-sum(combinedData$genotypes=="0"))/length(combinedData$genotypes)
	genotypeRate<-round(genotypeRate, digits=2)
	averageReadDepth<-mean(combinedData$totalReads)
	averageReadDepth<-round(averageReadDepth, digits=2)

	#plot results, exclude ratios with NA from plot to prevent warnings  
	locusID<-locusTable[1]
	summaryText=paste("average depth: ",averageReadDepth,"					","genotype_rate: ", genotypeRate,sep=" ")
	
	if(type=="ratio"){
		genoPlot<-ggplot()+geom_histogram(data=combinedData,aes(ratios,color=genotypes, fill=genotypes),binwidth=0.01,alpha=0.5,na.rm=TRUE)+
		xlim(-0.01,1.01)+labs(title=locusID,x="Allele Ratio",y="Frequency",subtitle=summaryText)+
		theme_bw()+theme(plot.title=element_text(hjust=0.5),plot.subtitle=element_text(hjust=0.5))
	}else if(type=="scatter"){
		genoPlot<-ggplot()+geom_point(data=combinedData,aes(x=alleleReads_1,y=alleleReads_2,color=genotypes))+
		xlim(range(combinedData$alleleReads_1,combinedData$alleleReads_2))+
		ylim(range(combinedData$alleleReads_1,combinedData$alleleReads_2))+
		labs(title=locusID,x="Allele 1 Reads",y="Allele 2 Reads",subtitle=summaryText)+coord_fixed(ratio=1)+
		theme_bw()+theme(plot.title=element_text(hjust=0.5),plot.subtitle=element_text(hjust=0.5))
	}
	#save plot if specified
	if(savePlot=="Y"){
		JPGoutfile<-paste(saveDir,"/",locusID,"_",type,".jpg",sep="")
		jpeg(file=JPGoutfile)
		print(genoPlot)
		#capture.output(dev.off(),file=NULL)
		dev.off()
		
	}else{
		print(genoPlot)
	}
}



summarizeMismatches<-function(mismatchData,saveDir){
  for(i in 1:dim(mismatchData)[1]){
    locusID<-mismatchData$Locus[i]
    locusSeq<-mismatchData$RefSeq[i]
    locusMismatches<-mismatchData$Mismatches[i]
    mismatchByPositions<-as.numeric(unlist(str_split(locusMismatches,",")))
    #mismatchByPositions<-as.numeric(mismatchByPositions)
    mismatchPositions<-as.numeric(seq(1,length(mismatchByPositions),by=1))
    #mismatchPositions<-as.numeric(mismatchPositions)
    seqBases<-unlist(str_split(locusSeq,""))
    mismatchPlotData<-data.frame(cbind(mismatchPositions,mismatchByPositions))
    locusLabel<-paste("Locus",locusID,sep=" ")
    annotateYpos<-(-1*max(mismatchByPositions)/100)
    plot<-ggplot()+geom_point(data=mismatchPlotData,aes(x=mismatchPositions,y=mismatchByPositions))+
      annotate("text",x=mismatchPositions,y=annotateYpos,label=seqBases,hjust=0.5,vjust=1,family="mono")+
      ggtitle(locusLabel)+xlab("Position")+ylab("Mismatches")+theme_bw()+theme(plot.title=element_text(hjust=0.5))+
      geom_line(data=mismatchPlotData,aes(x=mismatchPositions,y=mismatchByPositions))
    
    JPGoutfile<-paste(saveDir,"/",locusID,".jpg",sep="")
    jpeg(file=JPGoutfile, width=960, height=960)
    print(plot)
    dev.off()
  }
}



#Generate alignments of reference sequences, amplified sequences, primers, and probes
require(msa)
require(Biostrings)
library(tools)
#library(plyr)
library(utils)

alignMatchedSeqs<-function(referenceSeqs=NULL,primerProbes,matchedReads,minReads=1,maxAlignedSeqs=100,type="primerProbe",saveDir=""){
  outDir=paste(saveDir,"/",sep="")
  #loci<-unique(primerProbes$Locus)
  loci<-primerProbes
  for (x in 1:dim(loci)[1]){
    locus<-loci$Locus[x]
    if(type=="primerProbe"){
		locusSNP<-paste(loci$Locus[x],loci$SNP[x],sep="_")
		locusReads<-matchedReads[matchedReads$Locus==locusSNP,]
		#make new column of combined locus name and SNP position
		primerProbes$LocusSNP<-paste(primerProbes$Locus,primerProbes$SNPpos,sep="_")
		#filter to retain probes from one locus
		probes<-primerProbes[primerProbes$LocusSNP==locusSNP,]
		#convert problem characters in locus name
		safeLocusName<-gsub("-","_",locusSNP)
		safeLocusName<-gsub("\\.","_",safeLocusName)
		safeLocusName<-gsub("'","prime",safeLocusName)
	}else if(type=="primer"){
		locusReads<-matchedReads[matchedReads$Locus==locus,]
		#filter to retain probes from one locus
		probes<-primerProbes[primerProbes$Locus==locus,]
		#convert problem characters in locus name
		safeLocusName<-gsub("-","_",locus)
		safeLocusName<-gsub("\\.","_",safeLocusName)
		safeLocusName<-gsub("'","prime",safeLocusName)
	}
	
	
	if(dim(locusReads)[1]>0){
		#filter to retain unique reads and sum counts for each unique read
		uniqueLocusReads<-aggregate(Count ~ Sequence, data=locusReads, sum)
	}else{
		if(type=="primerProbe"){
			noReads<-paste(locusSNP,"No Reads", sep=" ")
		}else if(type=="primer"){
			noReads<-paste(locus,"No Reads", sep=" ")
		}
		print(noReads)
		next
	}
	if(max(uniqueLocusReads$Count>=minReads)){
		uniqueLocusReads<-uniqueLocusReads[uniqueLocusReads$Count>=minReads,]
		#restrict MSA alignment to N unique sequences ranked by number of reads (high to low)
		uniqueLocusReads<-head(uniqueLocusReads[order(-uniqueLocusReads$Count),], n=maxAlignedSeqs)
		
		#make fasta file of retained sequences
		makeFasta<-function(refSeq=NULL,sequences,probes,safeLocusName){
		  #initialize fasta output file
		  fastaOut<-paste(outDir,safeLocusName,".fasta",sep="")
		  cat(NULL,file=fastaOut,append=FALSE)
		  if(!is.null(refSeq)){
			  #add reference sequence to fasta file
			  cat(">Reference",as.character(refSeq$refSeq),sep="\n",file=fastaOut,append=TRUE)
		  }
		  #add matched sequence reads to fasta file
		  for (i in 1:dim(sequences)[1]){
			#locusName<-paste(">",sequences$Locus[i],"Reads: ", sequences$Count[i],sep="")
			locusName<-paste(">", sequences$Count[i], "Reads",sep=" ")
			locusSequence<-as.character(sequences$Sequence[i])
			cat(locusName,locusSequence,sep="\n",file=fastaOut,append=TRUE)
		  }
		  for (i in 1:dim(probes)[1]){
			probe1Name<-">probe1"
			probe2Name<-">probe2"
			#primer<-as.character(probes$Primer[i])
			probe1<-as.character(probes$Probe1[i])
			probe2<-as.character(probes$Probe2[i])
			#replace any brackets in probe with IUB code
			probe1<-str_replace_all(probe1,c("\\[AG\\]"="R","\\[GA\\]"="R","\\[CT\\]"="Y","\\[TC\\]"="Y","\\[GT\\]"="K","\\[TG\\]"="K","\\[AC\\]"="M","\\[CA\\]"="M","\\[GC\\]"="S","\\[CG\\]"="S","\\[AT\\]"="W","\\[TA\\]"="W"))
			probe2<-str_replace_all(probe2,c("\\[AG\\]"="R","\\[GA\\]"="R","\\[CT\\]"="Y","\\[TC\\]"="Y","\\[GT\\]"="K","\\[TG\\]"="K","\\[AC\\]"="M","\\[CA\\]"="M","\\[GC\\]"="S","\\[CG\\]"="S","\\[AT\\]"="W","\\[TA\\]"="W"))
			
			cat(probe1Name,probe1,sep="\n",file=fastaOut,append=TRUE)
			cat(probe2Name,probe2,sep="\n",file=fastaOut,append=TRUE)
		  }
		}
		
		if(is.null(referenceSeqs)){
			makeFasta(sequences=uniqueLocusReads,probes=probes,safeLocusName=safeLocusName)
		}else{
			#filter to retain reference sequence from one locus
			refSeq<-referenceSeqs[as.character(referenceSeqs$Locus)==as.character(locus),]
			#force uppercase to prevent errors in sequence alignment
			refSeq$refSeq<-toupper(refSeq$refSeq)
			
			makeFasta(refSeq,uniqueLocusReads,probes,safeLocusName)
		}
		
		#load fasta file of retained sequences
		locusSequences<-readAAStringSet(paste(outDir,safeLocusName,".fasta",sep=""))
		#align sequences
		#use capture.output to suppress stdout from msa alignment
		capture.output(locusAlignments<-msa(locusSequences),file=NULL)
		#convert alignments to dataframe
		seqCount<-names(locusAlignments@unmasked)
		seq<-paste(locusAlignments)
		seqDF<-data.frame(seqCount, seq)
		#head(seqDF)
		
		#write dataframe output
		dfOut<-paste(outDir,safeLocusName,".txt",sep="")
		write.table(seqDF,dfOut,sep="\t",quote=FALSE,row.names=FALSE)
		
		#call formatMSAalignments.pl to convert file to conditionally formatted excel file
		formatMSAcmd<-paste("perl formatMSAalignments.pl", dfOut, sep=" ")
		system(formatMSAcmd)
		
		#report that locus sequence alignment was completed
		if(type=="primerProbe"){
			completed<-paste(locusSNP,"completed", sep=" ")
		}else if(type=="primer"){
			completed<-paste(locus,"completed", sep=" ")
		}
		print(completed)
	  }else{
	  	if(type=="primerProbe"){
			noReads<-paste(locusSNP,"No Reads", sep=" ")
		}else if(type=="primer"){
			noReads<-paste(locus,"No Reads", sep=" ")
		}
		print(noReads)
	  }
	}
}



########################################################################
#
#
#                               DEVELOPMENT
#
#
########################################################################

#summarize sample genotype rate and heterozygosity
summarizeSamples <- function(genotypes, alleleReads, locusTable = NULL) {
  gt_qc(genotypes, alleleReads, locusTable)$sample
}

#generate ratio and scatter plots of genotypes for samples
plotGenotypes_sample<-function(locusTable,alleleReads,genotypes,type="ratio",savePlot="N",saveDir=""){
  #remove correction factor column from locusTable (if present)
  if("correctionFactors" %in% colnames(locusTable)){
    locusTable<-locusTable %>% select(-correctionFactors)
  }
  #combine data to allow running through apply
  #add a column specifying the number of columns for each section
  #genotypes, total allele reads, and allele ratios should all have the same number of columns
  sectionColumns<-dim(genotypes)[2]
  combinedData<-cbind(locusTable,sectionColumns,genotypes,alleleReads)
  #use invisible to suppress stdout from dev.off() while allowing errors to print
  
  #invisible(pbapply(combinedData,1,plotGenotypes_sample_setup,type,savePlot,saveDir))
  
  #send allele reads only for plotting
  #remove paralogs since these are expected to have heterozygous ratios that differ from 1:1
  alleleReads<-alleleReads[rownames(alleleReads) %in% locusTable$Locus_ID[locusTable$ploidy==2],]
  #formattedReads<-rbind(colnames(alleleReads),alleleReads)
  
  #filter genotypes and add below allele reads
  genotypes<-genotypes[row.names(genotypes) %in% locusTable$Locus_ID[locusTable$ploidy==2],]

  formattedReads<-rbind(colnames(alleleReads),alleleReads,genotypes)
  
  invisible(pbapply(formattedReads,2,plotGenotypes_sample_setup,type,savePlot,saveDir))
}

plotGenotypes_sample_setup<-function(genoData,type,savePlot,saveDir){
  ##separate data into categories
  #locusTable<-genoData[1:3]
  #sectionColumns<-as.numeric(genoData[4])
  #genotypesStart<-5
  #genotypesEnd<-5+sectionColumns-1
  #alleleReadsStart<-genotypesEnd+1
  #alleleReadsEnd<-alleleReadsStart+sectionColumns-1
  #genotypes<-genoData[genotypesStart:genotypesEnd]
  #alleleReads<-genoData[alleleReadsStart:alleleReadsEnd]
  
  #need to separate alleleReads from genotypes
  #allele reads are first half of data, genotypes are second
  alleleEnd<-(length(genoData)/2)+0.5
  
  alleleReads<-genoData[2:alleleEnd]

  
  genotypes<-genoData[(alleleEnd+1):length(genoData)]
  

  #convert genotypes to 0 (homozygous) or 1 (heterozygous)
  #split genotypes by allele
  genoAllele_1<-str_split_fixed(genotypes,",",2)[,1]
  genoAllele_2<-str_split_fixed(genotypes,",",2)[,2]
  hetGenos<-genoAllele_1==genoAllele_2
  #assign NA to no-call genotypes, otherwise these are counted as homozygous
  hetGenos[genotypes=="0"]<-NA
  hetGenos[genotypes=="00"]<-NA
  #multiply results by 1 to convert true false to numeric
  hetGenos<-hetGenos*1
  #convert NA to no-call to allow plotting of samples with no called genotypes
  hetGenos[is.na(hetGenos)]<-"no-call"
  
  #split reads by allele
  alleleReads_1<-str_split_fixed(alleleReads,",",2)[,1]
  alleleReads_2<-str_split_fixed(alleleReads,",",2)[,2]
  ##combine results into data frame
  #combinedData<-data.frame(genotypes,alleleReads_1,alleleReads_2,stringsAsFactors=FALSE)
  combinedData<-data.frame(alleleReads_1,alleleReads_2,stringsAsFactors=FALSE)
  combinedData$alleleReads_1<-as.numeric(combinedData$alleleReads_1)
  combinedData$alleleReads_2<-as.numeric(combinedData$alleleReads_2)
  #calculate total reads
  combinedData$totalReads<-combinedData$alleleReads_1+combinedData$alleleReads_2
  #calculate read ratio
  combinedData$ratios<-combinedData$alleleReads_1/combinedData$totalReads
  
  #add het genotypes to combined data
  combinedData$hetGenos<-hetGenos
  
  ##calculate summary statistics
  #genotypeRate<-(length(combinedData$genotypes)-sum(combinedData$genotypes=="0"))/length(combinedData$genotypes)
  #genotypeRate<-round(genotypeRate, digits=2)
  averageReadDepth<-mean(as.numeric(combinedData$totalReads))
  averageReadDepth<-round(averageReadDepth, digits=2)
  
  #plot results, exclude ratios with NA from plot to prevent warnings  
  sampleID<-genoData[1]
  #summaryText=paste("average depth: ",averageReadDepth,"					","genotype_rate: ", genotypeRate,sep=" ")
  #summaryText=paste("average depth: ",averageReadDepth,"					","genotype_rate: TODO", sep=" ")
  
  if(type=="ratio"){
    #genoPlot<-ggplot()+geom_histogram(data=combinedData,aes(ratios,color=genotypes, fill=genotypes),binwidth=0.01,alpha=0.5,na.rm=TRUE)+
    genoPlot<-ggplot()+geom_histogram(data=combinedData,aes(ratios),binwidth=0.01,alpha=0.5,na.rm=TRUE)+
      #xlim(-0.01,1.01)+labs(title=sampleID,x="Allele Ratio",y="Frequency",subtitle=summaryText)+
      xlim(-0.01,1.01)+labs(title=sampleID,x="Allele Ratio",y="Frequency")+
      #theme_bw()+theme(plot.title=element_text(hjust=0.5),plot.subtitle=element_text(hjust=0.5))
      theme_bw()+theme(plot.title=element_text(hjust=0.5))
  }else if(type=="scatter"){
    #genoPlot<-ggplot()+geom_point(data=combinedData,aes(x=alleleReads_1,y=alleleReads_2,color=genotypes))+
    genoPlot<-ggplot()+geom_point(data=combinedData,aes(x=alleleReads_1,y=alleleReads_2,color=as.factor(hetGenos)))+
      xlim(range(combinedData$alleleReads_1,combinedData$alleleReads_2))+
      ylim(range(combinedData$alleleReads_1,combinedData$alleleReads_2))+
      #labs(title=sampleID,x="Allele 1 Reads",y="Allele 2 Reads",subtitle=summaryText)+coord_fixed(ratio=1)+
      labs(title=sampleID,x="Allele 1 Reads",y="Allele 2 Reads",color="Het Genotype")+coord_fixed(ratio=1)+
      #theme_bw()+theme(plot.title=element_text(hjust=0.5),plot.subtitle=element_text(hjust=0.5))
      theme_bw()+theme(plot.title=element_text(hjust=0.5))
  }
  #save plot if specified
  if(savePlot=="Y"){
    JPGoutfile<-paste(saveDir,"/",sampleID,"_",type,".jpg",sep="")
    jpeg(file=JPGoutfile)
    print(genoPlot)
    #capture.output(dev.off(),file=NULL)
    dev.off()
    
  }else{
    print(genoPlot)
  }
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
  
  #combine results into data framealleleReads<-genoData[2:length(genoData)]
  #split reads by allele
  alleleReads_1<-str_split_fixed(sexLocus_alleleReads,",",2)[,1]
  alleleReads_2<-str_split_fixed(sexLocus_alleleReads,",",2)[,2]
  #combine results into data frame
  genotypes<-t(sexLocus_genotypes)
  genotypes<-genotypes[,1]
  combinedData<-data.frame(samples=colnames(locusReads),alleleReads_1,alleleReads_2,genotypes,stringsAsFactors=FALSE)
  combinedData$alleleReads_1<-as.numeric(combinedData$alleleReads_1)
  combinedData$alleleReads_2<-as.numeric(combinedData$alleleReads_2)
  
  #plot genotypes
  if(plotGenotypes=="Y"){
   plotGenotypes(sexLocusTable, sexLocus_alleleReads, sexLocus_genotypes, type='scatter', savePlot="Y", saveDir=saveDir)
  }
  #return results
  #return(t(sexLocus_genotypes))
  return(combinedData)
}


#adjust read counts using correction factors
gt_apply_correction <- function(locusTable, readCounts, process) {
  loci <- gt_loci(locusTable)
  reads <- gt_align_grid(readCounts, loci, "readCounts")
  if (!"correctionFactors" %in% names(loci)) {
    stop("locusTable must include correctionFactors", call. = FALSE)
  }
  result <- matrix(character(), nrow(reads), ncol(reads), dimnames = dimnames(reads))
  if (!length(reads)) return(result)

  for (i in seq_len(nrow(loci))) {
    factors <- strsplit(as.character(loci$correctionFactors[i]), ",", fixed = TRUE)[[1]]
    if (length(factors) != 2L || any(!is.finite(suppressWarnings(as.numeric(factors))))) {
      stop("Expected two numeric correction factors at locus ", loci$Locus_ID[i], call. = FALSE)
    }
    if (length(strsplit(loci$alleles[i], ",", fixed = TRUE)[[1]]) != 2L) {
      stop("Read correction requires two alleles at locus ", loci$Locus_ID[i], call. = FALSE)
    }
    counts <- gt_parse_counts(reads[i, ], loci$Locus_ID[i], colnames(reads), 2L)
    values <- vapply(counts, paste, character(1), collapse = ",")
    result[i, ] <- process(c(loci$Locus_ID[i], loci$ploidy[i], loci$alleles[i],
                            loci$correctionFactors[i], values))
  }
  result
}

correctReads <- function(locusTable, readCounts) {
  gt_apply_correction(locusTable, readCounts, readCorrection)
}

readCorrection<-function(readData){
  #get alleles for locus
  allele1<-str_split_fixed(readData[3],",",2)[,1]
  allele2<-str_split_fixed(readData[3],",",2)[,2]
  #get genotypes
  A1hom<-paste(allele1,allele1,sep=",")
  Het<-paste(allele1,allele2,sep=",")
  A2hom<-paste(allele2,allele2,sep=",")
  
  #get correction factors
  A1corr<-as.numeric(str_split_fixed(readData[4],",",2)[,1])
  A2corr<-as.numeric(str_split_fixed(readData[4],",",2)[,2])
  
  #subset combined data to allele reads
  reads<-readData[5:length(readData)]
  #get reads for allele 1, allele 2, and combined reads
  allele1Reads<-as.numeric(str_split_fixed(reads,",",2)[,1])
  allele2Reads<-as.numeric(str_split_fixed(reads,",",2)[,2])
  sum_xy=allele1Reads+allele2Reads
  
  #make dataframe to store data
  genoData<-data.frame(allele1Reads,allele2Reads,sum_xy,stringsAsFactors=FALSE)
  head(genoData)
  #adjust allele counts using correction factor
  #counts are coerced to integers to repliate behavior of campbell pipeline.
  #not that this is not the same as rounding.  
  #values of 3.2 and 3.8 will both give integers of 3
  genoData<-genoData %>% mutate(allele1Count = as.integer(allele1Reads - (sum_xy/4*A1corr))) %>%
    mutate(allele2Count = as.integer(allele2Reads - (sum_xy/4*A2corr)))
  
  head(genoData)
  
  #set negative reads to 0
  genoData$allele1Count[genoData$allele1Count<0]<-0
  genoData$allele2Count[genoData$allele2Count<0]<-0
  
  #combine reads and return
  newReads<-paste(genoData$allele1Count,genoData$allele2Count,sep=",")
  return(newReads)
}

#genotype using same method as Campbell GTseq genotyper
campbellStyle <- function(locusTable, readCounts) {
  gt_apply_correction(locusTable, readCounts, campbellType)
}

campbellType<-function(readData){
  #get alleles for locus
  allele1<-str_split_fixed(readData[3],",",2)[,1]
  allele2<-str_split_fixed(readData[3],",",2)[,2]
  #get genotypes
  A1hom<-paste(allele1,allele1,sep=",")
  Het<-paste(allele1,allele2,sep=",")
  A2hom<-paste(allele2,allele2,sep=",")
  
  #get correction factors
  A1corr<-as.numeric(str_split_fixed(readData[4],",",2)[,1])
  A2corr<-as.numeric(str_split_fixed(readData[4],",",2)[,2])

  #subset combined data to allele reads
  reads<-readData[5:length(readData)]
  #get reads for allele 1, allele 2, and combined reads
  allele1Reads<-as.numeric(str_split_fixed(reads,",",2)[,1])
  allele2Reads<-as.numeric(str_split_fixed(reads,",",2)[,2])
  sum_xy=allele1Reads+allele2Reads
  
  #make dataframe to store data
  genoData<-data.frame(allele1Reads,allele2Reads,sum_xy,stringsAsFactors=FALSE)
  head(genoData)
  #adjust allele counts using correction factor
  #counts are coerced to integers to repliate behavior of campbell pipeline.
  #not that this is not the same as rounding.  
  #values of 3.2 and 3.8 will both give integers of 3
  genoData<-genoData %>% mutate(allele1Count = as.integer(allele1Reads - (sum_xy/4*A1corr))) %>%
                         mutate(allele2Count = as.integer(allele2Reads - (sum_xy/4*A2corr)))
  
  head(genoData)
  
  #set negative reads to 0
  genoData$allele1Count[genoData$allele1Count<0]<-0
  genoData$allele2Count[genoData$allele2Count<0]<-0
  
  head(genoData)
  

  #Fix allele counts to non-zero number for division ratio calculation...
  genoData<-genoData %>% mutate(A1fix=case_when(allele1Count==0 ~ 0.1,
                                                allele1Count!=0 ~ allele1Count),
                         A2fix=case_when(allele2Count==0 ~ 0.1,
                                                allele2Count!=0 ~ allele2Count),
                         ratio=A1fix/A2fix)
  
  
  head(genoData)
  
  #initialize genotypes as "00"
  genoData$geno="00"
  #use TRUE as catch-all statement at end of case_when to replace unmatched conditions with the original value "00
  genoData<-genoData %>% mutate(geno=case_when((allele1Count+allele2Count)<10 ~ "00",
                                               ratio >= 10 ~ A1hom,
											   ratio <10 & ratio > 5 ~ "00",
                                               ratio <= 0.1 ~ A2hom,
                                               ratio <= 0.5 ~ "00",
                                               ratio <= 2 ~ Het,
                                               TRUE ~ .$geno))
  
  #initialize genotype classification as NA
  genoData$genoClass="NA"
  genoData<-genoData %>% mutate(genoClass=case_when((allele1Count+allele2Count)<10 ~ "NA",
                                                    ratio >= 10 ~ "A1HOM",
													ratio <10 & ratio > 5 ~ "00",
                                                    ratio <= 0.1 ~ "A2HOM",
                                                    ratio <= 0.5 ~ "in-betweeners",
                                                    ratio <= 2 ~ "HET"))
  #return(genoData$ratio)
  return(genoData$geno)
  #return(genoData$allele1Count)
  #return(genoData$allele2Count)
}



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
