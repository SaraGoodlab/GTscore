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
exportGenepop<-function(polygenResults,locusTable,exportParalogs=FALSE,sampleWhitelist=NULL,locusWhitelist=NULL,sampleBlacklist=NULL,locusBlacklist=NULL,filename="polygenResults.genepop"){
  #use ploidy and allele information from locusTable for genotype conversion and paralog filtering
  #remove correction factor column from locusTable (if present)
  if("correctionFactors" %in% colnames(locusTable)){
    locusTable<-locusTable %>% select(-correctionFactors)
  }
  
  #filter locusTable and polyGenResults based on locus and sample whitelists and blacklists
  if(!is.null(locusWhitelist)){
    locusTable<-locusTable %>% filter(Locus_ID %in% locusWhitelist)
    polygenResults<-polygenResults[rownames(polygenResults) %in% locusWhitelist,]
  }
  if(!is.null(locusBlacklist)){
    locusTable<-locusTable %>% filter(!Locus_ID %in% locusBlacklist)
    polygenResults<-polygenResults[!rownames(polygenResults) %in% locusBlacklist,]
  }
  if(!is.null(sampleWhitelist)){
    polygenResults<-polygenResults[,colnames(polygenResults) %in% sampleWhitelist]
  }
  if(!is.null(sampleBlacklist)){
    polygenResults<-polygenResults[,!colnames(polygenResults) %in% sampleBlacklist]
  }
  
  #combine locusTable and polyGenResults
  combinedData<-cbind(locusTable,polygenResults)
  #print(combinedData[1:5,1:5])
  #function to convert alleles to numeric code
  alleleConvert<-function(combinedData){
    alleles<-unlist(strsplit(as.character(combinedData[3]),","))
    genotypes<-combinedData[4:length(combinedData)]
    if(nchar(alleles[1])==1){
      numericAlleles<-str_replace_all(genotypes,"0",paste(rep("0",as.numeric(combinedData[2])*2),collapse=""))
      numericAlleles<-str_replace_all(numericAlleles,c("A"="01","C"="02","G"="03","T"="04","-"="05"))
      numericAlleles<-str_replace_all(numericAlleles,",","")
    }else{
      hapAlleles<-unlist(strsplit(as.character(combinedData[3]),","))
      hapAlleleNumbers<-seq(1,length(hapAlleles),by=1)
      #check if number allele for haplotype is already same length as ploidy, if not pad with a 0
      hapAlleleNumbers<-ifelse(hapAlleleNumbers<10,paste("0",hapAlleleNumbers,sep=""),hapAlleleNumbers)
      hapAlleleCode<-hapAlleleNumbers
      names(hapAlleleCode)<-hapAlleles
      numericAlleles<-str_replace_all(genotypes,"0",paste(rep("0",as.numeric(combinedData[2])*2),collapse=""))
      numericAlleles<-str_replace_all(numericAlleles,hapAlleleCode)
      numericAlleles<-str_replace_all(numericAlleles,",","")
    }
    return(numericAlleles)
  }
  #convert bases to genepop code
  genepopBases<-apply(combinedData,1,alleleConvert)
  rownames(genepopBases)<-colnames(polygenResults)
  rownames(genepopBases)<-paste(rownames(genepopBases),",",sep="")
  colnames(genepopBases)<-combinedData$Locus_ID
  #print (genepopBases[1:5,1:5])
  #exclude paralogs if exportParalogs flag is FALSE
  if(exportParalogs==FALSE){
    genepopBases<-genepopBases[,colnames(genepopBases) %in% locusTable$Locus_ID[locusTable$ploidy==2]]
  }
  #write output file
  write("Title Line:",filename)
  write(colnames(genepopBases),filename,ncolumns=1,append=TRUE)
  write("Pop",filename,append=TRUE)
  write.table(genepopBases,filename,quote=FALSE,sep="\t",col.names=FALSE,append=TRUE)
}

exportRubias<-function(polygenResults,locusTable,sampleMetaData=NULL,sampleWhitelist=NULL,locusWhitelist=NULL,sampleBlacklist=NULL,locusBlacklist=NULL,filename="polygenResults_rubias.txt"){
  #use ploidy and allele information from locusTable for genotype conversion and paralog filtering
  #remove correction factor column from locusTable (if present)
  if("correctionFactors" %in% colnames(locusTable)){
    locusTable<-locusTable %>% select(-correctionFactors)
  }
  
  #filter locusTable and polyGenResults based on locus and sample whitelists and blacklists
  if(!is.null(locusWhitelist)){
    locusTable<-locusTable %>% filter(Locus_ID %in% locusWhitelist)
    polygenResults<-polygenResults[rownames(polygenResults) %in% locusWhitelist,]
  }
  if(!is.null(locusBlacklist)){
    locusTable<-locusTable %>% filter(!Locus_ID %in% locusBlacklist)
    polygenResults<-polygenResults[!rownames(polygenResults) %in% locusBlacklist,]
  }
  if(!is.null(sampleWhitelist)){
    polygenResults<-polygenResults[,colnames(polygenResults) %in% sampleWhitelist]
    if(!is.null(sampleMetaData)){
      sampleMetaData<-sampleMetaData %>% filter(indiv %in% sampleWhitelist)
    }
  }
  if(!is.null(sampleBlacklist)){
    polygenResults<-polygenResults[,!colnames(polygenResults) %in% sampleBlacklist]
    if(!is.null(sampleMetaData)){
      sampleMetaData<-sampleMetaData %>% filter(!indiv %in% sampleBlacklist)
    }
  }
  
  
  #combine locusTable and polyGenResults
  combinedData<-cbind(locusTable,polygenResults)
  rownames(combinedData)<-rownames(polygenResults)
  #replace missing genotypes with NA
  combinedData[combinedData==0]<-NA
  #exclude loci that are paralogs, these are not currently accepted by rubias
  combinedData<-combinedData[combinedData$ploidy==2,]
  #remove Locus_ID, ploidy, and alleles columns and transpose
  genotypes<-t(combinedData[,4:dim(combinedData)[2]])
  #split genotypes into alleles
  splitGenotypes<-as.data.frame(apply(genotypes,2,function(x) data.frame(str_split_fixed(x,",",2))),check.names=FALSE)
  #format column names
  #colnames(splitGenotypes)<-str_replace_all(colnames(splitGenotypes),c(".X1",".X2"),c("",".1")) #this code used to work but doesn't with new versions of stringr, use code below to make named vector for replacement
  orgVals=c(".X1",".X2")
  newVals=c("",".1")
  names(newVals)<-orgVals
  colnames(splitGenotypes)<-str_replace_all(colnames(splitGenotypes),newVals)
  #str_replace_all replaces NA with "", fill in missing NAs
  splitGenotypes[splitGenotypes==""]<-NA
  rownames(splitGenotypes)<-rownames(genotypes)
  
  #make new columns for sample type, reporting group, collection, and indivdual
  if(is.null(sampleMetaData)){
    rubiasFile<-data.frame(matrix(NA, nrow=dim(splitGenotypes)[1],ncol=4))
    colnames(rubiasFile)<-c("sample_type","repunit","collection","indiv")
    rubiasFile$indiv<-rownames(genotypes)
    rubiasFile<-cbind(rubiasFile,splitGenotypes)
  }else{
    splitGenotypes$indiv<-rownames(genotypes)
    #combine sample data with genotypes, retain all genotyped samples but include sample data only from genotyped samples
	rubiasFile<-merge(sampleMetaData,splitGenotypes,all.x=FALSE,all.y=TRUE)
    #reorder columns to fit rubias format
    rubiasFile<-rubiasFile[c(2:4,1,5:dim(rubiasFile)[2])]
  }
  write.table(rubiasFile,filename,quote=FALSE,sep="\t",row.names=FALSE,col.names=TRUE)
}



################################################################################################
#
#                                         DATA SUMMARIES
#
################################################################################################

#CALCULATE AVERAGE READ DEPTH, GENOTYPE RATE, MINOR ALLELE FREQUENCY, AND MAJOR ALLELE FREQUENCY
summarizeGTscore<-function(alleleReads, locusTable, genotypes){
	#remove correction factor column from locusTable (if present)
	if("correctionFactors" %in% colnames(locusTable)){
		locusTable<-locusTable %>% select(-correctionFactors)
	}
	#calculate average read depth
	reads<-apply(alleleReads, 1:2, function(x) sum(as.numeric(unlist(str_split(x,",")))))
	totalReads<-apply(reads, 1, sum)
	#Average read depth is calculated by dividing my number of samples with non-zero reads
	#Is this appropriate?
	nonZeroSamples<-apply(reads, 1, function(x) {length(x)-sum(x=="0")})
	avgReads<-totalReads/nonZeroSamples
	calcReadDepth_results<-data.frame(keyName=names(avgReads), value=avgReads, row.names=NULL)
	colnames(calcReadDepth_results)<-c("Locus_ID","AvgReadDepth")
	
	#calculate genotype rate
	genotypeRate_results<-apply(genotypes,1,function(x){(length(x)-sum(x=="0"))/length(x)})
	genotypeRate_results<-data.frame(keyName=names(genotypeRate_results), value=genotypeRate_results,row.names=NULL)
	colnames(genotypeRate_results)<-c("Locus_ID","GenotypeRate")
	
	#calculate minor allele frequency and major allele frequency
	getAlleleFreqs<-function(alleleFreqsCombinedData){
		Locus_ID<-as.character(alleleFreqsCombinedData[1])
		#get unique alleles
		alleles<-unlist(str_split(unlist(alleleFreqsCombinedData[3]),","))
		#get counts and frequency for each unique allele
		alleleCounts<-unlist(lapply(alleles, function(x) sum(str_count(as.character(unlist(alleleFreqsCombinedData[4:length(alleleFreqsCombinedData)])),x))))
		alleleFreqs<-alleleCounts/sum(alleleCounts)
		#get minimum frequency and maximum frequency
		minFreq<-min(alleleFreqs)
		maxFreq<-max(alleleFreqs)
		#combine all frequencies into comma delimited string
		allFreqs<-paste(round(alleleFreqs,digits=2),collapse=",")
		#combine and return minFreq,maxFreq,allFreqs
		freqResults<-paste(Locus_ID,minFreq,maxFreq,alleleFreqsCombinedData[3],allFreqs,sep=" ")
		return(freqResults)
	}
	alleleFreqsCombinedData<-cbind(locusTable,genotypes)
	alleleFreqs_results<-as.data.frame(apply(alleleFreqsCombinedData,1,getAlleleFreqs),row.names=NULL)
	alleleFreqs_results<-data.frame(str_split_fixed(alleleFreqs_results[,1]," ",5))
	colnames(alleleFreqs_results)<-c("Locus_ID","minFreq","maxFreq","alleles","allFreqs")
	#alleleFreqs_results
	
	####################################################################################################
	
	#calculate contamination score, this applies a binomial test to read counts from heterozygous genotypes
	#the contamination score is the proportion of heterozygous genotypes that failed the binomial test for each sample
	
	#function to create hetMatrix, 1 is heterozygous, 0 is homozygous
	idHets<-function(genos){
	  alleles<-str_split(genos,",")
	  hetCount<-unlist(lapply(alleles,function(x) length(unique(x))))
	  hetCount[hetCount!=2]<-0
	  hetCount[hetCount==2]<-1
	  return(hetCount)
	}

	#function to run binomial test
	binomTest<-function(reads){
	  ########binomial test doesn't work for haplotypes as written
	  #should be able to work for haplotypes as long as locus is diploid
	  #work on fixing, for now check if there are more than two alleles and set all reads to 0 if that is the case_when
	  #can't directly check for more than two alleles because splitting alleles previously into allele1 and allele2 forced
	  #counts into two columns.
	  #if more than two alleles, conversion to number in the second column results in NA.
	  #check for NA and if present reset all A1 and A2 in this code to 0
	  A1<-as.numeric(str_split_fixed(reads,",",2)[,1])
	  A2<-as.numeric(str_split_fixed(reads,",",2)[,2])
	  A1NA<-sum(is.na(A1))
	  A2NA<-sum(is.na(A2))

	  if(A1NA>0|A2NA>0){
	    A1<-0
		A2<-0
	  }

	  tot<-A1+A2
	  
	  if(tot!=0){
		result<-binom.test(A1, tot, 0.5, alternative=c("two.sided"), conf.level = 0.95)
		return(result$p.value)
	  }else{
		return(NA)
	  }
	}

	#function to manage binomial test
	testHet<-function(reads){
	  binomTest_results<-unlist(lapply(reads,binomTest))
	  numOutlier<-sum(binomTest_results<=0.05,na.rm=TRUE)
	  numHet<-sum(!is.na(binomTest_results))
	  #result is number of genotypes that failed binomial test over total number of heterozygous genotypes for each sample
	  result<-numOutlier/numHet
	  return(result)
	}

	#make matrix where heterozygous genotypes are 1 and homozygous genotypes are 0
	hetMatrix<-apply(genotypes,1,function(x){idHets(x)})

	#######################################################
	#this step causes problems if loci have more than two alleles, work on fixing...

	#split reads into allele 1 and allele 2
	allele1<-apply(alleleReads,1,function(x) as.numeric(str_split_fixed(x,",",2)[,1]))
	allele2<-apply(alleleReads,1,function(x) as.numeric(str_split_fixed(x,",",2)[,2]))

	#multiply by het matrix to keep only counts from heterozygous genotypes
	allele1HetCounts<-allele1*hetMatrix
	allele2HetCounts<-allele2*hetMatrix
	
	
	#recombine counts so only heterozygous genotypes from original count data are retained
	combinedHetCounts<-paste(allele1HetCounts,allele2HetCounts,sep=",")
	#reset dimensions and reassign column names
	dim(combinedHetCounts)<-c(dim(allele1HetCounts)[1],dim(allele1HetCounts)[2])
	colnames(combinedHetCounts)<-colnames(allele1HetCounts)


	#run function to get heterozygous contamination score for all samples
	hetContaminationResults<-apply(combinedHetCounts,2,testHet)
	hetContaminationResults<-data.frame(Locus_ID=names(hetContaminationResults),conScore=hetContaminationResults,stringsAsFactors=FALSE,row.names=NULL)
	
	
	####################################################################################################
	
	#combine results and return
	depth_geno<-merge(calcReadDepth_results, genotypeRate_results)
	all_combined<-merge(depth_geno,alleleFreqs_results)
	
	all_combined<-merge(all_combined,hetContaminationResults)
	
	all_combined$Locus_ID<-as.character(all_combined$Locus_ID)
	#ensure appropriate columns are numeric
	all_combined$AvgReadDepth<-as.numeric(as.character(all_combined$AvgReadDepth))
	all_combined$GenotypeRate<-as.numeric(as.character(all_combined$GenotypeRate))
	all_combined$minFreq<-as.numeric(as.character(all_combined$minFreq))
	all_combined$maxFreq<-as.numeric(as.character(all_combined$maxFreq))
	#set final column names
	colnames(all_combined)<-c("Locus_ID","AvgReadDepth","GenotypeRate","minAF","majAF","alleles","allFreqs","conScore")
	
	return(all_combined)
}


#calculate sample genotype rate
sampleGenoRate<-function(genotypes){
	#missing genotypes are coded as 0
	#calculate genotype rate as proportion of non-zero genotypes for each locus
	genotypeRate_results<-apply(genotypes,2,function(x){(length(x)-sum(x=="0"))/length(x)})
	genotypeRate_results<-data.frame(keyName=names(genotypeRate_results), value=genotypeRate_results,row.names=NULL)
	colnames(genotypeRate_results)<-c("sample","GenotypeRate")
	return(genotypeRate_results)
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
summarizeSamples<-function(genotypes, alleleReads){
	#missing genotypes are coded as 0
	#calculate genotype rate as proportion of non-zero genotypes for each locus
	genotypeRate_results<-apply(genotypes,2,function(x){(length(x)-sum(x=="0"))/length(x)})
	genotypeRate_results<-data.frame(keyName=names(genotypeRate_results), value=genotypeRate_results,row.names=NULL)
	colnames(genotypeRate_results)<-c("sample","GenotypeRate")
	
	#calculate heterozygosity
	#function to count number of heterozygous genotypes
	#need to split genotypes by , then compare alleles to estimate heterozygosity
	countHets<-function(genos){
		alleles<-str_split(genos,",")
		hetCount<-sum(unlist(lapply(alleles,function(x) length(unique(x))))>1)
		return(hetCount)
	}
	heterozygosity_results<-apply(genotypes,2,function(x){countHets(x)/length(x)})
	heterozygosity_results<-data.frame(keyName=names(heterozygosity_results), value=heterozygosity_results,row.names=NULL)
	colnames(heterozygosity_results)<-c("sample","Heterozygosity")
	
	#calculate contamination score, this applies a binomial test to read counts from heterozygous genotypes
	#the contamination score is the proportion of heterozygous genotypes that failed the binomial test for each sample
	
	#function to create hetMatrix, 1 is heterozygous, 0 is homozygous
	idHets<-function(genos){
	  alleles<-str_split(genos,",")
	  hetCount<-unlist(lapply(alleles,function(x) length(unique(x))))
	  hetCount[hetCount!=2]<-0
	  hetCount[hetCount==2]<-1
	  return(hetCount)
	}

	#function to run binomial test
	binomTest<-function(reads){
	  A1<-as.numeric(str_split_fixed(reads,",",2)[,1])
	  A2<-as.numeric(str_split_fixed(reads,",",2)[,2])
	  tot<-A1+A2

	  if(tot!=0){
		result<-binom.test(A1, tot, 0.5, alternative=c("two.sided"), conf.level = 0.95)
		return(result$p.value)
	  }else{
		return(NA)
	  }
	}

	#function to manage binomial test
	testHet<-function(reads){
	  binomTest_results<-unlist(lapply(reads,binomTest))
	  numOutlier<-sum(binomTest_results<=0.05,na.rm=TRUE)
	  numHet<-sum(!is.na(binomTest_results))
	  #result is number of genotypes that failed binomial test over total number of heterozygous genotypes for each sample
	  result<-numOutlier/numHet
	  return(result)
	}

	#make matrix where heterozygous genotypes are 1 and homozygous genotypes are 0
	hetMatrix<-apply(genotypes,2,function(x){idHets(x)})

	#split reads into allele 1 and allele 2
	allele1<-apply(alleleReads,2,function(x) as.numeric(str_split_fixed(x,",",2)[,1]))
	allele2<-apply(alleleReads,2,function(x) as.numeric(str_split_fixed(x,",",2)[,2]))

	#multiply by het matrix to keep only counts from heterozygous genotypes
	allele1HetCounts<-allele1*hetMatrix
	allele2HetCounts<-allele2*hetMatrix

	#recombine counts so only heterozygous genotypes from original count data are retained
	combinedHetCounts<-paste(allele1HetCounts,allele2HetCounts,sep=",")
	#reset dimensions and reassign column names
	dim(combinedHetCounts)<-c(dim(allele1HetCounts)[1],dim(allele1HetCounts)[2])
	colnames(combinedHetCounts)<-colnames(allele1HetCounts)

	#run function to get heterozygous contamination score for all samples
	hetContaminationResults<-apply(combinedHetCounts,2,testHet)
	hetContaminationResults<-data.frame(sample=names(hetContaminationResults),conScore=hetContaminationResults,stringsAsFactors=FALSE,row.names=NULL)
	
	sampleSummary<-merge(genotypeRate_results,heterozygosity_results)
	sampleSummary<-merge(sampleSummary,hetContaminationResults)
	return(sampleSummary)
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



#function to compare genotypes between all pairs of samples
#input format: rows are loci, columns are samples, alleles are 0 and 1, missing genotypes are NA
#heterozygous calls must be consistent within a locus, ie all 0/1, no 1/0
IDduplicateSamples<-function(genotypes,MAF=NULL){
  #function to calculate MAF
  calcMAF<-function(locusGenos){
    allele1Counts<-sum(str_count(locusGenos,"0"),na.rm=TRUE)
    allele2Counts<-sum(str_count(locusGenos,"1"),na.rm=TRUE)
    allele1Freq<-allele1Counts/sum(allele1Counts,allele2Counts)
    if(allele1Freq>0.5){
      MAF<-1-allele1Freq
    }else{
      MAF<-allele1Freq
    }
    return(MAF)
  }
  
  #filter loci using MAF if threshold is specified
  if(!is.null(MAF)){
    #calculate MAF
    message(paste("MAF threshold applied:",MAF,"MAF",sep=" "))
    message("calculating MAF")
    locusMAF<-pbapply(genotypes,1,calcMAF)
    #convert to dataframe
    locusMAF<-data.frame(locus_ID=names(locusMAF),MAF=locusMAF,row.names=NULL)
    locusMAF$locus_ID<-as.character(locusMAF$locus_ID)
    #filter loc based on MAF threshold
    genotypes<-genotypes[rownames(genotypes)%in%locusMAF$locus_ID[locusMAF$MAF>=MAF],]
  }else{
    message("No MAF threshold applied, using all loci")
  }
  
  #make matrix of called vs NA genotypes for faster counting of missing data
  genotypes_NAmatrix<-genotypes
  genotypes_NAmatrix[!is.na(genotypes_NAmatrix)]<-0
  genotypes_NAmatrix[is.na(genotypes_NAmatrix)]<-1
  class(genotypes_NAmatrix)<-"numeric"
  
  #identify all unique pairs of samples
  allPairs<-combn(dim(genotypes)[2], 2)
  ncombo<-dim(allPairs)[2]
  nloci<-dim(genotypes)[1]
  message(paste("number of samples:",dim(genotypes)[2],sep=" "))
  message(paste("number of loci:",nloci,sep=" "))
  message(paste("number of sample pairs:",ncombo,sep=" "))
  #reshape into 2xn matrix
  allPairs<-matrix(allPairs,nrow=2)
  
  #function to compare genotypes
  compareGenos<-function(samplePair){
    #count number of loci that are genotyped in both samples
    NAcounts<-genotypes_NAmatrix[,samplePair[1]]+genotypes_NAmatrix[,samplePair[2]]
    sharedCounts<-nloci-(sum(NAcounts)-sum(NAcounts[NAcounts==2])/2)
    #count number of loci with genotypes that match in both samples
    genotypeMatches<-sum(genotypes[,samplePair[1]]==genotypes[,samplePair[2]],na.rm=TRUE)
    #return counts of genotype matches and shared loci
    return(c(genotypeMatches,sharedCounts))
  }
  
  #do all pairwise sample comparisons
  message("comparing genotypes")
  matches<-pbapply(allPairs,2,compareGenos)
  
  #make dataframe of results
  comparisonResults<-data.frame(matrix(NA,nrow=dim(allPairs)[2],ncol=7))
  colnames(comparisonResults)<-c("Sample1","Sample2","matchedGenotypes","commonGenotypes","proportionMatch","proportionCommon","totalLoci")
  comparisonResults$Sample1<-colnames(genotypes)[allPairs[1,]]
  comparisonResults$Sample2<-colnames(genotypes)[allPairs[2,]]
  comparisonResults$matchedGenotypes<-matches[1,]
  comparisonResults$commonGenotypes<-matches[2,]
  comparisonResults$proportionMatch<-comparisonResults$matchedGenotypes/comparisonResults$commonGenotypes
  comparisonResults$proportionCommon<-comparisonResults$commonGenotypes/nloci
  comparisonResults$totalLoci<-nloci
  return(comparisonResults)
}





