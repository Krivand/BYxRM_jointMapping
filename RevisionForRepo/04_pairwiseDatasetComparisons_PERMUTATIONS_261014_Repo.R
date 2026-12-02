library(tidyverse)
library(readxl)
library(GenomicRanges)
#library(pheatmap)
#library(RColorBrewer)
#library(ggbeeswarm)
library(qvalue)
library(lme4)
#library(grid)
library(lmerTest)
library(future.apply)

# paths are set to MSI, GDrive paths are commented out
load("data/qtls_list_260819.RDa")

# chop down to only the QTL lists (no "specific" loci, joint loci, etc)
qtls_list <- qtls_list[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Parts_2014", "Brion_2020_mRNA", "Brion_2020_protein")]

geneAnnotation <- data.frame(read_xlsx("data/yeastGenes_SGD_240227.xlsx"))
rownames(geneAnnotation) <- geneAnnotation$geneID

# make GRanges for all QTL sets
# preservse direction as strand, attach gene names to chromosomes to allow matching on the full sets
# add a padder to prevent non-overlap of very narrow QTLs
qtlGRanges <- list()
for(i in names(qtls_list)){
  print(i)
  padder = 10000
  thisQTLGranges <- GRanges(seqnames = str_c(qtls_list[[i]]$CI_chr, qtls_list[[i]]$gene_ID, sep="_"),
                            ranges=IRanges(qtls_list[[i]]$CI_min_base - padder, qtls_list[[i]]$CI_max_base + padder),
                            strand=case_when(
                              sign(qtls_list[[i]]$cor_coef) > 0 ~ "+",
                              sign(qtls_list[[i]]$cor_coef) < 0 ~ "-")
                            )
  mcols(thisQTLGranges)$gene <- qtls_list[[i]]$gene_ID
  mcols(thisQTLGranges)$LOD <- qtls_list[[i]]$LOD
  mcols(thisQTLGranges)$cis <- qtls_list[[i]]$cis
  mcols(thisQTLGranges)$peakMarker <- qtls_list[[i]]$marker_name
  mcols(thisQTLGranges)$r <- qtls_list[[i]]$cor_coef
  qtlGRanges[[i]] <- thisQTLGranges
}

# extract genes measured in the various datasets
datDir <- "data/"
allGeneNamesList <- list()
for(thisDat in c("Albert_2018", "Brem_2002", "Brem_2005", "Foss_2011", "GrossbachPRT_2022", "GrossbachRNA_2022", "Khan_2009", "Picotti_2013", "SmithEth_2008", "SmithGlc_2008")){
  #for(thisDat in c("Brem_2005")){
  load(str_c(datDir, thisDat, ".rda"))
  theseGenes <- get(thisDat)
  allGeneNamesList[[thisDat]] <- colnames(theseGenes$pheno)
}
names(allGeneNamesList) <- c("Albert_2018", "Brem_2002", "Brem_2005", "Foss_2011", "Grossbach_2022_protein", "Grossbach_2022_mRNA", "Khan_2009", "Picotti_2013", "Smith_2008_Ethanol", "Smith_2008_Glucose")


#albert14GeneInfo <- read_xlsx("../forRepo/data/41586_2014_BFnature12904_MOESM49_ESM.xlsx")
albert14GeneInfo <- read_xlsx("data/41586_2014_BFnature12904_MOESM49_ESM.xlsx")
allGeneNamesList[["Albert_2014"]] <- albert14GeneInfo$ORF[albert14GeneInfo$`reasonExcluded?` == "NA"]
Albert14_localGenes <- albert14GeneInfo$ORF[albert14GeneInfo$`localExperiment?` == "yes"]
allGeneNamesList[["Brion_2020_mRNA"]] <- c("YGL202W", "YDR099W", "YDL022W", "YKR080W", "YKL035W", "YJR048W", "YGL055W", "YLL028W", "YLR286C", "YOR293W") # just type in all 10 manually here
allGeneNamesList[["Brion_2020_protein"]] <- c("YGL202W", "YDR099W", "YDL022W", "YKR080W", "YKL035W", "YJR048W", "YGL055W", "YLL028W", "YLR286C", "YOR293W") # just type in all 10 manually here

# Parts14
allGeneNamesList[["Parts_2014"]] <- unique(qtls_list[["Parts_2014"]]$gene_ID)

# also load the p-values, for pi1 (big file)
load("data/gene_marker_pvals_251022.rda")
# and the association statistics the p-values, for effect correlations (big file)
load("data/gene_marker_associations.rda")

# update names. BE VERY CAREFUL HERE
names(gene_marker_pvals) <- c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "AlbertAlt_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")
names(gene_marker_associations) <- c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "AlbertAlt_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")

# lookup table for which loci to exclude if they don't segregate in the target dataset
# best to make this a list of technical markers each dataset has, and then exclude any that do not agree

techMarkers <- c("YCL018W", "YCR039C", "YEL021W", "YBR158W", "YNL132W")
names(techMarkers) <- c("LEU2", "MAT", "URA3", "AMN1", "KRE33")

techMarkerList <- list()
techMarkerList[["Brem_2002"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Brem_2005"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Smith_2008_Glucose"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Smith_2008_Ethanol"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Khan_2009"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Foss_2011"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Picotti_2013"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Grossbach_2022_mRNA"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Grossbach_2022_protein"]] <- c("LEU2", "URA3", "AMN1", "MAT")
techMarkerList[["Albert_2018"]] <- c("MAT", "KRE33")
techMarkerList[["Albert_2014"]] <- c()
techMarkerList[["Parts_2014"]] <- c()
techMarkerList[["Brion_2020_mRNA"]] <- c()
techMarkerList[["Brion_2020_protein"]] <- c()



##########################
# a function that takes a query and a target and reports various overlaps
# needs NAMES to be supplied (not datasets directly) so that it can use the gene name lists

datasetOverlap_PERM <- function(x, y, cisOrTransOnly=NA){
  # pull the two datasets
  xDat <- qtlGRanges[[x]]
  yDat <- qtlGRanges[[y]]
  if(!is.na(cisOrTransOnly)){
    if(cisOrTransOnly == "cis"){
      xDat <- xDat[xDat$cis]
      yDat <- yDat[yDat$cis]
    }
    if(cisOrTransOnly == "trans"){
      xDat <- xDat[!xDat$cis]
      yDat <- yDat[!yDat$cis]
    }
  }
  # reduce x to genes that were measured in y
  xDat <- xDat[xDat$gene %in% allGeneNamesList[[y]]]

  # exclude technical markers that do not exist in the target set
  excludeMarkers <- techMarkerList[[x]][which(!techMarkerList[[x]] %in% techMarkerList[[y]])]
  if(length(excludeMarkers > 0)){
    excludeMarkerGRs <- GRanges(seqnames = geneAnnotation[techMarkers[excludeMarkers],"chr"],
                                ranges=IRanges(geneAnnotation[techMarkers[excludeMarkers],"start"], geneAnnotation[techMarkers[excludeMarkers],"end"]))
    # need to make a new xDat where the seqnames are just chrs, not chr_gene
    xDat2 <- GRanges(seqnames=str_split_i(as.character(seqnames(xDat)), "_", 1), ranges=ranges(xDat))
    xDat <- xDat[countOverlaps(xDat2, excludeMarkerGRs, ignore.strand=TRUE) == 0]
  }
    
  # more exclusions based on the specific datasets compared
  if (y %in% c("Brion_2020_protein", "Brion_2020_mRNA", "Parts_2014")){xDat <- xDat[!xDat$cis]}
  if (x %in% c("Brion_2020_protein", "Brion_2020_mRNA", "Parts_2014")){xDat <- xDat[!xDat$cis]}
  if (y == "Albert_2014"){xDat <- xDat[!xDat$cis | (xDat$cis & xDat$gene %in% Albert14_localGenes)]}
  if (x == "Albert_2014"){xDat <- xDat[!xDat$cis | (xDat$cis & xDat$gene %in% Albert14_localGenes)]}
  
  xDatStrongest <- xDat[xDat$LOD >= quantile(xDat$LOD, 0.8)]
  
  #########
  # HERE GOES THE PERMUTATION
  # swap the gene IDs in the target Data
  yGenes <- yDat$gene
  yGenes <- sample(yGenes)
  yDat$gene <- yGenes
  newSeqnames <- str_c(str_split_i(as.character(seqnames(yDat)), "_", 1), yGenes, sep="_")
  seqlevels(yDat) <- unique(c(seqlevels(yDat), newSeqnames))
  #seqnames(yDat) <- newSeqnames
  seqnames(yDat)[seq_along(yDat)] <- newSeqnames
  ######
  
  # determine overlap
  # Note: the suppressWarnings here is because the "chromosome" names in the two comapred sets are not the same. This is because we format them "CHR_GENE". Not all chr-gene pairings in one dataset will exist in the other, hence the warning
  numberOverlapsWithStrand <- suppressWarnings(countOverlaps(xDat, yDat, ignore.strand=FALSE))
#  numberOverlapsSansStrand <- suppressWarnings(countOverlaps(xDat, yDat, ignore.strand=TRUE))
  numberOverlapsStrongest <- suppressWarnings(countOverlaps(xDatStrongest, yDat, ignore.strand=FALSE))

  ret <- c(
      length(numberOverlapsWithStrand), length(which(numberOverlapsWithStrand > 0)), length(which(numberOverlapsWithStrand > 0)) / length(numberOverlapsWithStrand),
      NA, NA, # turns out I had three NAs here, which threw the column assignments out of alignment...
      #length(which(numberOverlapsSansStrand > 0)), length(which(numberOverlapsSansStrand > 0)) / length(numberOverlapsWithStrand),
      length(numberOverlapsStrongest), length(which(numberOverlapsStrongest > 0)), length(which(numberOverlapsStrongest > 0))/ length(numberOverlapsStrongest),
      NA, NA, NA, NA, NA # these are for pi1 and the correlation results
    )
  names(ret) <- c("numberOfQTLs", "overlapsWithStrand", "fractionOverlapsWithStrand", "overlapsSansStrand", "fractionOverlapsSansStrand", "numberOfStrongQTLs", "overlapsStrong", "fractionOverlapsStrong", "pi1", "effectCor_Rho", "effectCor_P", "effectCorStrong_Rho", "effectCorStrong_P")
  
  # pi1 and correlations
  if (y %in% names(gene_marker_pvals) & length(xDat) >= 80){ # initially set to 100, but Foss11 has many comparions just over 80 and under 100, so lots of pi1 gets lost here
    yPVals <- gene_marker_pvals[[y]]
    yR <- gene_marker_associations[[y]]$r
    
    ###############
    # HERE GOES THE PERMUTATION
    permGenesForMatrix <- sample(rownames(yPVals))
    rownames(yPVals) <- permGenesForMatrix
    rownames(yR) <- permGenesForMatrix

    # needed for AB18, split off the allele bases
    colnames(yPVals) <- str_split_i(colnames(yPVals), "_", 1)
    colnames(yR) <- str_split_i(colnames(yR), "_", 1)
    # need to find the closest marker in y to the max QTL marker
    # (can use the same closests marker for correlations)
    yMarkersGR <- GRanges(seqnames = str_split_i(colnames(yPVals), ":", 1), ranges=IRanges(as.numeric(str_split_i(colnames(yPVals), ":", 2)), as.numeric(str_split_i(colnames(yPVals), ":", 2))))
    peakMarkersGR <- GRanges(seqnames = str_split_i(xDat$peakMarker, ":", 1), ranges=IRanges(as.numeric(str_split_i(xDat$peakMarker, ":", 2)), as.numeric(str_split_i(xDat$peakMarker, ":", 2))))
    closestMarkers <- nearest(peakMarkersGR, yMarkersGR)
    peakMarkersGR_Strong <- GRanges(seqnames = str_split_i(xDatStrongest$peakMarker, ":", 1), ranges=IRanges(as.numeric(str_split_i(xDatStrongest$peakMarker, ":", 2)), as.numeric(str_split_i(xDatStrongest$peakMarker, ":", 2))))
    closestMarkers_Strong <- nearest(peakMarkersGR_Strong, yMarkersGR)
    pValsAtPeaks <- sapply(1:length(xDat), function(i){yPVals[xDat$gene[i], closestMarkers[i]]})
    #hist(pValsAtPeaks, breaks=20)
    # the lambda trick here was necessary due to going from Brem05 to Khan09: only 101 p-values, heavily skewed to small values
    # see Sean Hackett here: https://github.com/StoreyLab/qvalue/issues/19 "The problem is that there are no p-values greater than one of the values of lambda used to fit the smoothing spline to estimate pi0"
    #print(summary(pValsAtPeaks))
    this_pi0 <- try(qvalue(pValsAtPeaks)$pi0, silent = TRUE)
    if ("try-error" %in% class(this_pi0)) {
      #this_pi0 <- qvalue(pValsAtPeaks, lambda = seq(0.05, max(pValsAtPeaks) - 0.01, 0.05))$pi0 # this does not work for a dataset referring to itself since the max p-value is sometimes too small
      this_pi0 <- qvalue(c(pValsAtPeaks, 1))$pi0
    }
    ret["pi1"] <- 1-this_pi0
    
    # correlations
    y_rAtPeaks <- sapply(1:length(xDat), function(i){yR[xDat$gene[i], closestMarkers[i]]})
    x_rAtPeaks <- xDat$r
    corTest <- cor.test(y_rAtPeaks, x_rAtPeaks, method="s")
    
    y_rAtPeaks_Strong <- sapply(1:length(xDatStrongest), function(i){yR[xDatStrongest$gene[i], closestMarkers_Strong[i]]})
    x_rAtPeaks_Strong <- xDatStrongest$r
    corTest_Strong <- cor.test(y_rAtPeaks_Strong, x_rAtPeaks_Strong, method="s")
    
    #plot(x_rAtPeaks, y_rAtPeaks); abline(v=0, lty=2); abline(h=0, lty=2)
    #points(x_rAtPeaks_Strong, y_rAtPeaks_Strong, col="#FF000066", pch=16)
    ret["effectCor_Rho"] <- corTest$est
    ret["effectCor_P"] <- corTest$p.value
    ret["effectCorStrong_Rho"] <- corTest_Strong$est
    ret["effectCorStrong_P"] <- corTest_Strong$p.value
    
  }
  
  ret
}

# example runs
datasetOverlap_PERM("Parts_2014", "Albert_2018")
datasetOverlap_PERM("Brion_2020_protein", "Brion_2020_mRNA")
# positive effect correlation!

# wrapper for multiple permutations
datasetOverlap_PERM_WRAPPER <- function(x, y, nPerm=3){
  sapply(1:nPerm, function(i){
    thisRet <- datasetOverlap_PERM(x, y)
    #thisRet["fractionOverlapsWithStrand"]
    thisRet[c("fractionOverlapsWithStrand", "fractionOverlapsStrong", "pi1", "effectCor_Rho", "effectCor_P")]
  })
}
datasetOverlap_PERM_WRAPPER("Parts_2014", "Albert_2018", 3)

dataPairs <- expand.grid(names(qtlGRanges), names(qtlGRanges))
dataPairs <- dataPairs[,2:1]
names(dataPairs) <- c("fromData", "toData")
#dataPairs <- dataPairs[1:3,]


plan(multicore)

#allComparisonsPERM <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){
allComparisonsPERM <- data.frame(dataPairs, future_apply(dataPairs, 1, function(x){
  datasetOverlap_PERM_WRAPPER(x[1], x[2], 4)
}))

allComparisonsPERM_LIST <- future_sapply(str_c(dataPairs[,1], dataPairs[,2], sep=":"), function(x){
  datasetOverlap_PERM_WRAPPER(str_split_i(x, ":", 1), str_split_i(x, ":", 2), 1000)
}, simplify=FALSE) # this preserves the names, i.e. the two groups compared


#save(allComparisonsPERM, file="R_allComparisonsPERM_261014.RDat")
#save(allComparisonsPERM_LIST, file="R_allComparisonsPERM_LIST_261015_1000perms.RDat")


# load the "real" results
allComparisons <- read.table("allComparisons_260821.txt", sep="\t", header=TRUE)
# these have the same layout as the PERMs, so we can just compare them directly

# what is the overall mean of all non-same comparisons:
summary(allComparisons[allComparisons$toData != allComparisons$fromData, "fractionOverlapsWithStrand"])
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#0.00000 0.07143 0.18750 0.25786 0.39166 1.00000      11
# how many non-NA:
length(which(!(is.na(allComparisons[allComparisons$toData != allComparisons$fromData, "fractionOverlapsWithStrand"]))))
# 171

# more summaries. strong:
summary(allComparisons[allComparisons$toData != allComparisons$fromData, "fractionOverlapsStrong"])
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#0.0000  0.2026  0.3889  0.4444  0.6667  1.0000      11 

# cis, need to read the cis-based table
allComparisonsCIS <- read.table("allComparisons_CIS_260821.txt", sep="\t", header=TRUE)
summary(allComparisonsCIS[allComparisonsCIS$toData != allComparisonsCIS$fromData, "fractionOverlapsWithStrand"])


# also read Krisna's version, which has the power-predicted rediscovery fractions:
allComparisonsKrisna <- read.table("rediscovery_predictions_comparisons.tsv", sep="\t", header=TRUE)

# of course these are not using the same column headers. link them up:
allComparisons_combined <- allComparisons %>% 
  left_join(allComparisonsKrisna, by = join_by(fromData == source_study, toData == target_study))
# unclear if Krisna uses "same direction" as a criterion
# he did not go into X-QTL datasets, which makes sense
# he also did not go out of X-QTL datasets, which also makes sense because the effect size is not known there on the needed scale

# older version, did not use list as output yet
#permResults <- t(sapply(1:nrow(allComparisons), function(i){
#  ret <- c(NA, NA, NA)
#  names(ret) <- c("permP", "permMean", "actual")
#  if(!is.na(allComparisons[i,"fractionOverlapsWithStrand"])){
#    thesePerms <- as.numeric(allComparisonsPERM[i,3:ncol(allComparisonsPERM)])
#    ret[1] <- length(which(thesePerms >= allComparisons[i,"fractionOverlapsWithStrand"])) / (ncol(allComparisonsPERM) - 2)
#    ret[2] <- mean(thesePerms)
#    ret[3] <- allComparisons[i,"fractionOverlapsWithStrand"]
#  }
#  ret
#}))

load("R_allComparisonsPERM_LIST_261015_1000perms.RDat")
# first compute p-values and means for each, then attach them
permResults <- t(sapply(names(allComparisonsPERM_LIST), function(i){
  print(i)
  thisFromSet <- str_split_i(i, ":", 1)
  thisToSet <- str_split_i(i, ":", 2)
  # pull the actual result for these dataset combo
  thisActual <- allComparisons_combined[allComparisons_combined$fromData == thisFromSet & allComparisons_combined$toData == thisToSet,]
  #print(thisActual[,"fractionOverlapsWithStrand"])
  ret <- c(NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA, NA)
  names(ret) <- c("permP_fractionOverlap", "permMean_fractionOverlap", "actual_fractionOverlap", 
                  "permP_fractionOverlapStrong", "permMean_fractionOverlapStrong", "actual_fractionOverlapStrong",
                  "permP_pi1", "permMean_pi1", "actual_pi1",
                  "permP_cor", "permMean_cor", "actual_cor")

    thesePerms <- allComparisonsPERM_LIST[[i]]
    if (!is.na(thisActual[,"fractionOverlapsWithStrand"])){
      tPFOwS <- thesePerms["fractionOverlapsWithStrand",]
      ret["permP_fractionOverlap"] <- length(which(thesePerms["fractionOverlapsWithStrand",] >= thisActual[,"fractionOverlapsWithStrand"])) / ncol(thesePerms)
      ret["permMean_fractionOverlap"] <- mean(thesePerms["fractionOverlapsWithStrand",])
      ret["actual_fractionOverlap"] <- thisActual[,"fractionOverlapsWithStrand"]
    }
    if (!is.na(thisActual[,"fractionOverlapsStrong"])){
      ret["permP_fractionOverlapStrong"] <- length(which(thesePerms["fractionOverlapsStrong",] >= thisActual[,"fractionOverlapsStrong"])) / ncol(thesePerms)
      ret["permMean_fractionOverlapStrong"] <- mean(thesePerms["fractionOverlapsStrong",])
      ret["actual_fractionOverlapStrong"] <- thisActual[,"fractionOverlapsStrong"]
    }
    if(!is.na(thisActual[,"pi1"])){
      ret["permP_pi1"] <- length(which(thesePerms["pi1",] >= thisActual[,"pi1"])) / ncol(thesePerms)
      ret["permMean_pi1"] <- mean(thesePerms["pi1",])
      ret["actual_pi1"] <- thisActual[,"pi1"]
      ret["permP_cor"] <- length(which(thesePerms["effectCor_Rho",] >= thisActual[,"effectCor_Rho"])) / ncol(thesePerms)
      ret["permMean_cor"] <- mean(thesePerms["effectCor_Rho",])
      ret["actual_cor"] <- thisActual[,"effectCor_Rho"]
  }
  ret
}))
# interestingly, random pi1s are often quite high, and the observed ones therefore not significant
# happens much more often than for correlation and overlap

# now attach this to the master object and then plot / analyze from there
pR_prepared <- as.data.frame(permResults) %>% tibble::rownames_to_column(var = "temp_id") %>% 
  separate_wider_delim(cols = temp_id, delim = ":", names = c("fromData", "toData"))
    
allComparisons_combined_withPerms <- allComparisons_combined %>% 
  left_join(pR_prepared, by = join_by(fromData, toData))

# now can plot etc
agreementFraction <- "fractionOverlapsWithStrand"
normalizeCounts <- "numberOfQTLs"
agreementCounts <- "overlapsWithStrand"

# what fraction is significant?

# first plot agreement as as function of dataset size
#(with comparisons to same excluded)
length(which((!is.na(allComparisons_combined_withPerms$permP_fractionOverlap)) & allComparisons_combined_withPerms$permP_fractionOverlap < 0.05 & allComparisons_combined_withPerms$fromData != allComparisons_combined_withPerms$toData))
# 136
length(which((!is.na(allComparisons_combined_withPerms$permP_fractionOverlap)) & allComparisons_combined_withPerms$fromData != allComparisons_combined_withPerms$toData))
# 171; same number we have non-NA data for above. good.

ggplot(allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & !is.na(allComparisons_combined_withPerms$permP_fractionOverlap),], aes(x = log10(numberOfQTLs+1), y = -log10(permP_fractionOverlap+(1/1000)))) +
  #geom_point(aes(fill=(permP_fractionOverlapStrong < 0.05)), shape = 21, color="black") +
  geom_point(aes(color=(permP_fractionOverlap < 0.05)), shape = 21) +
  #scale_fill_manual(values = c("TRUE" = "#FF000044", "FALSE" = "white"), labels = c("TRUE" = "p < 0.05", "FALSE" = "N.S."), name = "Significant?") +
  scale_color_manual(values = c("TRUE" = "orange", "FALSE" = "blue"), labels = c("TRUE" = "p < 0.05", "FALSE" = "not significant"), name = "Significant?") +
  labs(y = "-log10(p-value) for fraction of matching QTLs", x = "Number of QTLs") + scale_x_continuous(breaks = c(0, 1, 2, 3, 4), labels = c(1, 10, 100, 1000, 10000)) +
  geom_abline(intercept = -log10(0.05 + 1/1000), slope = 0, linetype = "dashed") +
  theme_bw(base_size = 14)
# saved as 6 x 4.7 pdf
# non-significant p-values enriched for small comparisons
length(which(allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & allComparisons_combined_withPerms$permP_fractionOverlap > 0.05 & !is.na(allComparisons_combined_withPerms$permP_fractionOverlap)))
# 35 nonsigs
length(which(allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & allComparisons_combined_withPerms$permP_fractionOverlap > 0.05 & (!is.na(allComparisons_combined_withPerms$permP_fractionOverlap))  & allComparisons_combined_withPerms$numberOfQTLs < 100))
# 32 nonsigs with < 100 QTLs
length(which(allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & (!is.na(allComparisons_combined_withPerms$permP_fractionOverlap))  & allComparisons_combined_withPerms$numberOfQTLs > 100))
# 80 comparisons with > 100 QTLs
length(which(allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & allComparisons_combined_withPerms$permP_fractionOverlap < 0.05 & (!is.na(allComparisons_combined_withPerms$permP_fractionOverlap))  & allComparisons_combined_withPerms$numberOfQTLs > 100))
# 77 of these are significant (96.25%)

ggplot(allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData,], aes(x = fractionOverlapsWithStrand, y = permP_fractionOverlap)) +
  geom_point(aes(size=.data[[normalizeCounts]], color=(permP_fractionOverlap < 0.05)), shape = 21) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  ) +
  #scale_fill_manual(values = c("TRUE" = "#FF000044", "FALSE" = "white"), labels = c("TRUE" = "p < 0.05", "FALSE" = "N.S."), name = "Significant?") +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "darkgrey"), labels = c("TRUE" = "p < 0.05", "FALSE" = "N.S."), name = "Significant?") +
  labs(y = "P-value for fraction of matching QTLs", x = "Fraction of matching QTLs") +
  theme_bw(base_size = 14)



# now bring in the expected/observed
#ggplot(allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData,], aes(x = predicted_rediscovery_fraction_80pct_effect, y = observed_rediscovery_fraction)) +
ggplot(allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData,], aes(x = predicted_rediscovery_fraction_80pct_effect, y = observed_rediscovery_fraction)) +
  #geom_point(aes(size=.data[[normalizeCounts]], color=(permP_fractionOverlap < 0.05), fill=analyteCombo, alpha=0.2), shape = 21) +
  #geom_point(aes(size=.data[[normalizeCounts]], color=(permP_fractionOverlap < 0.05)), shape = 21) +
  geom_point(aes(size=.data[[normalizeCounts]], fill=analyteCombo, alpha=0.4), shape = 21) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  ) +
  #scale_color_manual(values = c("TRUE" = "red", "FALSE" = "darkgrey"), labels = c("TRUE" = "p < 0.05", "FALSE" = "N.S."), name = "Significant?") +
  labs(y = "Observed fraction of matching QTLs", x = "Predicted fraction of matching QTLs") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
  theme_bw(base_size = 14)
# no obvious pattern such that the highest predictions would be nonsig

# also not many nonsigs here, because the smaller sets were often X-QTL and excluded from the power simulations:
length(which(allComparisons_combined_withPerms$permP_fractionOverlap < 0.05 & !is.na(allComparisons_combined_withPerms$predicted_rediscovery_fraction_80pct_effect) & allComparisons_combined_withPerms$fromData != allComparisons_combined_withPerms$toData))
#83  
length(which(!is.na(allComparisons_combined_withPerms$predicted_rediscovery_fraction_80pct_effect) & allComparisons_combined_withPerms$fromData != allComparisons_combined_withPerms$toData))
# out of 90, so only 7 nonsigs here  
# permutations don't meaningfully constrain the analysis space here

# what is the typical gap between expected/observed?
aCwP <- allComparisons_combined_withPerms[allComparisons_combined_withPerms$fromData != allComparisons_combined_withPerms$toData,]
summary(aCwP$observed_rediscovery_fraction / aCwP$predicted_rediscovery_fraction_80pct_effect)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#0.1454  0.3467  0.5396  0.6469  0.7701  2.6430      92
summary(aCwP$observed_rediscovery_fraction / aCwP$predicted_rediscovery_fraction_full_effect)
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#0.07222 0.19295 0.33594 0.38850 0.53606 1.21190      92 

cor.test(aCwP$observed_rediscovery_fraction , aCwP$predicted_rediscovery_fraction_80pct_effect)
# r = 0.83, p < 2.2e-16

cor.test(aCwP$observed_rediscovery_fraction , aCwP$predicted_rediscovery_fraction_full_effect)
# r = 0.73, p = 3.9e-16

# do the bubble plots look better with significance as color?
# bubble bee plots
if (agreementFraction != "pi1"){
  plotModel <- glmer(
    cbind(get(agreementCounts), get(normalizeCounts) - get(agreementCounts)) ~ analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = allComparisons[allComparisons$toData != allComparisons$fromData,], control = glmerControl(optimizer = "bobyqa")
  )
}
if (agreementFraction %in% c("pi1", "effectCor_Rho", "effectCorStrong_Rho")){
  plotModel <- lmer(get(agreementFraction) ~ analyteCombo + (1|fromData) + (1|toData), data = allComparisons[allComparisons$toData != allComparisons$fromData,])
}
# estimates are log odds
# https://stats.oarc.ucla.edu/r/dae/logit-regression/
# https://stats.oarc.ucla.edu/other/mult-pkg/faq/general/faq-how-do-i-interpret-odds-ratios-in-logistic-regression/
# https://stats.oarc.ucla.edu/r/dae/logit-regression/ they add the SE and THEN plogis in this
plotBase <- (fixef(plotModel)[1])
plotMeans <- c(plotBase, plotBase + fixef(plotModel)[2], plotBase + fixef(plotModel)[3], plotBase + fixef(plotModel)[4])
plotSE <- summary(plotModel)$coefficients[, "Std. Error"]
#plotMeansDF <- data.frame(xSpot = 1:4, plotMeans1 = plotMeans, plotSE <- plotSE)

if (agreementFraction != "pi1"){
  plotMeansDF <- data.frame(xSpot = 1:4, plotMeans1 = plogis(plotMeans), plotSE1 = plogis(plotMeans + plotSE), plotSE2 = plogis(plotMeans - plotSE))
  yLabel <- "Fraction of overlapping QTLs"
}
if (agreementFraction %in% c("pi1", "effectCor_Rho", "effectCorStrong_Rho")){
  plotMeansDF <- data.frame(xSpot = 1:4, plotMeans1 = plotMeans, plotSE1 = plotMeans + plotSE, plotSE2 = plotMeans - plotSE)
  yLabel <- agreementFraction
}


ggplot(allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData,], aes(x = analyteCombo, y = .data[[agreementFraction]])) +
  geom_quasirandom(aes(size=.data[[normalizeCounts]], color=(permP_fractionOverlap < 0.05)), shape = 21) +
  #geom_quasirandom(aes(fill=mediumSame, size=.data[[normalizeCounts]]), shape = 21, stroke=0, alpha=0.8) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  ) +
  #scale_fill_discrete(name = "Media", labels = c("Different", "Same")) +
  scale_color_manual(values = c("TRUE" = "red", "FALSE" = "darkgrey"), labels = c("TRUE" = "p < 0.05", "FALSE" = "N.S."), name = "Significant?") +
  geom_segment(
    data = plotMeansDF, # Use the summary data frame
    #aes(x = xSpot - 0.45, xend = xSpot + 0.45, y = plogis(plotMeans1), yend = plogis(plotMeans1)),
    aes(x = xSpot - 0.45, xend = xSpot + 0.45, y = plotMeans1, yend = plotMeans1),
    color = "grey20", linewidth = 2, linetype = "solid"
  ) +
  geom_segment(
    data = plotMeansDF, # Use the summary data frame
    #aes(x = xSpot, xend = xSpot, y = plogis(plotMeans1 + plotSE), yend = plogis(plotMeans1 - plotSE)),
    aes(x = xSpot, xend = xSpot, y = plotSE1, yend = plotSE2),
    color = "grey20", linewidth = 1, linetype = "solid"
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Analyte combination: from_to", y = yLabel) +
  theme_bw(base_size = 14) + theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank()) 

# highlighting significance does not make this prettier
# maybe just remove the X-QTL outlines and media colors



# hmmm, what happens if we throw out the nonsig comparisons? they are all the worst agreements in p-p
# pairwise comparisons
analyteComboPairs <- data.frame(t(combn(unique(allComparisons_combined_withPerms$analyteCombo), 2)))
ret <- apply(analyteComboPairs, 1, function(x){
  thisDat <- allComparisons_combined_withPerms[allComparisons_combined_withPerms$toData != allComparisons_combined_withPerms$fromData & allComparisons_combined_withPerms$analyteCombo %in% x,]
  print(dim(thisDat))
  thisDat <- thisDat[thisDat$permP_fractionOverlap < 0.05,] # exclude nonsig
  thisDat <- thisDat[thisDat$toData != "Albert_2018" & thisDat$fromData != "Albert_2018",] # exclude AB18 completely
  print(dim(thisDat))
  
  pi_P <- NA
  try({
    pi1ModelFull <- lmer(pi1 ~ mediumSame + containsXQTL + analyteCombo + (1|fromData) + (1|toData), data = thisDat)
    pi1ModelReduced <- lmer(pi1 ~ mediumSame + containsXQTL + (1|fromData) + (1|toData), data = thisDat)
    pi_P <- anova(pi1ModelFull, pi1ModelReduced)$P[2]
  })
  
  cor_P <- NA
  try({
    corModelFull <- lmer(effectCor_Rho ~ mediumSame + containsXQTL + analyteCombo + (1|fromData) + (1|toData), data = thisDat)
    corModelReduced <- lmer(effectCor_Rho ~ mediumSame + containsXQTL + (1|fromData) + (1|toData), data = thisDat)
    cor_P <- anova(corModelFull, corModelReduced)$P[2]
  })
  
  allQTLsFull <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + containsXQTL + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTLsReduced <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + containsXQTL + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTL_P <- anova(allQTLsFull, allQTLsReduced)$P[2]
  
  strongQTLsFull <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ mediumSame + containsXQTL + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTLsReduced <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ mediumSame + containsXQTL + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTL_P <- anova(strongQTLsFull, strongQTLsReduced)$P[2]
  ret <- c(pi_P, cor_P, allQTL_P, strongQTL_P)
  ret
})
colnames(ret) <- str_c(analyteComboPairs[,1], analyteComboPairs[,2], sep=":")
rownames(ret) <- c("pi1_p", "cor_p", "allQTL_p", "strong_QTL_p")

t(ret)
# excluding the nonsig ones does not lead to group differences:
#pi1_p     cor_p  allQTL_p strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.3957534 0.1066170 0.9147176    0.6403936
#mRNA_mRNA:protein_mRNA       0.4601164 0.2527918 0.3429922    0.1426300
#mRNA_mRNA:protein_protein    0.8521366 0.1771134 0.4442372    0.8203096
#mRNA_protein:protein_mRNA    0.1579325 0.8223407 0.3436088    0.3686104
#mRNA_protein:protein_protein 0.8601999 0.7674684 0.6736153    0.6568841
#protein_mRNA:protein_protein 0.6074833 0.6997289 0.2826066    0.3334496

# excluding AB18 completely (but keeping the nonsig ones in):
#pi1_p      cor_p  allQTL_p strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.8625270 0.10913974 0.5889316   0.88055548
#mRNA_mRNA:protein_mRNA       0.9644665 0.04852383 0.0891762   0.02155599
#mRNA_mRNA:protein_protein    0.6467060 0.03147443 0.7525021   0.44701459
#mRNA_protein:protein_mRNA    0.5970583 0.91586801 0.1335629   0.17685739
#mRNA_protein:protein_protein 0.9366338 0.80585985 0.8364757   0.35492534
#protein_mRNA:protein_protein 0.8773769 0.76060953 0.1722747   0.22167151

# excluding AB18 and nonsig:
#pi1_p      cor_p   allQTL_p strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.8625270 0.10913974 0.66705375   0.78204710
#mRNA_mRNA:protein_mRNA       0.9630368 0.04585959 0.08236281   0.02105322
#mRNA_mRNA:protein_protein    0.6695774 0.03461547 0.64223182   0.42141018
#mRNA_protein:protein_mRNA    0.6070167 0.91121257 0.14445835   0.18361605
#mRNA_protein:protein_protein 0.9284959 0.81193364 0.96854187   0.39802702
#protein_mRNA:protein_protein 0.9121868 0.82374039 0.16088454   0.21139107



#############################
# stitch mashr in here as well

# read the mashr table
mashrTable <-  read.table("ds_pi_weighted_correlation_matrix.tsv", sep="\t", header=TRUE)
# need to wrangle...
# set one triangle to NA to avoid double counting later
# actually, no, let's not do that. The same comparison needs to be present, say, as an e-p and a p-e
#mashrTable[lower.tri(mashrTable)] <- NA

# fix Krisna's names
colnames(mashrTable) <- c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")
mashrTable$fromData <- colnames(mashrTable)

mashrLonger <- mashrTable %>% pivot_longer(cols = -fromData, names_to = "toData", values_to = "mashCor")

allComparisons_combined_withPerms_withMash <- allComparisons_combined_withPerms %>% 
  left_join(mashrLonger, by = join_by(fromData, toData))

# save this
save(allComparisons_combined_withPerms_withMash, file="R_allComparisons_combined_withPerms_withMash_261102.RDat")
# and write to table that can be used as supplement table
write.table(allComparisons_combined_withPerms_withMash, file="allComparisons_combined_withPerms_withMash_261102.txt", sep="\t", quote=FALSE, col.names = TRUE, row.names=FALSE)


