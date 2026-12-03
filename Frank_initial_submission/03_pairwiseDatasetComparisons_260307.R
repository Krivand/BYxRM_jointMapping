library(tidyverse)
library(readxl)
library(GenomicRanges)
library(pheatmap)
library(RColorBrewer)
library(ggbeeswarm)
library(qvalue)
library(lme4)
library(grid)
library(lmerTest)

load("data/qtls_list_260204.RDa")

# chop down to only the QTL lists (no "specific" loci, joint loci, etc)
qtls_list <- qtls_list[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein")]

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
datDir <- "data/rawData/"
allGeneNamesList <- list()
for(thisDat in c("Albert_2018", "Brem_2002", "Brem_2005", "Foss_2011", "GrossbachPRT_2022", "GrossbachRNA_2022", "Khan_2009", "Picotti_2013", "SmithEth_2008", "SmithGlc_2008")){
  #for(thisDat in c("Brem_2005")){
  load(str_c(datDir, thisDat, ".rda"))
  theseGenes <- get(thisDat)
  allGeneNamesList[[thisDat]] <- colnames(theseGenes$pheno)
}
names(allGeneNamesList) <- c("Albert_2018", "Brem_2002", "Brem_2005", "Foss_2011", "Grossbach_2022_protein", "Grossbach_2022_mRNA", "Khan_2009", "Picotti_2013", "Smith_2008_Ethanol", "Smith_2008_Glucose")


albert14GeneInfo <- read_xlsx("data/41586_2014_BFnature12904_MOESM49_ESM.xlsx")
allGeneNamesList[["Albert_2014"]] <- albert14GeneInfo$ORF[albert14GeneInfo$`reasonExcluded?` == "NA"]
Albert14_localGenes <- albert14GeneInfo$ORF[albert14GeneInfo$`localExperiment?` == "yes"]
allGeneNamesList[["Brion_2020_mRNA"]] <- c("YGL202W", "YDR099W", "YDL022W", "YKR080W", "YKL035W", "YJR048W", "YGL055W", "YLL028W", "YLR286C", "YOR293W") # just type in all 10 manually here
allGeneNamesList[["Brion_2020_protein"]] <- c("YGL202W", "YDR099W", "YDL022W", "YKR080W", "YKL035W", "YJR048W", "YGL055W", "YLL028W", "YLR286C", "YOR293W") # just type in all 10 manually here

# also load the p-values, for pi1 (big file)
load("data/rawData/gene_marker_pvals_251022.rda")
# and the association statistics the p-values, for effect correlations (big file)
load("data/rawData/gene_marker_associations.rda")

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
techMarkerList[["Brion_2020_mRNA"]] <- c()
techMarkerList[["Brion_2020_protein"]] <- c()



##########################
# a function that takes a query and a target and reports various overlaps
# needs NAMES to be supplied (not datasets directly) so that it can use the gene name lists

datasetOverlap <- function(x, y, cisOrTransOnly=NA){
  print(c(x, y))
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
  if (y %in% c("Brion_2020_protein", "Brion_2020_mRNA")){xDat <- xDat[!xDat$cis]}
  if (x %in% c("Brion_2020_protein", "Brion_2020_mRNA")){xDat <- xDat[!xDat$cis]}
  if (y == "Albert_2014"){xDat <- xDat[!xDat$cis | (xDat$cis & xDat$gene %in% Albert14_localGenes)]}
  if (x == "Albert_2014"){xDat <- xDat[!xDat$cis | (xDat$cis & xDat$gene %in% Albert14_localGenes)]}
  
  xDatStrongest <- xDat[xDat$LOD >= quantile(xDat$LOD, 0.8)]
  
  # determine overlap
  # Note: the suppressWarnings here is because the "chromosome" names in the two comapred sets are not the same. This is because we format them "CHR_GENE". Not all chr-gene pairings in one dataset will exist in the other, hence the warning
  numberOverlapsWithStrand <- suppressWarnings(countOverlaps(xDat, yDat, ignore.strand=FALSE))
  numberOverlapsSansStrand <- suppressWarnings(countOverlaps(xDat, yDat, ignore.strand=TRUE))
  numberOverlapsStrongest <- suppressWarnings(countOverlaps(xDatStrongest, yDat, ignore.strand=FALSE))
  #print(numberOverlapsStrongest)
  ret <- c(
      length(numberOverlapsWithStrand), length(which(numberOverlapsWithStrand > 0)), length(which(numberOverlapsWithStrand > 0)) / length(numberOverlapsWithStrand),
      length(which(numberOverlapsSansStrand > 0)), length(which(numberOverlapsSansStrand > 0)) / length(numberOverlapsWithStrand),
      length(numberOverlapsStrongest), length(which(numberOverlapsStrongest > 0)), length(which(numberOverlapsStrongest > 0))/ length(numberOverlapsStrongest),
      NA, NA, NA, NA, NA # these are for pi1 and the correlation results
    )
  names(ret) <- c("numberOfQTLs", "overlapsWithStrand", "fractionOverlapsWithStrand", "overlapsSansStrand", "fractionOverlapsSansStrand", "numberOfStrongQTLs", "overlapsStrong", "fractionOverlapsStrong", "pi1", "effectCor_Rho", "effectCor_P", "effectCorStrong_Rho", "effectCorStrong_P")
  
  # pi1
  # pi1 cannot be done "into" X-QTL data
  # and only makes sense if there is at least, say, 100 QTLs to get a meaningful p-value distribution
  # currently, the 100 threshold excludes Picotti and the two Brions
  # add correlations to this as well, just use the same markers
  if (y %in% names(gene_marker_pvals) & length(xDat) >= 80){ # intitially set to 100, but Foss11 has many comparions just over 80 and under 100, so lots of pi1 gets lost here
    yPVals <- gene_marker_pvals[[y]]
    yR <- gene_marker_associations[[y]]$r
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
    hist(pValsAtPeaks, breaks=20)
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
        
    plot(x_rAtPeaks, y_rAtPeaks); abline(v=0, lty=2); abline(h=0, lty=2)
    points(x_rAtPeaks_Strong, y_rAtPeaks_Strong, col="#FF000066", pch=16)
    ret["effectCor_Rho"] <- corTest$est
    ret["effectCor_P"] <- corTest$p.value
    ret["effectCorStrong_Rho"] <- corTest_Strong$est
    ret["effectCorStrong_P"] <- corTest_Strong$p.value
    
  }
  ret
}

# example runs
datasetOverlap("Brem_2005", "Smith_2008_Glucose")
datasetOverlap("Brion_2020_mRNA", "Smith_2008_Glucose", cisOrTransOnly = "cis")

dataPairs <- expand.grid(names(qtlGRanges), names(qtlGRanges))
dataPairs <- dataPairs[,2:1]
names(dataPairs) <- c("fromData", "toData")
# grab a coffee while this runs, or parallelize it
allComparisons <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2])})))
allComparisonsCis <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2], cisOrTransOnly = "cis")})))
allComparisonsTrans <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2], cisOrTransOnly = "trans")})))

#save(allComparisons, allComparisonsCis, allComparisonsTrans, file="R_allComparisons_all_cis_trans_260414.RDat")


############### 
# CAREFUL:
# keep track here of if we're running all, cis, or trans
# CAREFUL with the override below:
#allComparisonsSAVE <- allComparisons
#allComparisons <- allComparisonsSAVE
#allComparisons <- allComparisonsCis
#allComparisons <- allComparisonsTrans
###############


# annotate allComparisons with analyte combo and whether medium is the same
annotation_data <- data.frame(
  Analyte = factor(c("mRNA", "mRNA", "mRNA", "mRNA", "protein", "protein", "protein", "mRNA", "mRNA", "protein", "protein", "mRNA", "protein")),
  Method = factor(c("QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "X-QTL", "X-QTL", "X-QTL")),
  Medium = factor(c("SC", "SC", "YNB", "YNB Ethanol", "SC", "SC", "SC", "YNB", "SC", "SC", "YNB", "SC", "SC"))
)
rownames(annotation_data) <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein")

allComparisons <- allComparisons %>%
  mutate(
    toData_analyte = annotation_data[toData,"Analyte"],
    fromData_analyte = annotation_data[fromData,"Analyte"],
    toData_medium = annotation_data[toData,"Medium"],
    fromData_medium = annotation_data[fromData,"Medium"],
    analyteCombo = str_c(fromData_analyte, toData_analyte, sep="_"),
    mediumSame = toData_medium == fromData_medium,
    containsXQTL = annotation_data[toData,"Method"] == "X-QTL" | annotation_data[fromData,"Method"] == "X-QTL",
    containsEthanol = annotation_data[toData,"Medium"] == "SC Ethanol" | annotation_data[fromData,"Medium"] == "SC Ethanol"
  )

#write.table(allComparisons, file="allComparisons_260414.txt", row.names=FALSE, quote=FALSE, sep="\t")
#write.table(allComparisons, file="allComparisons_CIS_260414.txt", row.names=FALSE, quote=FALSE, sep="\t")
#write.table(allComparisons, file="allComparisons_TRANS_260414.txt", row.names=FALSE, quote=FALSE, sep="\t")

######################
# CAREFUL
# exclude Brem2002
#allComparisons <- allComparisons[allComparisons$fromData != "Brem_2002" & allComparisons$toData != "Brem_2002",]
# this was for my sanity; looks fine; is not in paper

#####################
# select a quantity to plot / analyze

agreementFraction <- "fractionOverlapsWithStrand"
normalizeCounts <- "numberOfQTLs"
agreementCounts <- "overlapsWithStrand"

# or
agreementFraction <- "fractionOverlapsStrong"
normalizeCounts <- "numberOfStrongQTLs"
agreementCounts <- "overlapsStrong"

# or
agreementFraction <- "pi1"
normalizeCounts <- "numberOfQTLs"
agreementCounts <- "overlapsWithStrand"

# or
agreementFraction <- "effectCor_Rho"
normalizeCounts <- "numberOfQTLs"
agreementCounts <- "overlapsWithStrand"


################
# heatmaps

wide_allComparisons <- pivot_wider(allComparisons, id_cols="fromData", names_from = "toData", values_from={{agreementFraction}})
if (agreementFraction == "pi1"){
  wide_allComparisons <- pivot_wider(allComparisons %>% filter(!fromData %in% c("Brion_2020_mRNA", "Brion_2020_protein", "Picotti_2013")) %>% filter(!toData %in% c("Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein", "Picotti_2013"))
                                     , id_cols="fromData", names_from = "toData", values_from={{agreementFraction}})
}
tempNames <- wide_allComparisons$fromData
wide_allComparisons <- wide_allComparisons %>% dplyr::select(-fromData)
rownames(wide_allComparisons) <- tempNames

customLabels <- matrix(paste(as.matrix(pivot_wider(allComparisons, id_cols="fromData", names_from = "toData", values_from={{agreementCounts}})  %>% dplyr::select(-fromData)),
                      as.matrix(pivot_wider(allComparisons, id_cols="fromData", names_from = "toData", values_from={{normalizeCounts}}) %>% dplyr::select(-fromData)), sep=" / "), nrow=nrow(wide_allComparisons), ncol=ncol(wide_allComparisons))
if (agreementFraction %in% c("pi1", "effectCor_Rho", "effectCorStrong_Rho")){
  customLabels <- round(wide_allComparisons, 2)
}

# for CIS, remove Brion
#wide_allComparisons <- wide_allComparisons[-c(12, 13),-c(12, 13)]
#rownames(wide_allComparisons) <- colnames(wide_allComparisons)
#customLabels <- customLabels[-c(12,13),-c(12,13)]

# for correlations, also remove Picotti as the source and Albert14 as the sink
#wide_allComparisons <- wide_allComparisons[-c(7, 12, 13),-c(11, 12, 13)]
#rownames(wide_allComparisons) <- c(colnames(wide_allComparisons)[-7], "Albert_2014")
#customLabels <- customLabels[-c(7, 12,13),-c(11, 12,13)]

#cbSet2 <- c("#66C2A5FF", "#FC8D62FF", "#8DA0CBFF", "#E78AC3FF", "#A6D854FF", "#FFD92FFF", "#E5C494FF", "#B3B3B3FF")
anno_colors_list <- list(
  Analyte = c(mRNA = "#8DA0CBFF", protein = "#E78AC3FF"),
  Method = c(QTL = "#66C2A5FF", "X-QTL" = "#FFD92FFF"),
  Medium = c(SC = "#FC8D62FF", YNB = "#A6D854FF", "YNB Ethanol" = "#E5C494FF")
)
breaksList <- seq(0, 1, length.out = 101) # for forcing color scale to be 0 to 1

pheatmap(as.matrix(wide_allComparisons), color = rev(colorRampPalette(rev(brewer.pal(n = 9, name = "YlOrRd")))(100)),
         display_numbers = customLabels, number_color = "grey60",
         breaks = breaksList, # Forces range 0-1
         annotation_row = annotation_data, annotation_col = annotation_data, annotation_colors = anno_colors_list,
         main = agreementFraction, labels_row = paste0("from: ", rownames(wide_allComparisons)), labels_col = paste0("to: ", colnames(wide_allComparisons)))


###################
# bubble plots & linear models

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


ggplot(allComparisons[allComparisons$toData != allComparisons$fromData,], aes(x = analyteCombo, y = .data[[agreementFraction]])) +
  #geom_beeswarm(shape = 21) +
  geom_quasirandom(aes(size=.data[[normalizeCounts]], stroke=containsXQTL), shape = 21, color="black") +
  geom_quasirandom(aes(fill=mediumSame, size=.data[[normalizeCounts]]), shape = 21, stroke=0, alpha=0.8) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  ) +
  #scale_fill_discrete(name = "Media", labels = c("Different", "Same")) +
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


# for descriptives in the paper (swap out the comparison to be looked at as needed):
median(allComparisons[(allComparisons$toData != allComparisons$fromData) & allComparisons$analyteCombo == "mRNA_mRNA", agreementFraction], na.rm=TRUE)
summary(allComparisons[(allComparisons$toData != allComparisons$fromData) & allComparisons$analyteCombo == "mRNA_protein" & allComparisons$numberOfQTLs > 9, agreementFraction], na.rm=TRUE)
# for overall weighted means in the text, use the plotMeansDF, which are the same as in the figures
# unweighted quartiles:
quantile(allComparisons[allComparisons$toData_analyte == "protein" & allComparisons$fromData_analyte == "mRNA", "fractionOverlapsWithStrand"], na.rm=TRUE)


# pairwise comparisons
analyteComboPairs <- data.frame(t(combn(unique(allComparisons$analyteCombo), 2)))
ret <- apply(analyteComboPairs, 1, function(x){
  thisDat <- allComparisons[allComparisons$toData != allComparisons$fromData & allComparisons$analyteCombo %in% x,]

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
#                             pi1_p     allQTL_p     strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.4173561 0.9672605    0.6898905
#mRNA_mRNA:protein_mRNA       0.4519435 0.5275638    0.2082134
#mRNA_mRNA:protein_protein    0.8740422 0.5104504    0.9957552
#mRNA_protein:protein_mRNA    0.1732161 0.5715405    0.5938037
#mRNA_protein:protein_protein 0.8577537 0.5325697    0.9028168
#protein_mRNA:protein_protein 0.4790161 0.4094023    0.3875483
# confirmed that neither correlations based on all or on strong QTLs are significant for any of these pairwise comparisons. In paper, show those based on "all"

# CIS
#mRNA_mRNA:mRNA_protein       0.07259686 0.1540822   0.05789187
#mRNA_mRNA:protein_mRNA       0.26488576 0.7640730   0.27832822
#mRNA_mRNA:protein_protein            NA 0.8863594   0.89058095
#mRNA_protein:protein_mRNA    0.03130537 0.4499458   0.15086197
#mRNA_protein:protein_protein         NA 0.1755562   0.05871596
#protein_mRNA:protein_protein         NA 0.9153851   0.97085484

#TRANS
#mRNA_mRNA:mRNA_protein       0.6516399 0.7853066    0.9803495
#mRNA_mRNA:protein_mRNA       0.3678464 0.7265484    0.4756784
#mRNA_mRNA:protein_protein    0.9748619 0.3959983    0.8291081
#mRNA_protein:protein_mRNA    0.2237652 0.5416728    0.5213479
#mRNA_protein:protein_protein 0.6842851 0.5601115    0.7768797
#protein_mRNA:protein_protein 0.5925996 0.3935235    0.3966480


retSameMedium <- apply(analyteComboPairs, 1, function(x){
  thisDat <- allComparisons[allComparisons$toData != allComparisons$fromData & allComparisons$analyteCombo %in% x & allComparisons$mediumSame,]
  
  pi1ModelFull <- lmer(pi1 ~ containsXQTL + analyteCombo + (1|fromData) + (1|toData), data = thisDat)
  pi1ModelReduced <- lmer(pi1 ~ containsXQTL + (1|fromData) + (1|toData), data = thisDat)
  pi_P <- anova(pi1ModelFull, pi1ModelReduced)$P[2]
  
  allQTLsFull <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ containsXQTL + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTLsReduced <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ containsXQTL + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTL_P <- anova(allQTLsFull, allQTLsReduced)$P[2]
  
  strongQTLsFull <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ containsXQTL + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTLsReduced <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ containsXQTL + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTL_P <- anova(strongQTLsFull, strongQTLsReduced)$P[2]
  ret <- c(pi_P, allQTL_P, strongQTL_P)
  ret
})
colnames(retSameMedium) <- str_c(analyteComboPairs[,1], analyteComboPairs[,2], sep=":")
rownames(retSameMedium) <- c("pi1_p", "allQTL_p", "strong_QTL_p")
t(retSameMedium)
#                             pi1_p     allQTL_p     strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.8079675 0.5119011    0.6929042
#mRNA_mRNA:protein_mRNA       0.8020920 0.2985573    0.1003371
#mRNA_mRNA:protein_protein    0.9649228 0.9339838    0.6763801
#mRNA_protein:protein_mRNA    0.9598553 0.2096165    0.2283352
#mRNA_protein:protein_protein 0.9121323 0.5118068    0.3895971
#protein_mRNA:protein_protein 0.7130739 0.4827577    0.5544296


retNoX <- apply(analyteComboPairs, 1, function(x){
  thisDat <- allComparisons[allComparisons$toData != allComparisons$fromData & allComparisons$analyteCombo %in% x & !allComparisons$containsXQTL,]
  
  pi1ModelFull <- lmer(pi1 ~ mediumSame + analyteCombo + (1|fromData) + (1|toData), data = thisDat)
  pi1ModelReduced <- lmer(pi1 ~ mediumSame + (1|fromData) + (1|toData), data = thisDat)
  pi_P <- anova(pi1ModelFull, pi1ModelReduced)$P[2]
  
  allQTLsFull <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTLsReduced <- glmer(
    cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  allQTL_P <- anova(allQTLsFull, allQTLsReduced)$P[2]
  
  strongQTLsFull <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ mediumSame + analyteCombo + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTLsReduced <- glmer(
    cbind(overlapsStrong, numberOfStrongQTLs - overlapsStrong) ~ mediumSame + (1|fromData) + (1|toData),
    family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
  )
  strongQTL_P <- anova(strongQTLsFull, strongQTLsReduced)$P[2]
  ret <- c(pi_P, allQTL_P, strongQTL_P)
  ret
})
colnames(retNoX) <- str_c(analyteComboPairs[,1], analyteComboPairs[,2], sep=":")
rownames(retNoX) <- c("pi1_p", "allQTL_p", "strong_QTL_p")
t(retNoX)
#pi1_p  allQTL_p strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.4173561 0.5185752    0.3776119
#mRNA_mRNA:protein_mRNA       0.4882057 0.9442705    0.6222016
#mRNA_mRNA:protein_protein    0.8819730 0.6320735    0.9546755
#mRNA_protein:protein_mRNA    0.1929312 0.7393743    0.6210023
#mRNA_protein:protein_protein 0.8694788 0.7366861    0.6900099
#protein_mRNA:protein_protein 0.7398680 0.1807252    0.3615309
