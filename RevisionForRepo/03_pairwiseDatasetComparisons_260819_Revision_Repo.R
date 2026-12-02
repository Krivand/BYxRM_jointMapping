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

load("data/qtls_list_260819.RDa")

# chop down to only the QTL lists (no "specific" loci, joint loci, etc)
qtls_list <- qtls_list[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Parts_2014", "Brion_2020_mRNA", "Brion_2020_protein")]

geneAnnotation <- data.frame(read_xlsx("data/yeastGenes_SGD_240227.xlsx"))
rownames(geneAnnotation) <- geneAnnotation$geneID

# make GRanges for all QTL sets
# preserve direction as strand, attach gene names to chromosomes to allow matching on the full sets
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

# Parts14
allGeneNamesList[["Parts_2014"]] <- unique(qtls_list[["Parts_2014"]]$gene_ID)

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
techMarkerList[["Parts_2014"]] <- c()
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
  if (y %in% c("Brion_2020_protein", "Brion_2020_mRNA", "Parts_2014")){xDat <- xDat[!xDat$cis]}
  if (x %in% c("Brion_2020_protein", "Brion_2020_mRNA", "Parts_2014")){xDat <- xDat[!xDat$cis]}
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
  if (y %in% names(gene_marker_pvals) & length(xDat) >= 80){ # initially set to 100, but Foss11 has many comparions just over 80 and under 100, so lots of pi1 gets lost here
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
datasetOverlap("Parts_2014", "Albert_2018")
# positive effect correlation!

dataPairs <- expand.grid(names(qtlGRanges), names(qtlGRanges))
dataPairs <- dataPairs[,2:1]
names(dataPairs) <- c("fromData", "toData")
# grab a coffee while this runs, or parallelize it
allComparisons <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2])})))
allComparisonsCis <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2], cisOrTransOnly = "cis")})))
allComparisonsTrans <- data.frame(dataPairs, t(apply(dataPairs, 1, function(x){datasetOverlap(x[1], x[2], cisOrTransOnly = "trans")})))

#save(allComparisons, allComparisonsCis, allComparisonsTrans, file="R_allComparisons_all_cis_trans_260819.RDat")


##############
# analyses of the correlations
plot(allComparisons$effectCor_Rho, allComparisons$effectCorStrong_Rho); abline(0,1); abline(h=0, lty=2); abline(v=0, lty=2, col="grey")
points(allComparisons$effectCor_Rho[allComparisons$effectCor_P < 0.05], allComparisons$effectCorStrong_Rho[allComparisons$effectCor_P < 0.05], pch=16, col="#FF000066")
points(allComparisons$effectCor_Rho[allComparisons$effectCorStrong_P < 0.05], allComparisons$effectCorStrong_Rho[allComparisons$effectCorStrong_P < 0.05], lwd=2)

length(which(!is.na(allComparisons$effectCor_P)))
# 91
length(which(!is.na(allComparisons$effectCor_P) & allComparisons$effectCor_P < 0.05))
# 87
length(which(!is.na(allComparisons$effectCor_P) & allComparisons$effectCor_Rho > 0))
# 91
summary(allComparisons$effectCor_Rho)
#median=0.5185
summary(allComparisons$effectCorStrong_Rho)
#median=0.6978
wilcox.test(allComparisons$effectCor_Rho, allComparisons$effectCorStrong_Rho, paired=TRUE)
# p = 6.8e-12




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
  Gene_product = factor(c("mRNA", "mRNA", "mRNA", "mRNA", "protein", "protein", "protein", "mRNA", "mRNA", "protein", "protein", "protein", "mRNA", "protein")),
  Mapping = factor(c("Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Bulk", "Bulk", "Bulk", "Bulk")),
  Medium = factor(c("SC", "SC", "YNB", "YNB EtOH", "SC", "SC", "SC", "YNB", "SC", "SC", "YNB", "SC", "SC", "SC"))
)
rownames(annotation_data) <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Parts_2014", "Brion_2020_mRNA", "Brion_2020_protein")

allComparisons <- allComparisons %>%
  mutate(
    toData_analyte = annotation_data[toData, "Gene_product"],
    fromData_analyte = annotation_data[fromData, "Gene_product"],
    toData_medium = annotation_data[toData,"Medium"],
    fromData_medium = annotation_data[fromData,"Medium"],
    analyteCombo = str_c(fromData_analyte, toData_analyte, sep="_"),
    mediumSame = toData_medium == fromData_medium,
    containsXQTL = annotation_data[toData,"Mapping"] == "Bulk" | annotation_data[fromData,"Mapping"] == "Bulk",
    containsEthanol = annotation_data[toData,"Medium"] == "YNB Ethanol" | annotation_data[fromData,"Medium"] == "YNB EtOH"
  )

#write.table(allComparisons, file="allComparisons_260821.txt", row.names=FALSE, quote=FALSE, sep="\t")
#write.table(allComparisons, file="allComparisons_CIS_260821.txt", row.names=FALSE, quote=FALSE, sep="\t")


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
  wide_allComparisons <- pivot_wider(allComparisons %>% filter(!fromData %in% c("Brion_2020_mRNA", "Brion_2020_protein", "Picotti_2013")) %>% filter(!toData %in% c("Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein", "Picotti_2013", "Parts_2014"))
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

anno_colors_list <- list(
  Gene_product = c(mRNA = "#191970", protein = "#EC5800"),
  Mapping = c(Individual = "#00add4", Bulk = "#FFD92FFF"),
  Medium = c(SC = "#7fc97f", YNB = "#beaed4", "YNB EtOH" = "#fdc086")
)
breaksList <- seq(0, 1, length.out = 101) # for forcing color scale to be 0 to 1

pheatmap(as.matrix(wide_allComparisons), color = rev(colorRampPalette(rev(brewer.pal(n = 9, name = "YlOrRd")))(100)),
         display_numbers = customLabels, number_color = "grey60",
         breaks = breaksList, # Forces range 0-1
         annotation_row = annotation_data, annotation_col = annotation_data, annotation_colors = anno_colors_list,
         #main = agreementFraction, labels_row = paste0("from: ", rownames(wide_allComparisons)), labels_col = paste0("to: ", colnames(wide_allComparisons)))
         main = agreementFraction, labels_row = rownames(wide_allComparisons), labels_col = colnames(wide_allComparisons))
# export this as pdf with 12x10 inches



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
  geom_quasirandom(aes(size=.data[[normalizeCounts]], stroke=containsXQTL), shape = 21, color="black", alpha=0.6) +
  geom_quasirandom(aes(fill=mediumSame, size=.data[[normalizeCounts]]), shape = 21, stroke=0, alpha=0.6) +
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
    color = "grey20", linewidth = 3, linetype = "solid"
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
# export as 9x7inch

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
# POST PARTS14
#                             pi1_p     cor_p     allQTL_p     strong_QTL_p
#mRNA_mRNA:mRNA_protein       0.4173561 0.1047900 0.8260497    0.7441113
#mRNA_mRNA:protein_mRNA       0.4598171 0.2613457 0.3657305    0.1337666
#mRNA_mRNA:protein_protein    0.8453410 0.1598875 0.4974348    0.8905915
#mRNA_protein:protein_mRNA    0.1559341 0.8151313 0.3528621    0.3583541
#mRNA_protein:protein_protein 0.8727076 0.7435839 0.8097631    0.6610002
#protein_mRNA:protein_protein 0.5858632 0.6421033 0.3066478    0.3367315
round(t(ret), 2)

# PRE-PARTS14
# CIS
# is same post-Parts, since no cis-QTLs in that data
#mRNA_mRNA:mRNA_protein       0.07259686 0.1540822   0.05789187
#mRNA_mRNA:protein_mRNA       0.26488576 0.7640730   0.27832822
#mRNA_mRNA:protein_protein            NA 0.8863594   0.89058095
#mRNA_protein:protein_mRNA    0.03130537 0.4499458   0.15086197
#mRNA_protein:protein_protein         NA 0.1755562   0.05871596
#protein_mRNA:protein_protein         NA 0.9153851   0.97085484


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
round(t(retSameMedium), 2)
#                             pi1_p     allQTL_p     strong_QTL_p
#mRNA_mRNA:mRNA_protein        0.81     0.48         0.67
#mRNA_mRNA:protein_mRNA        0.85     0.21         0.06
#mRNA_mRNA:protein_protein     0.96     0.84         0.46
#mRNA_protein:protein_mRNA     0.86     0.11         0.13
#mRNA_protein:protein_protein  0.90     0.31         0.24
#protein_mRNA:protein_protein  0.82     0.38         0.50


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
round(t(retNoX), 2)
#pi1_p  allQTL_p strong_QTL_p
#mRNA_mRNA:mRNA_protein        0.42     0.52         0.38
#mRNA_mRNA:protein_mRNA        0.49     0.94         0.62
#mRNA_mRNA:protein_protein     0.88     0.63         0.95
#mRNA_protein:protein_mRNA     0.19     0.74         0.62
#mRNA_protein:protein_protein  0.87     0.74         0.69
#protein_mRNA:protein_protein  0.74     0.18         0.36






#######################
# additional slices requested by reviewers

# read in the computed pairwise comparisons
allComparisons <- read.table("allComparisons_260821.txt", sep="\t", header=TRUE)

# annotate with segregant panel & whether something is RNASeq
segPanels <- tribble(
  ~dataset, ~segPanel, ~tech,
  "Brem_2002", "Brem", "microarray",
  "Brem_2005", "Brem", "microarray",
  "Smith_2008_Glucose", "Brem", "microarray",
  "Smith_2008_Ethanol", "Brem", "microarray",
  "Khan_2009", "Brem", "MS",
  "Foss_2011", "Brem", "MS",
  "Picotti_2013", "Brem", "MS",
  "Albert_2018", "AB18", "RNASeq",
  "Grossbach_2022_mRNA", "Brem", "RNASeq",
  "Grossbach_2022_protein", "Brem", "MS",
  "Albert_2014", "bulk", "bulk",
  "Parts_2014", "bulk", "bulk",
  "Brion_2020_mRNA", "bulk", "bulk",
  "Brion_2020_protein", "bulk", "bulk"
)

# count how many RNASeq experiments are involved in each comparison
allComparisons$fromTech <- (allComparisons %>% left_join(segPanels, by = c("fromData" = "dataset")))$tech
allComparisons$toTech <- (allComparisons %>% left_join(segPanels, by = c("toData" = "dataset")))$tech
allComparisons$numberOfRNASeqs <- as.factor((allComparisons$fromTech == "RNASeq") + (allComparisons$toTech == "RNASeq"))

agreementFraction <- "fractionOverlapsWithStrand"
normalizeCounts <- "numberOfQTLs"
#agreementCounts <- "overlapsWithStrand"
ggplot(allComparisons[allComparisons$toData != allComparisons$fromData & !allComparisons$containsXQTL,], aes(x = numberOfRNASeqs, y = .data[[agreementFraction]])) +
  #geom_beeswarm(shape = 21) +
  geom_quasirandom(aes(size=.data[[normalizeCounts]]), shape = 21, color="black", alpha=0.6) +
  geom_quasirandom(aes(fill=mediumSame, size=.data[[normalizeCounts]]), shape = 21, stroke=0, alpha=0.6) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  )+
  labs(x = "Number of RNA-Seq experiments in comparison", y = "Fraction of matching QTLs") +
  theme_bw(base_size = 14) + theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank()) 

thisDat <- allComparisons[allComparisons$toData != allComparisons$fromData & !allComparisons$containsXQTL & allComparisons$numberOfRNASeqs != 2,]
allQTLsFull <- glmer(
  cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + numberOfRNASeqs + (1|fromData) + (1|toData),
  family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
)
allQTLsReduced <- glmer(
  cbind(overlapsWithStrand, numberOfQTLs - overlapsWithStrand) ~ mediumSame + (1|fromData) + (1|toData),
  family = binomial, data = thisDat, control = glmerControl(optimizer = "bobyqa")
)
anova(allQTLsFull, allQTLsReduced)
#                  npar    AIC    BIC  logLik -2*log(L)  Chisq Df Pr(>Chisq)
#allQTLsReduced    4 1386.2 1396.1 -689.11    1378.2                     
#allQTLsFull       5 1386.7 1399.1 -688.36    1376.7 1.4937  1     0.2217

