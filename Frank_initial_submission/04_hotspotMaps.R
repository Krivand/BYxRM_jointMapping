library(tidyverse)
library(readxl)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(GenomicRanges)

########################
# this makes Figures 4 and 5A


########################
# helpers, annotations, etc
getGcoords = function ( chr , pos, spacing=0, sgd.table="data/sacCer3ChromLengths.txt" ) {
  offind = as.vector(cumsum(read.table(sgd.table, header=FALSE, sep="\t")[,2] + spacing))
  offind = offind[-length(offind)]
  offind = c(0, offind)
  names(offind) = as.character(read.table(sgd.table, header=FALSE, sep="\t")[,1])
  chr.off = as.numeric(sapply(chr, function(x) {offind[[x]]}))
  return(chr.off+pos)
}
#sepBetweenChr <- 1e5
sepBetweenChr <- 0
chromosomeDividers <- c(0, 230218, 1043402, 1360022, 2891955, 3468829, 3738990, 4829930, 5392573, 5832461, 6578212, 7245028, 8323205, 9247636, 10031969, 11123260, 12071326)

geneAnnotation <- data.frame(read_xlsx("data/yeastGenes_SGD_240227.xlsx"))
rownames(geneAnnotation) <- geneAnnotation$geneID
allNames <- geneAnnotation$geneName
names(allNames) <- geneAnnotation$geneID
allNames[which(is.na(allNames))] <- names(allNames)[which(is.na(allNames))]

# dataset-specific hotspots
# LEU2, MAT, URA3, AMN1, KRE33
highlightHS <- c("YCL018W", "YCR039C", "YEL021W", "YBR158W", "YNL132W")

# dataset-shared hotspots mentioned in text
# MKT1, IRA2, BUL2, HAP1
highlightHSShared <- c("YNL085W", "YOL081W", "YML111W", "YLR256W")


##################
# load the master QTL list 
# has individual datasets, specific loci, joint results
load("data/qtls_list_260204.Rda")


#####################
# analyses

# how many QTLs?
summary(sapply(qtls_list, nrow))
# exclude the X-QTLs
summary(sapply(qtls_list[which(!names(qtls_list) %in% c("Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein"))], nrow))

sapply(qtls_list, function(x){nrow(x[x$cis,])})
sapply(qtls_list, function(x){nrow(x[!x$cis,])})

# for how many genes?
sapply(qtls_list, function(x){length(unique(x$gene_ID))})

# info above was entered into QTLCounts_251001.xlsx


# 2D plot for each dataset
# not included in paper; kept here

pdf("2D_alleQTL_maps.pdf", width=8, height=8)
for(thisName in names(qtls_list)[1:length(qtls_list)]){

thisDataSet <- qtls_list[[thisName]]
# need to add the gcoords
thisDataSet$marker.gcoord <- getGcoords(
  str_split_i(thisDataSet$marker_name, ":", 1),
  as.numeric(str_split_i(thisDataSet$marker_name, ":", 2)),
  spacing=sepBetweenChr,
  sgd.table=
  )

# have to cut out genes that are no longer in SGD (e.g. merged ORFs)
thisDataSet <- thisDataSet[thisDataSet$gene_ID %in% geneAnnotation$geneID,]
# remove any mitchondria
thisDataSet <- thisDataSet[geneAnnotation[thisDataSet$gene_ID, "chr"] != "chrmt",]
thisDataSet$gene.gcoord <- getGcoords(
  geneAnnotation[thisDataSet$gene_ID, "chr"],
  geneAnnotation[thisDataSet$gene_ID, "start"],
  spacing=sepBetweenChr,
  sgd.table="/Users/falbert/Library/CloudStorage/GoogleDrive-falbert@umn.edu/My Drive/code/eQTL1k/scripts_2016/code4repo/RObjectsAndAnnotations/sacCer3ChromLengths.txt"
)

thisPlotCol <- rep("#00000044", nrow(thisDataSet))
thisPlotCol[thisDataSet$cis] <- "red"

plot(thisDataSet$"marker.gcoord", thisDataSet$"gene.gcoord", pch=19, cex=0.7,
     ylab="Gene position (chromosome)", xlab="eQTL position (chromosome)",
     xaxt="n", yaxt="n", xaxs="i", yaxs="i", col=thisPlotCol,
     xlim=c(-200000, 12.2e6), ylim=c(-200000, 12.2e6),
     main=str_remove(thisName, "_trans")
     )

for(i in 1:length(chromosomeDividers)){
    abline(v=chromosomeDividers[i], col="lightblue", lty=2)
    abline(h=chromosomeDividers[i], col="lightblue", lty=2)
}
abline(0, 1, col="lightgrey", lty=2)

for(thisHS in highlightHS){
  abline(v=getGcoords(geneAnnotation[thisHS, "chr"], geneAnnotation[thisHS, "start"], spacing=sepBetweenChr), col="orange", lwd=2)
}

axis(1, at=sapply(1:16, function(i){chromosomeDividers[i] + ((chromosomeDividers[i+1] - chromosomeDividers[i])/2)}), labels=as.roman(1:16), tick=FALSE)
axis(2, at=sapply(1:16, function(i){chromosomeDividers[i] + ((chromosomeDividers[i+1] - chromosomeDividers[i])/2)}), labels=as.roman(1:16), tick=FALSE)

#legend("bottomright", box.lty=1, title="Effect size", legend=paste(cutBreaks[1:(nCols-1)], cutBreaks[2:nCols], sep=" - "), pch=19, col="black", pt.cex=(cutBreaks+0.1)*scaleFac, bg="white")

}
dev.off()



# hotspot maps
names4hotspots <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Albert_2014", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "mRNA_specific_loci", "protein_specific_loci", "qtls_joint_analyte_geno_IxnNO", "qtls_joint_analyte_ixn", "qtls_joint_medium_geno_IxnNO", "qtls_joint_medium_ixn")
plotCols <- c("#191970", "#191970", "#191970", "#191970", "#EC5800", "#EC5800", "#EC5800", "#191970", "#191970", "#EC5800", "#191970", "#EC5800", "black", "black", "black", "black")
names(plotCols) <- names4hotspots

pdf("all_hotspots_individualDataset_260504.pdf", height=9, width=7)
par(mar=c(0.5,4,0.5,2)+0.1)
par(mfrow=c(10, 1))
for(thisName in c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Albert_2014", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")){
  #thisName <- names4hotspots[1]
  print(thisName)
  thisDataSet <- qtls_list[[thisName]]
  # need to add the gcoords
  thisDataSet$marker.gcoord <- getGcoords(
    str_split_i(thisDataSet$marker_name, ":", 1),
    as.numeric(str_split_i(thisDataSet$marker_name, ":", 2)),
    spacing=sepBetweenChr,
    sgd.table="/Users/falbert/Library/CloudStorage/GoogleDrive-falbert@umn.edu/My Drive/code/eQTL1k/scripts_2016/code4repo/RObjectsAndAnnotations/sacCer3ChromLengths.txt"
  )

  thisHist <- hist(thisDataSet$marker.gcoord, breaks=600, plot=FALSE)
  plot(thisHist$mids, thisHist$counts, type="n", main=str_remove(thisName, "_trans"), xaxt="n", xlab=NA, ylab="", # xlab="Genome position (chromosome name)"
       xlim=c(-200000, 12.2e6), ylim=c(0, min(c(250, max(thisHist$counts)))), cex.main=1,
       col=plotCols[thisName])
  for(thisHS in highlightHS){
    abline(v=getGcoords(geneAnnotation[thisHS, "chr"], geneAnnotation[thisHS, "start"], spacing=sepBetweenChr), col="grey", lwd=2)
  }
  for(thisHS in highlightHSShared){
    abline(v=getGcoords(geneAnnotation[thisHS, "chr"], geneAnnotation[thisHS, "start"], spacing=sepBetweenChr), col="green", lwd=2) # color will be removed in Illustrator, this just marks the spot
  }
  
  points(thisHist$mids, thisHist$counts, type="h", col=plotCols[thisName], lwd=1.5)
    
  for(i in 2:(length(chromosomeDividers)-1)){
    abline(v=chromosomeDividers[i], col="grey", lty=2)
  }
  
  #axis(1, at=chromosomeDividers[-17], labels=paste0("chr", as.roman(1:16)))
  #axis(1, at=sapply(1:16, function(i){chromosomeDividers[i] + ((chromosomeDividers[i+1] - chromosomeDividers[i])/2)}), labels=as.roman(1:16), tick=FALSE)
  if(thisName == "Grossbach_2022_protein"){
    axis(1, at=sapply(1:16, function(i){chromosomeDividers[i] + ((chromosomeDividers[i+1] - chromosomeDividers[i])/2)}), labels=as.roman(1:16), tick=FALSE)
  }
}
dev.off()


########
# count loci in bins (vs the less formal visualization above)

chrInfo <- read.table("data/sacCer3ChromLengths.txt")
chrInfoVector <- chrInfo[1:16,2]
names(chrInfoVector) <- chrInfo[1:16,1]
# switch out tile width here. plot is 100kb, table can be either
genomeTiles <- tileGenome(chrInfoVector, tilewidth = 100e3, cut.last.tile.in.chrom=TRUE)

# want to not double-count these regions, only use their midpoints
QTLCountsInBins <- data.frame(sapply(names(qtls_list), function(x){
  theseQTLs <- qtls_list[[x]]
  thisGR <- GRanges(seqnames = str_split(theseQTLs$marker_name, ":", simplify=TRUE)[,1], ranges = IRanges(start = as.numeric(str_split(theseQTLs$marker_name, ":", simplify=TRUE)[,2]), end = as.numeric(str_split(theseQTLs$marker_name, ":", simplify=TRUE)[,2])))
  countOverlaps(genomeTiles, thisGR)  
}))
QTLCountsInBins$chr <- as.character(seqnames(genomeTiles))
QTLCountsInBins$start <- data.frame(genomeTiles)$start
QTLCountsInBins$end <- data.frame(genomeTiles)$end
QTLCountsInBins <- QTLCountsInBins %>% relocate(chr, start, end)

# bins with at least, say, 5% of that datasets QTLs
lapply(names(qtls_list), function(x){
  which(QTLCountsInBins[,x] / sum(QTLCountsInBins[,x]) >= 0.05)
#}, USE.NAMES = TRUE)
})

#write.table(QTLCountsInBins, file="QTLCountsInBins_251215.txt", sep="\t", quote=FALSE, col.names=TRUE, row.names = FALSE)
#write.table(QTLCountsInBins, file="QTLCountsInBins_251215_withSpecificLoci.txt", sep="\t", quote=FALSE, col.names=TRUE, row.names = FALSE)
#write.table(QTLCountsInBins, file="QTLCountsInBins_251223_withSpecificLociAndJoint.txt", sep="\t", quote=FALSE, col.names=TRUE, row.names = FALSE)

#write.table(QTLCountsInBins, file="QTLCountsInBins_260204_withSpecificLociAndJoint.txt", sep="\t", quote=FALSE, col.names=TRUE, row.names = FALSE)


# plot this as a heatmap using percentages of QTLs per dataset
# might do coarser bins for plotting; with 10kb it gets very needly
QTLCountsForHeat <- t(QTLCountsInBins[,4:26])
# reorder for plotting
QTLCountsForHeat <- QTLCountsForHeat[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein",
                                       "mRNA_specific_loci", "protein_specific_loci",
                                       "qtls_joint_analyte_geno_IxnNO", "qtls_joint_analyte_geno_IxnYES", "qtls_joint_analyte_ixn",
                                       "qtls_joint_medium_geno_IxnNO", "qtls_joint_medium_geno_IxnYES", "qtls_joint_medium_ixn")
                                     ,]

# percentages of QTLs per dataset
QTLCountsForHeat <- QTLCountsForHeat/rowSums(QTLCountsForHeat)

# play with truncating the scale. one >0,4 value blows out the scale:
QTLCountsForHeat[QTLCountsForHeat >= 0.25] <- 0.25 
colnames(QTLCountsForHeat) <- paste0(QTLCountsInBins[,1], ":", QTLCountsInBins[,2], "_", QTLCountsInBins[,3])

annotation_data <- data.frame(
  Analyte = factor(c("mRNA", "mRNA", "mRNA", "mRNA", "protein", "protein", "protein", "mRNA", "mRNA", "protein", "protein", "mRNA", "protein", "mRNA", "protein", NA, NA, NA, "mRNA", "mRNA", "mRNA")),
  Mapping = factor(c("Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Individual", "Bulk", "Bulk", "Bulk", NA, NA, "Individual", "Individual", "Individual", "Individual", "Individual", "Individual")),
  Medium = factor(c("SC", "SC", "YNB", "YNB Ethanol", "SC", "SC", "SC", "YNB", "SC", "SC", "YNB", "SC", "SC", NA, NA, "SC", "SC", "SC", NA, NA, NA))
)
rownames(annotation_data) <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein",
                               "mRNA_specific_loci", "protein_specific_loci",
                               "qtls_joint_analyte_geno_IxnNO", "qtls_joint_analyte_geno_IxnYES", "qtls_joint_analyte_ixn",
                               "qtls_joint_medium_geno_IxnNO", "qtls_joint_medium_geno_IxnYES", "qtls_joint_medium_ixn")

chrAnnos <- data.frame(chr = factor(QTLCountsInBins[,1]))
rownames(chrAnnos) <- paste0(QTLCountsInBins[,1], ":", QTLCountsInBins[,2], "_", QTLCountsInBins[,3])

annotation_colors_list <- list(
  Analyte = c(mRNA = "#191970", protein = "#EC5800"),
  Mapping = c(Individual = "#00add4", Bulk = "#FFD92FFF"),
  Medium = c(SC = "#7fc97f", YNB = "#beaed4", "YNB Ethanol" = "#fdc086"),
  #chr = c(chrI = "#E9EAE0", chrII = "#F7BEC0", chrIII = "#E9EAE0", chrIV = "#F7BEC0", chrV = "#E9EAE0", chrVI = "#F7BEC0", chrVII = "#E9EAE0", chrVIII = "#F7BEC0", chrIX = "#E9EAE0", chrX = "#F7BEC0", chrXI = "#E9EAE0", chrXII = "#F7BEC0", chrXIII = "#E9EAE0", chrXIV = "#F7BEC0", chrXV = "#E9EAE0", chrXVI = "#F7BEC0")
  chr = c(chrI = "#E9EAE0", chrII = "grey", chrIII = "#E9EAE0", chrIV = "grey", chrV = "#E9EAE0", chrVI = "grey", chrVII = "#E9EAE0", chrVIII = "grey", chrIX = "#E9EAE0", chrX = "grey", chrXI = "#E9EAE0", chrXII = "grey", chrXIII = "#E9EAE0", chrXIV = "grey", chrXV = "#E9EAE0", chrXVI = "grey")
)

pheatmap(QTLCountsForHeat[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "qtls_joint_analyte_geno_IxnNO", "qtls_joint_analyte_ixn", "mRNA_specific_loci", "protein_specific_loci"),], 
         color = rev(colorRampPalette(rev(brewer.pal(n = 9, name = "Reds")))(20)),
         cluster_rows = FALSE, cluster_cols = FALSE, fontsize_col=8, angle_col = 90,
         annotation_col = chrAnnos, annotation_row = annotation_data, annotation_colors = annotation_colors_list,
         main = "Fraction of QTLs in dataset in bin", border_color = "lightgrey", cellwidth=6, cellheight = 10,  # the cellwidth is needed to make the borders appear
         #main = "Fraction of genes in dataset with a QTL in bin", border_color = "lightgrey", cellwidth=6, cellheight = 10,  # the cellwidth is needed to make the borders appear
         gaps_col = head(cumsum(rle(str_split_i(colnames(QTLCountsForHeat), ":", 1))$lengths), -1),
         #gaps_row = c(13, 15))
         gaps_row = c(10, 12))

# are there any hotspots that are mRNA or protein specific?
hotThres = 0.01
mRNADataSets <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA")
proteinDataSets <- c("Khan_2009", "Foss_2011", "Grossbach_2022_protein", "Albert_2014")
summary(t(
  apply(QTLCountsForHeat > hotThres, 2, function(x){
    ret <- c(
      sum(x[mRNADataSets]) == length(mRNADataSets) & sum(x[proteinDataSets]) == 0,
      sum(x[proteinDataSets]) == length(proteinDataSets) & sum(x[mRNADataSets]) == 0
    )
    ret
  })
))
#100 kb bins: all FALSE
#10 kb bins: all FALSE

