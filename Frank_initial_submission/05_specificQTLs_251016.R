library(tidyverse)
library(readxl)
library(GenomicRanges)
library(parallel)

load("data/qtls_list_251016.Rda")

# which genes had QTLs ever?
allGenesWithQTLs <- sort(Reduce(union, lapply(qtls_list, function(x){x$gene_ID})))
# 5839 genes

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

allGenes <- sort(union(allGenesWithQTLs, Reduce(union, allGeneNamesList)))
# 6326 total genes

# for each gene, in which datasets was it measured?
geneInDataSet <- matrix(FALSE, length(allGenes), length(qtls_list))
rownames(geneInDataSet) <- allGenes
colnames(geneInDataSet) <- names(qtls_list)
for(thisSet in colnames(geneInDataSet)){
  geneInDataSet[allGeneNamesList[[thisSet]],thisSet] <- TRUE
}

# how many protein and mRNA datasets is a gene in?
geneDatasetCounts <- t(apply(geneInDataSet, 1, function(thisRow){
  c(length(which(thisRow[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Brion_2020_mRNA")]))
    ,
    length(which(thisRow[c("Khan_2009", "Foss_2011", "Picotti_2013", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_protein")]))
  )
}))
colnames(geneDatasetCounts) <- c("numberRNADatasets", "numberProteinDatasets")

# how many genes are present in at least 2 each?
genesToAnalyze <- names(which(geneDatasetCounts[,1] > 1 & geneDatasetCounts[,2] > 1))
length(genesToAnalyze)
# 451 genes

# reduce to analyzable genes here
qtls_list4analyses <- list()
for(i in names(qtls_list)){
  qtls_list4analyses[[i]] <- qtls_list[[i]][qtls_list[[i]]$gene_ID %in% genesToAnalyze,]
}

# how many QTLs do these genes have?
t(t(sapply(qtls_list4analyses, nrow)))
#Brem_2002                 9
#Brem_2005               165
#Smith_2008_Glucose      552
#Smith_2008_Ethanol      467
#Khan_2009               218
#Foss_2011                99
#Picotti_2013             16
#Albert_2018            3559
#Grossbach_2022_mRNA     379
#Grossbach_2022_protein  367
#Albert_2014             857
#Brion_2020_mRNA          29
#Brion_2020_protein       70
sum(sapply(qtls_list4analyses, nrow))
#6787; 3559 from AB18

# make GRanges for all QTL sets
# preserve direction as strand, attach gene names to chromosomes to allow matching on the full sets
# add a padder to prevent non-overlap of very narrow QTLs
qtlGRanges <- list()
for(i in names(qtls_list4analyses)){
  padder = 10000
  thisQTLGranges <- GRanges(seqnames = str_c(qtls_list4analyses[[i]]$CI_chr, qtls_list4analyses[[i]]$gene_ID, sep="_"),
                            ranges=IRanges(qtls_list4analyses[[i]]$CI_min_base - padder, qtls_list4analyses[[i]]$CI_max_base + padder),
                            strand=case_when(
                              sign(qtls_list4analyses[[i]]$cor_coef) > 0 ~ "+",
                              sign(qtls_list4analyses[[i]]$cor_coef) < 0 ~ "-")
                            )
  qtlGRanges[[i]] <- thisQTLGranges
}

# overlap calculations
combined_ranges_mRNA <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Brion_2020_mRNA")])

# now count overlap between this combined set and the individual sets
overlap_counts_mRNA <- S4Vectors::mcols(combined_ranges_mRNA)$score <- 
  # Loop over all original GRanges objects
  vapply(
    X = qtlGRanges[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Brion_2020_mRNA")], 
    FUN = function(gr) {
      # For each range in combined_ranges, count how many ranges from the current original set 'gr' it overlaps.
      # Determine which combined ranges overlap the current original set 'gr'
      overlaps_gr <- GenomicRanges::countOverlaps(
        query = combined_ranges_mRNA, 
        subject = gr, 
        type = "any"
      )
      
      # Convert the count to a binary (1 or 0) indicating presence in 'gr'
      return(as.integer(overlaps_gr > 0))
    }, 
    FUN.VALUE = integer(length(combined_ranges_mRNA))
  )
# count how many datasets each QTL overlaps with
mcols(combined_ranges_mRNA)$total_overlaps_mRNA <- rowSums(overlap_counts_mRNA)
# filter down to those that overlap at least two:
combined_ranges_mRNAAtLeast2 <- combined_ranges_mRNA[combined_ranges_mRNA$total_overlaps_mRNA >= 2]
# 572 entries
table(combined_ranges_mRNAAtLeast2$total_overlaps_mRNA)
#   2   3   4   5   6 
# 351 139  50  26   6 

# now filter for those that do not overlap any in protein
exclusion_ZW_forRNA <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[c("Khan_2009", "Foss_2011", "Picotti_2013", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_protein")])

# instead want to just eliminate any eQTLs that touch a pQTL
combined_ranges_mRNAAtLeast2_noProtein_sameStrand <- subsetByOverlaps(combined_ranges_mRNAAtLeast2, exclusion_ZW_forRNA, invert=TRUE, maxgap = -1, ignore.strand=FALSE)
# 322 entries
combined_ranges_mRNAAtLeast2_noProtein_anyStrand <- subsetByOverlaps(combined_ranges_mRNAAtLeast2, exclusion_ZW_forRNA, invert=TRUE, maxgap = -1, ignore.strand=TRUE)
# 307 entries

# how many genes?
length(unique(str_split_i(as.character(seqnames(combined_ranges_mRNAAtLeast2_noProtein_anyStrand)), "_", 2)))
# 217

write.table(as.data.frame(combined_ranges_mRNAAtLeast2_noProtein_anyStrand), file="combined_ranges_mRNAAtLeast2_noProtein_anyStrand_251016.txt", sep="\t", quote=FALSE, row.names=FALSE)
save(combined_ranges_mRNAAtLeast2_noProtein_anyStrand, file="R_combined_ranges_mRNAAtLeast2_noProtein_anyStrand_251215.RData")



####################
# let's see if there are any protein-specific QTLs:
combined_ranges_protein <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[c("Khan_2009", "Foss_2011", "Picotti_2013", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_protein")])
overlap_counts_protein <- S4Vectors::mcols(combined_ranges_protein)$score <- 
  vapply(
    X = qtlGRanges[c("Khan_2009", "Foss_2011", "Picotti_2013", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_protein")], 
    FUN = function(gr) {
      overlaps_gr <- GenomicRanges::countOverlaps(
        query = combined_ranges_protein, 
        subject = gr, 
        type = "any" # default, but good to be explicit
      )
      return(as.integer(overlaps_gr > 0))
    }, 
    FUN.VALUE = integer(length(combined_ranges_protein))
  )
mcols(combined_ranges_protein)$total_overlaps_protein <- rowSums(overlap_counts_protein)
combined_ranges_proteinAtLeast2 <- combined_ranges_protein[combined_ranges_protein$total_overlaps_protein >= 2]
# 165 entries
table(combined_ranges_proteinAtLeast2$total_overlaps_protein)
#  2   3   4 
#148  12   5 
combined_ranges_proteinAtLeast2[combined_ranges_proteinAtLeast2$total_overlaps_protein == 4]
#GRanges object with 4 ranges and 2 metadata columns:
#  seqnames        ranges strand |     score total_overlaps_protein
#<Rle>     <IRanges>  <Rle> |  <matrix>              <numeric>
#[1] chrIII_YHR208W  69170-115429      + | 1:1:1:...                      4 # mating type?, present in everything but not AB18. URA2 etc?
#[2] chrXII_YLR153C 636705-685042      + | 1:1:0:...                      4 # present in everything
#[3] chrXII_YPL028W 630445-687164      + | 1:1:0:...                      4 # present in everything
#[4] chrXIV_YNL055C 471081-597028      - | 1:1:0:...                      4 # present in everything
#[5]  chrXV_YKL035W 105446-199700      + | 1:0:0:...                      4 # Grossbach, Khan, not FOSS, presumably Albert & Brion (locus is IRA2)

exclusion_ZW_forProtein <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Brion_2020_mRNA")])
combined_ranges_proteinAtLeast2_noRNA_sameStrand <- subsetByOverlaps(combined_ranges_proteinAtLeast2, exclusion_ZW_forProtein, invert=TRUE, maxgap = -1, ignore.strand=FALSE)
# 55 entries
combined_ranges_proteinAtLeast2_noRNA_anyStrand <- subsetByOverlaps(combined_ranges_proteinAtLeast2, exclusion_ZW_forProtein, invert=TRUE, maxgap = -1, ignore.strand=TRUE)
# 46 entries
# all of them have exactly 2 pQTLs. None is seen three times

write.table(as.data.frame(combined_ranges_proteinAtLeast2_noRNA_anyStrand), file="combined_ranges_proteinAtLeast2_noRNA_anyStrand_251016.txt", sep="\t", quote=FALSE, row.names=FALSE)
save(combined_ranges_proteinAtLeast2_noRNA_anyStrand, file="R_combined_ranges_proteinAtLeast2_noRNA_anyStrand_251215.RData")

# how many genes?
length(unique(str_split_i(as.character(seqnames(combined_ranges_proteinAtLeast2_noRNA_anyStrand)), "_", 2)))
# 38


###########################
# functionalize and get ready for permuting datasets
proteinDatasets <- c("Khan_2009", "Foss_2011", "Picotti_2013", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_protein")
mRNADatasets<- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Brion_2020_mRNA")

findAnalyteSpecificQTLs <- function(sharedAnalyteDatasets, otherAnalyteDatasets){
  combined_ranges_sharedAnalyte <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[sharedAnalyteDatasets])
  overlap_counts_sharedAnalyte <- S4Vectors::mcols(combined_ranges_sharedAnalyte)$score <- 
    vapply(
      X = qtlGRanges[sharedAnalyteDatasets], 
      FUN = function(gr) {
        overlaps_gr <- GenomicRanges::countOverlaps(
          query = combined_ranges_sharedAnalyte, 
          subject = gr, 
          type = "any" # default, but good to be explicit
        )
        return(as.integer(overlaps_gr > 0))
      }, 
      FUN.VALUE = integer(length(combined_ranges_sharedAnalyte))
    )
  mcols(combined_ranges_sharedAnalyte)$total_overlaps_sharedAnalyte <- rowSums(overlap_counts_sharedAnalyte)
  combined_ranges_sharedAnalyteAtLeast2 <- combined_ranges_sharedAnalyte[combined_ranges_sharedAnalyte$total_overlaps_sharedAnalyte >= 2]
  exclusion_ZW_otherAnalyte <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[otherAnalyteDatasets])
  # ignore.strand can be TRUE (exclude ANY overlapping QTL from the other analyte, even if opposite sign)
  # or FALSE (accept an overlapping other-QTL if it is opposite sign; needed for sign flips)
  combined_ranges_sharedAnalyteAtLeast2_noOtherAnalyte_sameStrand <- subsetByOverlaps(combined_ranges_sharedAnalyteAtLeast2, exclusion_ZW_otherAnalyte, invert=TRUE, maxgap = -1, ignore.strand=FALSE)
  
  return(combined_ranges_sharedAnalyteAtLeast2_noOtherAnalyte_sameStrand)
}

findAnalyteSpecificQTLs(proteinDatasets, mRNADatasets) # 55
findAnalyteSpecificQTLs(mRNADatasets, proteinDatasets) # 322
# this works and finds the same number of QTls as above

# find SHARED loci
findAnalyteSharedQTLs <- function(analyteDatasets1, analyteDatasets2){
  combined_ranges_sharedAll <- Reduce(function(x,y) union(x, y, ignore.strand=FALSE), qtlGRanges[c(analyteDatasets1, analyteDatasets2)])
  overlap_counts_sharedAll <- S4Vectors::mcols(combined_ranges_sharedAll)$score <- 
    vapply(
      X = qtlGRanges[c(analyteDatasets1, analyteDatasets2)], 
      FUN = function(gr) {
        overlaps_gr <- GenomicRanges::countOverlaps(
          query = combined_ranges_sharedAll, 
          subject = gr, 
          type = "any", # default, but good to be explicit
          ignore.strand = FALSE, # default, but good to be explicit
        )
        return(as.integer(overlaps_gr > 0))
      }, 
      FUN.VALUE = integer(length(combined_ranges_sharedAll))
    )
  mcols(combined_ranges_sharedAll)$total_overlaps_sharedAll <- rowSums(overlap_counts_sharedAll)
  #print(combined_ranges_sharedAll)
  mcols(combined_ranges_sharedAll)$total_overlaps_sharedAnalyte1 <- rowSums(overlap_counts_sharedAll[,analyteDatasets1])
  mcols(combined_ranges_sharedAll)$total_overlaps_sharedAnalyte2 <- rowSums(overlap_counts_sharedAll[,analyteDatasets2])
  combined_ranges_sharedAll <- combined_ranges_sharedAll[combined_ranges_sharedAll$total_overlaps_sharedAnalyte1 >= 2 & combined_ranges_sharedAll$total_overlaps_sharedAnalyte2 >= 2]

  return(combined_ranges_sharedAll)
}

findAnalyteSharedQTLs(proteinDatasets, mRNADatasets) # 86
findAnalyteSharedQTLs(mRNADatasets, proteinDatasets) # 86 as well, and they look like they're the same ones



#############
# which are cis?
geneAnnotation <- data.frame(read_xlsx("/Users/falbert/Library/CloudStorage/GoogleDrive-falbert@umn.edu/My Drive/code/Matthew_eQTL_pQTL/yeastGenes_SGD_240227.xlsx"))
rownames(geneAnnotation) <- geneAnnotation$geneID
allNames <- geneAnnotation$geneName
names(allNames) <- geneAnnotation$geneID
allNames[which(is.na(allNames))] <- names(allNames)[which(is.na(allNames))]

padder = 10000 # results were the same without padding, in this case
geneGRanges <- GRanges(seqnames = str_c(geneAnnotation$chr, geneAnnotation$geneID, sep="_"), ranges=IRanges(geneAnnotation$start - padder, geneAnnotation$end + padder))

# now can ask for each QTL whether it has a match in the gene annotation GRanges (with padding the QTLs)
length(which(countOverlaps(combined_ranges_proteinAtLeast2_noRNA_anyStrand, geneGRanges) > 0))
# zero cis!
length(which(countOverlaps(combined_ranges_mRNAAtLeast2_noProtein_anyStrand, geneGRanges) == 0))
# 307-259 = 48 cis
length(which(countOverlaps(findAnalyteSharedQTLs(proteinDatasets, mRNADatasets), geneGRanges) > 0))
# 15 cis



