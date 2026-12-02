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

# we can attach the mashr result to allComparisons so that we can use the same annotations
allComparisons <- read.table("allComparisons_260821.txt", sep="\t", header=TRUE)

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
allComparisons_combined_withMash <- allComparisons %>% left_join(mashrLonger, by = join_by(fromData, toData))

# remove one of e-p or p-e since those are identical
allComparisons_combined_withMash <- allComparisons_combined_withMash[allComparisons_combined_withMash$analyteCombo != "protein_mRNA",]

#####################
# select a quantity to plot / analyze

agreementFraction <- "mashCor"
normalizeCounts <- "numberOfQTLs"
agreementCounts <- "overlapsWithStrand"

###################
# bubble plots & linear models

# bubble bee plots
plotModel <- lmer(get(agreementFraction) ~ analyteCombo + (1|fromData) + (1|toData), data = allComparisons_combined_withMash[allComparisons_combined_withMash$toData != allComparisons_combined_withMash$fromData,])
plotBase <- (fixef(plotModel)[1])
plotMeans <- c(plotBase, plotBase + fixef(plotModel)[2], plotBase + fixef(plotModel)[3])
plotSE <- summary(plotModel)$coefficients[, "Std. Error"]

plotMeansDF <- data.frame(xSpot = 1:3, plotMeans1 = plotMeans, plotSE1 = plotMeans + plotSE, plotSE2 = plotMeans - plotSE)
yLabel <- agreementFraction

ggplot(allComparisons_combined_withMash[allComparisons_combined_withMash$toData != allComparisons_combined_withMash$fromData,], aes(x = analyteCombo, y = .data[[agreementFraction]])) +
#  geom_quasirandom(aes(size=.data[[normalizeCounts]], stroke=containsXQTL), shape = 21, color="black", alpha=0.6) +
  geom_quasirandom(aes(size=.data[[normalizeCounts]], fill=mediumSame), shape = 21, stroke=1, alpha=0.6) +
  #geom_quasirandom(aes(fill=mediumSame), shape = 21, stroke=1, alpha=0.6) +
  scale_size_continuous(
    range = c(1, 20), # Adjust the minimum and maximum point sizes
    breaks = c(10, 100, 1000, 10000), # Specify breaks for the legend
    name = "Number of QTLs" # Label for the legend
  ) +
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
  labs(x = "Analyte combination", y = "mashr correlation coefficient") +
  theme_bw(base_size = 14) + theme(panel.grid.major.x = element_blank(), panel.grid.minor.x = element_blank()) 
# export as 9x7inch

# for descriptives in the paper (swap out the comparison to be looked at as needed):
median(allComparisons_combined_withMash[(allComparisons_combined_withMash$toData != allComparisons_combined_withMash$fromData) & allComparisons_combined_withMash$analyteCombo == "mRNA_mRNA", agreementFraction], na.rm=TRUE)
summary(allComparisons_combined_withMash[(allComparisons_combined_withMash$toData != allComparisons_combined_withMash$fromData) & allComparisons_combined_withMash$analyteCombo == "mRNA_protein" & allComparisons_combined_withMash$numberOfQTLs > 9, agreementFraction], na.rm=TRUE)
# for overall weighted means in the text, use the plotMeansDF, which are the same as in the figures


# pairwise comparisons
analyteComboPairs <- data.frame(t(combn(unique(allComparisons_combined_withMash$analyteCombo), 2)))
ret <- apply(analyteComboPairs, 1, function(x){
  thisDat <- allComparisons_combined_withMash[allComparisons_combined_withMash$toData != allComparisons_combined_withMash$fromData & allComparisons_combined_withMash$analyteCombo %in% x,]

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
  
  mash_P <- NA
  try({
    mashModelFull <- lmer(mashCor ~ mediumSame + analyteCombo + (1|fromData) + (1|toData), data = thisDat)
    mashModelReduced <- lmer(mashCor ~ mediumSame + (1|fromData) + (1|toData), data = thisDat)
    mash_P <- anova(mashModelFull, mashModelReduced)$P[2]
  })
  
  ret <- c(pi_P, cor_P, allQTL_P, strongQTL_P, mash_P)
  ret
})
colnames(ret) <- str_c(analyteComboPairs[,1], analyteComboPairs[,2], sep=":")
rownames(ret) <- c("pi1_p", "cor_p", "allQTL_p", "strong_QTL_p", "mash_p")
t(ret)

#                             pi1_p     cor_p  allQTL_p strong_QTL_p    mash_p
#mRNA_mRNA:mRNA_protein       0.4173561 0.1047900 0.8260497    0.7441113 0.3913698
#mRNA_mRNA:protein_mRNA       0.4598171 0.2613457 0.3657305    0.1337666 0.3913698
#mRNA_mRNA:protein_protein    0.8453410 0.1598875 0.4974348    0.8905915 0.8659471
#mRNA_protein:protein_mRNA    0.1559341 0.8151313 0.3528621    0.3583541 0.9999999
#mRNA_protein:protein_protein 0.8727076 0.7435839 0.8097631    0.6610002 0.6334725
#protein_mRNA:protein_protein 0.5858632 0.6421033 0.3066478    0.3367315 0.6334725

# nothing significant with mash again

# chop out the redundant comparisons:
#                             pi1_p     cor_p       allQTL_p   strong_QTL_p    mash_p
#mRNA_mRNA:mRNA_protein       0.4173561 0.1047900 0.8260497    0.7441113 0.3913698
#mRNA_mRNA:protein_protein    0.8453410 0.1598875 0.4974348    0.8905915 0.8659471
#mRNA_protein:protein_protein 0.8727076 0.7435839 0.8097631    0.6610002 0.6334725


