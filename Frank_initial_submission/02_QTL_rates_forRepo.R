library(tidyverse)
library(readxl)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(MASS)
library(car)
library(lme4)
library(lmerTest)
library(glmmTMB)
library(GenomicRanges)

###############################
# QTL counts, rates, etc
# colors were later adjusted externally, to match rest of the figures in the paper

QTLCounts <- read_xlsx("data/QTLCounts_251001.xlsx", na=c("", "NA"))
QTLCounts1 <- QTLCounts %>% filter(mappingApproach == "QTL" & !sampleSize == "data not available")
QTLCounts1$sampleSize <- as.numeric(QTLCounts1$sampleSize)
QTLCounts1$numberOfGenes <- as.numeric(QTLCounts1$numberOfGenes)
QTLCounts1$medium <- fct_relevel(QTLCounts1$medium, "SC", "YNB 2% glucose", "YNB 1% ethanol")

ggplot(QTLCounts1, aes(x=sampleSize, y = QTLsPerGene, color=molecule, shape=medium)) +
  geom_point(size=4) + theme_bw() + scale_color_brewer(palette = "Dark2") + scale_fill_brewer(palette = "Dark2") + ylab("Number of QTLs / number of genes") + xlab("Sample size") +
  ylim(0, max(QTLCounts$QTLsPerGene)) +
  ylim(0, 1.3) + xlim(0, 130) +
  geom_text_repel(aes(label = str_c(FirstAuthor, Year, sep=" ")), size = 3.5) +
  #geom_smooth(method=lm, se=FALSE, fullrange=TRUE, linetype = "dashed", linewidth=0.5, aes(fill = molecule)) +
  # CAREFUL HERE: colors for the XQTL lines are set manually!
  geom_hline(yintercept=QTLCounts$QTLsPerGene[QTLCounts$mappingApproach == "bulk segregant"], linetype="dashed", 
             color = brewer.pal(n = 3, name = "Dark2")[c(2,1,2)], size=1) +
  annotate("text", x = rep(0, 3), y = QTLCounts$QTLsPerGene[QTLCounts$mappingApproach == "bulk segregant"], label = str_c(QTLCounts$FirstAuthor, QTLCounts$Year, sep= " ")[QTLCounts$mappingApproach == "bulk segregant"], vjust = -1, hjust=-0, color = brewer.pal(n = 3, name = "Dark2")[c(2,1,2)])

# is the rate of detection different for RNA vs protein?
anova(glm.nb(numberOfQTLs ~ log10(sampleSize) * molecule + offset(log(QTLCounts1$numberOfGenes)), data = QTLCounts1))
#                            Df Deviance Resid. Df Resid. Dev  Pr(>Chi)    
#NULL                                           9     52.324              
#log10(sampleSize)           1   40.738         8     11.586 1.741e-10 ***
#molecule                    1    1.364         7     10.222    0.2429    
#log10(sampleSize):molecule  1    0.000         6     10.222    0.9968 

# without Albert & Bloom 2018
anova(glm.nb(numberOfQTLs ~ log10(sampleSize) * molecule + offset(log(QTLCounts_noAB18$numberOfGenes)), data = QTLCounts_noAB18))
#                           Df Deviance Resid. Df Resid. Dev  Pr(>Chi)    
#NULL                                           8     39.694              
#log10(sampleSize)           1  24.3874         7     15.307 7.878e-07 ***
#molecule                    1   5.2747         6     10.032   0.02164 *  
#log10(sampleSize):molecule  1   1.1284         5      8.904   0.28812  


# expand this model to separate cis and trans
temp <- pivot_longer(QTLCounts1, cols=c(numberOfCisQTLs, numberOfTransQTLs), names_to="cisOrTrans", values_to="nQTL")
temp_noAB18 <- temp %>% filter(Year != 2018)
temp1 <- temp %>% mutate(study = str_c(FirstAuthor, Year, molecule, sep="_"))
temp1_noAB18 <- temp1 %>% filter(Year != 2018)

# glmmTMB:
# https://stackoverflow.com/questions/65565135/model-convergence-warning-with-negative-binomial-glmer

theModel <- glmmTMB(nQTL ~ log10(sampleSize) * cisOrTrans * molecule + (1|study) + offset(log(as.matrix(temp1[,"numberOfGenes"]))), data = temp1, family="nbinom2")
Anova(theModel, type="III")
summary(theModel)
#                                                             Estimate Std. Error z value Pr(>|z|)    
#(Intercept)                                                    -6.2612     1.1529  -5.431  5.6e-08 ***
#log10(sampleSize)                                               1.9796     0.5467   3.621 0.000294 ***
#cisOrTransnumberOfTransQTLs                                    -0.3371     0.5093  -0.662 0.508041    
#moleculeprotein                                                 3.9732    10.7662   0.369 0.712092    
#log10(sampleSize):cisOrTransnumberOfTransQTLs                   0.8963     0.2407   3.723 0.000197 ***
#log10(sampleSize):moleculeprotein                              -2.4987     5.5031  -0.454 0.649794    
#cisOrTransnumberOfTransQTLs:moleculeprotein                    -3.6095     8.6632  -0.417 0.676933    
#log10(sampleSize):cisOrTransnumberOfTransQTLs:moleculeprotein   2.3289     4.3992   0.529 0.596543  


theModel_noAB18 <- glmmTMB(nQTL ~ log10(sampleSize) * cisOrTrans * molecule + (1|study) + offset(log(as.matrix(temp1_noAB18[,"numberOfGenes"]))), data = temp1_noAB18, family="nbinom2")
Anova(theModel_noAB18, type="III")
summary(theModel_noAB18)
#                                                             Estimate Std. Error z value Pr(>|z|)    
#(Intercept)                                                   -11.9246     2.0840  -5.722 1.05e-08 ***
#log10(sampleSize)                                               5.1819     1.1431   4.533 5.81e-06 ***
#cisOrTransnumberOfTransQTLs                                    -0.4911     1.3236  -0.371    0.711    
#moleculeprotein                                                 9.5546     9.5038   1.005    0.315    
#log10(sampleSize):cisOrTransnumberOfTransQTLs                   0.9815     0.7088   1.385    0.166    
#log10(sampleSize):moleculeprotein                              -5.6527     4.8643  -1.162    0.245    
#cisOrTransnumberOfTransQTLs:moleculeprotein                    -3.3318     8.8211  -0.378    0.706    
#log10(sampleSize):cisOrTransnumberOfTransQTLs:moleculeprotein   2.1742     4.4861   0.485    0.628  


#################
# facet plot showing cis and trans effects for each dataset

load("data/qtls_list_251003.RDa")
allQTLs <- rbind(bind_rows(qtls_list, .id="dataset"))
allQTLs <- allQTLs %>% filter(!dataset %in% c("Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein", "Picotti_2013"))
#allQTLs <- allQTLs %>% filter(!dataset %in% c("Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein"))
allQTLs$dataset <- fct_relevel(allQTLs$dataset, "Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Khan_2009", "Foss_2011", "Grossbach_2022_protein")
allQTLs$mRNAOrProtein <- case_when(allQTLs$dataset %in% c("Khan_2009", "Foss_2011", "Grossbach_2022_protein") ~ "protein", .default="mRNA")
allQTLs$cisOrTrans <- case_when(allQTLs$cis ~ "cis", .default="trans")
# Picotti is p=0.42 and SMALLER for cis, but let's exclude due to few QTLs (only 2 cis & 14 trans)


ann_text <- data.frame(cisOrTrans = 1.5, cor_coef  = 0.25, dataset = levels(allQTLs$dataset))
ann_text$wilcoxPValues <- sapply(ann_text$dataset, function(thisName){
  thisDat <- qtls_list[[thisName]]
  theseCis <- abs(thisDat[thisDat$cis,]$cor_coef)
  theseTrans <- abs(thisDat[!thisDat$cis,]$cor_coef)
  wilcox.test(theseCis, theseTrans)$p.value
})
ann_text$dataset <- factor(ann_text$dataset)
ann_text$dataset <- fct_relevel(ann_text$dataset, "Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Albert_2018", "Grossbach_2022_mRNA", "Khan_2009", "Foss_2011", "Grossbach_2022_protein")

facet_names <- as_labeller(
  c(`Brem_2002` = "Brem 2002", `Brem_2005` = "Brem 2005", `Smith_2008_Glucose` = "Smith 2008 glucose", `Smith_2008_Ethanol` = "Smith 2008 ethanol", `Albert_2018` = "Albert & Bloom 2018", `Grossbach_2022_mRNA` = "Grossbach 2022 mRNA", `Khan_2009` = "Khan 2009", `Foss_2011` = "Foss 2011", `Grossbach_2022_protein` = "Grossbach 2022 protein"))

ggplot(allQTLs, aes(cisOrTrans, abs(cor_coef), color=mRNAOrProtein)) +
  scale_color_brewer(palette = "Dark2") + scale_fill_brewer(palette = "Dark2") +
  ylab("Absolute effect size") + xlab("") + theme_bw() +
  geom_jitter(shape=16, position=position_jitter(0.4), size=0.2) +
  geom_violin(alpha=0.8) +
  geom_boxplot(width=0.1, color="grey", alpha=0.8, outliers=FALSE) +
  facet_wrap(~dataset, nrow=3, labeller = facet_names) +
  geom_text(data = ann_text, mapping = aes(x = 1.5, y = -Inf, label = str_c("P-value: ", signif(wilcoxPValues, digits=2))), color="black", hjust = "inward", vjust = -1)



############################
# cisVsTransPerGene

ggplot(QTLCounts1, aes(numberOfCisQTLs / numberOfGenes, numberOfTransQTLs / numberOfGenes, color=molecule, shape=medium)) +
  scale_color_brewer(palette = "Dark2") + scale_fill_brewer(palette = "Dark2") +
  xlab("Number of cis QTLs / number of genes") + ylab("Number of trans QTLs / number of genes") +
  ylim(0, 1.2) + xlim(0, 0.25) +
  geom_point(size=4) + theme_bw() +
  geom_text_repel(aes(label = str_c(FirstAuthor, "_", Year, "_", medium, ", \nn = ", sampleSize, "; genes: ", numberOfGenes)), size = 3.5) +
  geom_abline()


########################
# specifically look at Albert2014 QTLs
# for the 41 genes tested with cis

Albert14_geneInfo <- read_excel("data/41586_2014_BFnature12904_MOESM49_ESM.xlsx")
A14_cisGenes <- Albert14_geneInfo$ORF[Albert14_geneInfo$`localExperiment?` == "yes"] 

A14_QTLs <- read_excel("data/41586_2014_BFnature12904_MOESM50_ESM.xlsx")
# how many (trans) QTLs at the cisGenes?
# (did spot check to confirm that this table has no cis-pQTLs
# exceptions are YDL126, YNL061W, for which the "local" data was used in the distant mapping AND that had a local eQTL. so, trans-pQTLs are inflated by n=2, out 347
# 3 additional genes were treated this way but had no cis
A14_numberOfQTLsAtCisGenes <- A14_QTLs %>% filter(gene %in% A14_cisGenes) %>% group_by(gene) %>% summarise(numberOfQTLs = n())
summary(A14_numberOfQTLsAtCisGenes$numberOfQTLs)
sum(A14_numberOfQTLsAtCisGenes$numberOfQTLs)
#347 trans QTLs for 41 genes => 8.41 per gene
# fraction of QTLs that are trans:
347/(347+20)

# for the same genes in AB18:
qtls_list[["Albert_2018"]] %>% filter(gene_ID %in% A14_cisGenes) %>% filter(!cis) %>% count(gene_ID) %>% summary()
# median is seven, i.e. one fewer than in A14
# compare by paired test
tmpJoin <- inner_join(A14_numberOfQTLsAtCisGenes, qtls_list[["Albert_2018"]] %>% filter(gene_ID %in% A14_cisGenes) %>% filter(!cis) %>% count(gene_ID), by = join_by(gene == gene_ID))
t.test(tmpJoin$numberOfQTLs, tmpJoin$n, paired=FALSE)
# paired p = 0.44, unpaired p = 0.57
wilcox.test(tmpJoin$numberOfQTLs, tmpJoin$n, paired=TRUE)
# paired p = 0.49, unpaired p = 0.74


# similar comparison for ALL A14 genes
tmpJoin_AllA14_AB18 <- inner_join(qtls_list[["Albert_2014"]] %>% filter(!cis) %>% count(gene_ID),
                                  qtls_list[["Albert_2018"]] %>% filter(!cis) %>% count(gene_ID),
                                  by = join_by(gene_ID), suffix=c(".A14", ".AB18"))
wilcox.test(tmpJoin_AllA14_AB18$n.A14, tmpJoin_AllA14_AB18$n.AB18, paired=TRUE)
# p = 0.13
cor.test(tmpJoin_AllA14_AB18$n.A14, tmpJoin_AllA14_AB18$n.AB18, method="s")
# rho=0.33, p=2.7e-5
# similar complexity, QTL numbers are correlated

tmpJoin_AllB20p_AB18 <- inner_join(qtls_list[["Brion_2020_protein"]] %>% filter(!cis) %>% count(gene_ID),
                                  qtls_list[["Albert_2018"]] %>% filter(!cis) %>% count(gene_ID),
                                  by = join_by(gene_ID), suffix=c(".B20p", ".AB18"))
wilcox.test(tmpJoin_AllB20p_AB18$n.B20p, tmpJoin_AllB20p_AB18$n.AB18, paired=TRUE)
# p = 0.67


# Brion mRNA compared to others:
tmpJoin_AllB20m_AB18 <- inner_join(qtls_list[["Brion_2020_mRNA"]] %>% filter(!cis) %>% count(gene_ID),
                                   qtls_list[["Albert_2018"]] %>% filter(!cis) %>% count(gene_ID),
                                   by = join_by(gene_ID), suffix=c(".B20m", ".AB18"))
wilcox.test(tmpJoin_AllB20m_AB18$n.B20m, tmpJoin_AllB20m_AB18$n.AB18, paired=TRUE)
# p = 0.002

tmpJoin_AllB20m_A14 <- inner_join(qtls_list[["Brion_2020_mRNA"]] %>% filter(!cis) %>% count(gene_ID),
                                   qtls_list[["Albert_2014"]] %>% filter(!cis) %>% count(gene_ID),
                                   by = join_by(gene_ID), suffix=c(".B20m", ".A14"))
wilcox.test(tmpJoin_AllB20m_A14$n.B20m, tmpJoin_AllB20m_A14$n.A14, paired=TRUE)
# p = 0.02

tmpJoin_AllB20m_B20m <- inner_join(qtls_list[["Brion_2020_mRNA"]] %>% filter(!cis) %>% count(gene_ID),
                                  qtls_list[["Brion_2020_protein"]] %>% filter(!cis) %>% count(gene_ID),
                                  by = join_by(gene_ID), suffix=c(".B20m", ".B20p"))
wilcox.test(tmpJoin_AllB20m_B20m$n.B20m, tmpJoin_AllB20m_B20m$n.B20p, paired=TRUE)
# p = 0.016
