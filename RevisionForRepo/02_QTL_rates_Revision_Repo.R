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
library(ggbreak)

###############################
# QTL counts, rates, etc
# updated colors and x-axis break

QTLCounts <- read_xlsx("data/QTLCounts_260819.xlsx", na=c("", "NA"))
QTLCounts1 <- QTLCounts %>% filter(mappingApproach == "QTL" & !sampleSize == "data not available")
QTLCounts1$sampleSize <- as.numeric(QTLCounts1$sampleSize)
QTLCounts1$numberOfGenes <- as.numeric(QTLCounts1$numberOfGenes)
QTLCounts1$medium <- fct_relevel(QTLCounts1$medium, "SC", "YNB 2% glucose", "YNB 1% ethanol")

ggplot(QTLCounts1, aes(x=sampleSize, y = QTLsPerGene, color=molecule, shape=medium)) +
  geom_point(size=4) + theme_bw() + scale_color_manual(values = c(mRNA = "#191970", protein = "#EC5800")) + ylab("Number of QTLs / number of genes") + xlab("Sample size") +
  xlim(0, 1030) +
  geom_text_repel(aes(label = str_c(FirstAuthor, Year, sep=" ")), size = 3.5) +
  scale_x_continuous(breaks = seq(0, 1000, by = 50)) +
  scale_x_break(c(120, 980)) +
  # CAREFUL HERE: colors for the XQTL lines are set manually!
  geom_hline(yintercept=QTLCounts$QTLsPerGene[QTLCounts$mappingApproach == "bulk segregant"], linetype="dashed", 
             color = c("#EC5800", "#191970", "#EC5800", "#EC5800"), size=1) +
  annotate("text", x = rep(0, 4), y = QTLCounts$QTLsPerGene[QTLCounts$mappingApproach == "bulk segregant"], label = str_c(QTLCounts$FirstAuthor, QTLCounts$Year, sep= " ")[QTLCounts$mappingApproach == "bulk segregant"], vjust = -1, hjust=-0, color = c("#EC5800", "#191970", "#EC5800", "#EC5800"))
# Parts is the same height as Brion20 proteins. Edit the plot afterwards to fix label collision



##############
# compare Parts to AB18

tmpJoin_AllP14_AB18 <- inner_join(qtls_list[["Parts_2014"]] %>% filter(!cis) %>% count(gene_ID),
                                  qtls_list[["Albert_2018"]] %>% filter(!cis) %>% count(gene_ID),
                                  by = join_by(gene_ID), suffix=c(".P14", ".AB18"))
wilcox.test(tmpJoin_AllP14_AB18$n.P14, tmpJoin_AllP14_AB18$n.AB18, paired=TRUE)
# p = 0.127
