library(tidyverse)
library(readxl)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)

mashDat <- read.table("data/ds_pi_weighted_correlation_matrix.tsv", sep="\t", header=TRUE)
# careful here...
names(mashDat)
#[1] "Brem_2002"         "Brem_2005"         "SmithEth_2008"     "SmithGlc_2008"     "Khan_2009"         "Foss_2011"         "Picotti_2013"     
#[8] "AlbertAlt_2018"    "GrossbachRNA_2022" "GrossbachPRT_2022"
names(mashDat) <- c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")
rownames(mashDat) <- names(mashDat)

summary(mashDat[upper.tri(mashDat, diag = FALSE)])
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#0.4791  0.5662  0.7254  0.7282  0.8682  0.9638 

annotation_data <- data.frame(
  Analyte = factor(c("mRNA", "mRNA", "mRNA", "mRNA", "protein", "protein", "protein", "mRNA", "mRNA", "protein", "protein", "mRNA", "protein")),
#  Method = factor(c("QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "QTL", "X-QTL", "X-QTL", "X-QTL")),
  Medium = factor(c("SC", "SC", "YNB", "YNB Ethanol", "SC", "SC", "SC", "YNB", "SC", "SC", "YNB", "SC", "SC"))
)
rownames(annotation_data) <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Brion_2020_mRNA", "Brion_2020_protein")


#heatmap
anno_colors_list <- list(
  Analyte = c(mRNA = "#191970", protein = "#EC5800"),
  #Method = c(QTL = "#66C2A5FF", "X-QTL" = "#FFD92FFF"),
  Medium = c(SC = "#7fc97f", YNB = "#beaed4", "YNB Ethanol" = "#fdc086")
)
breaksList <- seq(0, 1, length.out = 101) # for forcing color scale to be 0 to 1

mashDatPlot <- mashDat
hc <- hclust(dist(mashDatPlot))
mashDatPlot <- mashDatPlot[hc$order, hc$order]
mashDatPlot[lower.tri(mashDatPlot, diag = FALSE)] <- NA

pheatmap(mashDatPlot, color = rev(colorRampPalette(rev(brewer.pal(n = 9, name = "YlOrRd")))(100)),
         display_numbers = round(mashDatPlot, 2), number_color = "grey80",
         breaks = breaksList, # Forces range 0-1
         cluster_rows = FALSE, cluster_cols = hcPlot, na_col = "white", # this reorders the rows AGAIN, which is nonsensical.
         annotation_col = annotation_data, annotation_colors = anno_colors_list,
         main = "Weighted mash correlation", labels_row = paste0("from: ", rownames(mashDatPlot)), labels_col = paste0("to: ", colnames(mashDatPlot)))


# the above does not give me what I want: lower triangle gone, but still have the dendrogram. It anyay keeps the lower, just makes it white!
# Just make the full heatmap and clip out in Illustrator
pheatmap(mashDat, color = rev(colorRampPalette(rev(brewer.pal(n = 9, name = "YlOrRd")))(100)),
         display_numbers = round(mashDat, 2), number_color = "grey80",
         breaks = breaksList, # Forces range 0-1
         annotation_col = annotation_data, annotation_colors = anno_colors_list,
         main = "Weighted mash correlation", labels_row = paste0("from: ", rownames(mashDat)), labels_col = paste0("to: ", colnames(mashDat)))




######################
# PC plots

PCDat <- read.table("data/ds_pi_weighted_eigenvectors.tsv", sep="\t", header=TRUE)
rownames(PCDat) <- PCDat[,1]
PCDat <- as.matrix(PCDat[,2:ncol(PCDat)])
colnames(PCDat) <- paste0("PC", 1:ncol(PCDat))
rownames(PCDat) <- c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein")

# make the largest value positive
for(i in 1:ncol(PCDat)){
  if(sign(PCDat[,i][which(abs(PCDat[,i]) == max(abs(PCDat[,i])))]) == -1){
    PCDat[,i] <- PCDat[,i] * -1
  }
}

# widen
PCDatWide <- data.frame(PCDat) %>% rownames_to_column(var = "Dataset") %>% pivot_longer(cols = -Dataset, names_to = "PC", values_to = "Loading")
PCDatWide <- PCDatWide %>% mutate(Analyte = if_else(Dataset %in% c("Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Albert_2018", "Grossbach_2022_mRNA"), "mRNA", "protein"))
PCDatWide <- PCDatWide %>% mutate(Medium = case_when(
  Dataset %in% c("Smith_2008_Ethanol") ~ "YNB Ethanol",
  Dataset %in% c("Smith_2008_Glucose", "Albert_2018") ~ "YNB",
  TRUE ~ "SC"))
PCDatWide <- PCDatWide %>% mutate(PVE = case_when(
  PC == "PC1" ~ 0.827080069,
  PC == "PC2" ~ 0.085573021,
  PC == "PC3" ~ 0.041929591,
  PC == "PC4" ~ 0.021720111,
  PC == "PC5" ~ 0.011143014,
  PC == "PC6" ~ 0.006527073,
  PC == "PC7" ~ 0.002006888,
  PC == "PC8" ~ 0.001460343,
  PC == "PC9" ~ 0.001338376,
  PC == "PC10" ~ 0.001221513
  ))
PCDatWide$PVE <- paste0("Variance: ", round(PCDatWide$PVE * 100, 1), "%")

PCDatWide <- PCDatWide %>% mutate(Dataset = fct_relevel(Dataset, "Brem_2002", "Brem_2005", "Smith_2008_Ethanol", "Smith_2008_Glucose", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein"))
PCDatWide <- PCDatWide %>% mutate(PC = fct_relevel(PC, paste0("PC", 1:10)))

plotCols <- c("mRNA" = "#191970", "protein" = "#EC5800")
plotCols <- c("mRNA" = "#191970", "protein" = "#EC5800", "SC" = "#7fc97f", "YNB" = "#beaed4", "YNB Ethanol" = "#fdc086")
#outlineCols <- c("SC" = "#7fc97f", "YNB" = "#beaed4", "YNB Ethanol" = "#fdc086")

ggplot(PCDatWide, aes(x = Dataset, y=Loading, fill=Analyte, colour = Medium)) +
  geom_col() +
  scale_fill_manual(values = plotCols) + scale_color_manual(values = plotCols) +
  facet_wrap(~ PC + PVE, nrow=2, labeller = label_wrap_gen(multi_line = FALSE)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# top 3 for main figure
ggplot(PCDatWide[PCDatWide$PC %in% c("PC1", "PC2", "PC3"),], aes(x = Dataset, y=Loading, fill=Analyte, colour = Medium)) +
  geom_col() +
  scale_fill_manual(values = plotCols) + scale_color_manual(values = plotCols) +
  facet_wrap(~ PC + PVE, nrow=3, labeller = label_wrap_gen(multi_line = FALSE)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 45, hjust = 1))

# remaining 7 for supplement
ggplot(PCDatWide[!PCDatWide$PC %in% c("PC1", "PC2", "PC3"),], aes(x = Dataset, y=Loading, fill=Analyte)) +
  geom_col() +
  scale_fill_manual(values = plotCols) + scale_color_manual(values = plotCols) +
  facet_wrap(~ PC + PVE, nrow=3, labeller = label_wrap_gen(multi_line = FALSE)) +
  theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1))
