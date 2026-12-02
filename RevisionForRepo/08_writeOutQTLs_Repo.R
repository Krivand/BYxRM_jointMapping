library(tidyverse)
library(readxl)


##################
# load the master QTL list 
# has individual datasets, specific loci, joint results
load("qtls_list_261105.Rda")

# individual QTL sets
# write them into one big file with dataset as a column
individualDatasets <- c("Brem_2002", "Brem_2005", "Smith_2008_Glucose", "Smith_2008_Ethanol", "Khan_2009", "Foss_2011", "Picotti_2013", "Albert_2018", "Grossbach_2022_mRNA", "Grossbach_2022_protein", "Albert_2014", "Parts_2014", "Brion_2020_mRNA", "Brion_2020_protein")

combined_table <- bind_rows(qtls_list[individualDatasets], .id = "dataset")
write.table(combined_table, file="individualQTLs_261112.txt", sep="\t", quote=FALSE, row.names=FALSE, col.names=TRUE)
# from this, need to trim off extra columns introduced by Parts, and fill in "conf_interval_min_marker_name" & "conf_interval_max_marker_name" columns to make the supplement table

# "specific" QTLs
combined_tableSpecific <- bind_rows(qtls_list[c("mRNA_specific_loci", "protein_specific_loci")], .id = "typeOfSpecificity")
write.table(combined_tableSpecific, file="specificQTLs_261105.txt", sep="\t", quote=FALSE, row.names=FALSE, col.names=TRUE)
