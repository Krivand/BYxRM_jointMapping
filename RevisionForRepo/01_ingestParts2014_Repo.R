# add Parts 2014 to the qtls_lists
library(tidyverse)
library(readxl)
library(GenomicRanges)


load("data/qtls_list_260204.RDa")

Parts14 <- read_xlsx("data/Parts2014_S7_modified.xlsx", na=c("", "NA"))

# make/change needed columns
Parts14$CI_chr <- str_c("chr", Parts14$CI_chr, sep="")
Parts14$marker_name <- str_c(Parts14$CI_chr, Parts14$CI_peak_base, sep=":")

# how many unique genes?
length(unique(Parts14$gene_ID))
# 23, but 25 were mapped according to the paper. paper says that number of QTLs ranged from zero to 22, median five
# so apparently there were two genes with zero QTLs.
# what are they genes? Their Table S6 also has only 23.
# In the Dataset S1, there are files for these genes:
#YPL058C, YOR153W, YOL151W, YOL098C, YNR019W, YNL301C, YMR189W, YMR170C, YMR011W, YLR249W, YJR009C, YJL088W, YJL052W, YHR174W, YHR053C, YHR023W, YGR234W, YFR001W, YER053C-A, YDR461W, YDR077W, YBR072W, YAL044C
# that is still only 23
# OK, 23 it is

#how many QTLs?
nrow(Parts14)
# 353
# this seems high; >15 per gene
# distribution per gene?
summary(as.numeric(table(Parts14$gene_ID)))
# median = 14. their paper says 5
# what was the set they actually analyzed?
# "we found 156 genomic regions in which the RM allele frequency was at least 20% different between the GFP low and high populations and defined these as protein level quantitative trait loci (pQTLs; false discovery rate = 22%)"
# which are these 156?
# is it based on effect size (we already called this "cor_coef" here, but it is an allele frequency difference, I think)
length(which(abs(Parts14$cor_coef) >= 0.2))
# 162. closer!
#Supplemental methods: "...and the posterior mean of the allele frequency difference was at least 5 standard deviations away from 0. "
length(which(abs(Parts14$cor_coef) >= 0.2 & Parts14$SDs_from_zero > 5))
# 161. closer again; still 5 too many. maybe we just go with these
# what if we do their "FDR"?
length(which(Parts14$average_fraction_of_sites_in_replication_set_that_have_at_least_this_magnitude_of_pQTL_signal <= 0.2))
# only 48. That's not it either

Parts14_reported <- Parts14[abs(Parts14$cor_coef) >= 0.2 & Parts14$SDs_from_zero > 5,]
summary(as.numeric(table(Parts14_reported$gene_ID)))
#Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#1.0     3.5     5.0     7.0     9.0    21.0 
# OK, that is close enough to what they reported in the paper

qtls_list[["Parts_2014"]] <- Parts14_reported
save(qtls_list, file="data/qtls_list_260819.RDa")


# once run including Parts14, update the mRNA/protein specific etc loci:
load("data/qtls_list_260819.RDa")
# replace the previous "specific" lists
qtls_list[["mRNA_specific_loci"]] <- NULL
qtls_list[["protein_specific_loci"]] <- NULL

load("R_combined_ranges_proteinAtLeast2_noRNA_anyStrand_261105.RData")
load("R_combined_ranges_mRNAAtLeast2_noProtein_anyStrand_260821.RData")

# now attach them to the qtls_list
# make some needed columns for consistency with the other qtl sets, then just append everything as a DF
qtls_list[["mRNA_specific_loci"]] <- data.frame(
  gene_ID = str_split_i(as.character(seqnames(combined_ranges_mRNAAtLeast2_noProtein_anyStrand)), "_", 2),
  marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_mRNAAtLeast2_noProtein_anyStrand)), "_", 1), ":",
                      round(((as.data.frame(ranges(combined_ranges_mRNAAtLeast2_noProtein_anyStrand))$start + as.data.frame(ranges(combined_ranges_mRNAAtLeast2_noProtein_anyStrand))$end)/2))
  ),
  conf_interval_min_marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_mRNAAtLeast2_noProtein_anyStrand)), "_", 1), ":", as.data.frame(ranges(combined_ranges_mRNAAtLeast2_noProtein_anyStrand))$start),
  conf_interval_max_marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_mRNAAtLeast2_noProtein_anyStrand)), "_", 1), ":", as.data.frame(ranges(combined_ranges_mRNAAtLeast2_noProtein_anyStrand))$end),
  as.data.frame(combined_ranges_mRNAAtLeast2_noProtein_anyStrand) # just append everything else as a df
)

qtls_list[["protein_specific_loci"]] <- data.frame(
  gene_ID = str_split_i(as.character(seqnames(combined_ranges_proteinAtLeast2_noRNA_anyStrand)), "_", 2),
  marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_proteinAtLeast2_noRNA_anyStrand)), "_", 1), ":",
                      round(((as.data.frame(ranges(combined_ranges_proteinAtLeast2_noRNA_anyStrand))$start + as.data.frame(ranges(combined_ranges_proteinAtLeast2_noRNA_anyStrand))$end)/2))
  ),
  conf_interval_min_marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_proteinAtLeast2_noRNA_anyStrand)), "_", 1), ":", as.data.frame(ranges(combined_ranges_proteinAtLeast2_noRNA_anyStrand))$start),
  conf_interval_max_marker_name = str_c(str_split_i(as.character(seqnames(combined_ranges_proteinAtLeast2_noRNA_anyStrand)), "_", 1), ":", as.data.frame(ranges(combined_ranges_proteinAtLeast2_noRNA_anyStrand))$end),
  as.data.frame(combined_ranges_proteinAtLeast2_noRNA_anyStrand) # just append everything else as a df
)

# and save
#save(qtls_list, file="qtls_list_261105.RDa")


