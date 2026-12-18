root = "/PHShome/kv1026/p05"
cat("Directory exists",dir.exists(root),"\n")
print(list.files(root,pattern="mash|remap_functions|imed",ignore.case=TRUE))
base = file.path(root,"imed")
d = file.path(base,"mashr","ds_training")
print(list.files(base,pattern="mash|analyte"))
print(list.files(file.path(base,"mashr")))
print(list.files(d))
print(list.files(file.path(base,"mashr","ds_sharing_analyses")))
for (f in list.files(root,pattern="^jMashr.*[.]R$",full.names=TRUE)) {
  cat(basename(f),"\n")
  print(head(grep("alpha =|alpha=|mash_set_data|mash\\(|global_mash_model|mixture|line cross|direction_match",readLines(f,warn=FALSE),value=TRUE),30))
}
library(mashr)
cat("mashr",as.character(packageVersion("mashr")),"\n")
read_fit = function(x) readRDS(file.path(d,paste0("ds_",x,".rds")))
for (x in c("metadata_qtl","null_correlation","global_mash_model","train_data","training_rows_supported_analyte_global_ldpruned")) try({
  obj = read_fit(x)
  cat(x,"\n")
  if (x=="metadata_qtl") print(obj[,c("study","analyte")]) else if (x=="null_correlation") print(obj) else if (length(obj$blocks)) {
    print(length(obj$blocks))
    str(obj$blocks[[1]],max.level=1)
    print(head(names(obj$blocks)))
  } else str(obj,max.level=2,list.len=14)
})
for (x in c("ixn","geno")) try({
  a = new.env()
  q = a[[load(file.path(base,paste0("qtls_aug_analyte_",x,".rda")),envir=a)[1]]]
  print(names(q))
  print(table(q$bin))
  if(x=="ixn") print(table(q$marker[q$bin=="line cross"]))
})
a = new.env()
print(load(file.path(d,"ds_gene_fits_supported_analyte.rda"),envir=a))
print(length(a$gene_fits))
str(a$gene_fits[[1]][[1]],max.level=1)
cat("Done\n")
