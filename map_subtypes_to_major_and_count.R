#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(Seurat))

out_dir <- "outputs/donor_subtype_mapping_20261125"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- c(
  major = "Rdata/1.5_Dong_Zheng_MajorCelltype_harmony_umap_tsne.Rds",
  endothelial = "Rdata/1.6_Endothelial_Dong_Zheng_rename.Rds",
  immune = "Rdata/1.6_Immune_Dong_Zheng_rename.Rds",
  smc = "Rdata/Wengxingyu_9Sample_SMC1-5_20260818.Rds",
  refined = "Rdata/Wengxingyu_vSMC1-5_Fibroblast_refined_47133cells.Rds"
)
objs <- lapply(files, readRDS)
base <- objs$major
cells <- colnames(base)
orig <- as.character(base$Celltype)
sample <- as.character(base$Sample)
sample2 <- as.character(base$Sample2)
stopifnot(length(cells) == 56625L, !anyDuplicated(cells), !anyNA(orig), !anyNA(sample))

for (nm in names(objs)[-1]) {
  x <- objs[[nm]]
  stopifnot(!anyDuplicated(colnames(x)), all(colnames(x) %in% cells))
  ix <- match(colnames(x), cells)
  stopifnot(identical(as.character(x$Sample), sample[ix]))
}
smc_ids <- colnames(objs$smc)
refined <- objs$refined
refined_fibro_ids <- colnames(refined)[as.character(refined$Celltype) == "Fibroblast"]
stopifnot(setequal(smc_ids, colnames(refined)[as.character(refined$Celltype) != "Fibroblast"]))
stopifnot(identical(as.character(objs$smc$Celltype[match(smc_ids, colnames(objs$smc))]),
                    as.character(refined$Celltype[match(smc_ids, colnames(refined))])))

mapped_major <- orig
mapped_subtype <- orig
mapped_source <- rep("major_only", length(cells))
assign_labels <- function(ids, labels, family, source) {
  ix <- match(ids, cells)
  stopifnot(!anyNA(ix), !any(mapped_source[ix] != "major_only"))
  mapped_major[ix] <<- if (length(family) == 1L) family else family
  mapped_subtype[ix] <<- labels
  mapped_source[ix] <<- source
}

# These mutually exclusive assignments resolve the 127 endothelial/refined-fibroblast overlaps.
assign_labels(smc_ids, as.character(objs$smc$Celltype), "vSMC", "SMC_subcluster")
assign_labels(refined_fibro_ids, rep("Fibroblast", length(refined_fibro_ids)),
              "Fibroblast", "refined_fibroblast")
endo_ids <- setdiff(colnames(objs$endothelial), refined_fibro_ids)
assign_labels(endo_ids, as.character(objs$endothelial$Celltype[match(endo_ids, colnames(objs$endothelial))]),
              "Endothelial", "endothelial_subcluster")
immune_ids <- colnames(objs$immune)
immune_labels <- as.character(objs$immune$Celltype)
immune_family <- ifelse(grepl("^(Macro_|cDC|Myeloid)", immune_labels), "Myeloid",
                        ifelse(grepl("^NK", immune_labels), "NK", "T"))
assign_labels(immune_ids, immune_labels, immune_family, "immune_subcluster")

base$Major_celltype_original <- orig
base$Mapped_major_celltype <- mapped_major
base$Mapped_subtype <- mapped_subtype
base$Mapped_annotation_source <- mapped_source
saveRDS(base, file.path(out_dir, "MajorCelltype_with_mapped_subtypes.rds"), compress = TRUE)

md <- data.frame(Cell = cells, Sample = sample,
                 Group = ifelse(sample2 == "Rad", "RA", "PTA"),
                 Major_original = orig, Major_mapped = mapped_major,
                 Subtype_mapped = mapped_subtype,
                 Annotation_source = mapped_source, stringsAsFactors = FALSE)
write.csv(md, file.path(out_dir, "cell_annotation_mapping.csv"), row.names = FALSE)

make_counts <- function(type_col, family = FALSE) {
  keys <- expand.grid(Sample=unique(md$Sample), Celltype=sort(unique(md[[type_col]])),
                      stringsAsFactors=FALSE)
  keys$Group <- ifelse(grepl("^Rad",keys$Sample),"RA","PTA")
  keys <- keys[order(keys$Group,keys$Sample,keys$Celltype),]
  tab <- as.data.frame(table(md$Sample,md[[type_col]]), stringsAsFactors=FALSE)
  names(tab) <- c("Sample","Celltype","Cell_count")
  d <- merge(keys,tab,by=c("Sample","Celltype"),all.x=TRUE,sort=FALSE)
  d$Group <- ifelse(grepl("^Rad",d$Sample),"RA","PTA")
  d$Cell_count[is.na(d$Cell_count)] <- 0L
  d$Total_all_cells <- as.integer(table(md$Sample)[d$Sample])
  d$Percent_of_all_cells <- 100*d$Cell_count/d$Total_all_cells
  if (family) {
    family_key <- unique(md[,c("Subtype_mapped","Major_mapped")])
    stopifnot(!anyDuplicated(family_key$Subtype_mapped))
    d$Major_mapped <- family_key$Major_mapped[match(d$Celltype,family_key$Subtype_mapped)]
    total_family <- table(md$Sample,md$Major_mapped)
    d$Total_mapped_major <- as.integer(total_family[cbind(d$Sample,d$Major_mapped)])
    d$Percent_within_mapped_major <- ifelse(d$Total_mapped_major>0,
                                             100*d$Cell_count/d$Total_mapped_major, NA_real_)
    d <- d[,c("Sample","Group","Major_mapped","Celltype","Cell_count","Total_mapped_major","Percent_within_mapped_major","Total_all_cells","Percent_of_all_cells")]
  } else d <- d[,c("Sample","Group","Celltype","Cell_count","Total_all_cells","Percent_of_all_cells")]
  d[order(d$Group,d$Sample,d$Celltype),]
}
original_counts <- make_counts("Major_original")
mapped_major_counts <- make_counts("Major_mapped")
subtype_counts <- make_counts("Subtype_mapped", TRUE)
write.csv(original_counts,file.path(out_dir,"original_major_counts.csv"),row.names=FALSE)
write.csv(mapped_major_counts,file.path(out_dir,"mapped_major_counts.csv"),row.names=FALSE)
write.csv(subtype_counts,file.path(out_dir,"mapped_subtype_counts.csv"),row.names=FALSE)

cross <- as.data.frame(table(Major_original=orig,Major_mapped=mapped_major), stringsAsFactors=FALSE)
cross <- cross[cross$Freq>0,]
names(cross)[3] <- "Cell_count"
write.csv(cross,file.path(out_dir,"major_annotation_crosscheck.csv"),row.names=FALSE)
qc <- data.frame(
  Check=c("Total cells","SMC matched","Endothelial matched","Immune matched","Refined fibroblast matched",
          "Endothelial/refined fibroblast overlap resolved to fibroblast","Original major versus mapped major changed",
          "Donor sample mismatch","Unmapped to any subtype source"),
  Value=c(length(cells),length(smc_ids),length(endo_ids),length(immune_ids),length(refined_fibro_ids),
          length(intersect(colnames(objs$endothelial),refined_fibro_ids)),sum(orig!=mapped_major),0L,
          sum(mapped_source=="major_only"))
)
write.csv(qc,file.path(out_dir,"mapping_qc.csv"),row.names=FALSE)
stopifnot(sum(original_counts$Cell_count)==length(cells),sum(mapped_major_counts$Cell_count)==length(cells),
          sum(subtype_counts$Cell_count)==length(cells))
cat("Output:",out_dir,"\n")
print(qc)
