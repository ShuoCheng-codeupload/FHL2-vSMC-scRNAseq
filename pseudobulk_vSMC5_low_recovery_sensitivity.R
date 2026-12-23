#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

input_rds <- "Rdata/Wengxingyu_SMC_full_atlas_DoubletFinder_singlets_7.5pct.Rds"
output_dir <- "pseudobulk_vSMC5_low_recovery_sensitivity"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

min_cells <- 10L
excluded_low_recovery <- c("Rad04", "Tib01")
focus_genes <- c(
  "FHL2", "CCL19", "CCL21", "CXCL12", "ACTA2", "CNN1",
  "MYH11", "TAGLN", "THY1", "FGF7", "APOE", "CFD"
)

obj <- readRDS(input_rds)
DefaultAssay(obj) <- "RNA"
required <- c("Sample", "Sample2", "Celltype")
if (!all(required %in% colnames(obj[[]]))) {
  stop("Missing metadata: ", paste(setdiff(required, colnames(obj[[]])), collapse = ", "))
}
if (!"counts" %in% Layers(obj[["RNA"]])) stop("RNA counts layer is required.")

md <- obj[[]] %>%
  transmute(
    Cell = rownames(.),
    Sample = as.character(Sample),
    Group = recode(as.character(Sample2), Rad = "RA", Tib = "PTA"),
    Celltype = as.character(Celltype),
    Comp_Group = ifelse(Celltype == "vSMC5", "vSMC5", "Other_vSMC")
  )
if (anyNA(md[, c("Sample", "Group", "Celltype")])) stop("Missing grouping metadata.")
if (!setequal(unique(md$Celltype), paste0("vSMC", 1:5))) {
  stop("Expected exactly vSMC1-vSMC5.")
}

obj$Comp_Group_sensitivity <- md$Comp_Group[match(colnames(obj), md$Cell)]
Idents(obj) <- "Comp_Group_sensitivity"
pb <- AggregateExpression(
  obj, assays = "RNA", slot = "counts", return.seurat = TRUE,
  group.by = c("Sample", "ident"), verbose = FALSE
)
counts <- round(GetAssayData(pb, assay = "RNA", layer = "counts"))

pb_names <- colnames(counts)
comp_group <- ifelse(grepl("_(Other[-_]vSMC)$", pb_names), "Other_vSMC",
                     ifelse(grepl("_vSMC5$", pb_names), "vSMC5", NA))
sample <- sub("_(Other[-_]vSMC|vSMC5)$", "", pb_names)
sample_group <- unique(md[, c("Sample", "Group")])
coldata <- data.frame(
  Sample = sample,
  Comp_Group = comp_group,
  row.names = pb_names,
  stringsAsFactors = FALSE
) %>% left_join(sample_group, by = "Sample")
rownames(coldata) <- pb_names

cell_tab <- with(md, table(Sample, Comp_Group))
coldata$Cell_number <- as.integer(cell_tab[
  cbind(coldata$Sample, coldata$Comp_Group)
])
pair_counts <- as.data.frame.matrix(cell_tab) %>%
  tibble::rownames_to_column("Sample") %>%
  left_join(sample_group, by = "Sample") %>%
  mutate(
    Eligible_at_10_cells = Other_vSMC >= min_cells & vSMC5 >= min_cells,
    Included_all_9_model = Eligible_at_10_cells,
    Included_7_donor_sensitivity = Eligible_at_10_cells &
      !Sample %in% excluded_low_recovery
  )
write.csv(pair_counts,
          file.path(output_dir, "pseudobulk_cell_counts_and_inclusion.csv"),
          row.names = FALSE)

run_paired_deseq <- function(included_samples, analysis_name) {
  cd <- coldata[coldata$Sample %in% included_samples, , drop = FALSE]
  cd <- cd[order(cd$Sample, cd$Comp_Group), , drop = FALSE]
  stopifnot(all(table(cd$Sample) == 2L))
  cd$Sample <- factor(cd$Sample)
  cd$Comp_Group <- factor(cd$Comp_Group, levels = c("Other_vSMC", "vSMC5"))
  x <- counts[, rownames(cd), drop = FALSE]
  keep_gene <- rowSums(x >= 10) >= 2

  dds <- DESeqDataSetFromMatrix(
    countData = x[keep_gene, , drop = FALSE],
    colData = cd,
    design = ~ Sample + Comp_Group
  )
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(
    dds, contrast = c("Comp_Group", "vSMC5", "Other_vSMC"), alpha = 0.05
  )
  out <- as.data.frame(res) %>%
    tibble::rownames_to_column("Gene") %>%
    arrange(padj, pvalue)
  write.csv(out, file.path(output_dir, paste0(analysis_name, "_DESeq2_results.csv")),
            row.names = FALSE)
  list(result = out, included_samples = included_samples,
       pseudobulk_samples = nrow(cd), genes_tested = sum(keep_gene))
}

all9_samples <- pair_counts$Sample[pair_counts$Included_all_9_model]
seven_samples <- pair_counts$Sample[pair_counts$Included_7_donor_sensitivity]
if (length(all9_samples) != 9L || length(seven_samples) != 7L) {
  stop("Expected 9 donors in baseline and 7 after excluding Rad04/Tib01.")
}

fit9 <- run_paired_deseq(all9_samples, "all_9_donors")
fit7 <- run_paired_deseq(seven_samples, "exclude_Rad04_Tib01_7_donors")

comparison <- full_join(
  fit9$result %>%
    select(Gene, baseMean_9 = baseMean, log2FC_9 = log2FoldChange,
           lfcSE_9 = lfcSE, pvalue_9 = pvalue, padj_9 = padj),
  fit7$result %>%
    select(Gene, baseMean_7 = baseMean, log2FC_7 = log2FoldChange,
           lfcSE_7 = lfcSE, pvalue_7 = pvalue, padj_7 = padj),
  by = "Gene"
)
write.csv(comparison,
          file.path(output_dir, "all9_vs_exclude_low_recovery_DESeq2_comparison.csv"),
          row.names = FALSE)

key_comparison <- comparison %>%
  filter(Gene %in% focus_genes) %>%
  mutate(
    Direction_9 = case_when(log2FC_9 > 0 ~ "Higher in vSMC5",
                            log2FC_9 < 0 ~ "Higher in other vSMCs",
                            TRUE ~ "No change"),
    Direction_7 = case_when(log2FC_7 > 0 ~ "Higher in vSMC5",
                            log2FC_7 < 0 ~ "Higher in other vSMCs",
                            TRUE ~ "No change")
  )
write.csv(key_comparison,
          file.path(output_dir, "key_genes_all9_vs_exclude_low_recovery.csv"),
          row.names = FALSE)

plot_data <- comparison %>%
  filter(is.finite(log2FC_9), is.finite(log2FC_7)) %>%
  mutate(Label = ifelse(Gene %in% focus_genes, Gene, ""))
pearson_r <- cor(plot_data$log2FC_9, plot_data$log2FC_7, method = "pearson")
spearman_rho <- cor(plot_data$log2FC_9, plot_data$log2FC_7, method = "spearman")

p <- ggplot(plot_data, aes(log2FC_9, log2FC_7)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              linewidth = 0.45, color = "#666666") +
  geom_point(size = 1.25, alpha = 0.32, color = "#386CB0") +
  geom_point(data = filter(plot_data, Label != ""),
             size = 2.3, alpha = 0.9, color = "#C33C3C") +
  geom_text_repel(data = filter(plot_data, Label != ""), aes(label = Label),
                  seed = 20261123, size = 3.4, max.overlaps = Inf,
                  box.padding = 0.45, point.padding = 0.25,
                  min.segment.length = 0) +
  labs(
    x = expression(log[2]~"fold change, all 9 donors"),
    y = expression(log[2]~"fold change, excluding RA-4 and PTA-1"),
    title = "Pseudobulk sensitivity to low-recovery donors",
    subtitle = sprintf("%s common genes; Pearson r = %.3f; Spearman rho = %.3f",
                       format(nrow(plot_data), big.mark = ","), pearson_r,
                       spearman_rho)
  ) +
  coord_equal() +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "#555555"))

ggsave(file.path(output_dir, "Figure_log2FC_all9_vs_exclude_low_recovery.png"),
       p, width = 7.4, height = 6.6, dpi = 400, bg = "white")
ggsave(file.path(output_dir, "Figure_log2FC_all9_vs_exclude_low_recovery.pdf"),
       p, width = 7.4, height = 6.6, device = cairo_pdf, bg = "white")

capture.output({
  cat("Paired pseudobulk vSMC5 versus other vSMC sensitivity analysis\n\n")
  cat("Input:", normalizePath(input_rds), "\n")
  cat("Assay/layer: RNA/counts (integer pseudobulk sums)\n")
  cat("Minimum cells in each donor x compartment:", min_cells, "\n")
  cat("Gene filter: count >=10 in at least 2 pseudobulk samples, applied separately\n")
  cat("Design: ~ Sample + Comp_Group\n")
  cat("Contrast: vSMC5 versus Other_vSMC; positive log2FC = higher in vSMC5\n\n")
  cat("All 9 donors:", paste(fit9$included_samples, collapse = ", "), "\n")
  cat("Pseudobulk samples:", fit9$pseudobulk_samples,
      " Genes tested:", fit9$genes_tested, "\n\n")
  cat("Seven-donor sensitivity:", paste(fit7$included_samples, collapse = ", "), "\n")
  cat("Pseudobulk samples:", fit7$pseudobulk_samples,
      " Genes tested:", fit7$genes_tested, "\n\n")
  cat("Common genes with estimable log2FC:", nrow(plot_data), "\n")
  cat("Pearson r:", pearson_r, "\n")
  cat("Spearman rho:", spearman_rho, "\n\n")
  cat("Key genes:\n")
  print(key_comparison, row.names = FALSE)
  cat("\nSession information:\n")
  print(sessionInfo())
}, file = file.path(output_dir, "analysis_summary_and_sessionInfo.txt"))

cat("Completed pseudobulk low-recovery sensitivity analysis in",
    normalizePath(output_dir), "\n")
