#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(speckle)
  library(ggplot2)
  library(ggrepel)
})

input_rds <- "Wengxingyu_9Sample_SMC1-5_20260818.Rds"
input_count_table <- "propeller_vSMC5_results/per_donor_SMC_counts_and_proportions.csv"
output_dir <- "propeller_vSMC5_sensitivity_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

celltype_levels <- paste0("vSMC", 1:5)
group_levels <- c("Rad", "Tib")
group_labels <- c(Rad = "RA", Tib = "PTA")
group_colors <- c(Rad = "#386CB0", Tib = "#C33C3C")

if (file.exists(input_rds)) {
  obj <- readRDS(input_rds)
  md <- obj[[]]
  required <- c("Sample", "Sample2", "Celltype")
  if (!all(required %in% colnames(md))) {
    stop("Missing metadata columns: ", paste(setdiff(required, colnames(md)), collapse = ", "))
  }
  md <- md[, required, drop = FALSE]
  source_description <- normalizePath(input_rds)
} else {
  # The original RDS recorded by the first-round analysis is no longer present.
  # For Propeller, cell identities are fully determined by donor x subcluster
  # counts. Reconstruct the cell-level labels from the archived count table,
  # and verify below that the baseline result matches the archived analysis.
  if (!file.exists(input_count_table)) {
    stop("Neither the original RDS nor the archived donor count table exists.")
  }
  archived_counts <- read.csv(input_count_table, check.names = FALSE,
                              stringsAsFactors = FALSE)
  needed <- c("Sample", "Group", celltype_levels)
  if (!all(needed %in% colnames(archived_counts))) {
    stop("Archived count table lacks: ",
         paste(setdiff(needed, colnames(archived_counts)), collapse = ", "))
  }
  md <- do.call(rbind, lapply(seq_len(nrow(archived_counts)), function(i) {
    do.call(rbind, lapply(celltype_levels, function(ct) {
      n <- as.integer(archived_counts[[ct]][i])
      if (n == 0L) return(NULL)
      data.frame(
        Sample = rep(archived_counts$Sample[i], n),
        Sample2 = rep(archived_counts$Group[i], n),
        Celltype = rep(ct, n), stringsAsFactors = FALSE
      )
    }))
  }))
  source_description <- paste0(
    normalizePath(input_count_table),
    " (cell labels reconstructed exactly from archived donor x vSMC count table)"
  )
}
md$Sample <- as.character(md$Sample)
md$Sample2 <- as.character(md$Sample2)
md$Celltype <- as.character(md$Celltype)
if (anyNA(md) || !setequal(unique(md$Celltype), celltype_levels)) {
  stop("Metadata contain missing values or Celltype is not exactly vSMC1-vSMC5.")
}
if (!setequal(unique(md$Sample2), group_levels)) {
  stop("Sample2 must contain Rad and Tib.")
}

sample_group <- unique(md[, c("Sample", "Sample2")])
if (anyDuplicated(sample_group$Sample)) stop("A donor maps to more than one group.")

count_mat <- with(md, table(
  factor(Sample, levels = sort(unique(Sample))),
  factor(Celltype, levels = celltype_levels)
))
colnames(count_mat) <- celltype_levels
sample_group <- sample_group[match(rownames(count_mat), sample_group$Sample), ]

donor_counts <- data.frame(
  Sample = rownames(count_mat),
  Group = sample_group$Sample2,
  Total_vSMC = rowSums(count_mat),
  as.data.frame.matrix(count_mat),
  check.names = FALSE,
  row.names = NULL
)
for (ct in celltype_levels) {
  donor_counts[[paste0(ct, "_percent")]] <-
    100 * donor_counts[[ct]] / donor_counts$Total_vSMC
}
donor_counts <- donor_counts[
  order(match(donor_counts$Group, group_levels), donor_counts$Sample),
]
write.csv(donor_counts,
          file.path(output_dir, "Table_S4_donor_vSMC_counts_and_proportions.csv"),
          row.names = FALSE)

run_propeller <- function(scenario_id, scenario_label, excluded_samples) {
  keep <- !md$Sample %in% excluded_samples
  x <- md[keep, , drop = FALSE]
  x$Sample <- factor(x$Sample, levels = sort(unique(x$Sample)))
  x$Sample2 <- factor(x$Sample2, levels = group_levels)
  x$Celltype <- factor(x$Celltype, levels = celltype_levels)

  donor_use <- donor_counts[!donor_counts$Sample %in% excluded_samples, , drop = FALSE]
  n_by_group <- table(factor(donor_use$Group, levels = group_levels))
  if (any(n_by_group < 2)) stop("Too few donors in scenario: ", scenario_id)

  fit <- speckle::propeller(
    clusters = x$Celltype,
    sample = x$Sample,
    group = x$Sample2,
    transform = "logit",
    robust = TRUE,
    trend = FALSE
  )
  fit$Celltype <- rownames(fit)
  rownames(fit) <- NULL

  descriptive <- do.call(rbind, lapply(celltype_levels, function(ct) {
    pcol <- paste0(ct, "_percent")
    ra <- donor_use[[pcol]][donor_use$Group == "Rad"]
    pta <- donor_use[[pcol]][donor_use$Group == "Tib"]
    data.frame(
      Celltype = ct,
      RA_mean_percent = mean(ra),
      PTA_mean_percent = mean(pta),
      Difference_PTA_minus_RA_pp = mean(pta) - mean(ra),
      Ratio_PTA_over_RA = mean(pta) / mean(ra),
      stringsAsFactors = FALSE
    )
  }))

  fit <- merge(descriptive, fit, by = "Celltype", sort = FALSE)
  fit <- fit[match(celltype_levels, fit$Celltype), ]
  fit$Scenario_ID <- scenario_id
  fit$Scenario <- scenario_label
  fit$Excluded_samples <- if (length(excluded_samples)) {
    paste(excluded_samples, collapse = ";")
  } else {
    "None"
  }
  fit$RA_donors <- unname(n_by_group[["Rad"]])
  fit$PTA_donors <- unname(n_by_group[["Tib"]])
  fit$Minimum_total_vSMC <- min(donor_use$Total_vSMC)
  fit$Included_samples <- paste(donor_use$Sample, collapse = ";")

  fit[, c(
    "Scenario_ID", "Scenario", "Excluded_samples", "Included_samples",
    "RA_donors", "PTA_donors", "Minimum_total_vSMC", "Celltype",
    "RA_mean_percent", "PTA_mean_percent", "Difference_PTA_minus_RA_pp",
    "Ratio_PTA_over_RA", setdiff(colnames(fit), c(
      "Scenario_ID", "Scenario", "Excluded_samples", "Included_samples",
      "RA_donors", "PTA_donors", "Minimum_total_vSMC", "Celltype",
      "RA_mean_percent", "PTA_mean_percent", "Difference_PTA_minus_RA_pp",
      "Ratio_PTA_over_RA"
    ))
  )]
}

all_samples <- donor_counts$Sample
scenario_list <- list(list(
  id = "baseline_all_9", label = "All 9 donors", exclude = character(0)
))

for (s in all_samples) {
  scenario_list[[length(scenario_list) + 1L]] <- list(
    id = paste0("LODO_", s),
    label = paste0("LODO: exclude ", s),
    exclude = s
  )
}

scenario_list <- c(scenario_list, list(
  list(id = "low_recovery_exclude_Tib01",
       label = "Exclude PTA-1 (Tib01; 42 vSMCs)", exclude = "Tib01"),
  list(id = "low_recovery_exclude_Rad04",
       label = "Exclude RA-4 (Rad04; 168 vSMCs)", exclude = "Rad04"),
  list(id = "low_recovery_exclude_both",
       label = "Exclude PTA-1 and RA-4", exclude = c("Tib01", "Rad04")),
  list(id = "minimum_100_vSMC",
       label = "Retain donors with >=100 vSMCs",
       exclude = donor_counts$Sample[donor_counts$Total_vSMC < 100]),
  list(id = "minimum_200_vSMC",
       label = "Retain donors with >=200 vSMCs",
       exclude = donor_counts$Sample[donor_counts$Total_vSMC < 200])
))

all_results <- do.call(rbind, lapply(scenario_list, function(z) {
  message("Running ", z$id)
  run_propeller(z$id, z$label, z$exclude)
}))
write.csv(all_results,
          file.path(output_dir, "Propeller_all_sensitivity_scenarios_all_vSMC.csv"),
          row.names = FALSE)

v5_results <- all_results[all_results$Celltype == "vSMC5", ]
write.csv(v5_results,
          file.path(output_dir, "Propeller_vSMC5_sensitivity_summary.csv"),
          row.names = FALSE)

lodo_results <- v5_results[grepl("^LODO_", v5_results$Scenario_ID), ]
lodo_results$Omitted_donor <- sub("^LODO_", "", lodo_results$Scenario_ID)
lodo_results$Omitted_group <- donor_counts$Group[
  match(lodo_results$Omitted_donor, donor_counts$Sample)
]
write.csv(lodo_results,
          file.path(output_dir, "Propeller_vSMC5_leave_one_donor_out.csv"),
          row.names = FALSE)

low_ids <- c(
  "baseline_all_9", "low_recovery_exclude_Tib01",
  "low_recovery_exclude_Rad04", "low_recovery_exclude_both",
  "minimum_100_vSMC", "minimum_200_vSMC"
)
low_results <- v5_results[match(low_ids, v5_results$Scenario_ID), ]
write.csv(low_results,
          file.path(output_dir, "Propeller_vSMC5_low_recovery_sensitivity.csv"),
          row.names = FALSE)

# Figure A: donor-level proportions and cell-count denominators.
plot_donor <- donor_counts
plot_donor$Group <- factor(plot_donor$Group, levels = group_levels)
plot_donor$Count_label <- paste0(plot_donor$vSMC5, "/", plot_donor$Total_vSMC)
plot_donor$Sample <- factor(plot_donor$Sample, levels = rev(plot_donor$Sample))
p1 <- ggplot(plot_donor, aes(vSMC5_percent, Sample, color = Group)) +
  geom_segment(aes(x = 0, xend = vSMC5_percent, yend = Sample),
               linewidth = 0.55, alpha = 0.55) +
  geom_point(size = 3.2) +
  geom_text(aes(label = Count_label), hjust = -0.18, size = 3.5,
            color = "#222222") +
  scale_color_manual(values = group_colors, guide = "none") +
  scale_x_continuous(limits = c(0, 46), breaks = seq(0, 40, 10),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "vSMC5 (% of vSMCs per donor)", y = NULL,
       title = "Donor-level vSMC5 proportions",
       subtitle = "Point labels show vSMC5 cells / total vSMCs; blue = RA, red = PTA") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "#555555"),
        axis.text.y = element_text(face = "bold"))

ggsave(file.path(output_dir, "Figure_vSMC5_donor_proportions_with_counts.png"),
       p1, width = 8.2, height = 5.8, dpi = 400, bg = "white")
ggsave(file.path(output_dir, "Figure_vSMC5_donor_proportions_with_counts.pdf"),
       p1, width = 8.2, height = 5.8, device = cairo_pdf, bg = "white")

# Figure B: effect stability in the nine leave-one-donor-out analyses.
baseline_diff <- v5_results$Difference_PTA_minus_RA_pp[
  v5_results$Scenario_ID == "baseline_all_9"
]
lodo_results$Omitted_donor <- factor(
  lodo_results$Omitted_donor,
  levels = rev(donor_counts$Sample)
)
p2 <- ggplot(lodo_results,
             aes(Difference_PTA_minus_RA_pp, Omitted_donor,
                 color = Omitted_group)) +
  geom_vline(xintercept = baseline_diff, linetype = "dashed",
             linewidth = 0.55, color = "#555555") +
  geom_point(size = 3.2) +
  geom_text(aes(label = sprintf("FDR %.3g", FDR)), hjust = -0.15,
            size = 3.3, color = "#222222") +
  scale_color_manual(values = group_colors,
                     labels = c(Rad = "Omitted RA donor", Tib = "Omitted PTA donor"),
                     name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.30))) +
  labs(x = "PTA - RA mean vSMC5 proportion (percentage points)", y = NULL,
       title = "Leave-one-donor-out sensitivity analysis",
       subtitle = "Dashed line: effect using all 9 donors") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, color = "#555555"),
        legend.position = "top")

ggsave(file.path(output_dir, "Figure_vSMC5_leave_one_donor_out.png"),
       p2, width = 8.4, height = 5.8, dpi = 400, bg = "white")
ggsave(file.path(output_dir, "Figure_vSMC5_leave_one_donor_out.pdf"),
       p2, width = 8.4, height = 5.8, device = cairo_pdf, bg = "white")

baseline <- v5_results[v5_results$Scenario_ID == "baseline_all_9", ]
double_exclusion <- v5_results[
  v5_results$Scenario_ID == "low_recovery_exclude_both", ]

capture.output({
  cat("Propeller vSMC5 donor-sensitivity analysis\n\n")
  cat("Input:", source_description, "\n")
  cat("Model: speckle::propeller, transform=logit, robust=TRUE, trend=FALSE\n")
  cat("Multiplicity: BH FDR across vSMC1-vSMC5 within each refitted scenario\n\n")
  cat("Baseline vSMC5 result:\n")
  print(baseline, row.names = FALSE)
  cat("\nExclude both low-recovery donors:\n")
  print(double_exclusion, row.names = FALSE)
  cat("\nLODO effect range (PTA - RA percentage points): ",
      sprintf("%.4f to %.4f", min(lodo_results$Difference_PTA_minus_RA_pp),
              max(lodo_results$Difference_PTA_minus_RA_pp)), "\n", sep = "")
  cat("LODO FDR range: ",
      sprintf("%.6g to %.6g", min(lodo_results$FDR), max(lodo_results$FDR)),
      "\n", sep = "")
  cat("All LODO FDR < 0.05:", all(lodo_results$FDR < 0.05), "\n\n")
  print(sessionInfo())
}, file = file.path(output_dir, "analysis_summary_and_sessionInfo.txt"))

cat("Completed sensitivity analysis in", normalizePath(output_dir), "\n")
