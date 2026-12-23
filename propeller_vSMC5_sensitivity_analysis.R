#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(speckle)
  library(dplyr)
  library(ggplot2)
})

input_rds <- "Rdata/Wengxingyu_9Sample_SMC1-5_20260818.Rds"
output_dir <- "propeller_vSMC5_results"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(input_rds)
md <- obj[[]]
required <- c("Sample", "Sample2", "Celltype")
if (!all(required %in% colnames(md))) {
  stop("Missing metadata columns: ", paste(setdiff(required, colnames(md)), collapse = ", "))
}
md <- md %>%
  transmute(Sample = as.character(Sample),
            Group = recode(as.character(Sample2), Rad = "RA", Tib = "PTA"),
            Celltype = as.character(Celltype)) %>%
  filter(Celltype %in% paste0("vSMC", 1:5), Group %in% c("RA", "PTA"))
md$Sample <- factor(md$Sample, levels = sort(unique(md$Sample)))
md$Group <- factor(md$Group, levels = c("RA", "PTA"))
md$Celltype <- factor(md$Celltype, levels = paste0("vSMC", 1:5))

counts <- with(md, table(Sample, Celltype))
donor_info <- tibble(
  Sample = rownames(counts),
  Group = as.character(tapply(as.character(md$Group), md$Sample, function(x) unique(x)[1])),
  Total_vSMC = rowSums(counts)
)
for (ct in colnames(counts)) donor_info[[ct]] <- as.integer(counts[, ct])
write.csv(donor_info, file.path(output_dir, "donor_cell_counts_for_sensitivity.csv"), row.names = FALSE)

run_propeller <- function(dat, scenario) {
  dat$Sample <- droplevels(dat$Sample)
  dat$Group <- droplevels(dat$Group)
  dat$Celltype <- droplevels(dat$Celltype)
  fit <- speckle::propeller(
    clusters = dat$Celltype,
    sample = dat$Sample,
    group = dat$Group,
    transform = "logit",
    robust = TRUE,
    trend = FALSE
  )
  ra_col <- grep("^PropMean\\.(RA|Rad)$", colnames(fit), value = TRUE)
  pta_col <- grep("^PropMean\\.(PTA|Tib)$", colnames(fit), value = TRUE)
  if (length(ra_col) != 1L || length(pta_col) != 1L) {
    stop("Could not identify group mean columns in Propeller output: ",
         paste(colnames(fit), collapse = ", "))
  }
  fit$Celltype <- rownames(fit)
  fit <- fit %>%
    mutate(
      Scenario = scenario,
      RA_donors = sum(donor_info$Group == "RA" & donor_info$Sample %in% levels(dat$Sample)),
      PTA_donors = sum(donor_info$Group == "PTA" & donor_info$Sample %in% levels(dat$Sample)),
      Mean_RA_percent = 100 * .data[[ra_col]],
      Mean_PTA_percent = 100 * .data[[pta_col]],
      Difference_PTA_minus_RA_percent_points = Mean_PTA_percent - Mean_RA_percent
    ) %>%
    select(Scenario, Celltype, RA_donors, PTA_donors,
           Mean_RA_percent, Mean_PTA_percent,
           Difference_PTA_minus_RA_percent_points,
           PropRatio, Tstatistic, P.Value, FDR)
  fit
}

scenario_cells <- list(
  All_donors = levels(md$Sample),
  Exclude_PTA01 = setdiff(levels(md$Sample), "Tib01"),
  Exclude_Rad04 = setdiff(levels(md$Sample), "Rad04"),
  Exclude_PTA01_and_Rad04 = setdiff(levels(md$Sample), c("Tib01", "Rad04")),
  Min_100_total_vSMC = donor_info$Sample[donor_info$Total_vSMC >= 100],
  Min_200_total_vSMC = donor_info$Sample[donor_info$Total_vSMC >= 200]
)

scenario_results <- bind_rows(lapply(names(scenario_cells), function(s) {
  keep <- scenario_cells[[s]]
  run_propeller(filter(md, as.character(Sample) %in% keep), s)
}))
write.csv(scenario_results,
          file.path(output_dir, "propeller_low_recovery_sensitivity_all_vSMC.csv"),
          row.names = FALSE)
write.csv(filter(scenario_results, Celltype == "vSMC5"),
          file.path(output_dir, "vSMC5_low_recovery_sensitivity_summary.csv"),
          row.names = FALSE)

# Leave-one-donor-out: each result is refit and BH correction is recomputed
# within that analysis across the five vSMC populations.
loo_results <- bind_rows(lapply(levels(md$Sample), function(donor) {
  keep <- setdiff(levels(md$Sample), donor)
  run_propeller(filter(md, as.character(Sample) %in% keep),
                paste0("LOO_", donor))
}))
write.csv(loo_results,
          file.path(output_dir, "propeller_leave_one_donor_out_all_vSMC.csv"),
          row.names = FALSE)
write.csv(filter(loo_results, Celltype == "vSMC5"),
          file.path(output_dir, "vSMC5_leave_one_donor_out_summary.csv"),
          row.names = FALSE)

# Publication-friendly display of the vSMC5 leave-one-donor-out effect.
v5 <- filter(loo_results, Celltype == "vSMC5") %>%
  mutate(Excluded_donor = sub("^LOO_", "", Scenario),
         Excluded_donor = factor(Excluded_donor,
           levels = c("Rad01", "Rad02", "Rad03", "Rad04",
                      "Tib01", "Tib02", "Tib05", "Tib06", "Tib07")))
p <- ggplot(v5, aes(x = Excluded_donor,
                    y = Difference_PTA_minus_RA_percent_points)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 3, color = "#2C7FB8") +
  geom_text(aes(label = sprintf("%.2f", Difference_PTA_minus_RA_percent_points)),
            vjust = -0.8, size = 3.2) +
  labs(x = "Excluded donor", y = "PTA − RA vSMC5 proportion (percentage points)",
       title = "Leave-one-donor-out sensitivity analysis",
       subtitle = "Each point is a refitted Propeller analysis; BH correction is within run") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "grey35"),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(output_dir, "vSMC5_leave_one_donor_out_effect.png"), p,
       width = 9, height = 5.5, dpi = 400, bg = "white")
ggsave(file.path(output_dir, "vSMC5_leave_one_donor_out_effect.pdf"), p,
       width = 9, height = 5.5, device = cairo_pdf, bg = "white")

capture.output({
  cat("Input:", normalizePath(input_rds), "\n")
  cat("Celltype denominator: all retained vSMC1-vSMC5 cells per donor\n")
  cat("Primary transform: logit; robust empirical-Bayes moderation; BH within each run\n\n")
  print(donor_info, row.names = FALSE)
  cat("\nLow-recovery and exclusion vSMC5 results:\n")
  print(filter(scenario_results, Celltype == "vSMC5"), row.names = FALSE)
  cat("\nLeave-one-donor-out vSMC5 results:\n")
  print(v5, row.names = FALSE)
}, file = file.path(output_dir, "sensitivity_analysis_summary.txt"))

cat("Sensitivity analyses complete. Outputs written to ", normalizePath(output_dir), "\n", sep = "")
