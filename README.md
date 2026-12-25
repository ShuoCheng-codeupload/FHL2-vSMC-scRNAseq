# FHL2-vSMC-scRNAseq

Single-cell RNA sequencing analysis of human radial arteries (RAs)
and posterior tibial arteries (PTAs).

## Overview

This repository contains R scripts and donor-level cell count data
used for cell-type annotation mapping, cell proportion analysis,
and sensitivity analyses of single-cell RNA sequencing data
from nine human donors (four RA donors and five PTA donors).

## Analysis scripts

| File | Description |
|---|---|
| map_subtypes_to_major_and_count.R | Cell-type annotation mapping and donor-level counts of major cell populations and cell subtypes. |
| propeller_leave_one_donor_out_sensitivity.R | Donor-level Propeller analysis, leave-one-donor-out analysis, and low-cell-recovery sensitivity analyses. |
| propeller_vSMC5_sensitivity_analysis.R | Additional Propeller sensitivity analyses and visualization. |
| pseudobulk_vSMC5_low_recovery_sensitivity.R | Donor-level paired pseudobulk DESeq2 analysis with and without the two low-cell-recovery donors. |

## Data

The donor-level vSMC counts and proportions are provided in:

`propeller_vSMC5_results/per_donor_SMC_counts_and_proportions.csv`

This file contains cell counts and proportions for the five vSMC
subpopulations (vSMC1–5) across all nine donors.

Donor-level cell counts for all major cell populations and cell
subtypes, together with the Propeller and pseudobulk DESeq2
sensitivity analysis results, are provided in Supplemental Table S8
of the accompanying manuscript.

## Reproducing the Propeller sensitivity analyses

The Propeller leave-one-donor-out and low-cell-recovery sensitivity
analyses can be performed directly using the provided donor-level
cell count CSV file.

Run the following command from the repository root:

    Rscript propeller_leave_one_donor_out_sensitivity.R

Results are saved in the `propeller_vSMC5_sensitivity_results/`
directory.

The analysis uses logit-transformed cell proportions, with donors
as biological replicates and Benjamini–Hochberg correction across
the five vSMC subpopulations within each analysis.

## Software requirements

The analysis scripts use the following R packages:

- Seurat
- speckle
- DESeq2
- dplyr
- tibble
- ggplot2
- ggrepel

The cell-type annotation mapping, additional RDS-based Propeller
analysis, and pseudobulk DESeq2 scripts require their corresponding
Seurat RDS objects as specified in the scripts.

## Data availability

Additional information regarding the sequencing data and their
availability is provided in the Data Availability statement of
the accompanying manuscript.
