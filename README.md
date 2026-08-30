# Separation-Adaptive Structural Inference at Intersections of Statistical Models

This repository contains the complete reproducibility materials for the manuscript:

**Separation-Adaptive Structural Inference at Intersections of Statistical Models**

The repository provides R programs, numerical outputs, tables, figures, diagnostics, and metadata for the simulation studies, generalized-gamma analysis, and magnesium meta-analysis reported in the manuscript and Supplementary Material.

## Repository structure

### Main analysis programs

- `Structural_Inference_Simulation_ADVERSARIAL_FINAL.R`  
  Reproduces the adversarial random-intercept simulation, contact-order diagnostics, generalized-gamma experiments, calibration analyses, and associated numerical outputs.

- `Structural_Inference_Magnesium_MetaAnalysis_FINAL_V2.R`  
  Reproduces the magnesium meta-analysis, restricted-bootstrap calibration, structural stability analysis, sensitivity analysis, and leave-one-study-out diagnostics.

- `Structural_Inference_ALL_COSMETIC_REPLOTS_FINAL.R`  
  Regenerates the final publication-facing figures from the already-computed numerical result files. This program performs no simulation, bootstrap calibration, model fitting, or numerical re-estimation.

### Output directories

- `Structural_Inference_simulation_output/`  
  Simulation and generalized-gamma results, including figures, calibration tables, contact-order diagnostics, recovery summaries, numerical checks, and session information.

- `Magnesium_meta_structural_output/`  
  Magnesium meta-analysis results, including structural summaries, bootstrap calibration, sensitivity analyses, stability frequencies, leave-one-study-out diagnostics, figures, and session information.

## Reproducing the analyses

Run the programs from the repository root in the following order:

```r
source("Structural_Inference_Simulation_ADVERSARIAL_FINAL.R")

source("Structural_Inference_Magnesium_MetaAnalysis_FINAL_V2.R")

source("Structural_Inference_ALL_COSMETIC_REPLOTS_FINAL.R")
