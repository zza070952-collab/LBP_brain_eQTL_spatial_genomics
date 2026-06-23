# LBP brain eQTL and spatial genomics

This repository contains analysis scripts and documentation for the manuscript:

**Spatially contextualized integrative genomics highlights neuronal and glial regulatory programs in low back pain**

## Overview

The study integrates FinnGen low back pain GWAS summary statistics, brain single-nuclei eQTL data, gene prioritization, Mendelian randomization, Bayesian colocalization, gsMap spatial genetic mapping and supportive RT-qPCR validation.

## Repository structure

- `scripts/python/`: Python scripts for GWAS/eQTL preprocessing, colocalization extraction, gsMap post-processing and figure generation.
- `scripts/R/`: R scripts for LDSC/MAGMA/PoPS plotting, MR analysis, colocalization integration and supplementary table generation.
- `docs/`: Run order and reproducibility notes.
- `data_catalog/`: Public resource accessions and links.
- `results/final_tables/`: Final small tables and manifests used for manuscript reporting.
- `figures/final/`: Final figure files when included.
- `environment/`: Conda, Python and R environment information.

## Data

Large public datasets are not redistributed in this repository. Data accessions and links are provided in `data_catalog/public_data_resources.md`.

## Code availability

The scripts are provided for reproducibility of the analyses described in the manuscript. Some scripts assume that public datasets have been downloaded and arranged according to the paths described in the run-order document.

## License

This repository is intended for academic reproducibility. Please cite the corresponding manuscript if using the workflow.
