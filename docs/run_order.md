# Run order

This document summarizes the analysis order used in the manuscript.

1. Format FinnGen LBP GWAS summary statistics.
2. Prepare LDSC and MAGMA-ready GWAS files.
3. Run LDSC for SNP heritability and intercept estimation.
4. Run MAGMA gene-level association analysis.
5. Run PoPS gene prioritization.
6. Prepare brain single-nuclei eQTL exposure files.
7. Perform LD clumping for cis-eQTL instruments.
8. Harmonize exposure and outcome datasets.
9. Run brain cell-type-specific Mendelian randomization.
10. Extract full eQTL and GWAS regions for colocalization.
11. Run Bayesian colocalization using coloc.
12. Run gsMap for embryonic and adult spinal spatial references.
13. Summarize gsMap Cauchy and spatial hotspot results.
14. Generate main figures and supplementary tables.
15. Analyze RT-qPCR validation data and generate Figure 7.
