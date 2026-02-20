# Bonar et al. 2026 - Cities as genetic refugia: rural selection maintains Mc1R pigmentation cline in squirrels despite an urban bottleneck

This repository contains pipelines for data processing and analysis for the manuscript titled "Cities as genetic refugia: rural selection maintains Mc1R pigmentation cline in squirrels despite an urban bottleneck".

## Project Overview

Here we integrate whole genome sequencing, demographic modeling, and forward-in-time simulations to test how natural selection in urban and rural environments interact with non-adaptive forces to maintain a pigmentation cline in eastern gray squirrels (Sciurus carolinensis).

## Repository Structure

This repository was made for reproducibility purposes, the full script for each analysis is provided in an .Rmd file and corresponding html.

Description of the scripts in order of execution:

- **1. WGS raw data processing** - Raw data processing and SNP genotyping for lcWGS samples
- **2. Population demography** - Relatedness, admixture, PCA, and demographic models
- **3. Genetic differentiation** - Population differentiation between habitats and morphs across the lcWGS, and at the Mc1R- indel locus
- **4. Signatures of selective sweeps** - Identify selective sweeps using ancestral recombination graphs (ARG)
- **5. Estimating selection coefficients against Mc1R-𝚫24** - Forward simulation models (individual-based and population model)


## Contact

- **Author**: Maegwin Bonar
- **Email**: maegwinbonar@gmail.com
- **Institution**: Yale University
