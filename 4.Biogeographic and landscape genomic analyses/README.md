# Biogeographic and landscape genomic analyses

This directory contains the scripts for genotype–environment association, species distribution model evaluation, and spatial genetic structure analyses of the *Hordeum marinum* species complex (sea barley).

## Genotype–environment association

[Script](./01_GEA.R)

- Principal component analysis (PCA) of bioclimatic variables
- Genotype–environment association analysis using redundancy analysis (RDA)

## Species distribution model evaluation

[Script](./02_SDM.R)

- Model performance evaluation across ten bootstrap replicates using the continuous Boyce index (CBI) and mean absolute error (MAE)

## Spatial genetic structure

[Analysis script](./03_EEMS.sh) | [Visualization script](./03_EEMS_plot.R)

- Spatial genetic structure analysis using EEMS
- Visualization of effective migration and diversity surfaces using rEEMSplots

## Usage

Run the scripts from this directory using the corresponding input files in the `GEA/`, `SDM/`, and `EEMS/` subdirectories. Follow the instructions and comments provided in each script to reproduce the corresponding analysis.
