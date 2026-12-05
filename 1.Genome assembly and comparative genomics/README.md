# Genome assembly and comparative genomics

This directory contains the scripts for genome assembly, annotation, and comparative genomic analyses of the *Hordeum marinum* species complex (sea barley).

## 1.1 Genome size and ploidy estimation

[Scripts](./1.1%20Genome%20size%20and%20ploidy%20estimation)

- Genome size estimation using GenomeScope 2.0
- Ploidy estimation using Smudgeplot

## 1.2 Nuclear genome assembly and annotation

[Scripts](./1.2%20Nuclear%20genome%20assembly%20and%20annotation)

- PacBio HiFi contig assembly using hifiasm
- Hi-C-based chromosome scaffolding using Juicer and 3D-DNA
- Manual assembly curation using Juicebox
- Genome assembly quality assessment using QUAST, BUSCO, Merqury, and LAI
- Hi-C contact map visualization using plotHicGenome

## 1.3 Genome structure and evolution

[Scripts](./1.3%20Genome%20structure%20and%20evolution)

- Genome synteny analysis using JCVI
- DNA transposon and LTR retrotransposon distribution around genes
- Whole-genome duplication analysis based on collinearity-based and whole-paranome Ks distributions

## 1.4 Nuclear phylogenomics and molecular evolution

[Scripts](./1.4%20Nuclear%20phylogenomics%20and%20molecular%20evolution)

- Concatenation-based and coalescent-based phylogenetic inference using IQ-TREE and ASTRAL-IV
- Divergence time estimation using MCMCtree
- Gene family expansion and contraction analysis using CAFE5
- Phylogenetic discordance analysis using PhyParts
- Gene tree cloud visualization using ToyTree and Toyplot
- Comparative terminal branch length analysis
- Selective pressure analysis using PAML branch models

## 1.5 Chloroplast genome assembly and plastome phylogenomics

[Scripts](./1.5%20Chloroplast%20genome%20assembly%20and%20plastome%20phylogenomics)

- Chloroplast genome assembly using GetOrganelle and Bandage
- Plastome sequence standardization using BLAST and CPStools
- Chloroplast genome annotation using CPGAVAS2
- Plastome phylogenetic inference using IQ-TREE

## Usage

Each subdirectory contains the corresponding analysis scripts and supporting input files or instructions for preparing the required data. Follow the instructions and comments provided in each script to reproduce the corresponding analysis.
