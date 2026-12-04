# Population genetic analyses

This directory contains six scripts for population genetic analyses of the *Hordeum marinum* species complex (sea barley), covering nucleotide diversity (π), pairwise fixation index (FST), Tajima's D, runs of homozygosity (ROHs), genome-wide heterozygosity, and linkage disequilibrium (LD) decay.

## 1. Software requirements

- VCFtools v0.1.17
- PLINK v1.9
- BCFtools
- PopLDdecay v3.43
- Bash, AWK, Perl, and R

Ensure that `vcftools`, `plink`, `bcftools`, `PopLDdecay`, and `Plot_MultiPop.pl` are available on the system PATH.

## 2. Input files

### Genotype datasets

Place the following datasets in the same directory as the scripts.

| File | Analysis |
| --- | --- |
| `93SeaBarley_MasterCore.vcf.gz` | Nucleotide diversity |
| `93SeaBarley_MasterCore.bed`, `.bim`, `.fam` | FST, ROHs, and heterozygosity |
| `93SeaBarley_NoMAF_Geno15.vcf.gz` | Tajima's D |
| `SNP.bg.gz` | LD decay |

### Population files

- `M2subgr1.txt`, `M2subgr2.txt`, `G2.txt`, `G4subA.txt`, and `G4subB.txt`: sample lists for nucleotide diversity and FST. Place these in the same directory as the scripts.
- `SeaBarley_pops.txt`: two-column, whitespace-delimited file containing sample IDs and population assignments for Tajima's D. Use the population labels `G2`, `G4SubA`, `G4SubB`, `M2subgr1`, and `M2subgr2`. Place this file in the same directory as the scripts.
- `LDdecay/G4subA.list`, `LDdecay/G4subB.list`, `LDdecay/G2.list`, `LDdecay/M2subgr1.list`, and `LDdecay/M2subgr2.list`: sample lists for LD decay. Place these in the `LDdecay/` subdirectory.

Each population-specific `.txt` or `.list` file contains one sample ID per line, without a header. Sample IDs must match those in the corresponding genotype dataset. File names and population labels are case-sensitive.

## 3. Usage

From the directory containing the scripts and input files, run:

```bash
bash 01_Nucleotide_diversity.sh
bash 02_FST.sh
bash 03_TajimaD.sh
bash 04_ROH.sh
bash 05_Heterozygosity.sh
bash 06_LDdecay.sh
```

Each script can be run independently. Output directories are created automatically. For Tajima's D, the output directory must not already exist.

## 4. Analyses and outputs

| Analysis | Main settings | Main outputs |
| --- | --- | --- |
| Nucleotide diversity (π) | Five populations; 100-kb windows, 20-kb step; retain windows with at least one variant and finite π values between 0 and 0.1 (inclusive) in the combined dataset | `NucDiv/*.windowed.pi`, `NucDiv/combined_pi_clean.csv`, `NucDiv/processing.log` |
| Pairwise FST | VCF converted from PLINK binary files; all ten population pairs; 100-kb windows, 20-kb step | `Fst/*.windowed.weir.fst` |
| Tajima's D | Five populations; non-overlapping 100-kb windows; no MAF filtering or additional population-specific missingness filtering; summarize numeric values only | `TajimaD_NoMAF_100000_AllowMissing/*.Tajima.D`, `TajimaD_NoMAF_100000_AllowMissing/TajimaD_summary.tsv` |
| ROHs | All samples; minimum length of 500 kb and at least 50 SNPs per ROH | `ROH/93SeaBarley_ROH.hom`, `.hom.indiv`, `.hom.summary` |
| Genome-wide heterozygosity | All samples; PLINK `--het` without LD pruning | `Het/93SeaBarley_HeterozygosityResults_NoLD.het` |
| LD decay | Five populations; PopLDdecay `-OutType 2`; default values for other analysis parameters; r²-based multi-population plot | `LDdecay/*_LDdecay.stat.gz`, `LDdecay/Pop.list`, `LDdecay/93SeaBarleyLDdecayPopFig.*` |

All analysis parameters are specified in the corresponding scripts.
