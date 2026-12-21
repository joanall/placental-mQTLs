# Step 4 · Cohort-level quality control and harmonisation (EasyQC2)

EasyQC2 quality-controls and harmonises the TensorQTL results of each subset before the meta-analysis. It does not run any association. It adds chromosome, position and alleles from the PLINK `.pvar`, merges the results with the HRC r1.1 reference panel by **CPAID** (`chr:pos` with the two alleles in alphabetical order), aligns the effect alleles to the reference, removes invalid values, produces QC plots and writes a standardised file.

When the effect allele is switched, BETA changes sign and EAF becomes 1 − EAF. In the final files, **BETA and EAF refer to the HRC ALT allele**.

![Step 4](../../images/step4_easyqc.png)

## Scripts

| Script | What it does | Main output |
| :--- | :--- | :--- |
| `1_Get_RefPanel_HRC.R` | Adds a CPAID column to the HRC r1.1 panel (GRCh37, MAC ≥ 5) | `db/ref/HRC.r1-1.GRCh37.wgs.mac5.sites.CPAID.tab.gz` |
| `2_Define_Steps_EasyQC.ecf` | EasyQC2 configuration: input files and QC steps | – |
| `3_Run_EASYQC.R` | Runs EasyQC2 with the `.ecf` | cleaned file per subset (`QTL`, `P`, `BETA`, `SE`, `EAF`, `N`, `CHROM`, `POS`, `OTHER_ALLELE`, `EFFECT_ALLELE`), `.rep` report, QC plots |

Steps in the `.ecf`:

1. Define the input files (TensorQTL results, with N per subset)
2. Merge the `.pvar` into the results (adds CHROM, POS, REF, ALT)
3. Clean: remove invalid or missing P, BETA, SE and EAF, and SNPs with MAF < 0.05
4. Create the CPAID; effect allele = alphabetically first allele
5. Merge with HRC by CPAID and align alleles (`ADJUSTALLELES`); effect allele = HRC ALT
6. QC plots: PZ plot and allele frequency against HRC
7. Write the final file, with `QTL = CpG_CPAID`

## Installing EasyQC2 (once)

1. `conda activate mqtl_env`
2. Download `EasyQC2_1.1.2.tar.gz` from https://www.genepi-regensburg.de/charge-gl and move it to the working folder
3. In R: `install.packages(c("plotrix", "forestplot", "Cairo", "data.table"), dependencies = TRUE)`
4. In bash: `R CMD INSTALL EasyQC2_1.1.2.tar.gz`

Citation: Winkler et al. Quality control and conduct of genome-wide association meta-analyses. *Nature Protocols* 2014.

![EasyQC2 inputs](../../images/step4_easyqc_inputs.png)
![EasyQC2 steps and allele switch](../../images/step4_easyqc_steps.png)
