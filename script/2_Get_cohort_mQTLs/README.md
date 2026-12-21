# Step 2 · Cohort-level trans mQTLs (TensorQTL)

Runs the trans mQTL analysis with TensorQTL (`map_trans`) in each subset. For every SNP–CpG pair, placental DNAm (RNT1) is regressed on the SNP (ALT allele dosage):

```
RNT1 ~ SNP + sex + 6 cell types + gPC1-5 + mPC1-5
```

To save space only associations with **P ≤ 1e-5** are kept; pairs with the SNP within **0.5 Mb** of the CpG (cis) are then removed.

![Step 2](../../images/step2_cohort_mqtls.png)

## Scripts

| Script | What it does |
| :--- | :--- |
| `2_Run_mQTLs.py` | TensorQTL trans mapping for one subset, cis pairs removed |
| `2_Call_Run_mQTLs.sh` | SLURM array job, one task per subset |

Run on the cluster from the project root:

```bash
sbatch --array=0-3 script/2_Get_cohort_mQTLs/2_Call_Run_mQTLs.sh
# 0 = paired mothers (mp), 1 = paired children (cp), 2 = all mothers (m), 3 = all children (c)
```

**Input** (per subset, from Step 1): `db/{s}/rnt_pladnam_{s}.bed`, PLINK 2 genotypes `db/{s}/BISC_GWAS_..._{s}`, covariates `db/{s}/pheno_{s}.txt`.

**Output**: `results/2_BiSC_mQTLs/{s}/trans_mqtls_nocis_{s}.tsv.gz` with columns `variant_id`, `phenotype_id`, `pval`, `b`, `b_se`, `af`.

## Installing TensorQTL

```bash
conda create --name mqtl_env
conda activate mqtl_env
conda install anaconda::pandas
pip install torch
pip3 install tensorqtl
conda install -c conda-forge r-base r-qvalue rpy2
```

![TensorQTL inputs and outputs](../../images/step2_tensorqtl_inputs_outputs.png)
