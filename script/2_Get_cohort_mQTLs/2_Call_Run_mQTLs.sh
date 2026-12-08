#! /bin/bash
#SBATCH --job-name=mQTLs
#SBATCH --partition=long
#SBATCH --mail-type=begin       
#SBATCH --mail-type=end         
#SBATCH --mail-user=joana.llaurado@isglobal.org
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=80gb
#SBATCH --output=/PROJECTES/BISC_OMICS/analyses_final/PACE/pla_mat_mQTLs_JLLP/paired_mum_mqtls.txt


# Activate your env
source ~/.bashrc
conda activate mqtl_env

# Run Python script
python script/2_Run_mQTLs.py $SLURM_ARRAY_TASK_ID

# To run in bash shell write: sbatch --array=0-3 script/Call_Run_mQTLs.sh 0