#!/bin/bash - 
#SBATCH --time=01:00:00
#SBATCH --job-name=modelComp
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"
#source /local/env/envconda3.sh
conda activate multidils

source config.sh
#===============================================================================
#get parameters from best model:
best="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)

subdir=$1  #02_gof_pvals or 03_gof_pca passed from main scripts
writeDistribution=$2 #TRUE/FALSE

model="$best_model"_iter05

Rscript "$binpath"/Rscripts/05_gof3pop.R \
    timeStamp="$timeStamp" \
    sub_dir="$subdir" \
    model="$model" \
    writeDistribution="$writeDistribution"
