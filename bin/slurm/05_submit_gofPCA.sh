#!/bin/bash - 
#SBATCH --time=06:00:00
#SBATCH --job-name=modelComp
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=12
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"
#source /local/env/envconda3.sh
conda activate multidils

source "config3pop.sh"
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================

#run Rscript
subdir=$1  #02_gof_pvals or 03_gof_pca passed from main scripts
writeDistribution=$2 #TRUE/FALSE

#"03_gof_pca/" "TRUE" 
Rscript "$binpath"/Rscripts/05_gof3pop.R \
    timeStamp="$timeStamp" \
    subdir="$subdir" \
    writeDistribution="$writeDistribution"


