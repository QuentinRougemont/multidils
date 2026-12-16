#!/bin/bash
#SBATCH --time=00:20:00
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
#===============================================================================
source config.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
sub_dir=$1
"$binpath"/Rscripts/06_PCA.R timeStamp="$timeStamp" sub_dir="$sub_dir"

#should work for 2/3/4 pop or species
