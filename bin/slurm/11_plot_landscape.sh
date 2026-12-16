#!/bin/bash - 
##SBATCH --account=youraccount
#SBATCH --time=00:10:00
#SBATCH --job-name=correlationABC_ABCRF
#SBATCH --output=log_correlation-%J.out
#SBATCH --mem=5G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
source config.sh                            # to obtain all parameters
#===============================================================================
best_model=$(cat "$timeStamp"/best_model.txt)
bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )

Rscripts "$binpath"/Rscripts/09_plot_landscape.R "$timeStamp" "$FAI" "$bestModel" "$nspecies"
