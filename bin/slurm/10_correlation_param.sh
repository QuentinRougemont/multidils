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
Rscript "$binpath"/Rscripts/08_correlation_estimates.R  "$timeStamp"
