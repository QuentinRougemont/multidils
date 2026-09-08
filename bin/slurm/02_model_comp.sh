#!/bin/bash - 
#SBATCH --time=06:00:00
#SBATCH --job-name=modelComp
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=40G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=12
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
#source /local/env/envconda3.sh
conda activate multidils

source config3pop.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================

#run Rscript
ncores=$1
ntrees=$2
Rscript "$binpath"/Rscripts/03_model_comp_3pop_allModels.R  "$nameA" "$nameB" "$nameC" "$ncores" "$ntrees"
