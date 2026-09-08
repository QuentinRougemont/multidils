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

source "config3pop.sh"
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================

#run Rscript
Nref=$(echo "scale=2; $N_max /10" |bc -l )

ncores=$1       #passed from main scripts
subdirmodel=$2  #passed from main scripts
bestmodel=$3
nPosterior=$4   #passed from main scripts

Rscript "$binpath"/Rscripts/04_estimates_3pop_best.R  Nref="$Nref" \
    nameA="$nameA" \
    nameB="$nameB" \
    nameC="$nameC" \
    ncores="$ncores" \
    bestModel="$bestmodel" \
    sub_dir_model="$subdirmodel" \
    nPosterior="$nPosterior" \
    binpath="$binpath"/Rscripts \
    path2observation="$timeStamp"

#Rscript 00_code/Rscripts/04_estimates_3pop_best.R Nref=3e6 nameA=AmZ nameB=ATL nameC=CA ncores=8 sub_dir_model=iter00 bestModel=best_model.txt nPosterior=1000 binpath=00_code/Rscripts/ path2observation=$(pwd)

