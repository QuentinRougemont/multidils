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
#===============================================================================
source config.sh
#===============================================================================
timeStamp="$1"
ncores=$2
ntree=$3
#===============================================================================

if [ -s "$timeStamp"/04_locusComp/locus_specific_modelComp.txt ]
then
    echo "locus specific model comparison exists"
    exit
fi  

Rscript "$binpath"/Rscripts/07_model_comp_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"
