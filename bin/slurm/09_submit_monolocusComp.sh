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
#conda activate multidils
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

if [ -z ${pop4}     ] ; then #"03_gof_pca/" "TRUE"
Rscript "$binpath"/Rscripts/07_model_comp_3pop_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"
else 
Rscript "$binpath"/Rscripts/07_model_comp_4pop_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"
fi
