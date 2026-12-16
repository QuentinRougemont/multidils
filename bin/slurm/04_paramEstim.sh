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
source config.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
#run Rscript
Nref=$(echo "scale=2; $N_max /10" |bc -l )

ncores=$1       #passed from main scripts
iter=$2         #passed from main scripts
nPosterior=$4   #passed from main scripts

bestmodel="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)
subdirmodel="$best_model"_"$iter"

if [ -s "$timeStamp"/01_paramEstim/"$bestmodel"_"$subdirmodel"/posterior_"$best".pdf ]
then
    echo "pdf already present" 
    exit 0
else
    if [[ "$nspecies" = 2 ]] ; 
    then
        Rscript "$binpath"/Rscripts/04_estimates_2pop_best.R Nref="${Nref}" \
            nameA="${nameA}" \
            nameB="${nameB}" \
            ncores="$ncores" \
            sub_dir_model="${subdirmodel}" \
            bestModel="${bestmodel}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation="${timeStamp}"
    elif [[ "$nspecies" = 3 ]] ; 
    then
        Rscript "$binpath"/Rscripts/04_estimates_3pop_best.R Nref="${Nref}" \
            nameA="${nameA}" \
            nameB="${nameB}" \
            nameC="${nameC}" \
            ncores="$ncores" \
            sub_dir_model="${subdirmodel}" \
            bestModel="${bestmodel}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation="${timeStamp}"
    elif [[ "$nspecies" = 4 ]] ; 
    then
        Rscript "$binpath"/Rscripts/04_estimates_4pop_best.R Nref="${Nref}" \
            nameA="${nameA}" \
            nameB="${nameB}" \
            nameC="${nameC}" \
            nameD="${nameD}" \
            ncores="$ncores" \
            sub_dir_model="${subdirmodel}" \
            bestModel="${bestmodel}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation="${timeStamp}"
    fi
fi
