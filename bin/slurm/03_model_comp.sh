#!/bin/bash - 
#SBATCH --time=12:00:00
#SBATCH --job-name=modelComp
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=12
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
source config.sh
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
#===============================================================================
ncores=$1
ntrees=$2
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
if [ -s "array*tmp" ] ; then rm array*tmp ; fi

if [ -s "$timeStamp"/"best_model.txt" ]; then
    echo -e "\nmodel choice already done\n" ;
    exit 0
fi
if [[ "$nspecies" = 2 ]] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_2pop_allModels.R \
        nameA=${nameA} \
        nameB=${nameB} \
        nameC=${nameC} \
        ncores=$ncores \
        ntree=$ntrees 
elif [[ "$nspecies" = 3 ]] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_3pop_allModels.R \
        nameA=${nameA} \
        nameB=${nameB} \
        nameC=${nameC} \
        ncores=$ncores \
        ntree=$ntrees 
elif [[ "$nspecies" = 4 ]] ;
then 
    Rscript "$binpath"/Rscripts/03_model_comp_4pop_allModels.R \
        nameA=${nameA} \
        nameB=${nameB} \
        nameC=${nameC} \
        nameD=${nameD} \
        ncores=$ncores \
        ntree=$ntrees 
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error model comparison failed\n"
    exit   1
fi
