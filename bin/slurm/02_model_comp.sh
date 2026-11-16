#!/bin/bash - 
#SBATCH --time=08:00:00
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
ncores=$1
ntrees=$2
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
if [ "$nspecies" == 3 ] ; then fourpop=0 ; elif [ "$nspecies" == 4 ] ; then fourpop=1 ; else echo "error you specified a wrong number of species {3/4}" ; exit ; fi 

if [[ "$fourpop" = 0 ]] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_3pop_allModels.R \
        nameA=${nameA} \
        nameB=${nameB} \
        nameC=${nameC} \
        ncores=$ncores \
        ntree=$ntrees 
else 
    Rscript "$binpath"/Rscripts/03_model_comp_4pop_allModels.R \
        nameA=${nameA} \
        nameB=${nameB} \
        nameC=${nameC} \
        nameD=${nameD} \
        ncores=$ncores \
        ntree=$ntrees 
fi
