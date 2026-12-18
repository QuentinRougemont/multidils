#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-80 
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"
#===============================================================================
source config.sh
#===============================================================================

#get external parameters:
nReps=$1    #argument from runall
folder=$2   #04_locusCom
iterN_1=$3  #iter00 |iter01 |iter02 ....
mode=${4}        #migration or isolation

#-------------------------------------------------------------------#
#get parameters from best model:
best="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)
if [ "$nspecies" = 3 ] || [ "$nspecies" = 4 ] ; 
then
   bestTopo=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
   bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
   bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
   bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
   bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
   topo="$bestTopo"
if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi
elif [ "$nspecies" = 2 ]; 
then
   bestBott0=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
   bestModel=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
   bestNe=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
   bestMe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
   if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi
fi
model="$bestModel"
bott="$bestBott"
folder="01_paramEstim"      #00_modelComp #01_paramEstim 02_gof_pval/
Netype="$bestNe"
migtype="$bestMe"
posteriorfile=$(pwd)/"$timeStamp"/01_paramEstim/"$best_model"_"$iterN_1"/posterior_nnet.txt

seq 1 $nCPUsSims > array."$subfolder".tmp
arrayId=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array."$subfolder".tmp )
echo arrayId is $arrayId

$binpath/slurm/submit_sims_monolocus_array.sh "$arrayId" \
        "$nReps" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$posteriorfile" \
        "$mode" \
