#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-ARRAYSIZE
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR

#source /local/env/envconda3.sh
conda activate multidils

source config.sh

#get external parameters:
nReps=$1 #argument from runall OK
folder=$2   #eg: topo1_SC_bottleneck_Netype_migtype


#-------------------------------------------------------------------#
#get parameters from best model:
best="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)
bestTopo=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi

model="$bestModel"
topo="$bestTopo"
bott="$bestBott"
folder="01_paramEstim"      #00_modelComp #01_paramEstim
Netype="$bestNe"
migtype="$bestMe"

subfolder="$best_model"_"$folder"
#-------------------------------------------------------------------#
seq 1 "$nCPUS" > array."$subfolder".tmp
arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array."$subfolder".tmp )

$binpath/slurm/submit_sims_array.sh array."$subfolder".tmp \
    "$nReps" \
    "$model" \
    "$topo" \
    "$bott" \
    "$folder" \
    "$subfolder" \
    "$Netype" \
    "$migtype" \


rm array."$subfolder".tmp
