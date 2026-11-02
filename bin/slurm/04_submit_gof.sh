#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-40 
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"

#source /local/env/envconda3.sh
conda activate multidils

source config.sh

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bott_2N_1M_iterXX
Netype=$7      #eg: 2N
migtype=$8     #eg: 1M
posteriorfile=$9
gof=${10}        #
deviation=${11} #joint or random-beta

seq 1 40 > array."$subfolder".tmp
#arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array.tmp ) 
#$binpath/slurm/submit_sims_array.sh $arraysize
$binpath/slurm/submit_sims_gof_array.sh array."$subfolder".tmp \
        "$nReps" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" 


rm array.tmp
