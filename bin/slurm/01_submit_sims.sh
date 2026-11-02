#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-10 
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR

#source /local/env/envconda3.sh
conda activate multidils

source config3pop.sh

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$7
migtype=$8

seq 1 "$nCPUS" > array."$subfolder".tmp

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
