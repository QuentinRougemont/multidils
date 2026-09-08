#!/bin/bash
#if you don't have slurm
source config3pop.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$7
migtype=$8

if [ -z ${outgroup+x} ] ; then og=0 ; else og=1 ; fi 
#arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array.tmp ) 
#$binpath/slurm/submit_sims_array.sh $arraysize
#echo -e "

seq 1 80 | parallel -j 80 "$binpath"/03_submit_simulations_3pop.py \
        "$og" \
        "$nReps" \
	{} \
        "$model" \
        "$topo"  \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" \
        "$binpath"
#"
