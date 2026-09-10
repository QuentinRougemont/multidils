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

if [ -z ${pop4}     ] ; then fourpop=0 ; else fourpop=1 ; fi 
if [ -z ${outgroup+x} ] ; then og=0 ; else og=1 ; fi 
if [ $bott == 'bott' ] ; then bottle=Y ; else bottle=N ; fi

if [[ "$fourpop" = 0 ]] ; 
then
    echo running three pop model
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/03_submit_simulations_3pop.py \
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
fi
if [[ "$fourpop" = 1 ]] ; 
then
    echo running four pop model
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/03_submit_simulations_3pop.py \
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
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" ETC\
        "$binpath"
fi
