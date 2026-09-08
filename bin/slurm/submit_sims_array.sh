#!/bin/bash

source config3pop.sh

rep=$1

#external parameter - do not change the order!!
nReps=$2
model=$3
topo=$4         #topo1/topo2/topo3
bott=$5         #Y/N
folder=$6       #eg: 00_modelComp #01_paramEstim
subfolder=$7    #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$8
migtype=$9

#outgroup/binpath and m12 m21 ... are downloaded from config3pop.sh
if [ -z ${outgroup+x} ] ; then og=0 else og=1 ; fi 
 
"$binpath"/02_submit_simulations_3pop.py \
        "$outgroup" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$topo"  \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" \
        "$binpath"
