#!/bin/bash

#source /local/env/envconda3.sh
conda activate multidils

source config.sh

#external parameters:
rep=$1
nReps=$2
model=$3
topo=$4
bott=$5
folder=$6      #00_modelComp #01_paramEstim
subfolder=$7   #eg: topo1_SC_bott_2N_1M_iterXX
Netype=$8      #eg: 2N
migtype=$9     #eg: 1M
posteriorfile=${10}
gof=${11}        #
deviation=${12} #joint or random-beta


#set outgroup:
if [ -z ${outgroup+x} ] ; then og=0 else og=1 ; fi 

$binpath/04_submit_simulations_3popGof.py "$og" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" \
        "$binpath"

#seq 1 10 |parallel -j 2 ./03_submit_simulations_3popGof.py 1 1000 {} SC topo1 N 01_paramEstim/ topo1_contant_SC_2N_1M_iter0 2N 1M 1 1 1 1 1 1 $(pwd)/posterior_nnet.txt gof disjoint

