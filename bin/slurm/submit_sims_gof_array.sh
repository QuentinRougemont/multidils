#!/bin/bash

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

if [[ "$nspecies" = 2 ]] ; 
then
    "$binpath"/04_submit_simulations_2popGof.py "$og" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" \
        "$binpath"
elif [[ "$nspecies" = 3 ]] ; 
then
    "$binpath"/04_submit_simulations_3popGof.py "$og" \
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
elif [[ "$nspecies" = 4 ]] ; 
then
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
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" "$m14" "$m41" "$m24" "$m42" "$m34" "$m43" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" \
        "$binpath"
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error model comparison failed\n"
    exit   1
fi
