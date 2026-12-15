#!/bin/bash
source config.sh
#===============================================================================
#external parameter - do not change the order!!
rep=$1
nReps=$2
model=$3
topo=$4         #topo1/topo2/topo3
bott=$5         #Y/N
folder=$6       #eg: 00_modelComp #01_paramEstim
subfolder=$7    #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$8
migtype=$9
#===============================================================================
#outgroup/binpath and m12 m21 ... are downloaded from config3pop.sh
if [ -z "${outgroup}" ] ; then og=0 ; else og=1 ; fi 
if [ "$nspecies" == 3 ] ; then 
    fourpop=0 ; 
elif [ "$nspecies" == 4 ] ; then 
    fourpop=1 ;
elif [ "$nspecies" == 2 ] ; then 
     twopop=1 
else echo "error you specified a wrong number of species {2/3/4}" ; exit ; fi 
if [[ "$twopop" = 1 ]] ; 
then
    echo running three pop model
    "$binpath"/03_submit_simulations_2pop.py \
        "$og" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" \
        "$timeStamp" \
        "$binpath"
fi

if [[ "$fourpop" = 0 ]] ; 
then
    echo running three pop model
    "$binpath"/03_submit_simulations_3pop.py \
        "$og" \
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
fi
if [[ "$fourpop" = 1 ]] ; 
then
#    echo running four pop model
    "$binpath"/03_submit_simulations_3pop.py \
        "$og" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$topo"  \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" "$m14" "$m41" "$m24" "$m42" "$m34" "$m42"\
        "$binpath"
fi
