#!/bin/bash
#source /local/env/envconda3.sh
#conda activate multidils
source config3pop.sh

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00 04_locusComp #_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bott_2N_1M
Netype=$7      #eg: 2N
migtype=$8     #eg: 1M
posteriorFile=$9
mode=${10}        #migration or isolation
if [ -z ${outgroup+x} ] ; then og=0 ; else og=1 ; fi 
if [ "$nspecies" == 3 ] ; then fourpop=0 ; elif [ "$nspecies" == 4 ] ; then fourpop=1 ; else echo "error you specified a wrong number of species {3/4}" ; exit ; fi 
if [ $bott == 'bott' ] ; then bottle=Y ; else bottle=N ; fi

seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/05_submit_simulations_3popGof_monolocus.py \
        "$og" \
        "$nReps" \
	{} \
        "$model" \
        "$topo"  \
        "$bottle" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" \
	"$posteriorFile" \
	"$mode"\
        "$binpath"       

