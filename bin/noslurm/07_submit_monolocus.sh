#!/bin/bash
#source /local/env/envconda3.sh
conda activate multidils

source config3pop.sh

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bott_2N_1M_iterXX
Netype=$7      #eg: 2N
migtype=$8     #eg: 1M
posteriorfile=$9
mode=${10}        #migration or isolation
if [ -z ${pop4} ] ; then fourpop=0 ; else fourpop=1 ; fi
seq 1 10 > array.tmp
#arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array.tmp ) 
#$binpath/slurm/submit_sims_array.sh $arraysize
$binpath/slurm/submit_sims_monolocus_array.sh array.tmp \
        "$nReps" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$posteriorfile" \
        "$mode" \


rm array.tmp
