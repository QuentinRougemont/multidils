#!/bin/bash
#if you don't have slurm
source config.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
# ERROR TRACKING.                                          #
set -eE -o functrace
failure() {
  local lineno=$1
  local msg=$2
  echo "command failed at line $lineno: $msg"
}
trap 'failure ${LINENO} "$BASH_COMMAND"' ERR
#===============================================================================

nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$7
migtype=$8

if [ -z "${outgroup}" ] ; then og=0 ; else og=1 ; fi 
#===============================================================================
#check if sims are present before running them :
target="$RefTabSize"
#check if model are already been run:
count=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$subfolder"/"$subfolder"*" -name "priorfile.txt1.gz" ) ; 
do 
    zcat "$i" \
   |sed 1d \
   |wc -l ; 
done  \
        |awk '{s+=$1}END{print s}'  ) #> count.tmp
if [ -z "${count}" ] ; then count=0 ; fi
if [ "$count" -ge "$target" ] ; then
        echo "prior for $subfolder ok"
fi
sumstat=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$subfolder"/"$subfolder"*" -name "ABCstat.txt.gz" ) ; 
do 
    zcat "$i" \
   |sed 1d \
   |wc -l ; 
done  \
        |awk '{s+=$1}END{print s}'  ) #> count.tmp

if [ -z "${sumstat}" ] ; then sumstat=0 ; fi
if [ "$sumstat" -ge "$target" ] ; then
        echo "sumstat for $subfolder ok"
        exit
fi
#===============================================================================
if [[ "$nspecies" = 2 ]] ; 
then
    seq 1 "$nCPUsSims" \
        | parallel -j "$nCPUsSims" "$binpath"/03_submit_simulations_2pop.py \
        "$og" \
        "$nReps" \
	    {} \
        "$model" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" \
        /"$timeStamp"/ \
        "$binpath"
elif [[ "$nspecies" = 3 ]] ; 
then
    seq 1 "$nCPUsSims" \
        | parallel -j "$nCPUsSims" "$binpath"/03_submit_simulations_3pop.py \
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

elif [[ "$nspecies" = 4 ]] ; 
then
    seq 1 "$nCPUsSims" \
        | parallel -j "$nCPUsSims" "$binpath"/03_submit_simulations_4pop.py \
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
        "$m14" "$m41" "$m24" "$m42" "$m34" "$m42"\
        "$binpath"
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error model comparison failed\n"
    exit   1
fi
