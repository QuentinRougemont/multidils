#!/bin/bash
#===============================================================================
#
#          FILE: ./bin/noslurm/07_submit_monolocus.sh
# 
#         USAGE: ./bin/noslurm/07_submit_monolocus.sh
# 
#   DESCRIPTION: nano script to submit monolocus comparison
# 
#       OPTIONS: options are sourced from config.sh - other options are provided from multidils
#  REQUIREMENTS: python and pypy (installed from mamba/conda)
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Quentin Rougemont
#  ORGANIZATION: CNRS
#       CREATED: 21/12/2026 14:34:09
#      REVISION:  ---
#===============================================================================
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
folder=$5      #00 04_locusComp #_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bott_2N_1M
Netype=$7      #eg: 2N
migtype=$8     #eg: 1M
posteriorFile=$9
mode=${10}        #migration or isolation
if [ -z ${outgroup+x} ] ; then og=0 ; else og=1 ; fi 
if [ "$nspecies" == 3 ] ; then 
    fourpop=0 ; 
elif [ "$nspecies" == 4 ] ; then 
    fourpop=1 ; 
else 
    echo "error you specified a wrong number of species {3/4}" ; 
    exit ; 
fi 
if [ $bott == 'bott' ] ; then bottle=Y ; else bottle=N ; fi
#===============================================================================
#check if sims are present before running them :
target="$RefTabSize"
#check if model are already been run:
count=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$mode"*" -name "priorfile.txt1.gz" ) ; 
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
sumstat=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$mode"*" -name "ABCstat.txt.gz" ) ; 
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
if [[ "$nspecies" = 2 ]] ; 
then
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/05_submit_simulations_2popGof_monolocus.py \
        "$og" \
        "$nReps" \
	    {} \
        "$model" \
        "$bottle" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" \
	    "$posteriorFile" \
	    "$mode"\
        "$binpath"       
elif [[ "$nspecies" = 3 ]] ; 
then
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
elif [[ "$nspecies" = 4 ]] ; 
then
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/05_submit_simulations_4popGof_monolocus.py \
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
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" "$m14" "$m41" "$m24" "$m42" "$m34" "$m43" \
	    "$posteriorFile" \
	    "$mode"\
        "$binpath"       
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error python code failed\n"
    exit   1
fi

