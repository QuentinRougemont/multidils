#!/bin/bash
#if you don't have slurm
#===============================================================================
#          FILE: 03_paramEstim.sh
#         USAGE: ./03_paramEstim.sh  <$Nref>" <$ncores"> <sub_dir_model=iter00> <"$bestModel"> <"$nPosterior>
#   DESCRIPTION: code to estimate parameters of ABC-RF best model
#       OPTIONS: COMPULSORY: 
		 #<ncores>        : number of core for the ABC-RF #passed from runall.sh
		 #<sub_dir_model> : the run of iteration
		 #<$bestModel>    : file containing the name of the bestModel obtained from the modelComp
		 #<$nPosterior>   : number of posterior to keep
#  REQUIREMENTS: R + ABC-RF R package + nnet
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Q. Rougemont (CNRS), 
#  ORGANIZATION: 
#       CREATED: 08/09/2026 08:14:19
#      REVISION:  ---
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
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
#get parameter from files and args
source config.sh
nReps=$1
model=$2       		#$bestModel #make sur it is parsing the file
topo=$3        		#bestTopo 
bott=$4        		#bestBott
folder=$5      		#01_paramEstim     #00_modelComp #01_paramEstim
subfolder=$6   		#"$best_model"_iter01
Netype=$7      		#bestNe
migtype=$8     		#bestMe
posteriorFile=$9	#PosteriorFile	
target=${10}  		#gof or other
modePrior=${11} 	#joint/disjoint/randombeta
#===============================================================================
#get outgroup info
if [ -z ${outgroup} ] ; then og=0 ; else og=1 ; fi 
if [ ${bott} == 'bott' ] ; then bottle=Y ; else bottle=N ; fi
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
        |awk '{s+=$1}END{print s}'  ) 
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
        |awk '{s+=$1}END{print s}'  ) 
if [ -z "${sumstat}" ] ; then sumstat=0 ; fi
if [ "$sumstat" -ge "$target" ] ; then
        echo "sumstat for $subfolder ok"
        exit
fi
#===============================================================================
if [[ "$nspecies" = 2 ]] ; 
then
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/04_submit_simulations_2popGof.py \
        "$og" \
        "$nReps" \
        {} \
        "$model" \
        "$bottle" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21"  \
        "$posteriorFile" \
        "$target" \
        "$modePrior"\
        "$binpath"
elif [[ "$nspecies" = 2 ]] ; 
then
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/04_submit_simulations_3popGof.py \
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
        "$target" \
        "$modePrior"\
        "$binpath"
elif [[ "$nspecies" = 4 ]] ; 
then
    seq 1 "$nCPUsSims" | parallel -j "$nCPUsSims" "$binpath"/04_submit_simulations_4popGof.py \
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
        "$target" \
        "$modePrior"\
        "$binpath"
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error python code failed\n"
    exit   1
fi
