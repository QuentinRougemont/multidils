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
#  REQUIREMENTS: R + ABC-RF R package
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Q. Rougemont (CNRS), 
#  ORGANIZATION: 
#       CREATED: 08/09/2026 08:14:19
#      REVISION:  ---
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
eval "$(conda shell.bash hook)"
conda activate my_cool_pypy
#===============================================================================
#get parameter from files and args
source config3pop.sh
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
echo outgroup is set to $og 
echo model is $model
echo nReps is $nReps
echo folder if $folder
echo "subfolder is $subfolder"
echo "posteriorfile is $posteriorFile"
echo "bott is $bott"
if [ $bott == 'bott' ] ; then bottle=Y ; else bottle=N ; fi
if [ -z ${nameD}  ] ; then fourpop=0 ; else fourpop=1 ; fi 

if [[ "$fourpop" = 0 ]] ; 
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
else 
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

