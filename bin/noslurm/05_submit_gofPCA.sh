#!/bin/bash
#if you don't have slurm
#===============================================================================
#
#          FILE: 03_paramEstim.sh
# 
#         USAGE: ./03_paramEstim.sh  <$Nref>" <$ncores"> <sub_dir_model=iter00> <"$bestModel"> <"$nPosterior>
# 
#   DESCRIPTION: code to estimate parameters of ABC-RF best model
# 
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
conda activate multidils
#===============================================================================
#get parameter from files and args
source config3pop.sh
sub_dir=$1
writeDistrib=$2

"${binpath}"/Rscripts/05_gof3pop.R timeStamp="$timeStamp" sub_dir="$sub_dir" writeDistribution="$writeDistrib"
