#!/bin/bash - 
#if you don't have slurm
#===============================================================================
#          FILE: ./bin/noslurm/05_submit_gofPCA.sh
#         USAGE: ./03_paramEstim.sh  <subdir>" <$wirteDistribution">
#   DESCRIPTION: code to plot and compute GOF
#       OPTIONS: COMPULSORY: 
		 #<subidr>          :subdir contain gof simulation
		 #writeDistribution :TRUE or FALSE : 
		 # if TRUE gof distribution are exported for PCA
		 #if FALSE: only p-values are computed 
#  REQUIREMENTS: R + tidyverse R package
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Q. Rougemont (CNRS), 
#  ORGANIZATION: 
#       CREATED: 08/09/2026 12:14:19
#      REVISION:  ---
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
#run Rscript
subdir=$1  #02_gof_pvals or 03_gof_pca passed from main scripts
model=$2   #bestModel
writeDistribution=$3 #TRUE/FALSE
Rscript "$binpath"/Rscripts/05_gof.R \
    timeStamp="$timeStamp" \
    model=$model \
    sub_dir="$subdir" \
    writeDistribution="$writeDistribution"
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error gof R code failed\n"
    exit   1
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R GOF code failed\n"
    exit   1
fi
