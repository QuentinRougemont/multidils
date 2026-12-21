#!/bin/bash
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

sub_dir=$1
"$binpath"/Rscripts/06_PCA.R timeStamp="$timeStamp" sub_dir="$sub_dir"
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R PCA code failed\n"
    exit   1
fi
