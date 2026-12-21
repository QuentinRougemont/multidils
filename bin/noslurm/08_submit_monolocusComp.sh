#!/bin/bash - 
#===============================================================================
#
#          FILE: ./bin/noslurm/08_submit_monolocusComp.sh
# 
#         USAGE: ./bin/noslurm/08_submit_monolocusComp.sh
# 
#   DESCRIPTION: nano script to submit monolocus comparison
# 
#       OPTIONS: options are sourced from config.sh
#  REQUIREMENTS: R packages (installed from conda/mamba)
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

#run Rscript
timeStamp="$1"
ncores=$2
ntree=$3

if [ -s "$timeStamp"/04_locusComp/locus_specific_modelComp.txt ]
then
    echo "locus specific model comparison exists"
    exit
fi
Rscript "$binpath"/Rscripts/07_model_comp_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"

status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R code locus model comparison failed\n"
    exit   1
fi
