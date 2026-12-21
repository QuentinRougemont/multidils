#!/bin/bash - 
#===============================================================================
#
#          FILE: ./10_correlation_param.sh
# 
#         USAGE: ./10_correlation_param.sh
# 
#   DESCRIPTION: nano script to look for correlation between RF estimates
#                and ABC-nnet estimates of demographic parameters
# 
#       OPTIONS: options are sourced from config.sh
#  REQUIREMENTS: R packages (installed from conda/mamba)
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Quentin Rougemont
#  ORGANIZATION: CNRS
#       CREATED: 18/11/2026 10:25:09
#      REVISION:  ---
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
source config.sh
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

Rscript "$binpath"/Rscripts/08_correlation_estimates.R "$timeStamp"
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R code for correlation estimates failed\n"
    exit   1
fi
