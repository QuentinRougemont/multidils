#!/bin/bash - 
#===============================================================================
#
#          FILE: 09_correlation_param.sh
# 
#         USAGE: ./09_correlation_param.sh 
# 
#   DESCRIPTION: nano script to look for correlation between RF estimates
#                and ABC-nnet estimates of demographic parameters
# 
#       OPTIONS: ---
#  REQUIREMENTS: ---
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: YOUR NAME (), 
#  ORGANIZATION: 
#       CREATED: 18/11/2026 10:25:09
#      REVISION:  ---
#===============================================================================

set -o nounset                              # Treat unset variables as an error

source config.sh

Rscript "$binpath"/Rscripts/08_correlation_estimates.R "$timeStamp"
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R code failed\n"
    exit   1
fi
