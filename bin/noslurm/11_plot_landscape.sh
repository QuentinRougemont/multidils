#!/bin/bash - 
#===============================================================================
#
#          FILE: ./bin/noslurm/11_plot_landscape.sh
# 
#         USAGE: ./bin/noslurm/11_plot_landscape.sh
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
source config.sh                            # to obtain all parameters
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

best_model=$(cat "$timeStamp"/best_model.txt)
bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )

Rscripts "$binpath"/Rscripts/09_plot_landscape.R "$timeStamp" "$FAI" "$bestModel" "$nspecies"
