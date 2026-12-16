#!/bin/bash - 
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
source config.sh                            # to obtain all parameters
#===============================================================================
best_model=$(cat "$timeStamp"/best_model.txt)
bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )

Rscripts "$binpath"/Rscripts/09_plot_landscape.R "$timeStamp" "$FAI" "$bestModel" "$nspecies"
