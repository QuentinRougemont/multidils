#!/bin/bash - 
#===============================================================================
#
#          FILE: 10_plot_landscape.sh
# 
#         USAGE: ./10_plot_landscape.sh 
# 
#   DESCRIPTION: 
# 
#       OPTIONS: ---
#  REQUIREMENTS: R and R packages
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: YOUR NAME (), 
#  ORGANIZATION: 
#       CREATED: 18/11/2026 10:26:01
#      REVISION:  ---
#===============================================================================

set -o nounset                              # Treat unset variables as an error

#given a fai file for the genome of the focal species, this will plot the landscape of 
#introgression/barrier loci
#the fai should be synchronized with the fasta/VCF file (i.e. from same species)

#plot R

