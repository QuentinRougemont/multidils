#!/bin/bash - 
#===============================================================================
#
#          FILE: 000_vcf2fa.sh
# 
#         USAGE: ./000_vcf2fa.sh 
# 
#   DESCRIPTION: 
# 
#       OPTIONS: ---
#  REQUIREMENTS: ---
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: YOUR NAME (), 
#  ORGANIZATION: 
#       CREATED: 16/09/2026 17:30:20
#      REVISION:  ---
#===============================================================================

set -o nounset                              # Treat unset variables as an error

source config.sh

python $binpath/00_VCF2Fasta_OK.py -Q 40 -q 30 -m 5 -M 200 -f all-sites_three-sp.vcf.gz

