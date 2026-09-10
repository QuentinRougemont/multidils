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
#source config3pop.sh
source config.sh

#if [ -z ${pop4}     ] ; then fourpop=0 ; else fourpop=1 ; fi
sub_dir=$1
"$binpath"/Rscripts/06_PCA.R $timeStamp $sub_dir
