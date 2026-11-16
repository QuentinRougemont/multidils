#!/bin/bash - 
conda activate multidils

source config.sh
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
if [ -z ${pop4}     ] ; then fourpop=0 ; else fourpop=1 ; fi
#run Rscript
#timeStamp="01_results/04_locusComp"
timeStamp="$1"
ncores=$2
ntree=$3
#"03_gof_pca/" "TRUE" 
Rscript "$binpath"/Rscripts/07_model_comp_3pop_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"


