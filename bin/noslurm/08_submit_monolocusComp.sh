#!/bin/bash - 
conda activate multidils

source config.sh
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
#===============================================================================
if [ -z ${pop4}     ] ; then fourpop=0 ; else fourpop=1 ; fi
#run Rscript
timeStamp="$1"
ncores=$2
ntree=$3

if [ -s "$timeStamp"/04_locusComp/locus_specific_modelComp.txt ]
then
    echo "locus specific model comparison exists"
    exit
fi
Rscript "$binpath"/Rscripts/07_model_comp_3pop_locus.R \
    timeStamp="$timeStamp" \
    ntree="$ntree" \
    ncores="$ncores"

status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R code failed\n"
    exit   1
fi
