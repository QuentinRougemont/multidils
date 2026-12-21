#!/bin/bash - 
#===============================================================================
#          FILE: 02_modelComp.sh
#         USAGE: ./02_modelComp.sh <$ncores"> <sub_dir_model=iter00> <"$bestModel"> <"$nPosterior>
#		#Rscript 03_model_comp_3pop_allModels.R  nameA=zoro nameB=spider nameC=popo ncores=8  ntree=1000 
#   DESCRIPTION: code to estimate parameters of ABC-RF best model
#       OPTIONS: COMPULSORY: 
		 #<ncores>        : number of core for the ABC-RF #passed from runall.sh
		 #<sub_dir_model> : the run of iteration
		 #<$bestModel>    : file containing the name of the bestModel obtained from the modelComp
		 #<$nPosterior>   : number of posterior to keep
#  REQUIREMENTS: R + ABC-RF R package
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: Q. Rougemont (CNRS), 
#  ORGANIZATION: 
#       CREATED: 08/09/2026 08:14:19
#      REVISION:  ---
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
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
#get parameter from files and args
source config.sh
ncores=$1
ntrees=$2 
if [ "$nspecies" == 2 ] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_2pop_allModels.R \
        nameA="${nameA}" \
        nameB="${nameB}" \
        ncores="$ncores" \
        ntree="$ntrees" 
elif [ "$nspecies" == 3 ] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_3pop_allModels.R \
        nameA="${nameA}" \
        nameB="${nameB}" \
        nameC="${nameC}" \
        ncores="$ncores" \
        ntree="$ntrees" 

elif [ "$nspecies" == 4 ] ; 
then
    Rscript "$binpath"/Rscripts/03_model_comp_4pop_allModels.R \
        nameA="${nameA}" \
        nameB="${nameB}" \
        nameC="${nameC}" \
        nameD="${nameD}" \
        ncores="$ncores" \
        ntree="$ntrees" 
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error model comparison failed\n"
    exit   1
fi
