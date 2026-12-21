#!/bin/bash - 
#===============================================================================
#          FILE: 03_paramEstim.sh
#         USAGE: ./03_paramEstim.sh  <$Nref>" <$ncores"> <sub_dir_model=iter00> <"$bestModel"> <"$nPosterior>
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
subdirmodel=$2
best_model=$3 
nPosterior=$4
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
best=$(cat "$timeStamp"/best_model.txt)
if [ -s "$timeStamp"/01_paramEstim/"$best"_"$subdirmodel"/posterior_"$best".pdf ]
then
    echo "pdf already present" 
    exit 0
else
    if [[ "$nspecies" = 2 ]] ; 
    then
        Rscript "$binpath"/Rscripts/04_estimates_2pop_best.R Nref="${Nref}" \
            nameA=${nameA} \
            nameB=${nameB} \
            ncores=$ncores \
            sub_dir_model=${subdirmodel} \
            bestModel="${best_model}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation=${timeStamp}
    elif [[ "$nspecies" = 3 ]] ; 
    then
        Rscript "$binpath"/Rscripts/04_estimates_3pop_best.R Nref="${Nref}" \
            nameA=${nameA} \
            nameB=${nameB} \
            nameC=${nameC} \
            ncores=$ncores \
            sub_dir_model=${subdirmodel} \
            bestModel="${best_model}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation=${timeStamp}
   elif  [[ "$nspecies" = 4 ]] ; 
   then 
        Rscript "$binpath"/Rscripts/04_estimates_4pop_best.R Nref="${Nref}" \
            nameA=${nameA} \
            nameB=${nameB} \
            nameC=${nameC} \
            nameD=${nameD} \
            ncores=$ncores \
            sub_dir_model=${subdirmodel} \
            bestModel="${best_model}"\
            nPosterior="${nPosterior}"\
            binpath="${binpath}" \
            path2observation=${timeStamp}
    fi
fi
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error R code failed\n"
    exit   1
fi

