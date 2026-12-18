#!/bin/bash
#SBATCH --time=24:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_gof_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-80 
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"

source config.sh

#get external parameters:
nReps=$1    #argument from runall
folder=$2   #01_paramEstim or 02_gof_pval or 03_gof_pca
iterN=$3    #iter01 |iter02 |iter03 .... [gof]
iterN_1=$4  #iter00 |iter01 |iter02 ....
gof=${5}    #gof
deviation=${6} #joint or random-beta

#-------------------------------------------------------------------#
#get parameters from best model:
best="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)
if [ "$nspecies" = 3 ] || [ "$nspecies" = 4 ] ; 
then
   bestTopo=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
   bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
   bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
   bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
   bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
   topo="$bestTopo"
if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi
elif [ "$nspecies" = 2 ]; 
then
   bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
   bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
   bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
   bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
   if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi
fi
model="$bestModel"
bott="$bestBott"
folder="01_paramEstim"      #00_modelComp #01_paramEstim 02_gof_pval/
Netype="$bestNe"
migtype="$bestMe"

#create full name:
if [ $folder = "01_paramEstim" ] ; then
    subfolder="$best_model"_"$iterN"
elif [ $folder = "02_gof_pval" ] || [ $folder = "03_gof_pca" ]; then
    subfolder="gof"
fi

posteriorfile=$(pwd)/"$timeStamp"/01_paramEstim/"$best_model"_"$iterN_1"/posterior_nnet.txt

seq 1 $nCPUsSims > array."$subfolder".tmp
arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array."$subfolder".tmp )
echo arraysize is $arraysize

$binpath/slurm/submit_sims_gof_array.sh "$arraysize" \
        "$nReps" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" 


rm array.tmp
