#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-ARRAYSIZE
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
#===============================================================================
#source /local/env/envconda3.sh
conda activate multidils
#===============================================================================
source config.sh
#===============================================================================
nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bottleneck_Netype_migtype
Netype=$7
migtype=$8

#check if sims are present before running them :
target="$RefTabSize"

#check if model are already been run:
count=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$subfolder"/"$subfolder"*" -name "priorfile.txt1.gz" ) ; 
do 
    zcat "$i" \
   |sed 1d \
   |wc -l ; 
done  \
        |awk '{s+=$1}END{print s}'  ) #> count.tmp

if [ -z "${count}" ] ; then count=0 ; fi
if [ "$count" -ge "$target" ] ; then
        echo "prior for $subfolder ok"
fi
sumstat=$( for i in $(find -path "./"$timeStamp"/"$folder"/"$subfolder"/"$subfolder"*" -name "ABCstat.txt.gz" ) ; 
do 
    zcat "$i" \
   |sed 1d \
   |wc -l ; 
done  \
        |awk '{s+=$1}END{print s}'  ) #> count.tmp

if [ -z "${sumstat}" ] ; then count=0 ; fi
if [ "$sumstat" -ge "$target" ] ; then
        echo "sumstat for $subfolder ok"
        exit
fi
#===============================================================================
seq 1 "$nCPUsSims" > array."$subfolder".tmp
arraysize=$(sed -n "${SLURM_ARRAY_TASK_ID}p" array."$subfolder".tmp )

$binpath/slurm/submit_sims_array.sh array."$subfolder".tmp \
    "$nReps" \
    "$model" \
    "$topo" \
    "$bott" \
    "$folder" \
    "$subfolder" \
    "$Netype" \
    "$migtype" \
rm array."$subfolder".tmp
