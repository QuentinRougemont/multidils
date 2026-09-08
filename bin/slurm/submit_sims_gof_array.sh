#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-10 
# Move to directory where job was submitted
cd "$SLURM_SUBMIT_DIR"

#source /local/env/envconda3.sh
conda activate multidils

source config3pop.sh

rep=$1

#external parameters:
nReps=$1
model=$2
topo=$3
bott=$4
folder=$5      #00_modelComp #01_paramEstim
subfolder=$6   #eg: topo1_SC_bott_2N_1M_iterXX
Netype=$7      #eg: 2N
migtype=$8     #eg: 1M
posteriorfile=$9
gof=${10}        #
deviation=${11} #joint or random-beta


#set outgroup:
if [ -z ${outgroup+x} ] ; then og=0 else og=1 ; fi 

$binpath/04_submit_simulations_3popGof.py "$og" \
        "$nReps" \
        "$rep" \
        "$model" \
        "$topo" \
        "$bott" \
        "$folder" \
        "$subfolder" \
        "$Netype" \
        "$migtype" \
        "$m12" "$m21" "$m13" "$m31" "$m23" "$m32" \
        "$posteriorfile" \
        "$gof" \
        "$deviation" \
        "$binpath"

#seq 1 10 |parallel -j 2 ./03_submit_simulations_3popGof.py 1 1000 {} SC topo1 N 01_paramEstim/ topo1_contant_SC_2N_1M_iter0 2N 1M 1 1 1 1 1 1 $(pwd)/posterior_nnet.txt gof disjoint

