#!/bin/bash - 
#SBATCH --account=youraccount
#SBATCH --time=06:00:00
#SBATCH --job-name=fa2bpfile
#SBATCH --output=log_fa2bpfile-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
# Move to directory where job was submitted
#cd $SLURM_SUBMIT_DIR
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
#===============================================================================
#all parameters are sourced from the config file 
source config3pop.sh

mkdir $timeStamp
Nref=$(echo "scale=2; $N_max /10" |bc -l )
#echo -e "
$binpath/fasta2ABC_3pops.py "$infile" "$timeStamp" "$nameA" "$nameB" "$nameC" "$outgroup" "$region" "$Lmin" "$max_N_tolerated" "$nMin" "$Nref" "$mu" "$rho_over_theta" "$binpath"
#"
