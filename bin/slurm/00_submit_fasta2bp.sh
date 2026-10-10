#!/bin/bash - 
#SBATCH --account=youraccount
#SBATCH --time=08:00:00
#SBATCH --job-name=fa2bpfile
#SBATCH --output=log_fa2bpfile-%J.out
#SBATCH --mem=60G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
source config.sh                            # to obtain all parameters
#===============================================================================
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
if [ "$nspecies" == 3 ] ; then 
        ${binpath}/01_fasta2ABC_3pops.py "$infile" \
            "$timeStamp" \
            "$nameA" \
            "$nameB" \
            "$nameC" \
           "$outgroup" \
            "$region" \
            "$Lmin" \
            "$max_N_tolerated" \
            "$nMin" \
            "$Nref" \
            "$mu" \
            "$rho_over_theta" \
            "$binpath"

fi
if [ "$nspecies" == 4 ] ; then
         ${binpath}/01_fasta2ABC_4pops.py "$infile" \
            "$timeStamp" \
            "$nameA" \
            "$nameB" \
            "$nameC" \
            "$nameD" \
            "$outgroup" \
            "$region" \
            "$Lmin" \
            "$max_N_tolerated" \
            "$nMin" \
            "$Nref" \
            "$mu" \
            "$rho_over_theta" \
            "$binpath"
fi
