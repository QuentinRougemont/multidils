#!/bin/bash - 
##SBATCH --account=youraccount
#SBATCH --time=04:00:00
#SBATCH --job-name=fa2bpfile
#SBATCH --output=log_fa2bpfile-%J.out
#SBATCH --mem=75G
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
minsize=2000
bp="$timeStamp"/bpfile
if [ -s $bp ]
then
    filesize=$(wc -c <$bp )
else
    filesize=0
fi
#---------  run minimap ----------#
if [ "$filesize" -gt "$minsize" ]
then
    echo bpfile already present     
    exit
fi
if [ "$nspecies" == 2 ] ; then 
    ${binpath}/01_fasta2ABC_2pops.py "$infile" \
        "$timeStamp" \
        "$nameA" \
        "$nameB" \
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
