#!/bin/bash - 
#===============================================================================
#
#          FILE: 00_submit_fasta2bp.sh
# 
#         USAGE: ./00_submit_fasta2bp.sh 
# 
#   DESCRIPTION: converts fasta to bpfile 
# 
#       OPTIONS: ---
#  REQUIREMENTS: ---
#          BUGS: ---
#         NOTES: ---
#        AUTHOR: YOUR NAME (), 
#  ORGANIZATION: 
#       CREATED: 15/09/2026 15:35:46
#      REVISION:  ---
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
    exit 0
fi
if [ "$nspecies" == 2 ] ; then 
        ${binpath}/01_fasta2ABC_3pops.py "$infile" \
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
status=$?
if [[  "${status}" -ne 0 ]] ; then
    printf "error python code failed\n"
    exit   1
fi

