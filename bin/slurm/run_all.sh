#!/bin/bash - 
#===============================================================================
#          FILE: run_all.sh
#         USAGE: ./run_all.sh 
#   DESCRIPTION: Launch all jobs with dependencies
#   HINT: Give meaningful job names in submission scripts to distinguish them
#       OPTIONS: ---
#  REQUIREMENTS: see mulidils.yml for installation
#          BUGS: None---
#         NOTES: ---
#        AUTHOR: ROUGEMONT Q, 
#  ORGANIZATION: CNRS
#       CREATED: 22/07/2026 22:05:17
#      REVISION:  ---
#===============================================================================
set -o nounset                              # Treat unset variables as an error
#===============================================================================
# Global variables:
source config3pop.sh
binpath="$binpath"              #imported from config3pop.sh - to be removed afterward ?
topolist="$topolist"            #imported from config3pop.sh
outgp="$outgroup"               #imported from config3pop.sh
timeStamp="01_results"          #imported from config3pop.sh

# to do here: 
# insert a check of the config file - and exit with lots of noise if incomplete

#===============================================================================
#other (hardcoded parameter):
nReps=1000
ncores=12
ntrees=2000
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
nPosterior=1000
nPosterior1=2000
nPosterior2=5000
#===============================================================================
#paths and slurm scripts:
DEPENDS="--dependency=afterok:"
SLURMPATH="$binpath"/slurm_code/
submit_fa2bp="$SLURMPATH"/"00_fa2bpfile.sh"
submit_sim="$SLURMPATH"/"01_submit_sims.sh"                  #to submit as a job-array of 10
submit_modelCompR="$SLURMPATH"/"02_model_comp.sh"           #lanceur Rscript 
submit_paramEstimR="$SLURMPATH"/"03_paramEstim.sh"          #lanceur Rscript
submit_gof="$SLURMPATH"/"04_submit_gof.sh"                  #gof
submit_gofR="$SLURMPATH"/"05_submit_gofPCA.sh"              #gof R
submit_monolocus="$SLURMPATH"/"06_submit_monolocus.sh"      #monolocus
submit_monolocusR="$SLURMPATH"/"07_submit_monolocusComp.sh" #Rscript modelComp monolocus
submit_corrparam="$SLURMPATH"/"06_submit_corr.sh"           #correlation bw RF and nnet
echo " "
#create help file here??
#Help
#===============================================================================
#step 0 - fasta2stats
#mkdir "$timeStamp" #01_results
#fasta2ABC_3pops.py "$infile" "$timeStamp"_$len"_"$miss" hel_AM hel_AT hel_CA ach_AM noncoding 4000 0.6 20 100000 0.00000001 1 pwd
createfile=$(sbatch $submit_fa2bp "$Nref" |awk '{print $4}' ) #other parameter will be source from config file  
#fasta2ABC_3pops.py "$infile" "$timeStamp"_"$len"_"$miss" "$nameA" "$nameB" "$nameC" "$outgp" "$region" "$Lmin" "$max_N_tolerated" "$Nmin" "$Nref" "$mu" 1 pwd

#cp config3pop.yaml bpfile 01_results/

#===============================================================================
#step 1 - run simuls
if "$topo1" = "YES" ; then
    if '$bottleneck' = "N" ; then
        #les m12/m21/m12 etc sont pas nécessaires - ni binpath
        p01=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p02=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p03=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p04=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p05=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p06=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p07=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p08=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p09=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p10=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p11=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p12=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p13=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_contant_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p14=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_contant_SI_2N_1M 2N 1M  |awk '{print $4}' )
    else 
        p01=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p02=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p03=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p04=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_contant_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p05=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p06=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p07=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p08=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_contant_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p09=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p10=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p11=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p12=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_contant_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p13=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_contant_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p14=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_contant_SI_2N_1M 2N 1M  |awk '{print $4}' )
        p15=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p16=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p17=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p18=$(sbatch  "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p19=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p20=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p21=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p22=$(sbatch  "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p23=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p24=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p25=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p26=$(sbatch  "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p27=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p28=$(sbatch  "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
    fi
fi
if '$topo2' = "YES" ; then
    if '$bottleneck' = "N" ; then
        p29=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p30=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p31=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p32=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p33=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p34=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p35=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p36=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p37=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p38=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p39=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p40=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p41=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_contant_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p42=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_contant_SI_2N_1M 2N 1M  |awk '{print $4}' )
    else    
        p29=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p30=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p31=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p32=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_contant_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p33=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p34=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p35=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p36=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_contant_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p37=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p38=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p39=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p40=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_contant_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p41=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_contant_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p42=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_contant_SI_2N_1M 2N 1M  |awk '{print $4}' )
        p43=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p44=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p45=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p46=$(sbatch  "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p47=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p48=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p49=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p50=$(sbatch  "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p51=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p52=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p53=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p54=$(sbatch  "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p55=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p56=$(sbatch  "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
    fi
fi
 if '{$topo3}' = YES ; then
    if '$bottleneck' = "N" ; then
        p57=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 N 00_modelComp topo3_contant_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p58=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 N 00_modelComp topo3_contant_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p59=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 N 00_modelComp topo3_contant_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p60=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 N 00_modelComp topo3_contant_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p61=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 N 00_modelComp topo3_contant_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p62=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 N 00_modelComp topo3_contant_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p63=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 N 00_modelComp topo3_contant_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p64=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 N 00_modelComp topo3_contant_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p65=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 N 00_modelComp topo3_contant_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p66=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 N 00_modelComp topo3_contant_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p67=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 N 00_modelComp topo3_contant_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p68=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 N 00_modelComp topo3_contant_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p69=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SI topo3 N 00_modelComp topo3_contant_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p70=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SI topo3 N 00_modelComp topo3_contant_SI_2N_1M 2N 1M  |awk '{print $4}' )
    
    else 
        p71=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
        p72=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
        p73=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
        p74=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
        p75=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
        p76=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
        p77=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
        p78=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
        p79=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
        p80=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
        p81=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
        p82=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
        p83=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
        p84=$(sbatch  "${submit_sim}" "${outgp}" "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
 fi
 fi

#===============================================================================
# 2 - MODEL COMPARISON
 #"$p4:$p3
 if "$topo1" = "YES" && "$topo2" = "YES" && "$bottleneck" = NO ; then
     deps=$(echo \p{01..14..1} \p{29..42..1}|sed 's/ /:/g')
 elif "$topo1" = "YES" && "$topo2" = "YES" && "$bottleneck" = YES ; then
     deps=$(echo \$p{01..56..1} |sed 's/ /:/g')
 elif "$topo1" = "YES" && "$topo3" = "YES" && "$bottleneck" = NO ; then
     deps=$(echo \p{01..14..1} \p{57..70..1}|sed 's/ /:/g')
 elif "$topo1" = "YES" && "$topo3" = "YES" && "$bottleneck" = YES ; then
    deps=$(echo \p{01..28..1} \p{57..84..1}|sed 's/ /:/g')
 elif "$topo2" = "YES" && "$topo3" = "YES" && "$bottleneck" = NO ; then
    deps=$(echo \p{29..42..1} \p{57..70..1}|sed 's/ /:/g')
 elif "$topo2" = "YES" && "$topo3" = "YES" && "$bottleneck" = YES ; then
   deps=$(echo \p{29..85..1} |sed 's/ /:/g')
 elif "$topo1" = "YES" && "$topo2" = "$YES" && "$topo3" = "YES" && "$bottleneck" = NO ; then
  deps=$(echo \p{01..14..1} \p{29..42..1} \p{57..70..1} |sed 's/ /:/g')
 elif "$topo1" = "YES" && "$topo2" = "$YES" && "$topo3" = "YES" && "$bottleneck" = YES ; then
   deps=$(echo \p{01..85..1} |sed 's/ /:/g')
 fi

comp0=$(sbatch "$DEPENDS""$deps" "$submit_modelCompR" "$ncores" "$ntrees"  | awk '{print $4}')

#===============================================================================
# 3 - PARAMETER ESTIMATION
#get central values:
best_model=$(cat "$timeStamp"/best_model.txt)
bestTopo=$( awk -F"_" '{print $1}' <(echo $best_model ) )
bestBott=$( awk -F"_" '{print $2}' <(echo $best_model ) )
bestModel=$( awk -F"_" '{print $3}' <(echo $best_model ) )
bestNe=$( awk -F"_" '{print $4}' <(echo $best_model ) )
bestMe=$( awk -F"_" '{print $5}' <(echo $best_model ) )

# 3.0.0 - paramEstim : simul - iter00
simul_estim0=$(sbatch "$DEPENDS""$comp0" "${submit_sim}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter00 "$bestNe" "$bestMe" |awk '{print $4}' )
#remarque: on est pas obligé de définir les m12 ... m32 ici il suffit de loader le config file dans $submit_sim. Idem pour le $binpath

# 3.0.1 - paramEstim : Rcode
param_estim0=$(stach "$DEPENDS""$simul_estim0" "$submit_paramEstimR" "$ncores" sub_dir_model=iter00 "$bestModel" "$nPosterior" | awk '{print $4}' )

# 3.1.0 - paramEstim : simul - iter01
simul_estim1=$(sbatch "$DEPENDS""$param_estim0" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter01 "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter00/posterior_nnet.txt gof joint   |awk '{print $4}' )

# 3.1.1 - paramEstim : Rcode
param_estim1=$(stach "$DEPENDS""$simul_estim1" "$submit_paramEstimR" "$Nref" "$ncores" sub_dir_model=iter01 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )

# 3.2.0 - paramEstim : simul - iter02
simul_estim2=$(sbatch "$DEPENDS""$param_estim1" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter02 "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter01/posterior_nnet.txt gof randomBeta   |awk '{print $4}' )

# 3.2.1 - paramEstim : Rcode
param_estim2=$(stach "$DEPENDS""$simul_estim2" "$submit_paramEstimR" "$Nref" "$ncores" sub_dir_model=iter02 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )


# 3.3.0 - paramEstim : simul - iter03
simul_estim3=$(sbatch "$DEPENDS""$param_estim2" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter03 "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter02/posterior_nnet.txt gof joint   |awk '{print $4}' )

# 3.3.1 - paramEstim : Rcode
param_estim3=$(stach "$DEPENDS""$simul_estim3" "$submit_paramEstimR" "$Nref" "$ncores" sub_dir_model=iter03 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )

# 3.4.0 - paramEstim : simul - iter04
simul_estim4=$(sbatch "$DEPENDS""$param_estim3" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter04 "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter03/posterior_nnet.txt gof randomBeta   |awk '{print $4}' )

# 3.4.1 - paramEstim : Rcode
param_estim4=$(stach "$DEPENDS""$simul_estim4" "$submit_paramEstimR" "$Nref" "$ncores" sub_dir_model=iter04 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )

# 3.5.0 - paramEstim : simul - iter05
simul_estim5=$(sbatch "$DEPENDS""$param_estim4" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter05 "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter04/posterior_nnet.txt gof joint   |awk '{print $4}' )

# 3.5.1 - paramEstim : Rcode
param_estim5=$(stach "$DEPENDS""$simul_estim5" "$submit_paramEstimR" "$Nref" "$ncores" sub_dir_model=iter05 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
#===============================================================================
# 4.0.0 - pvals - gof : simuls
simul_gof1=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 02_gof_pval gof "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint   |awk '{print $4}' )

# 4.0.1 - pvals - gof : Rcode 
simul_gofR=$(sbatch "$DEPENDS""$simul_gof1" "$submit_gofR" "02_gof_pvals/" "FALSE" )

# 4.1.0 - pca - gof : simuls
simul_gof2=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 03_gof_pca gof "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint   |awk '{print $4}' )

# 4.1.1 - pca - gof : Rcode 
simul_gofPCA=$(sbatch "$DEPENDS""$simul_gof2" "$submit_gofR" "03_gof_pca/" "TRUE" )

#Rscript 00_code/Rscripts/05_gof3pop.R timeStamp=01_results/ sub_dir=02_gof_pvals/ writeDistribution=TRUE
#===============================================================================
#here run some option if user wants to compare a best model but different migration patterns
# eg: m12 = 0 m21=0 m13=1, m31=1, m23=1, m32=1
#
#   To implement here
#
#===============================================================================
# 5 monolocus comparison 
monolocus_iso=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt isolation    |awk '{print $4}' )
monolocus_mig=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
    "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt migration    |awk '{print $4}' )

sbatch "$DEPENDS""$monolocus" "$submit_monolocusR" 01_results/04_locusComp/ $ncores $ntrees

#===============================================================================
# 6 correlation between parameters
#very quick and small
sbatch "$DEPENDS""$simul_gofPCA" "$submit_corrparam"  
