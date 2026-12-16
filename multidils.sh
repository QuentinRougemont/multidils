#!/bin/bash - 
#===============================================================================
#          FILE: multidilsh.sh
#         USAGE: ./multidilsh.sh 
#   DESCRIPTION: Launch all jobs with dependencies - work on SLURM or without 
#   HINT: Give meaningful job names in submission scripts to distinguish them
#       OPTIONS: all option must be set in config.sh
#  REQUIREMENTS: see mulidils.yml for installation
#          BUGS: None (so far)---
#         NOTES: ---
#        AUTHOR: ROUGEMONT Q, 
#  ORGANIZATION: CNRS
#       CREATED: 22/10/2026 22:05:17
#      REVISION:  ---
#===============================================================================
#set -o nounset                              # Treat unset variables as an error
eval "$(conda shell.bash hook)"
conda activate multidils
#===============================================================================
# Global variables:
source config.sh
timeStamp="01_results"          # imported from config.sh - 
                                # should always be 
                                # a fixed parameter
#===============================================================================
############################################################
# ERROR TRACKING.                                          #
############################################################
set -eE -o functrace
failure() {
  local lineno=$1
  local msg=$2
  echo "command failed at line $lineno: $msg"
}
trap 'failure ${LINENO} "$BASH_COMMAND"' ERR
#===============================================================================
#other parameter from config.sh :
nCPUsSims=$nCPUsSims      #imported from config3pop.sh
ncores="$nCPUsABC"        #from config3pop.sh 
              #number of CPU used in modelComp (ABC-RF) and paramEstim (ABC/ABC-RF)
ntrees=2000
nReps=$(echo "scale=0; $RefTabSize / $nCPUsSims" |bc -l ) 
#Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
#                                           #to generate better priors 
#                                           #we divide by 10 instead of 2
nPosterior=1000
#nPosterior1=2000
#nPosterior2=5000
SLURM=${SLURM^^}
topo1=${topo1^^}
topo2=${topo2^^}
topo3=${topo3^^}
#echo "nreps is $nReps"
#===============================================================================
#declare paths and slurm/noSlurm scripts:
if [[ "${SLURM}" = "NO" ]] ; then
    NOSLURMPATH=$binpath/noslurm/
    submit_vcf2fa="$NOSLURMPATH/000_vcf2fa.sh"                  # 
    submit_fa2bp="$NOSLURMPATH/00_submit_fasta2bp.sh"           #
    submit_sim="$NOSLURMPATH/01_submit_sims.sh"                 #to submit as a job-array 
    submit_modelCompR="$NOSLURMPATH/02_model_comp.sh"           #lanceur Rscript 
    submit_paramEstimR="$NOSLURMPATH/03_paramEstim.sh"          #lanceur Rscript
    submit_gof="$NOSLURMPATH/04_submit_gof.sh"                  #gof
    submit_gofR="$NOSLURMPATH/05_submit_gofPCA.sh"              #gof R
    submit_PCA="$NOSLURMPATH/06_submit_PCA.sh"                  #PCA plot code
    submit_monolocus="$NOSLURMPATH/07_submit_monolocus.sh"      #monolocus
    submit_monolocusR="$NOSLURMPATH/08_submit_monolocusComp.sh" #Rscript modelComp monolocus
    submit_corrparam="$NOSLURMPATH/10_correlation_param.sh"     #correlation bw RF and nnet
    submit_landscape="$NOSLURMPATH/11_landscape.sh"             #plotting the landscape of introgression/barriers and test correlation with chromosomes size
else #assumes SLURM cluster:
    DEPENDS="--dependency=afterok:"
    SLURMPATH=$binpath/slurm/
    submit_vcf2fa="$SLURMPATH"/"000_vcf2fa.sh" 
    submit_fa2bp="$SLURMPATH"/"00_submit_fasta2bp.sh" 
    submit_sim="$SLURMPATH"/"01_submit_sims.sh"                 #to submit as a job-array of 10
    submit_check="$SLURMPATH"/"02_checkmodelCompletion.sh"
    submit_sim_optim="$SLURMPATH"/"01_submit_sims_optim.sh"     #to submit as a job-array of 10
    submit_modelCompR="$SLURMPATH"/"03_model_comp.sh"           #lanceur Rscript 
    submit_paramEstimR="$SLURMPATH"/"04_paramEstim.sh"          #lanceur Rscript
    submit_gof="$SLURMPATH"/"05_submit_gof.sh"                  #gof
    submit_gofR="$SLURMPATH"/"06_submit_gofPCA.sh"              #gof R
    submit_PCA="$SLURMPATH"/"07_submit_PCA.sh"                  #PCA plot code
    submit_monolocus="$SLURMPATH"/"08_submit_monolocus.sh"      #monolocus
    submit_monolocusR="$SLURMPATH"/"09_submit_monolocusComp.sh" #Rscript modelComp monolocus
    submit_corrparam="$SLURMPATH"/"10_correlation_param.sh"     #correlation bw RF and nnet
    submit_landscape="$SLURMPATH"/"11_landscape.sh"             #plotting the landscape of introgression/barriers and test correlation with chromosomes size

    sed -i "s/ARRAYSIZE/$nCPUsSims/" "$submit_sim"
    sed -i "s/ARRAYSIZE/$nCPUsSims/" "$submit_sim_optim"
fi
if [ ! -d "$timeStamp" ] ; then
    mkdir "$timeStamp"
fi
if [ "$nspecies" == 3 ] ; then  
    sed 's/=/: /' config.sh |sed 's/ #.*$//' > config3pop.yaml 
    cp config3pop.yaml "$timeStamp" ; 
fi
if [ "$nspecies" == 4 ] ; then 
    sed 's/=/: /' config.sh |sed 's/ #.*$//' > config4pop.yaml
    cp config4pop.yaml "$timeStamp" ; 
fi
cp config.sh "$timeStamp" 
#===============================================================================
#create help file here if missing parameters from config file ??
#Help

#===============================================================================
#step 00 - vcf2fasta 
if [[ "${SLURM}" = "YES" ]] ; then
    if [ "$input" = "VCF" ] ; then 
        vc2fa=$(sbatch "$submit_vcf2fa" |awk '{print $4}' ) 
        #other parameter will be sourced from config file  
        if [ -e "slurm_JOB_ID" ] ; then
           rm slurm_JOB_ID
        fi 
        printf "vcf2fasta SLURM_ID: $vcf2fa\n" > slurm_JOB_ID 
    fi
fi
if [[ "${SLURM}" = "NO" ]] ; then
    if [ "$input" = "VCF" ] ; then 
        echo "creating fasta from VCF" 
        $submit_vcf2fa
    fi
fi
#===============================================================================
#step 0 - fasta2bpfile and stats
if [[ "${SLURM}" = "YES" ]] ; then
    if [ "$input" = "VCF" ] ; then 
        createInput=$(sbatch "$DEPENPDS""$vc2fa" "$submit_fa2bp" |awk '{print $4}' ) #other parameter will be source from config file  
        printf "fasta2bpfile SLURM_ID: $createInput\n" >> slurm_JOB_ID 
    else
        createInput=$(sbatch "$submit_fa2bp" |awk '{print $4}' ) #other parameter will be source from config file  
        if [ -e "slurm_JOB_ID" ] ; then
           rm slurm_JOB_ID
        fi 
        printf "fasta2bpfile SLURM_ID: $createInput\n" > slurm_JOB_ID 
    fi
fi
if [[ "${SLURM}" = "NO" ]] ; then
    echo "creating bpfile and computing empirical stat" 
    $submit_fa2bp
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
        printf "error in fasta2bpfile\n"
        printf "please check your config file and data"
        exit   1
    fi 
fi
#===============================================================================
if [[ "${SLURM}" = "NO" ]] ; then
    target=$(( $(("$nReps" + 1 )) * "$nCPUsSims" ))
    #run the short way:
    for model in IM AM SC ; do
        for topo in "${list_topo[@]}" ; do
            for bottleneck in "${list_bottleneck[@]}" ; do
                for migType in 1M 2M ; do
                    for NeType in 1N 2N ; do 
                    if [ "$bottleneck" == "Y" ] ; then b="bott" ; else b="constant" ; fi
                        echo -e " "${submit_sim}" "${nReps}" "$model" "$topo" \
                            "$bottleneck" 00_modelComp "$topo"_"$b"_"$model"_"$NeType"_"$migType" \
                            "$NeType" "$migType" " > run.tmp ;
                        bash run.tmp ; 
    	                if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
                            printf "error "$topo"_"$b"_"$model"_"$NeType"_"$migType" failed\n
                            check your setting/data/cluster\n"
                            rm run.tmp
                            exit   1
    	                fi 
                        rm run.tmp
                   done
               done
            done
        done
    done
    for model in SI ; do
        for topo in "${list_topo[@]}" ; do
            for bottleneck in "${list_bottleneck[@]}" ; do
                for migType in 1M ; do
                    for NeType in 1N 2N ; do 
                    if [ "$bottleneck" == "Y" ] ; then b="bott" ; else b="constant" ; fi
                        echo -e " "${submit_sim}" "${nReps}" "$model" "$topo" \
                            "$bottleneck" 00_modelComp \
                            "$topo"_"$b"_"$model"_"$NeType"_"$migType" \
                            "$NeType" "$migType" " > run.tmp ;
                        bash run.tmp ; 
                        rm run.tmp
                   done
               done
            done
        done
    done
fi
if [[ "${SLURM}" = "YES" ]] ; then
#step 1 - run simuls
    if [[ "${topo1}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p1=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p2=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p3=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p4=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p5=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p6=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p7=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p8=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p9=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p10=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p11=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p12=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p13=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p14=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p3":"$p4":"$p5":"$p6":"$p7":"$p8":"$p9":"$p10" "${submit_check}" |awk '{print $4}')
            for i in $(seq 1 14) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
        else
            p1=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p2=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p3=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p4=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p5=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p6=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p7=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p8=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p9=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p10=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p1":"$p2":"$p3":"$p4":"$p5":"$p6":"$p7":"$p8":"$p9":"$p10" "${submit_check}" |awk '{print $4}')
            p11=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p12=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p13=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p14=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            p15=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p16=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p17=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p18=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p19=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p20=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p11":"$p12":"$p13":"$p14":"$p15":"$p16":"$p17":"$p18":"$p19":"$p20" "${submit_check}" |awk '{print $4}')
            p21=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p22=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p23=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p24=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p25=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p26=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p27=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p28=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p21":"$p22":"$p23":"$p24":"$p25":"$p26":"$p27":"$p28" "${submit_check}" |awk '{print $4}')
            for i in $(seq 1 28) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
        fi
    fi
    if [[ "${topo2}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p29=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p30=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p29":"$p30" "${submit_check}" |awk '{print $4}')
            p31=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p32=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p33=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p34=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p35=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p36=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p37=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p38=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p39=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p40=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p31":"$p32":"$p33":"$p34":"$p35":"$p36":"$p37":"$p38":"$p39":"$p40" "${submit_check}" |awk '{print $4}')
            p41=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p42=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p41":"$p42" "${submit_check}" |awk '{print $4}')
            for i in $(seq 29 42) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
        else    
            p29=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p30=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p29":"$p30" "${submit_check}" |awk '{print $4}')
            p31=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p32=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p33=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p34=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p35=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p36=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p37=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p38=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p39=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p40=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p31":"$p32":"$p33":"$p34":"$p35":"$p36":"$p37":"$p38":"$p39":"$p40" "${submit_check}" |awk '{print $4}')
            p41=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p42=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            p43=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p44=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p45=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p46=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p47=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p48=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p49=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p50=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p41":"$p42":"$p43":"$p44":"$p45":"$p46":"$p47":"$p48":"$p49":"$p50" "${submit_check}" |awk '{print $4}')
            p51=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p52=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p53=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p54=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p55=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p56=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p51":"$p52":"$p53":"$p54":"$p55":"$p56" "${submit_check}" |awk '{print $4}')
            for i in $(seq 29 56) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
        fi
    fi
    if [[ "${topo3}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p57=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p58=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p59=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p60=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p57":"$p58":"$p59":"$p60" "${submit_check}" |awk '{print $4}')
            p61=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p62=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p63=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p64=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p65=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p66=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p67=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p68=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p69=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p70=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p61":"$p62":"$p63":"$p64":"$p65":"$p66":"$p67":"$p68":"$p69":"$p70" "${submit_check}" |awk '{print $4}')
            for i in $(seq 57 70) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
        else 
            p57=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p58=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p59=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p60=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p57":"$p58":"$p59":"$p60" "${submit_check}" |awk '{print $4}')
            p61=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p62=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p63=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p64=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p65=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p66=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p67=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p68=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p69=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p70=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p61":"$p62":"$p63":"$p64":"$p65":"$p66":"$p67":"$p68":"$p69":"$p70" "${submit_check}" |awk '{print $4}')
            p71=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p72=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p73=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p74=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p75=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p76=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p77=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p78=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p79=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p80=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p71":"$p72":"$p73":"$p74":"$p75":"$p76":"$p77":"$p78":"$p79":"$p80" "${submit_check}" |awk '{print $4}')
            p81=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p82=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p83=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p84=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
            jobCheck=$(sbatch "$DEPENDS""$p81":"$p82":"$p83":"$p84" "${submit_check}" |awk '{print $4}')
            for i in $(seq 57 84) ; do pvar="p$i" ; printf "SLURM simulation job_iD: $pvar: ${!pvar} \n" >> slurm_JOB_ID  ; done
       fi
    fi
fi
#===============================================================================
## 2 - check model completion #especially for SLURM node :
#if [[ "${SLURM}" = "YES" ]] ; then
#    echo "using SLURM"
#    if [ "$topo1" = "YES" ] && [ "$topo2" = "YES" ] && [ "$bottleneck" = NO ] ; then
#        deps=$(echo \p{01..14..1} \p{29..42..1}|sed 's/ /:/g')
#    elif [ "$topo1" = "YES" ] && [ "$topo2" = "YES" ] && [ "$bottleneck" = YES ] ; then
#        deps=$(echo \$p{01..56..1} |sed 's/ /:/g')
#    elif [ "$topo1" = "YES" ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = NO ] ; then
#        deps=$(echo \p{01..14..1} \p{57..70..1}|sed 's/ /:/g')
#    elif [ "$topo1" = "YES" ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = YES ] ; then
#       deps=$(echo \p{01..28..1} \p{57..84..1}|sed 's/ /:/g')
#    elif [ "$topo2" = "YES" ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = NO ] ; then
#       deps=$(echo \p{29..42..1} \p{57..70..1}|sed 's/ /:/g')
#    elif [ "$topo2" = "YES" ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = YES ] ; then
#      deps=$(echo \p{29..85..1} |sed 's/ /:/g')
#    elif [ "$topo1" = "YES" ] && [ "$topo2" = "$YES"  ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = NO ] ; then
#     deps=$(echo \p{01..14..1} \p{29..42..1} \p{57..70..1} |sed 's/ /:/g')
#    elif [ "$topo1" = "YES" ] && [ "$topo2" = "$YES" ] && [ "$topo3" = "YES" ] && [ "$bottleneck" = YES ] ; then
#      deps=$(echo \p{01..85..1} |sed 's/ /:/g')
#    fi
#    jobCheck=$(sbatch "$DEPENDS""$deps" "$submit_check" |awk '{print $4}')
#else
#    echo "no SLURM scheduler"
#fi
#===============================================================================
# 3 - MODEL COMPARISON
if [[ "${SLURM}" = "YES" ]] ; then
     comp0=$(sbatch "$DEPENDS""$jobCheck" "$submit_modelCompR" "$ncores" "$ntrees"  | awk '{print $4}')
     printf "slurm model comparison job ID : $comp0\n" >> slurm_JOB_ID
else 
    if  [ -s "$timeStamp"/"best_model.txt" ]; then
        echo -e "\nmodel choice already done\n" ;
    else
        echo -e "\nrunning model comparison\n"
        "$submit_modelCompR" "$ncores" "$ntrees"
    fi
fi
#===============================================================================
# 3 - PARAMETER ESTIMATION
#get central values:
if [[ "${SLURM}" = "NO" ]] ; then
    #get param:
    best="$timeStamp"/best_model.txt
    best_model=$(cat "$timeStamp"/best_model.txt)
    bestTopo=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
    bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
    bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
    bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
    bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
    if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi
fi
if [[ "${SLURM}" = "YES" ]] ; then
    echo -e  "\nusing SLURM for parameter estimation and optimisation\n"
    # 3.0.0 - paramEstim : simul - iter00
    simul_estim0=$(sbatch "$DEPENDS""$comp0" "${submit_sim_optim}" "${nReps}"  iter00 |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim0\n" >> slurm_JOB_ID

    # 3.0.1 - paramEstim : Rcode
    param_estim0=$(sbatch "$DEPENDS""$simul_estim0" "$submit_paramEstimR" "$ncores" iter00 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round0 job ID : $param_estim0\n" >> slurm_JOB_ID

    # 3.1.0 - paramEstim : simul - iter01
    simul_estim1=$(sbatch "$DEPENDS""$param_estim0" "${submit_gof}" "${nReps}" iter01 iter00 gof joint |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim1\n" >> slurm_JOB_ID

    # 3.1.1 - paramEstim : Rcode
    param_estim1=$(sbatch "$DEPENDS""$simul_estim1" "$submit_paramEstimR" "$ncores" iter01 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round1 job ID : $param_estim1\n" >> slurm_JOB_ID

    # 3.2.0 - paramEstim : simul - iter02
    simul_estim2=$(sbatch "$DEPENDS""$param_estim1" "${submit_gof}" "${nReps}" iter02 iter01 gof randomBeta |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim2\n" >> slurm_JOB_ID

    # 3.2.1 - paramEstim : Rcode
    param_estim2=$(sbatch "$DEPENDS""$simul_estim2" "$submit_paramEstimR" "$ncores" iter02 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round2 job ID : $param_estim2\n" >> slurm_JOB_ID

    # 3.3.0 - paramEstim : simul - iter03
    simul_estim3=$(sbatch "$DEPENDS""$param_estim2" "${submit_gof}" "${nReps}" iter03 iter02 gof joint |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim3\n" >> slurm_JOB_ID

    # 3.3.1 - paramEstim : Rcode
    param_estim3=$(sbatch "$DEPENDS""$simul_estim3" "$submit_paramEstimR" "$ncores" iter03 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round3 job ID : $param_estim3\n" >> slurm_JOB_ID

    # 3.4.0 - paramEstim : simul - iter04
    simul_estim4=$(sbatch "$DEPENDS""$param_estim3" "${submit_gof}" "${nReps}" iter04 iter03 gof randomBeta  |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim4\n" >> slurm_JOB_ID

    # 3.4.1 - paramEstim : Rcode
    param_estim4=$(sbatch "$DEPENDS""$simul_estim4" "$submit_paramEstimR" "$ncores" iter04 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round4 job ID : $param_estim4\n" >> slurm_JOB_ID

    # 3.5.0 - paramEstim : simul - iter05
    simul_estim5=$(sbatch "$DEPENDS""$param_estim4" "${submit_gof}" "${nReps}" iter05 iter04 gof joint |awk '{print $4}' )
    printf "slurm simul4param estimation job ID : $simul_estim5\n" >> slurm_JOB_ID

    # 3.5.1 - paramEstim : Rcode
    param_estim5=$(sbatch "$DEPENDS""$simul_estim5" "$submit_paramEstimR" "$ncores" iter05 "$nPosterior" | awk '{print $4}' )
    printf "slurm parameter estimation round5 job ID : $param_estim5\n" >> slurm_JOB_ID

    #===============================================================================
    # 4.0.0 - pvals - gof : simuls
    simul_gof1=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" 02_gof_pval gof iter05 gof joint |awk '{print $4}' )
    printf "slurm simul4GOF pvals job ID : $simul_gof1\n" >> slurm_JOB_ID

     # 4.1.0 - pca - gof : simuls
    simul_gof2=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" 03_gof_pca gof iter05 gof joint |awk '{print $4}' )
    printf "slurm simul4GOF PCA  job ID : $simul_gof2\n" >> slurm_JOB_ID

    # 4.0.1 - pvals - gof : Rcode 
    gofPV=$(sbatch "$DEPENDS""$simul_gof1" "$submit_gofR" "/02_gof_pval/" "FALSE"  |awk '{print $4}' )
    printf "slurm GOF Rcode pvals job ID : $gofPV\n" >> slurm_JOB_ID

    # 4.1.1 - pca - gof : Rcode 
    gofPCA=$(sbatch "$DEPENDS""$simul_gof2" "$submit_gofR" "/03_gof_pca/" "TRUE" |awk '{print $4}' )
    printf "slurm GOF Rcode PCA job ID : $gofPCA\n" >> slurm_JOB_ID

    #performing and plotting the PCA:
    PCAplot=$( sbatch "$DEPENDS""$simul_gofPCA" "${submit_PCA}" "/03_gof_pca/"  |awk '{print $4}' )
    printf "slurm GOF PCA job ID : $PCAplot\n" >> slurm_JOB_ID
     #===============================================================================
    # 5 monolocus comparison 
    monolocus_iso=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" \
         04_locusComp iter05 isolation  |awk '{print $4}' )
    printf "slurm simul monolocus isolation job ID : $monolocus_iso\n" >> slurm_JOB_ID

    monolocus_mig=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" \
         04_locusComp iter05 migration  |awk '{print $4}' )
    printf "slurm simul monolocus migration job ID : $monolocus_mig\n" >> slurm_JOB_ID

    monolocus_comp=$(sbatch "$DEPENDS""$monolocus_iso":"$monolocus_mig" "$submit_monolocusR" 01_results "$ncores" "$ntrees" | awk '{print $4}' )
    printf "slurm monolocus model comparison job ID : $monolocus_comp\n" >> slurm_JOB_ID

    #===============================================================================
    # 6 correlation between parameters
    #very quick and small
    corrpars=$( sbatch "$DEPENDS""$simul_gofPCA" "$submit_corrparam"  |awk '{print $4}' ) 
    printf "slurm code correlation between ABC-RF job ID : $corrpars\n" >> slurm_JOB_ID

    #7 add landscape analysis
    #if fai file provided in config.sh exist then plot the location of barriers
    if [ -z "$FAI" ] ; then
        final_code=$(sbatch "$DEPENDS""$corrpars" "$submit_landscape" "$FAI" |awk '{print $4}' )
        printf "slurm code landscape plot job ID : $final_code\n" >> slurm_JOB_ID
    fi
fi
#===============================================================================
if [[ "${SLURM}" = "NO" ]] ; then
    echo -e "\nNOT using SLURM for parameter estimation and optimisation\n"
    # 3.0.0 - paramEstim : simul - iter00
    "${submit_sim}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter00 "$bestNe" "$bestMe"     
    # 3.0.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter00 "$best" "$nPosterior" 
    # 3.1.0 - paramEstim : simul - iter01
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter01 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter00/posterior_nnet.txt gof joint   
    # 3.1.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter01 "$best" "$nPosterior" # "$binpath"/Rscripts/ 
    # 3.2.0 - paramEstim : simul - iter02
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter02 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter01/posterior_nnet.txt gof randomBeta 
    # 3.2.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter02 "$best" "$nPosterior"  
    # 3.3.0 - paramEstim : simul - iter03
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter03 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter02/posterior_nnet.txt gof joint 
    # 3.3.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter03 "$best" "$nPosterior" "$binpath"/Rscripts/  
    # 3.4.0 - paramEstim : simul - iter04
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter04 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter03/posterior_nnet.txt gof randomBeta  
    # 3.4.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter04 "$best" "$nPosterior" "$binpath"/Rscripts/ 
    # 3.5.0 - paramEstim : simul - iter05
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter05 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter04/posterior_nnet.txt gof joint 
    # 3.5.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter05 "$best" "$nPosterior" "$binpath"/Rscripts/  
    #===============================================================================
    # 4.0.0 - pvals - gof : simuls
    if [ -s "$timeStamp"/02_gof_pval/goodness_of_fit_test.txt ] ; then
         echo "gof pval ok"
    else
        "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 02_gof_pval gof "$bestNe" "$bestMe" \
            "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint
    fi
    
    # 4.1.0 - pca - gof : simuls
    if [ -s "$timeStamp"/03_gof_pca/distribution_PCA.txt ] ; then
         echo "gof pca ok"
    else
        "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 03_gof_pca gof "$bestNe" "$bestMe" \
            "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint
    fi
    # 4.0.1 - pvals - gof : Rcode
    if [ -s "$timeStamp"/02_gof_pval/goodness_of_fit_test.txt ] ; then
         echo "gof stats pval OK"
    else
         "${submit_gofR}" "/02_gof_pval/" "$best_model"_iter05  "FALSE"
    fi
    # 4.1.1 - pca - gof : Rcode
    if [ -s "$timeStamp"//03_gof_pca/distribution_PCA.txt ] ; then
         echo "pca distrib OK"
    else
         "${submit_gofR}" "/03_gof_pca/" "$best_model"_iter05  "TRUE"
    fi
    #performing and plotting the PCA:
    if [ -s "$timeStamp"/pca.pdf ] ; then
        echo "pca plot OK"
    else
        "${submit_PCA}" "/03_gof_pca/"
    fi
    #===============================================================================
    #here run some option if user wants to compare a best model but different migration patterns
    # eg: m12 = 0 m21=0 m13=1, m31=1, m23=1, m32=1
    #   To implement here
    #===============================================================================
    # 5 monolocus comparison 
    "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$best_model" "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt isolation        
    "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$best_model" "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt migration        
    
    "$submit_monolocusR" 01_results "$ncores" "$ntrees"
    #===============================================================================
    # 6 correlation between parameters
    #very quick and small
    #do the bash code for that
    grep -A80 'iter05' "$timeStamp"/report_*.txt |sed 1d > $timeStamp/param.txt
    "$submit_corrparam"  

    #final plots:
    if [ -z "$FAI" ] ; then 
       "$submit_landscape" "$FAI" 
    fi
fi
