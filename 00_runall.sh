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
source config.sh
timeStamp="01_results"          #imported from config3pop.sh

#===============================================================================
#other parameter:
nCPUsSims=$nCPUsSims      #imported from config3pop.sh
ncores="$nCPUsABC"        #from config3pop.sh 
              #number of CPU used in modelComp (ABC-RF) and paramEstim (ABC/ABC-RF)
ntrees=2000
RefTabSize=10000 #the size of the reference table (=total number of reps)
nReps=$(echo "scale=0; $RefTabSize / $nCPUsSims" |bc -l ) 
Nref=$(echo "scale=2; $N_max /10" |bc -l ) #N_max from config file - 
                                           #to generate better priors 
                                           #we divide by 10 instead of 2
nPosterior=1000
#nPosterior1=2000
#nPosterior2=5000
SLURM=${SLURM^^}
topo1=${topo1^^}
topo2=${topo2^^}
topo3=${topo3^^}
echo "nreps is $nReps"
#===============================================================================
#paths and slurm scripts:
if [[ "${SLURM}" = "NO" ]] ; then
    NOSLURMPATH=$binpath/noslurm/
    submit_fa2bp="$NOSLURMPATH"/"00_submit_fasta2bp.sh"
    submit_sim="$NOSLURMPATH"/"01_submit_sims.sh"                  #to submit as a job-array of 10
    submit_modelCompR="$NOSLURMPATH"/"02_model_comp.sh"           #lanceur Rscript 
    submit_paramEstimR="$NOSLURMPATH"/"03_paramEstim.sh"          #lanceur Rscript
    submit_gof="$NOSLURMPATH"/"04_submit_gof.sh"                  #gof
    submit_gofR="$NOSLURMPATH"/"05_submit_gofPCA.sh"              #gof R
    submit_PCA="$NOSLURMPATH"/"06_submit_PCA.sh"
    submit_monolocus="$NOSLURMPATH"/"07_submit_monolocus.sh"      #monolocus
    submit_monolocusR="$NOSLURMPATH"/"08_submit_monolocusComp.sh" #Rscript modelComp monolocus
    submit_corrparam="$NOSLURMPATH"/"09_submit_corr.sh"           #correlation bw RF and nnet
else #assumes SLURM cluster:
    DEPENDS="--dependency=afterok:"
    SLURMPATH=$binpath/slurm/
    submit_fa2bp="$SLURMPATH"/"00_submit_fasta2bp.sh" 
    submit_sim="$SLURMPATH"/"01_submit_sims.sh"                  #to submit as a job-array of 10
    submit_modelCompR="$SLURMPATH"/"02_model_comp.sh"           #lanceur Rscript 
    submit_paramEstimR="$SLURMPATH"/"03_paramEstim.sh"          #lanceur Rscript
    submit_gof="$SLURMPATH"/"04_submit_gof.sh"                  #gof
    submit_gofR="$SLURMPATH"/"05_cp config3.yamlsubmit_gofPCA.sh"              #gof R
    submit_PCA="$SLURMPATH"/"06_submit_PCA.sh"
    submit_monolocus="$SLURMPATH"/"07_submit_monolocus.sh"      #monolocus
    submit_monolocusR="$SLURMPATH"/"08_submit_monolocusComp.sh" #Rscript modelComp monolocus
    submit_corrparam="$SLURMPATH"/"09_submit_corr.sh"           #correlation bw RF and nnet
fi
echo " "
mkdir "$timeStamp" 2>/dev/null
if [ $nspecies == 3 ] ; then  
    sed 's/=/: /' config.sh |sed 's/ #.*$//' > config3pop.yaml 
    cp config3pop.yaml "$timeStamp" ; 
fi
if [ $nspecies == 4 ] ; then 
    sed 's/=/: /' config.sh |sed 's/ #.*$//' > config4pop.yaml
    cp config4pop.yaml "$timeStamp" ; 
fi
cp config.sh "$timeStamp" 

echo "here"
#create help file here??
#Help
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
#step 00 - vcf2fasta 
#to insert here
#===============================================================================
#step 0 - fasta2bpfile and stats
if [[ "${SLURM}" = "YES" ]] ; then
    createInput=$(sbatch $submit_fa2bp |awk '{print $4}' ) #other parameter will be source from config file  
fi
if [[ "${SLURM}" = "NO" ]] ; then
    #create input 
    $submit_fa2bp
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
        printf "error creation of input failed\n"
        exit   1
    fi 
fi
#===============================================================================
if [[ "${SLURM}" = "NO" ]] ; then

target=$(( $(("$nReps" + 1 )) * "$nCPUsSims" ))
#run the short way:
for model in IM AM SI SC ; do
    for topo in "${list_topo[@]}" ; do
        for bottleneck in "${list_bottleneck[@]}" ; do
            for migType in 1M 2M ; do
                for NeType in 1N 2N ; do 
                if [ "$bottleneck" == "Y" ] ; then b="bott" ; else b="constant" ; fi
                    #add check if data exist here:
                    runline=" "${submit_sim}" "${nReps}" "$model" "$topo" "$bottleneck" 00_modelComp "$topo"_"$b"_"$model"_"$NeType"_"$migType" "$NeType" "$migType" "
                    fullmod=""$topo"_"$b"_"$model"_"$NeType"_"$migType""
                    if [ -e $timeStamp/00_modelComp/"$topo"_"$b"_"$model"_"$NeType"_"$migType" ] ; 
                    then 
                        for i in $(find "$timeStamp"/00_modelComp/"$fullmod"/ -name "ABCstat.txt.gz" ) ;do 
                            zcat $i |wc -l ; done \
                            | awk '{s+=$1}END{print s}' \
                            | awk -v var="$fullmod" -v N=$target '{print var"\t"$0"\t"$1 /N}' \
                            | awk -v var="$runline" '{if ($3=="1") {print ""} else {print var } }' >> validation
                            bash validation
                    else 
                       echo -e " "${submit_sim}" "${nReps}" "$model" "$topo" "$bottleneck" 00_modelComp "$topo"_"$b"_"$model"_"$NeType"_"$migType" "$NeType" "$migType" ";
                       bash "$runline" ;
	                   if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
                           printf "error "$topo"_"$b"_"$model"_"$NeType"_"$migType" failed\ncheck your setting/data/cluster\n"
                           exit   1
	                    fi 
                    fi
               done
           done
        done
    done
done

#run the loong loooooooooong way:
    if [[ "${topo1}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	       printf "error topo1_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
                   exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
        else 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	       printf "error topo1_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
                   exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_IM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_2M 1N 2M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_1M 2N 1M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SC_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo1_bott_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
        fi
    fi
    if [[ "${topo2}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	        printf "error topo2_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
               exit 1
	       fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
        else 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	       printf "error topo2_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
                   exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
           "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 N 00_modelComp topo2_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 N 00_modelComp topo2_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_IM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" IM topo2 Y 00_modelComp topo2_bott_IM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_1N_2M 1N 2M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_1M 2N 1M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" AM topo2 Y 00_modelComp topo2_bott_AM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SC_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
            "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo2_bott_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	           exit   1
	        fi 
         fi #fi b
    fi      #fi t
    if [[ "${topo3}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_1M 1N 1M  
	       if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	       printf "error topo3_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
               exit 1
	       fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
        else 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_1M 1N 1M  
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
	       printf "error topo3_constant_IM_1N_1M failed\ncheck your setting/data/cluster\n"
                  exit  1
	        fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_2M 1N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_1M 2N 1M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
           "${submit_sim}" "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_2M 2N 2M                 
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_1M 1N 1M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_1N_2M 1N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_1M 2N 1M                       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 N 00_modelComp topo3_constant_AM_2N_2M 2N 2M                
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_1N_2M 1N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 N 00_modelComp topo3_constant_SC_2N_2M 2N 2M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_1N_1M 1N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 N 00_modelComp topo3_constant_SI_2N_1M 2N 1M       
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_constant_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_IM_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_IM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_IM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_IM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_AM_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_1N_2M 1N 2M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_AM_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_1M 2N 1M      
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_AM_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" AM topo3 Y 00_modelComp topo3_bott_AM_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_AM_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SC_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_1N_2M 1N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SC_1N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SC_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_2M 2N 2M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SC_2N_2M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_1N_1M 1N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SI_1N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
            "${submit_sim}" "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_2N_1M 2N 1M          
	        if [[  "${PIPESTATUS[0]}" -ne 0 ]] ; then 
               printf "error topo3_bott_SI_2N_1M failed\ncheck your setting/data/cluster\n"
	          exit  1
	        fi 
       fi #fi de bottleneck
    fi    #fi de topo
fi        #fi de slurm
if [[ "${SLURM}" = "YES" ]] ; then
#step 1 - run simuls
    if [[ "${topo1}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p01=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p02=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p03=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p04=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
            p05=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )
            p06=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p07=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p08=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M  |awk '{print $4}' )
            p09=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p10=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p11=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p12=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p13=$(sbatch "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p14=$(sbatch "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
        else 
           p01=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_1M 1N 1M  |awk '{print $4}' ) 
           p02=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_1N_2M 1N 2M  |awk '{print $4}' ) 
           p03=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )               
           p04=$(sbatch "${submit_sim}" "${nReps}" IM topo1 N 00_modelComp topo1_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )                
            p05=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_1M 1N 1M  |awk '{print $4}' )           
            p06=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_1N_2M 1N 2M  |awk '{print $4}' )               
            p07=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_1M 2N 1M  |awk '{print $4}' )                     
            p08=$(sbatch "${submit_sim}" "${nReps}" AM topo1 N 00_modelComp topo1_constant_AM_2N_2M 2N 2M |awk '{print $4}' )           
            p09=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_1M 1N 1M  |awk '{print $4}' ) 
            p10=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_1N_2M 1N 2M  |awk '{print $4}' ) 
            p11=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_1M 2N 1M  |awk '{print $4}' ) 
            p12=$(sbatch "${submit_sim}" "${nReps}" SC topo1 N 00_modelComp topo1_constant_SC_2N_2M 2N 2M  |awk '{print $4}' ) 
            p13=$(sbatch "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_1N_1M 1N 1M  |awk '{print $4}' ) 
            p14=$(sbatch "${submit_sim}" "${nReps}" SI topo1 N 00_modelComp topo1_constant_SI_2N_1M 2N 1M  |awk '{print $4}' ) 
            p15=$(sbatch "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )    
            p16=$(sbatch "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_1N_2M 1N 2M  |awk '{print $4}' )    
            p17=$(sbatch "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_1M 2N 1M  |awk '{print $4}' )    
            p18=$(sbatch "${submit_sim}" "${nReps}" IM topo1 Y 00_modelComp topo1_bott_IM_2N_2M 2N 2M  |awk '{print $4}' )    
            p19=$(sbatch "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_1M 1N 1M  |awk '{print $4}' )    
            p20=$(sbatch "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_1N_2M 1N 2M  |awk '{print $4}' )
            p21=$(sbatch "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_1M 2N 1M  |awk '{print $4}' )
            p22=$(sbatch "${submit_sim}" "${nReps}" AM topo1 Y 00_modelComp topo1_bott_AM_2N_2M 2N 2M  |awk '{print $4}' )    
            p23=$(sbatch "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )    
            p24=$(sbatch "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )    
            p25=$(sbatch "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )    
            p26=$(sbatch "${submit_sim}" "${nReps}" SC topo1 Y 00_modelComp topo1_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )    
            p27=$(sbatch "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )    
            p28=$(sbatch "${submit_sim}" "${nReps}" SI topo1 Y 00_modelComp topo1_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )    
        fi
    fi
    if [[ "${topo2}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p29=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p30=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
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
            p41=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p42=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 N 00_modelComp topo2_constant_SI_2N_1M 2N 1M  |awk '{print $4}' )
        else    
            p29=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p30=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" IM topo2 N 00_modelComp topo2_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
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
            p51=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_1M 1N 1M  |awk '{print $4}' )
            p52=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_1N_2M 1N 2M  |awk '{print $4}' )
            p53=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p54=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SC topo2 Y 00_modelComp topo2_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p55=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p56=$(sbatch "$DEPENDS""$createInput" "${submit_sim}" "${nReps}" SI topo2 Y 00_modelComp topo2_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
        fi
    fi
    if [[ "${topo3}" = "YES" ]] ; then
        if [[ "${bottleneck}" = "NO"  ]] ; then
            p57=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_1M 1N 1M  |awk '{print $4}' )
            p58=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_1N_2M 1N 2M  |awk '{print $4}' )
            p59=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_1M 2N 1M  |awk '{print $4}' )
            p60=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 N 00_modelComp topo3_constant_IM_2N_2M 2N 2M  |awk '{print $4}' )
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
        
        else 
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
            p81=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_1M 2N 1M  |awk '{print $4}' )
            p82=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SC topo3 Y 00_modelComp topo3_bott_SC_2N_2M 2N 2M  |awk '{print $4}' )
            p83=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_1N_1M 1N 1M  |awk '{print $4}' )
            p84=$(sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" SI topo3 Y 00_modelComp topo3_bott_SI_2N_1M 2N 1M  |awk '{print $4}' )
       fi
    fi
fi
#===============================================================================
## 2 - MODEL COMPARISON
if [[ "${SLURM}" = "YES" ]] ; then
    echo "using SLURM"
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
#
comp0=$(sbatch "$DEPENDS""$deps" "$submit_modelCompR" "$ncores" "$ntrees"  | awk '{print $4}')
#
else 
    echo "no SLURM scheduler"
    echo "running model comparison"
    #TO DO: insert a check to see if output files already exists. 
    target=$(( $(("$nReps" + 1 )) * "$nCPUsSims" ))
    cd $timeStamp 
    cd 00_modelComp
    ls -d topo* > list.models
    for i in $(cat list.models ) ; do 
        zcat "$i"/"$i"_*/ABCstat.txt.gz \
            |wc -l\
            |awk -v var="$i" -v N=$target '{print var"\t"$0"\t"$1 /N}' \
            |awk '{if ($3=="1") {print $0"\tvalid"} else {print $0"\tnot_valid" }}'; 
        done   >> check.files
        #test=$(grep -c "not_valid" check.files )
    awk '$4=="not_valid" {print $1}' check.files > model.to.run
    if [ -s "model.to.run" ] ; 
    then 
        echo "error some models are incomplete please check the check.files " ; 
        awk '$4=="not_valid" {print $1}' check.files > model.to.run
        awk '{gsub("_","\t",$0); print }' model.to.run \
       |awk '{if($2=="bott") 
            {print "${submit_sim}","${nReps}",$3,$1,"Y 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5} 
            else 
        {print "${submit_sim}","${nReps}",$3,$1,"N 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5}
        }' > rerun
        cp rerun ../../
        cd ../../
        bash rerun
     else 
        echo "all models have the good number of repetition" ;
	cd ../../
      fi
    "$submit_modelCompR" "$ncores" "$ntrees" 
fi
#===============================================================================
# 3 - PARAMETER ESTIMATION
#get central values:
best="$timeStamp"/best_model.txt
best_model=$(cat "$timeStamp"/best_model.txt)
bestTopo=$( awk -F"_" '{print $1}' <(echo "$best_model" ) )
bestBott0=$( awk -F"_" '{print $2}' <(echo "$best_model" ) )
bestModel=$( awk -F"_" '{print $3}' <(echo "$best_model" ) )
bestNe=$( awk -F"_" '{print $4}' <(echo "$best_model" ) )
bestMe=$( awk -F"_" '{print $5}' <(echo "$best_model" ) )
if [ "$bestBott0" == "bott" ] ; then bestBott="Y" ; else bestBott="N" ; fi

if [[ "${SLURM}" = "YES" ]] ; then
    echo "using SLURM for parameter estimation and optimisation"
    # 3.0.0 - paramEstim : simul - iter00
    simul_estim0=$(sbatch "$DEPENDS""$comp0" "${submit_sim}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter00 "$bestNe" "$bestMe" |awk '{print $4}' )
    #remarque: on est pas obligé de définir les m12 ... m32 ici il suffit de loader le config file dans $submit_sim. Idem pour le $binpath
    # 3.0.1 - paramEstim : Rcode
    param_estim0=$(stach "$DEPENDS""$simul_estim0" "$submit_paramEstimR" "$ncores" iter00 "$bestModel" "$nPosterior" | awk '{print $4}' )
    # 3.1.0 - paramEstim : simul - iter01
    simul_estim1=$(sbatch "$DEPENDS""$param_estim0" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter01 "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter00/posterior_nnet.txt gof joint   |awk '{print $4}' )
    
    # 3.1.1 - paramEstim : Rcode
    param_estim1=$(stach "$DEPENDS""$simul_estim1" "$submit_paramEstimR" "$Nref" "$ncores" iter01 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
    
    # 3.2.0 - paramEstim : simul - iter02
    simul_estim2=$(sbatch "$DEPENDS""$param_estim1" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter02 "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter01/posterior_nnet.txt gof randomBeta   |awk '{print $4}' )
    
    # 3.2.1 - paramEstim : Rcode
    param_estim2=$(stach "$DEPENDS""$simul_estim2" "$submit_paramEstimR" "$Nref" "$ncores" iter02 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
    
    # 3.3.0 - paramEstim : simul - iter03
    simul_estim3=$(sbatch "$DEPENDS""$param_estim2" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter03 "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter02/posterior_nnet.txt gof joint   |awk '{print $4}' )
    
    # 3.3.1 - paramEstim : Rcode
    param_estim3=$(stach "$DEPENDS""$simul_estim3" "$submit_paramEstimR" "$Nref" "$ncores" iter03 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
    
    # 3.4.0 - paramEstim : simul - iter04
    simul_estim4=$(sbatch "$DEPENDS""$param_estim3" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter04 "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter03/posterior_nnet.txt gof randomBeta   |awk '{print $4}' )
    
    # 3.4.1 - paramEstim : Rcode
    param_estim4=$(stach "$DEPENDS""$simul_estim4" "$submit_paramEstimR" "$Nref" "$ncores" iter04 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
    
    # 3.5.0 - paramEstim : simul - iter05
    simul_estim5=$(sbatch "$DEPENDS""$param_estim4" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter05 "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter04/posterior_nnet.txt gof joint   |awk '{print $4}' )
    
    # 3.5.1 - paramEstim : Rcode
    param_estim5=$(stach "$DEPENDS""$simul_estim5" "$submit_paramEstimR" "$Nref" "$ncores" iter05 "$bestModel" "$nPosterior" "$binpath"/Rscripts/  | awk '{print $4}' )
    
    #===============================================================================
    # 4.0.0 - pvals - gof : simuls
    simul_gof1=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 02_gof_pval gof "$bestNe" "$bestMe" \
	    "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint   |awk '{print $4}' )
    
    # 4.0.1 - pvals - gof : Rcode 
    $(sbatch "$DEPENDS""$simul_gof1" "$submit_gofR" "/02_gof_pval/" "$best_model"_iter05 "FALSE" )
    
    # 4.1.0 - pca - gof : simuls
    simul_gof2=$(sbatch "$DEPENDS""$param_estim5" "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 03_gof_pca gof "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint  |awk '{print $4}' )
    # 4.1.1 - pca - gof : Rcode 
    simul_gofPCA=$(sbatch "$DEPENDS""$simul_gof2" "$submit_gofR" "/03_gof_pca/" "$best_model"_iter05 "TRUE"  |awk '{print $4}' )
    #performing and plotting the PCA:
    sbatch "$DEPENDS""$simul_gofPCA" "${submit_PCA}" "/03_gof_pca/"  

    #===============================================================================
    # 5 monolocus comparison 
    monolocus_iso=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
    "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt isolation    |awk '{print $4}' )
    monolocus_mig=$(sbatch "$DEPENDS""$simul_gofPCA"  "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
    "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt migration    |awk '{print $4}' )
     
    sbatch "$DEPENDS""$monolocus_iso":"$monolocus_mig" "$submit_monolocusR" 01_results/04_locusComp/ $ncores $ntrees
    #===============================================================================
    # 6 correlation between parameters
    #very quick and small
    sbatch "$DEPENDS""$simul_gofPCA" "$submit_corrparam"  

fi
#===============================================================================
#===============================================================================
if [[ "${SLURM}" = "NO" ]] ; then
    echo "NOT using SLURM for parameter estimation and optimisation"
    # 3.0.0 - paramEstim : simul - iter00
    "${submit_sim}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter00 "$bestNe" "$bestMe"     
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter00 failed -check your settings and data"
        exit 1
    fi
    # 3.0.1 - paramEstim : Rcode
    #test if posterior_nnet.txt already exist, if yes, then skip
    "$submit_paramEstimR" "$ncores" iter00 "$best" "$nPosterior" 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter00 failed -check your settings and data"
        exit 1
    fi

    # 3.1.0 - paramEstim : simul - iter01
    #test if simuls exists if yes; then skip
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter01 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter00/posterior_nnet.txt gof joint   
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter01 failed -check your settings and data"
    exit 1
    fi
    # 3.1.1 - paramEstim : Rcode
    #echo "running 3.1.1" 
    "$submit_paramEstimR" "$ncores" iter01 "$best" "$nPosterior" # "$binpath"/Rscripts/ 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter01 failed -check your settings and data"
        exit 1
    fi

    # 3.2.0 - paramEstim : simul - iter02
    echo "# 3.2.0 - paramEstim : simul - iter02"
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter02 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter01/posterior_nnet.txt gof randomBeta 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter02 failed -check your settings and data"
    exit 1
    fi
    # 3.2.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter02 "$best" "$nPosterior"  
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter00 failed -check your settings and data"
        exit 1
    fi
   
    # 3.3.0 - paramEstim : simul - iter03
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter03 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter02/posterior_nnet.txt gof joint 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter03 failed -check your settings and data"
        exit 1
    fi
  
    # 3.3.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter03 "$best" "$nPosterior" "$binpath"/Rscripts/  
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter00 failed -check your settings and data"
        exit 1
    fi
 
    # 3.4.0 - paramEstim : simul - iter04
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter04 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter03/posterior_nnet.txt gof randomBeta  
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter04 failed -check your settings and data"
        exit 1
    fi
    # 3.4.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter04 "$best" "$nPosterior" "$binpath"/Rscripts/ 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter00 failed -check your settings and data"
        exit 1
    fi

    # 3.5.0 - paramEstim : simul - iter05
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 01_paramEstim "$best_model"_iter05 "$bestNe" "$bestMe" \
        "$(pwd)"/"$timeStamp"/01_paramEstim/"$best_model"_iter04/posterior_nnet.txt gof joint 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for paramEstim iter05 failed -check your settings and data"
    exit 1
    fi
    # 3.5.1 - paramEstim : Rcode
    "$submit_paramEstimR" "$ncores" iter05 "$best" "$nPosterior" "$binpath"/Rscripts/  
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - paramEstim iter00 failed -check your settings and data"
        exit 1
    fi

    #===============================================================================
    # 4.0.0 - pvals - gof : simuls
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 02_gof_pval gof "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for goodness of fit failed -check your settings and data"
        exit 1
    fi

    # 4.1.0 - pca - gof : simuls
    "${submit_gof}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 03_gof_pca gof "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt gof joint  
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls for goodness of fit failed -check your settings and data"
        exit 1
    fi
 
    # 4.0.1 - pvals - gof : Rcode 
    "${submit_gofR}" "/02_gof_pval/" "$best_model"_iter05  "FALSE" 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - Rscode for goodness of fit failed -check your settings and data"
        exit 1
    fi
   
    # 4.1.1 - pca - gof : Rcode 
    "${submit_gofR}" "/03_gof_pca/" "$best_model"_iter05  "TRUE" 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - Rscode for goodness of fit failed -check your settings and data"
        exit 1
    fi

    #performing and plotting the PCA:
    "${submit_PCA}" "/03_gof_pca/" 
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - Rscode for pca faile -check your settings and data"
        exit 1
    fi

    #===============================================================================
    #here run some option if user wants to compare a best model but different migration patterns
    # eg: m12 = 0 m21=0 m13=1, m31=1, m23=1, m32=1
    #
    #   To implement here
    #
    #===============================================================================
    exit 
    # 5 monolocus comparison 
    "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt isolation        
    if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls monolocus failed -check your settings and data"
    exit 1
    fi

    "${submit_monolocus}" "${nReps}" "$bestModel" "$bestTopo" "$bestBott" 04_locusComp "$bestNe" "$bestMe" \
        "$timeStamp"/01_paramEstim/"$best_model"_iter05/posterior_nnet.txt migration        
     if [[  "${PIPESTATUS[0]}" -ne 0 ]] 
    then
        echo -e "error - simuls monolocus failed -check your settings and data"
    exit 1
    fi
   
    "$submit_monolocusR" 01_results/04_locusComp/ $ncores $ntrees
    
    #===============================================================================
    # 6 correlation between parameters
    #very quick and small
    #do the bash code for that
    sbatch "$submit_corrparam"  
fi
