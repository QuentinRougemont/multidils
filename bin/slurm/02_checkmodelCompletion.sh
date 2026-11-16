#!/bin/bash - 
#SBATCH --time=01:00:00
#SBATCH --job-name=simuls
#SBATCH --output=log_simul-%J.out
#SBATCH --mem=20G
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --array=1-10 
# Move to directory where job was submitted
cd $SLURM_SUBMIT_DIR
#source /local/env/envconda3.sh
conda activate multidils
#===============================================================================

for i in $(find . -name "priorfile.txt1.gz" ) ; do 
    zcat $i |wc -l |awk -v var=$i '{print var"\t"$0}' >> check ; 
done

sed 's#/#\t#g' check \
    |awk '{print $4"\t"$NF"\t"$(NF)-1}' \
    |sort \
    |uniq -c \
    |awk '{print $2"\t"$1*$NF}' >> compute.check
awk '{if ($2!=10000) {print $1}}' compute.check > model.to.run

if [ -s "model.to.run" ] ;
then
awk '{gsub("_","\t",$0); print }' model.to.run \
    |awk -v q="'" '{if($2=="bott")
        {{seq++}; print "p"seq"=$(sbatch","${submit_sim}","${nReps}",$3,$1,"Y 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5," | awk "q"{print $4}"q" )" }
        else
            {{seq++}; print "p"seq"=$(sbatch","${submit_sim}","${nReps}",$3,$1,"N 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5," | awk "q"{print $4}"q" )" }
    }' > rerun.sh

   mkdir -p 01_results/INCOMPLETE_MODELS
   for i in $(cat model.to.run ) ; do mv 01_results/00_ModelComp/$i 01_results/INCOMPLETE_MODELS ; done 
   
   sed -i '1i submit_landscape="$SLURMPATH"/"11_landscape.sh"             ' rerun.sh
   sed -i '1i submit_corrparam="$SLURMPATH"/"10_submit_corr.sh"           ' rerun.sh
   sed -i '1i submit_monolocusR="$SLURMPATH"/"09_submit_monolocusComp.sh" ' rerun.sh
   sed -i '1i submit_monolocus="$SLURMPATH"/"08_submit_monolocus.sh"      ' rerun.sh
   sed -i '1i submit_PCA="$SLURMPATH"/"07_submit_PCA.sh"' rerun.sh
   sed -i '1i submit_gofR="$SLURMPATH"/"06_cp config3.yamlsubmit_gofPCA.sh" ' rerun.sh
   sed -i '1i submit_gof="$SLURMPATH"/"05_submit_gof.sh"                  ' rerun.sh
   sed -i '1i submit_paramEstimR="$SLURMPATH"/"04_paramEstim.sh"          ' rerun.sh
   sed -i '1i submit_modelCompR="$SLURMPATH"/"03_model_comp.sh"           ' rerun.sh
   sed -i '1i submit_sim="$SLURMPATH"/"01_submit_sims.sh"                  ' rerun.sh
   sed -i '1i SLURMPATH=$binpath/slurm/' rerun.sh
   sed -i '1i DEPENDS="--dependency=afterok:"' rerun.sh
   sed -i '1i nReps=$(echo "scale=0; $RefTabSize / $nCPUsSims" |bc -l )' rerun.sh
   sed -i '1i RefTabSize=10000 #the size of the reference table (=total number of reps)' rerun.sh
   sed -i '1i source config.sh ' rerun.sh
   sed -i '1i #/bin/bash\n' rerun.sh
   
   bash rerun.sh 
fi

#sbatch "$DEPENDS""$createInput" "${submit_sim}"  "${nReps}" IM topo3 Y 00_modelComp topo3_bott_IM_1N_1M 1N 1M  |awk '{print $4}' )
