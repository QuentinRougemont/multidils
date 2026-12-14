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
source config.sh
#===============================================================================
for i in $(find . -path "./$timeStamp/00_modelComp/*" -name "priorfile.txt1.gz" ) ; do 
    zcat $i |sed 1d |wc -l |awk -v var=$i '{print var"\t"$0}' >> check2 ; 
done
sed 's#/#\t#g' check2 \
    |awk '{print $4"\t"$NF}' \
    | awk '
  NR == 0 { print; next }
  { a[$1] += $2 }
  END {
    for (i in a) {
      printf "%-15s\t%s\n", i, a[i];
    }
  }
' >> compute.check
awk -v var="$RefTabSize" '{if ($2 <var) {print $1}}' compute.check > model.to.run
if [ -s "model.to.run" ] ;
then
awk '{gsub("_","\t",$0); print }' model.to.run \
    |awk -v q="'" '{if($2=="bott")
        {{seq++}; print "p"seq"=$(sbatch","${submit_sim}","${nReps}",$3,$1,"Y 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5," | awk "q"{print $4}"q" )" }
        else
            {{seq++}; print "p"seq"=$(sbatch","${submit_sim}","${nReps}",$3,$1,"N 00_modelComp",$1"_"$2"_"$3"_"$4"_"$5,$4,$5," | awk "q"{print $4}"q" )" }
    }' > rerun.sh
    TIMESTAMP=$(date +%Y%m%d%H%M%S)
    for i in $(cat model.to.run ) ; do
      echo -e "cd 01_results/00_modelComp/$i\nfor j in topo* ; do mv "\$j" "\$j"$TIMESTAMP ; done\ncd ../../../" >> rename.tmp ;
    done
    sed -i 's/$j/"$j"/g' rename.tmp
    bash rename.tmp
    sed -i '1i submit_sim="$SLURMPATH"/"01_submit_sims.sh"                  ' rerun.sh
    sed -i '1i SLURMPATH=$binpath/slurm/' rerun.sh
    sed -i '1i DEPENDS="--dependency=afterok:"' rerun.sh
    sed -i '1i nReps=$(echo "scale=0; $RefTabSize / $nCPUsSims" |bc -l )' rerun.sh
    sed -i '1i RefTabSize=X' rerun.sh
    sed -i '1i source config.sh ' rerun.sh
    sed -i '1i #/bin/bash\n' rerun.sh

    neededsims=$(sort -k2,2 -n compute.check  |head -n 1 |awk '{print 10000 - $2}' |uniq )
    if [ $neededsims -lt $nCPUsSims ] ; then neededsims=1 ; fi
    sed -i "s/RefTabSize=.*$/RefTabSize=$neededsims/" rerun.sh
    bash rerun.sh
    rm rerun.sh model.to.run compute.check check rename.tmp
else
    echo ""
fi
