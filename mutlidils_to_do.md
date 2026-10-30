# MULTIDILS



## GLOBAL
in 00_runall.sh
[] 0 - faire schéma global du workflow

[] 1 - add option for vcf or fasta and test it


[X] 1 - add checks if simuls readily exists

[]  2 - add options for comparing models with different directions of migration

[]  3 - add possibility of ghost introgression.

[] 4 - rewrite mscalc : vmprof: 
    2.1. compDiv is the slowest : remove nested for loop
    2.2. compFreq
    2.3. sites


[X] 5 - modelComp monolocus : 
    add test for introgression instead of barriers

## 3POP: 

[] 0 - correlation test

[] 1 - revalidate on JB data

[] 2 - revalidate on small fake test

[] 3 - create and validate snakefile

[] 4 - add d3-stats (pease & hahn)

## 4 POPs

[] fasta2abc4pop.y : 
Consider using 'with' for resource-allocating operations (consider-using-with)
Formatting a regular string which could be an f-string (consider-using-f-string)

[x] validate topo3 constant

[] correct mscacl4pop bug

[] launch test on 10 loci file and paramEstim

 pypy3 -m vmprof --jitlog ../z.py <2000.ms



#### 
#vcf2fasta
Traceback (most recent call last):
  File "/home/quentin/TMP/./CLEAN_VCF2FASTA_FLORENT.py", line 153, in <module>
    sites = np.ravel(sites)
  File "/home/quentin/miniforge3/lib/python3.10/site-packages/numpy/core/fromnumeric.py", line 1874, in ravel
    return asanyarray(a).ravel(order=order)
ValueError: setting an array element with a sequence. The requested array has an inhomogeneous shape after 1 dimensions. The detected shape was (48947191,) + inhomogeneous part.

4. model4pops: revoir priorgen : probablement trop de valeurs impossibles.
cat: write error: Broken pipe
 Infinite coalescent time. No migration.
cat: write error: Broken pipe


cd /home/quentin/4POPv2/01_results//00_modelComp/topo1_constant_AM_1N_1M/topo1_constant_AM_1N_1M_40; python /home/quentin/4POPv2/bin//priorgen4pop.py  datapath=/home/quentin/4POPv2/01_results/ simulationpath=/home/quentin/4POPv2/01_results//00_modelComp/topo1_constant_AM_1N_1M/topo1_constant_AM_1N_1M_40 model=AM topology=topo1 nMultilocus=250 bottleneck=N AB=1 BA=1 BC=1 CB=1 AC=0 CA=0 AD=0 DA=0 BD=1 DB=1 CD=1 DC=1 Ne=1N MigType=1M >/home/quentin/4POPv2/01_results//00_modelComp/topo1_constant_AM_1N_1M/topo1_constant_AM_1N_1M_40/priors.ms ;cat priors.ms | /home/quentin/4POPv2/bin//msnsam tbs 24750 -t tbs -r tbs tbs -I 4 tbs tbs tbs tbs 0 -n 1 tbs -n 2 tbs -n 3 tbs -n 4 tbs -em tbs 1 3 tbs -em tbs 3 1 tbs -em tbs 2 4 tbs -em tbs 4 2 tbs -em tbs 1 2 tbs -em tbs 2 1 tbs -em tbs 2 3 tbs -em tbs 3 2 tbs -em tbs 1 4 tbs -em tbs 4 1 tbs -em tbs 3 4 tbs -em tbs 4 3 tbs -ej tbs 3 2 -en tbs 2 tbs -ej tbs 2 4 -en tbs 4 tbs -ej tbs 4 1 -eN tbs tbs > /home/quentin/4POPv2/01_results//00_modelComp/topo1_constant_AM_1N_1M/topo1_constant_AM_1N_1M_40/ms.out ;cat /home/quentin/4POPv2/01_results//00_modelComp/topo1_constant_AM_1N_1M/topo1_constant_AM_1N_1M_40/ms.out |pypy /home/quentin/4POPv2/bin//mscalc_4pop.py 0


