# MULTIDILS


## GLOBAL
in 00_runall.sh
[] 1 - correction vcf2fasta code and test it

[]  2 - add options for comparing models with different directions of migration

[]  3 - add possibility of ghost introgression.

[] 4 - rewrite mscalc : vmprof: 
    2.1. compDiv is the slowest : remove nested for loop
    2.2. compFreq
    2.3. sites


## 2POP:

[] clean all Rscripts

[] add case in test in slumr/noslurm bash code

[] compare two vs three pop for ghost case

[] validate whole new workflow  

## 3POP: 

[] 3 - create and validate snakefile

[] 4 - add d3-stats (pease & hahn)

## 4 POPs

[X] correct mscacl4pop bug

## code optimisation to do :
 pypy3 -m vmprof --jitlog ../z.py <2000.ms


