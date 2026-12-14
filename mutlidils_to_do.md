# MULTIDILS


## GLOBAL
in 00_runall.sh
[] 0 - faire schéma global du workflow

[] 1 - correction vcf2fasta code and test it

[X] 1 - add checks if simuls readily exists

[]  2 - add options for comparing models with different directions of migration

[]  3 - add possibility of ghost introgression.

[] 4 - rewrite mscalc : vmprof: 
    2.1. compDiv is the slowest : remove nested for loop
    2.2. compFreq
    2.3. sites

[] 5 - add option to plot introgression/barriers landscape if FAI exist

[] 6 - also plot correlation between chromosome size and barriers count


[X] 5 - modelComp monolocus : 
[X]    add test for introgression instead of barriers

## 3POP: 

[X] 0 - correlation test

[] 3 - create and validate snakefile

[] 4 - add d3-stats (pease & hahn)

## 4 POPs

[] lancer test 

[x] validate topo3 constant

[X] correct mscacl4pop bug

[] launch test on 10 loci file and paramEstim

## code optimisation to do :
 pypy3 -m vmprof --jitlog ../z.py <2000.ms


