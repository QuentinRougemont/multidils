# MULTIDILS

## GLOBAL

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


